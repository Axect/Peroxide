//! NetCDF-C ABI. The lock spans open/create through close, including Drop.
use super::super::NETCDF_LOCK;
use super::*;
use anyhow::{bail, Context};
use std::ffi::{c_char, c_int, c_void, CStr, CString};
use std::mem::size_of;
use std::ptr;

const NC_NETCDF4: c_int = 0x1000;
const NC_BYTE: c_int = 1;
const NC_CHAR: c_int = 2;
const NC_SHORT: c_int = 3;
const NC_INT: c_int = 4;
const NC_FLOAT: c_int = 5;
const NC_DOUBLE: c_int = 6;
const NC_UBYTE: c_int = 7;
const NC_USHORT: c_int = 8;
const NC_UINT: c_int = 9;
const NC_INT64: c_int = 10;
const NC_UINT64: c_int = 11;
const NC_STRING: c_int = 12;

#[link(name = "netcdf")]
extern "C" {
    fn nc_strerror(status: c_int) -> *const c_char;
    fn nc_create(path: *const c_char, mode: c_int, id: *mut c_int) -> c_int;
    fn nc_open(path: *const c_char, mode: c_int, id: *mut c_int) -> c_int;
    fn nc_close(id: c_int) -> c_int;
    fn nc_def_dim(id: c_int, name: *const c_char, len: usize, dim: *mut c_int) -> c_int;
    fn nc_def_var(
        id: c_int,
        name: *const c_char,
        kind: c_int,
        rank: c_int,
        dims: *const c_int,
        var: *mut c_int,
    ) -> c_int;
    fn nc_enddef(id: c_int) -> c_int;
    fn nc_inq_nvars(id: c_int, n: *mut c_int) -> c_int;
    fn nc_inq_varid(id: c_int, name: *const c_char, var: *mut c_int) -> c_int;
    fn nc_inq_varname(id: c_int, var: c_int, name: *mut c_char) -> c_int;
    fn nc_inq_vartype(id: c_int, var: c_int, kind: *mut c_int) -> c_int;
    fn nc_inq_varndims(id: c_int, var: c_int, rank: *mut c_int) -> c_int;
    fn nc_inq_vardimid(id: c_int, var: c_int, dims: *mut c_int) -> c_int;
    fn nc_inq_dimlen(id: c_int, dim: c_int, len: *mut usize) -> c_int;
    fn nc_get_vara(
        id: c_int,
        var: c_int,
        start: *const usize,
        count: *const usize,
        data: *mut c_void,
    ) -> c_int;
    fn nc_put_vara(
        id: c_int,
        var: c_int,
        start: *const usize,
        count: *const usize,
        data: *const c_void,
    ) -> c_int;
    fn nc_free_string(n: usize, data: *mut *mut c_char) -> c_int;
}

fn check(status: c_int) -> Result<()> {
    if status != 0 {
        // NetCDF returns a static, NUL-terminated error message.
        let msg = unsafe { CStr::from_ptr(nc_strerror(status)) };
        bail!("NetCDF-C ({status}): {}", msg.to_string_lossy());
    }
    Ok(())
}

struct Handle(c_int);
impl Drop for Handle {
    fn drop(&mut self) {
        unsafe {
            nc_close(self.0);
        }
    }
}

fn with_file<T>(path: &str, create: bool, f: impl FnOnce(c_int) -> Result<T>) -> Result<T> {
    let path = CString::new(path)?;
    let _lock = NETCDF_LOCK
        .lock()
        .map_err(|_| anyhow::anyhow!("NetCDF lock poisoned"))?;
    let mut id = 0;
    // The path and output id remain live for the complete call.
    unsafe {
        check(if create {
            nc_create(path.as_ptr(), NC_NETCDF4, &mut id)
        } else {
            nc_open(path.as_ptr(), 0, &mut id)
        })?;
    }
    let handle = Handle(id);
    let result = f(id);
    // Drop handles unwinding; on normal paths surface close/flush errors.
    std::mem::forget(handle);
    let close = check(unsafe { nc_close(id) });
    match (result, close) {
        (Err(e), Err(close)) => Err(e.context(format!("also failed to close: {close}"))),
        (result, close) => {
            close?;
            result
        }
    }
}

fn kind(values: &DTypeArray) -> Result<c_int> {
    use DTypeArray::*;
    Ok(match values {
        I8(_) => NC_BYTE,
        I16(_) => NC_SHORT,
        I32(_) => NC_INT,
        I64(_) | ISIZE(_) => NC_INT64,
        U8(_) | Bool(_) => NC_UBYTE,
        U16(_) => NC_USHORT,
        U32(_) => NC_UINT,
        U64(_) | USIZE(_) => NC_UINT64,
        F32(_) => NC_FLOAT,
        F64(_) => NC_DOUBLE,
        Char(v) => {
            ensure!(
                v.iter().all(|&x| x as u32 <= 255),
                "character does not fit NC_UBYTE"
            );
            NC_UBYTE
        }
        Str(v) => {
            ensure!(
                v.iter().all(|s| !s.as_bytes().contains(&0)),
                "NUL in NC_STRING"
            );
            NC_STRING
        }
    })
}

pub(super) fn write(df: &DataFrame, path: &str) -> Result<()> {
    // Check value conversions before truncating a destination.
    let kinds = df
        .data
        .iter()
        .map(|s| kind(&s.values))
        .collect::<Result<Vec<_>>>()?;
    with_file(path, true, |id| {
        let mut ids = Vec::with_capacity(df.data.len());
        for (i, ((name, s), ty)) in df.ics.iter().zip(&df.data).zip(kinds).enumerate() {
            let dim_name = CString::new(format!("{i}th col"))?;
            let name = CString::new(name.as_str())?;
            let (mut dim, mut var) = (0, 0);
            // Exactly one dimension id is passed and both names are C strings.
            unsafe {
                check(nc_def_dim(id, dim_name.as_ptr(), s.len(), &mut dim))?;
                check(nc_def_var(id, name.as_ptr(), ty, 1, &dim, &mut var))?;
            }
            ids.push(var);
        }
        check(unsafe { nc_enddef(id) })?;
        for (s, var) in df.data.iter().zip(ids) {
            if s.is_empty() {
                continue;
            }
            // These variants match kind() exactly. No Rust bool, char, usize
            // or String representation crosses the ABI boundary.
            macro_rules! put {
                ($v:expr) => {{
                    let values = $v;
                    check(unsafe {
                        nc_put_vara(id, var, &0, &values.len(), values.as_ptr().cast())
                    })?;
                }};
            }
            use DTypeArray::*;
            match &s.values {
                I8(v) => put!(v),
                I16(v) => put!(v),
                I32(v) => put!(v),
                I64(v) => put!(v),
                U8(v) => put!(v),
                U16(v) => put!(v),
                U32(v) => put!(v),
                U64(v) => put!(v),
                F32(v) => put!(v),
                F64(v) => put!(v),
                USIZE(v) => put!(v.iter().map(|&x| x as u64).collect::<Vec<_>>()),
                ISIZE(v) => put!(v.iter().map(|&x| x as i64).collect::<Vec<_>>()),
                Bool(v) => put!(v.iter().map(|&x| u8::from(x)).collect::<Vec<_>>()),
                Char(v) => put!(v.iter().map(|&x| x as u8).collect::<Vec<_>>()),
                Str(v) => {
                    for (i, x) in v.iter().enumerate() {
                        let text = CString::new(x.as_str())?;
                        check(unsafe {
                            nc_put_vara(
                                id,
                                var,
                                &i,
                                &1,
                                (&text.as_ptr() as *const *const c_char).cast(),
                            )
                        })?;
                    }
                }
            }
        }
        Ok(())
    })
}

fn column(id: c_int, var: c_int, remaining: &mut usize) -> Result<Series> {
    let (mut rank, mut dim, mut n, mut ty) = (0, 0, 0, 0);
    // Query rank separately: nc_inq_vardimid writes rank integers.
    unsafe {
        check(nc_inq_varndims(id, var, &mut rank))?;
        ensure!(rank == 1, "expected one dimension, found {rank}");
        check(nc_inq_vardimid(id, var, &mut dim))?;
        check(nc_inq_dimlen(id, dim, &mut n))?;
        check(nc_inq_vartype(id, var, &mut ty))?;
    }
    // The raw accessors use the variable's native type. Only fixed-width
    // primitive matches below can reach this macro. Bound the exact count,
    // even for unlimited dimensions which might subsequently grow.
    macro_rules! get {
        ($t:ty) => {{
            charge(remaining, n, size_of::<$t>())?;
            let mut values = Vec::<$t>::new();
            values.try_reserve_exact(n)?;
            if n != 0 {
                values.resize(n, <$t>::default());
                check(unsafe { nc_get_vara(id, var, &0, &n, values.as_mut_ptr().cast()) })?;
            }
            values
        }};
    }
    Ok(match ty {
        NC_BYTE => Series::new(get!(i8)),
        NC_SHORT => Series::new(get!(i16)),
        NC_INT => Series::new(get!(i32)),
        NC_INT64 => Series::new(get!(i64)),
        NC_UBYTE => Series::new(get!(u8)),
        NC_USHORT => Series::new(get!(u16)),
        NC_UINT => Series::new(get!(u32)),
        NC_UINT64 => Series::new(get!(u64)),
        NC_FLOAT => Series::new(get!(f32)),
        NC_DOUBLE => Series::new(get!(f64)),
        NC_CHAR => {
            charge(remaining, n, size_of::<char>() - 1)?;
            Series::new(get!(u8).into_iter().map(char::from).collect::<Vec<_>>())
        }
        NC_STRING => {
            charge(remaining, n, size_of::<String>())?;
            let mut values = Vec::new();
            values.try_reserve_exact(n)?;
            for i in 0..n {
                let mut p: *mut c_char = ptr::null_mut();
                // Each successful read hands back one owned C string. Copy
                // and free it before propagating UTF-8 or size errors.
                unsafe {
                    check(nc_get_vara(
                        id,
                        var,
                        &i,
                        &1,
                        (&mut p as *mut *mut c_char).cast(),
                    ))?;
                    ensure!(!p.is_null(), "null NC_STRING");
                    let text = CStr::from_ptr(p)
                        .to_str()
                        .map_err(anyhow::Error::from)
                        .and_then(|s| {
                            charge(remaining, s.len(), 1)?;
                            Ok(s.to_owned())
                        });
                    check(nc_free_string(1, &mut p))?;
                    values.push(text?);
                }
            }
            Series::new(values)
        }
        _ => bail!("unsupported NetCDF type {ty}"),
    })
}

pub(super) fn read(path: &str, names: Option<&[&str]>) -> Result<DataFrame> {
    with_file(path, false, |id| {
        let mut df = DataFrame::new(vec![]);
        let mut remaining = MAX_BYTES;
        let mut append = |var, name: String| -> Result<()> {
            df.data
                .push(column(id, var, &mut remaining).with_context(|| format!("reading {name}"))?);
            df.ics.push(name);
            Ok(())
        };
        // NC_MAX_NAME is 256 bytes excluding the trailing NUL.
        if let Some(names) = names {
            for &name in names {
                ensure!(valid_name(name), "invalid variable name");
                let cname = CString::new(name)?;
                let mut var = 0;
                check(unsafe { nc_inq_varid(id, cname.as_ptr(), &mut var) })
                    .with_context(|| format!("looking up {name}"))?;
                append(var, name.to_owned())?;
            }
        } else {
            let mut count = 0;
            check(unsafe { nc_inq_nvars(id, &mut count) })?;
            ensure!(count >= 0, "invalid variable count");
            for var in 0..count {
                let mut buf = [0u8; 257];
                check(unsafe { nc_inq_varname(id, var, buf.as_mut_ptr().cast()) })?;
                append(var, CStr::from_bytes_until_nul(&buf)?.to_str()?.to_owned())?;
            }
        }
        Ok(df)
    })
}
