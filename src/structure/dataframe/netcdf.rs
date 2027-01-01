use super::{DType, DTypeArray, DataFrame, Series, TypedVector};
use anyhow::{ensure, Result};
use std::{collections::HashSet, error::Error, fs::File, io::Read};

#[cfg(feature = "nc")]
#[path = "netcdf_c.rs"]
mod c;
#[cfg(feature = "nc-native")]
#[path = "netcdf_classic.rs"]
mod classic;

type NcResult<T> = std::result::Result<T, Box<dyn Error>>;

/// One-dimensional variables in the root group, in file or requested order.
/// Columns may have different lengths. Values are raw: attributes (including
/// fill values, scale and offset) are not applied or preserved. Duplicate and
/// missing requested names are errors. Reads limit decoded data to 1 GiB.
///
/// `nc-native` reads CDF-1/2 and writes CDF-1 by default. `nc` (alias
/// `netcdf`) links system libnetcdf, writes NetCDF-4, and reads classic and
/// NetCDF-4 files. With both, classic signatures use the native reader.
/// The C writer stores bool and byte-sized char as u8, usize/isize as
/// u64/i64. Larger characters and embedded NULs in strings are rejected.
///
/// ```no_run
/// use peroxide::prelude::*;
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let mut df = DataFrame::new(vec![]);
/// df.push("x", Series::new(vec![1i32, 2]));
/// df.write_nc("points.nc")?;
/// assert_eq!(DataFrame::read_nc_by_header("points.nc", vec!["x"])?, df);
/// # Ok(()) }
/// ```
pub trait WithNetCDF: Sized {
    fn write_nc(&self, file_path: &str) -> NcResult<()>;
    fn read_nc(file_path: &str) -> NcResult<Self>;
    fn read_nc_by_header(file_path: &str, header: Vec<&str>) -> NcResult<Self>;
}

impl WithNetCDF for DataFrame {
    fn write_nc(&self, path: &str) -> NcResult<()> {
        #[cfg(feature = "nc")]
        {
            validate(self)?;
            Ok(c::write(self, path)?)
        }
        #[cfg(not(feature = "nc"))]
        {
            self.write_nc_classic(path)
        }
    }
    fn read_nc(path: &str) -> NcResult<Self> {
        Ok(read(path, None)?)
    }
    fn read_nc_by_header(path: &str, header: Vec<&str>) -> NcResult<Self> {
        Ok(read(path, Some(&header))?)
    }
}

fn read(path: &str, names: Option<&[&str]>) -> Result<DataFrame> {
    if let Some(header) = names {
        let mut seen = HashSet::new();
        for name in header {
            ensure!(seen.insert(name), "duplicate variable: {name}");
        }
    }
    let mut file = File::open(path)?;
    let mut magic = [0; 4];
    file.read_exact(&mut magic)?;
    match &magic {
        #[cfg(feature = "nc-native")]
        b"CDF\x01" | b"CDF\x02" => classic::read(file, magic[3], names),
        #[cfg(feature = "nc")]
        b"\x89HDF" => {
            file.read_exact(&mut magic)?;
            ensure!(&magic == b"\r\n\x1a\n", "invalid HDF5 signature");
            c::read(path, names)
        }
        #[cfg(all(feature = "nc", not(feature = "nc-native")))]
        b"CDF\x01" | b"CDF\x02" => c::read(path, names),
        _ => anyhow::bail!("unsupported NetCDF signature or disabled backend: {magic:?}"),
    }
}

fn valid_name(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= 256
        && !name.ends_with(' ')
        && (name.as_bytes()[0].is_ascii_alphanumeric()
            || name.starts_with('_')
            || !name.as_bytes()[0].is_ascii())
        && !name.bytes().any(|b| b.is_ascii_control() || b == b'/')
}

fn validate(df: &DataFrame) -> Result<()> {
    ensure!(
        df.ics.len() == df.data.len(),
        "NetCDF column/header mismatch"
    );
    let mut names = HashSet::new();
    for (name, s) in df.ics.iter().zip(&df.data) {
        ensure!(
            valid_name(name) && names.insert(name),
            "invalid or duplicate variable: {name:?}"
        );
        use DTypeArray::*;
        let dtype = match &s.values {
            U8(_) => DType::U8,
            U16(_) => DType::U16,
            U32(_) => DType::U32,
            U64(_) => DType::U64,
            I8(_) => DType::I8,
            I16(_) => DType::I16,
            I32(_) => DType::I32,
            I64(_) => DType::I64,
            F32(_) => DType::F32,
            F64(_) => DType::F64,
            Bool(_) => DType::Bool,
            Char(_) => DType::Char,
            Str(_) => DType::Str,
            USIZE(_) => DType::USIZE,
            ISIZE(_) => DType::ISIZE,
        };
        ensure!(dtype == s.dtype, "dtype mismatch for {name}");
    }
    Ok(())
}

const MAX_BYTES: usize = 1 << 30;
fn charge(remaining: &mut usize, len: usize, width: usize) -> Result<()> {
    ensure!(
        len <= *remaining / width,
        "NetCDF decoded data exceeds 1 GiB"
    );
    *remaining -= len * width;
    Ok(())
}
