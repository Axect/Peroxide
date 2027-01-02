use super::{DTypeArray, DataFrame, Series, TypedVector};
use crate::structure::matrix::{matrix, Matrix, Shape};
use crate::traits::matrix::MatrixTrait;
use anyhow::{bail, ensure, Context, Result};
use std::convert::TryFrom;

// Only these entry points cross the ABI. Handles never escape the locked closure.
mod ffi {
    use super::super::NETCDF_LOCK;
    use anyhow::{ensure, Context, Result};
    use std::convert::TryFrom;
    use std::ffi::{c_char, c_int, c_void, CString};
    use std::mem::size_of;
    use std::ptr;

    extern "C" {
        fn peroxide_h5_open(path: *const c_char, write: c_int) -> i64;
        fn peroxide_h5_dataset(
            file: i64,
            name: *const c_char,
            ty: *const c_char,
            rank: c_int,
            dims: *mut u64,
            write: c_int,
        ) -> i64;
        fn peroxide_h5_transfer(
            ds: i64,
            ty: *const c_char,
            len: u64,
            width: usize,
            out: *mut c_void,
            input: *const c_void,
        ) -> c_int;
        fn H5Fclose(file: i64) -> c_int;
        fn H5Dclose(ds: i64) -> c_int;
    }

    struct Handle(i64, unsafe extern "C" fn(i64) -> c_int);
    impl Handle {
        fn close(mut self) -> Result<()> {
            let id = std::mem::replace(&mut self.0, -1);
            // SAFETY: this is the unique owner of the ID from the matching open.
            ensure!(unsafe { (self.1)(id) } >= 0, "HDF5 close failed");
            Ok(())
        }
    }
    impl Drop for Handle {
        fn drop(&mut self) {
            if self.0 >= 0 {
                // SAFETY: on early return the ID has not been closed yet.
                unsafe {
                    (self.1)(self.0);
                }
            }
        }
    }

    pub(super) trait Number: Copy + Default {
        const TAG: &'static str;
    }
    macro_rules! numbers {
        ($($t:ty),*) => { $(impl Number for $t {
            const TAG: &'static str = concat!(stringify!($t), "\0");
        })* };
    }
    numbers!(u8, u16, u32, u64, i8, i16, i32, i64, f32, f64);

    pub(super) struct File {
        handle: Handle,
        remaining: usize,
    }

    pub(super) fn with_file<T>(
        path: &str,
        write: bool,
        f: impl FnOnce(&mut File) -> Result<T>,
    ) -> Result<T> {
        let path = CString::new(path)?;
        let _lock = NETCDF_LOCK
            .lock()
            .map_err(|_| anyhow::anyhow!("HDF5 lock poisoned"))?;
        // SAFETY: the C string outlives the call; all handles close before unlock.
        let id = unsafe { peroxide_h5_open(path.as_ptr(), write.into()) };
        ensure!(id >= 0, "cannot open HDF5 file {:?}", path);
        let mut file = File {
            handle: Handle(id, H5Fclose),
            remaining: 512 * 1024 * 1024,
        };
        let value = f(&mut file)?;
        file.handle.close()?;
        Ok(value)
    }

    impl File {
        pub(super) fn charge<T>(&mut self, n: usize) -> Result<()> {
            self.remaining = n
                .checked_mul(size_of::<T>())
                .and_then(|bytes| self.remaining.checked_sub(bytes))
                .context("HDF5 read exceeds 512 MiB budget")?;
            Ok(())
        }

        fn dataset<T: Number>(&self, name: &str, dims: &mut [u64], write: bool) -> Result<Handle> {
            let key = CString::new(name)?;
            // SAFETY: NUL-terminated inputs and exactly rank writable dimensions.
            let id = unsafe {
                peroxide_h5_dataset(
                    self.handle.0,
                    key.as_ptr(),
                    T::TAG.as_ptr().cast(),
                    c_int::try_from(dims.len())?,
                    dims.as_mut_ptr(),
                    write.into(),
                )
            };
            ensure!(
                id >= 0,
                "missing, invalid or unsupported HDF5 dataset {name}"
            );
            Ok(Handle(id, H5Dclose))
        }

        pub(super) fn write<T: Number>(&self, name: &str, values: &[T]) -> Result<()> {
            self.write_dims(name, &mut [values.len() as u64], values)
        }

        pub(super) fn write_dims<T: Number>(
            &self,
            name: &str,
            dims: &mut [u64],
            values: &[T],
        ) -> Result<()> {
            ensure!(
                count(dims)? == values.len(),
                "incorrect HDF5 shape for {name}"
            );
            let ds = self.dataset::<T>(name, dims, true)?;
            // SAFETY: the shim checks element width and uses the slice length as memory extent.
            let rc = unsafe {
                peroxide_h5_transfer(
                    ds.0,
                    T::TAG.as_ptr().cast(),
                    values.len() as u64,
                    size_of::<T>(),
                    ptr::null_mut(),
                    values.as_ptr().cast(),
                )
            };
            ensure!(rc >= 0, "HDF5 write failed for {name}");
            ds.close()
        }

        pub(super) fn read<T: Number>(
            &mut self,
            name: &str,
            expected: Option<usize>,
        ) -> Result<Vec<T>> {
            self.read_dims(name, &mut [0], expected)
        }

        pub(super) fn read_dims<T: Number>(
            &mut self,
            name: &str,
            dims: &mut [u64],
            expected: Option<usize>,
        ) -> Result<Vec<T>> {
            let ds = self.dataset::<T>(name, dims, false)?;
            let n = count(dims)?;
            ensure!(
                expected.is_none_or(|len| len == n),
                "incorrect HDF5 length for {name}"
            );
            self.charge::<T>(n)?;
            let mut values = Vec::<T>::new();
            values.try_reserve_exact(n)?;
            values.resize(n, T::default());
            // SAFETY: initialized numeric storage, writable for n elements. The shim
            // checks width and passes an explicit bounded memory space to HDF5.
            let rc = unsafe {
                peroxide_h5_transfer(
                    ds.0,
                    T::TAG.as_ptr().cast(),
                    n as u64,
                    size_of::<T>(),
                    values.as_mut_ptr().cast(),
                    ptr::null(),
                )
            };
            ensure!(rc >= 0, "HDF5 read failed for {name}");
            ds.close()?;
            Ok(values)
        }
    }

    fn count(dims: &[u64]) -> Result<usize> {
        dims.iter().try_fold(1usize, |n, &d| {
            let d = usize::try_from(d)?;
            ensure!(d <= isize::MAX as usize, "oversize HDF5 dimension");
            n.checked_mul(d).context("HDF5 dimension overflow")
        })
    }
}

use ffi::{with_file, File};

fn write_column(file: &File, i: usize, series: &Series) -> Result<()> {
    let key = format!("values_{i}");
    // A caller can mark an existing value null. Do not copy its hidden
    // payload into a dataset visible to readers that ignore the mask.
    macro_rules! store {
        ($tag:literal, $v:expr) => {{
            let values = $v;
            if series.null_count() == 0 {
                file.write(&key, values)?;
            } else {
                let data = values
                    .iter()
                    .enumerate()
                    .map(|(r, &x)| {
                        if series.is_null(r) {
                            Default::default()
                        } else {
                            x
                        }
                    })
                    .collect::<Vec<_>>();
                file.write(&key, &data)?;
            }
            $tag
        }};
    }
    let tag = match &series.values {
        DTypeArray::U8(v) => store!("u8", v),
        DTypeArray::U16(v) => store!("u16", v),
        DTypeArray::U32(v) => store!("u32", v),
        DTypeArray::U64(v) => store!("u64", v),
        DTypeArray::I8(v) => store!("i8", v),
        DTypeArray::I16(v) => store!("i16", v),
        DTypeArray::I32(v) => store!("i32", v),
        DTypeArray::I64(v) => store!("i64", v),
        DTypeArray::F32(v) => store!("f32", v),
        DTypeArray::F64(v) => store!("f64", v),
        DTypeArray::USIZE(v) => store!("usize", &v.iter().map(|&x| x as u64).collect::<Vec<_>>()),
        DTypeArray::ISIZE(v) => store!("isize", &v.iter().map(|&x| x as i64).collect::<Vec<_>>()),
        DTypeArray::Char(v) => store!("char", &v.iter().map(|&x| x as u32).collect::<Vec<_>>()),
        DTypeArray::Bool(v) => store!("bool", &v.iter().map(|&x| u8::from(x)).collect::<Vec<_>>()),
        DTypeArray::Str(v) => {
            let mut offsets = Vec::with_capacity(v.len() + 1);
            offsets.push(0u64);
            let mut bytes = Vec::new();
            for (r, s) in v.iter().enumerate() {
                if !series.is_null(r) {
                    bytes.try_reserve(s.len())?;
                    bytes.extend_from_slice(s.as_bytes());
                }
                offsets.push(bytes.len() as u64);
            }
            file.write(&format!("offsets_{i}"), &offsets)?;
            file.write(&key, &bytes)?;
            "str"
        }
    };
    file.write(&format!("dtype_{i}"), tag.as_bytes())?;
    let valid: Vec<_> = (0..series.len())
        .map(|r| u8::from(!series.is_null(r)))
        .collect();
    file.write(&format!("valid_{i}"), &valid)
}

fn read_column(file: &mut File, i: usize, rows: usize) -> Result<Series> {
    let key = format!("values_{i}");
    let n = Some(rows);
    let tag = file.read::<u8>(&format!("dtype_{i}"), None)?;
    let mut series = match tag.as_slice() {
        b"u8" => Series::new(file.read::<u8>(&key, n)?),
        b"u16" => Series::new(file.read::<u16>(&key, n)?),
        b"u32" => Series::new(file.read::<u32>(&key, n)?),
        b"u64" => Series::new(file.read::<u64>(&key, n)?),
        b"i8" => Series::new(file.read::<i8>(&key, n)?),
        b"i16" => Series::new(file.read::<i16>(&key, n)?),
        b"i32" => Series::new(file.read::<i32>(&key, n)?),
        b"i64" => Series::new(file.read::<i64>(&key, n)?),
        b"f32" => Series::new(file.read::<f32>(&key, n)?),
        b"f64" => Series::new(file.read::<f64>(&key, n)?),
        b"usize" => Series::new(
            file.read::<u64>(&key, n)?
                .into_iter()
                .map(usize::try_from)
                .collect::<Result<Vec<_>, _>>()?,
        ),
        b"isize" => Series::new(
            file.read::<i64>(&key, n)?
                .into_iter()
                .map(isize::try_from)
                .collect::<Result<Vec<_>, _>>()?,
        ),
        b"char" => Series::new(
            file.read::<u32>(&key, n)?
                .into_iter()
                .map(char::try_from)
                .collect::<Result<Vec<_>, _>>()?,
        ),
        b"bool" => {
            let bytes = file.read::<u8>(&key, n)?;
            ensure!(bytes.iter().all(|&b| b <= 1), "invalid HDF5 boolean");
            Series::new(bytes.into_iter().map(|b| b == 1).collect::<Vec<_>>())
        }
        b"str" => {
            let offsets = file.read::<u64>(
                &format!("offsets_{i}"),
                Some(rows.checked_add(1).context("offset count overflow")?),
            )?;
            let text = String::from_utf8(file.read(&key, None)?)?;
            ensure!(
                offsets[0] == 0 && offsets[rows] == text.len() as u64,
                "invalid HDF5 string bounds"
            );
            file.charge::<String>(rows)?;
            let mut values = Vec::with_capacity(rows);
            for pair in offsets.windows(2) {
                let range = usize::try_from(pair[0])?..usize::try_from(pair[1])?;
                values.push(
                    text.get(range)
                        .context("invalid HDF5 UTF-8 offsets")?
                        .to_owned(),
                );
            }
            Series::new(values)
        }
        _ => bail!("unsupported HDF5 dtype in column {i}"),
    };
    for (r, bit) in file
        .read::<u8>(&format!("valid_{i}"), n)?
        .into_iter()
        .enumerate()
    {
        match bit {
            0 => series.set_null(r),
            1 => (),
            _ => bail!("invalid HDF5 validity byte"),
        }
    }
    Ok(series)
}

impl DataFrame {
    /// Replace a file with a rectangular Peroxide HDF5 frame (feature `hdf5`,
    /// system HDF5 >= 1.10 via pkg-config). Not atomic. All dtypes supported.
    /// Root `peroxide_frame` is u64 [version=1, rows, columns]. Column i has
    /// UTF-8 byte `name_i` and `dtype_i` (lowercase Rust type, `str` for strings),
    /// u8 `valid_i` (1 present, 0 null) and `values_i`. Numbers are little-endian;
    /// bool is u8, char is u32, pointer integers are 64-bit. Strings use concatenated
    /// UTF-8 bytes with `offsets_i` (rows+1 u64 byte boundaries). NaN is not null.
    ///
    /// ```no_run
    /// use peroxide::fuga::*;
    /// let frame = DataFrame::new(vec![Series::from_options(vec![Some(1u32), None])]);
    /// frame.write_hdf5("table.h5")?;
    /// let copy = DataFrame::read_hdf5("table.h5")?;
    /// assert!(copy[0].is_null(1));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn write_hdf5(&self, path: &str) -> Result<()> {
        self.validate()?;
        let rows = self.data.first().map_or(0, Series::len);
        with_file(path, true, |file| {
            file.write("peroxide_frame", &[1, rows as u64, self.data.len() as u64])?;
            for (i, series) in self.data.iter().enumerate() {
                file.write(&format!("name_{i}"), self.ics[i].as_bytes())?;
                write_column(file, i, series)?;
            }
            Ok(())
        })
    }

    /// Read the versioned schema in [`Self::write_hdf5`], not arbitrary tables.
    /// Only unfiltered contiguous or compact datasets via root hard links are
    /// supported. The read budget is 512 MiB of datasets plus column and string
    /// descriptors; larger files can be written but require another reader.
    pub fn read_hdf5(path: &str) -> Result<Self> {
        with_file(path, false, |file| {
            let meta = file.read::<u64>("peroxide_frame", Some(3))?;
            ensure!(meta[0] == 1, "unsupported HDF5 frame version");
            let rows = usize::try_from(meta[1])?;
            let cols = usize::try_from(meta[2])?;
            ensure!(cols > 0 || rows == 0, "nonempty HDF5 frame without columns");
            file.charge::<(String, Series)>(cols)?;
            let mut frame = Self::new(Vec::new());
            for i in 0..cols {
                frame
                    .ics
                    .push(String::from_utf8(file.read(&format!("name_{i}"), None)?)?);
                frame.data.push(read_column(file, i, rows)?);
            }
            frame.validate()?;
            Ok(frame)
        })
    }
}

impl Matrix {
    /// Replace a file with one rank-two little-endian f64 dataset `/matrix`.
    /// Both storage orders produce the same logical rows. Not atomic.
    ///
    /// ```no_run
    /// use peroxide::fuga::*;
    /// let m = matrix(vec![1, 3, 2, 4], 2, 2, Col);
    /// m.write_hdf5("matrix.h5")?;
    /// let copy = Matrix::read_hdf5("matrix.h5")?;
    /// assert_eq!(copy[(0, 1)], 2.0);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn write_hdf5(&self, path: &str) -> Result<()> {
        ensure!(
            self.row.checked_mul(self.col) == Some(self.data.len()),
            "invalid matrix dimensions"
        );
        with_file(path, true, |file| {
            let reordered;
            let data = match self.shape {
                Shape::Row => &self.data,
                Shape::Col => {
                    reordered = self.change_shape();
                    &reordered.data
                }
            };
            file.write_dims("matrix", &mut [self.row as u64, self.col as u64], data)
        })
    }

    /// Read `/matrix` into row-major storage. Requires a root hard link to an
    /// unfiltered contiguous or compact rank-two little-endian f64 dataset
    /// with at most 512 MiB of values. See [`Self::write_hdf5`].
    pub fn read_hdf5(path: &str) -> Result<Self> {
        with_file(path, false, |file| {
            let mut dims = [0; 2];
            let data = file.read_dims::<f64>("matrix", &mut dims, None)?;
            // read_dims checked each extent and their product against usize.
            Ok(matrix(data, dims[0] as usize, dims[1] as usize, Shape::Row))
        })
    }
}
