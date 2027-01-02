use super::{DTypeArray, DataFrame, Series, TypedVector};
#[cfg(feature = "nc")]
use anyhow::Context;
use anyhow::{ensure, Result};
#[cfg(feature = "nc")]
use std::io::{Seek, SeekFrom};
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
/// fill values, scale and offset) are not applied or preserved. Writers reject
/// null cells; fill or drop them explicitly before export. Duplicate and
/// missing requested names are errors. Reads limit decoded data to 1 GiB.
///
/// `nc-native` reads CDF-1/2 and writes CDF-1 by default. `nc` (alias
/// `netcdf`) links system libnetcdf, writes NetCDF-4, and reads local
/// CDF-1/2/5 and NetCDF-4 files. With both, CDF-1/2 use the native reader.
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
    // Open as a local path first. Pass the same absolute path to libnetcdf,
    // not a relative name that it might interpret as a URL or mode selector.
    #[cfg(feature = "nc")]
    let path = std::path::absolute(path)?;
    let mut file = File::open(&path)?;
    let mut magic = [0; 4];
    file.read_exact(&mut magic)?;

    #[cfg(feature = "nc-native")]
    if matches!(&magic, b"CDF\x01" | b"CDF\x02") {
        return classic::read(file, magic[3], names);
    }
    #[cfg(feature = "nc")]
    if matches!(&magic, b"CDF\x01" | b"CDF\x02" | b"CDF\x05")
        || has_hdf5_signature(&mut file, magic)?
    {
        // Libnetcdf can zero-pad a short classic header. Even an empty CDF-5
        // needs magic, an 8-byte record count and three 12-byte list headers.
        if &magic == b"CDF\x05" {
            ensure!(file.metadata()?.len() >= 48, "truncated CDF-5 header");
        }
        return c::read(path.to_str().context("non-UTF-8 NetCDF path")?, names);
    }
    anyhow::bail!("unsupported NetCDF signature or disabled backend: {magic:?}")
}

#[cfg(feature = "nc")]
fn has_hdf5_signature(file: &mut File, prefix: [u8; 4]) -> Result<bool> {
    const SIGNATURE: [u8; 8] = *b"\x89HDF\r\n\x1a\n";
    // Libnetcdf gives leading HDF4 magic priority over a later HDF5
    // signature. Do not select its HDF4 backend, even with a later match.
    if &prefix == b"\x0e\x03\x13\x01" {
        return Ok(false);
    }

    let mut magic = [0; SIGNATURE.len()];
    if prefix == SIGNATURE[..4] {
        magic[..4].copy_from_slice(&prefix);
        file.read_exact(&mut magic[4..])?;
        if magic == SIGNATURE {
            return Ok(true);
        }
    }

    // HDF5 can start after a user block at 512, 1024, 2048, ... .
    // Read only whole signatures within the file, with no offset overflow.
    let last = file
        .metadata()?
        .len()
        .saturating_sub(SIGNATURE.len() as u64);
    for shift in 9..u64::BITS {
        let offset = 1u64 << shift;
        if offset > last {
            break;
        }
        file.seek(SeekFrom::Start(offset))?;
        file.read_exact(&mut magic)?;
        if magic == SIGNATURE {
            return Ok(true);
        }
    }
    Ok(false)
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
    df.validate_metadata()?;
    for (name, s) in df.ics.iter().zip(&df.data) {
        ensure!(valid_name(name), "invalid variable name: {name:?}");
        ensure!(
            s.null_count() == 0,
            "NetCDF requires explicit null handling for {name}"
        );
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
