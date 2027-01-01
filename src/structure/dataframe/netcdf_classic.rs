use super::*;
use anyhow::{bail, Context};
use std::collections::HashMap;
use std::convert::TryFrom;
use std::io::{BufReader, BufWriter, Seek, SeekFrom, Write};

impl DataFrame {
    /// Write a classic CDF-1 file with 32-bit offsets. Supports i8, i16,
    /// i32, f32, f64 and characters in U+0000..=U+00FF. Empty columns
    /// share a zero-length unlimited dimension. No attributes are written.
    ///
    /// ```no_run
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::new(vec![1i16, -2])]);
    /// df.write_nc_classic("small.nc").unwrap();
    /// df.write_nc_classic_64("offset.nc").unwrap();
    /// ```
    pub fn write_nc_classic(&self, path: &str) -> NcResult<()> {
        Ok(write(self, path, false)?)
    }

    /// Write CDF-2 (64-bit offsets), with the same types as `write_nc_classic`.
    /// Individual padded variables must fit in a 32-bit size field.
    pub fn write_nc_classic_64(&self, path: &str) -> NcResult<()> {
        Ok(write(self, path, true)?)
    }
}

fn width(kind: u32) -> Result<u64> {
    match kind {
        1 | 2 => Ok(1),
        3 => Ok(2),
        4 | 5 => Ok(4),
        6 => Ok(8),
        _ => bail!("unsupported classic type {kind}"),
    }
}

// Only used for 32-bit counts multiplied by widths of at most eight.
fn padded(n: u64) -> u64 {
    (n + 3) & !3
}

fn put_name(out: &mut Vec<u8>, name: &str) {
    out.extend((name.len() as u32).to_be_bytes());
    out.extend(name.as_bytes());
    out.resize(out.len().next_multiple_of(4), 0);
}

fn write(df: &DataFrame, path: &str, wide: bool) -> Result<()> {
    validate(df)?;
    let n = u32::try_from(df.data.len())?;
    let mut header = if wide { b"CDF\x02" } else { b"CDF\x01" }.to_vec();
    let mut dims = HashMap::new();
    let mut lengths = Vec::new();
    for s in &df.data {
        let len = u32::try_from(s.len())?;
        ensure!(len <= i32::MAX as u32, "dimension too large");
        dims.entry(len).or_insert_with(|| {
            lengths.push(len);
            lengths.len() as u32 - 1
        });
    }
    let mut word = |x: u32| header.extend(x.to_be_bytes());
    word(0); // numrecs
    word(if n == 0 { 0 } else { 10 });
    word(lengths.len() as u32);
    for (i, len) in lengths.iter().enumerate() {
        put_name(&mut header, &format!("dim{i}"));
        header.extend(len.to_be_bytes());
    }
    header.extend([0; 8]); // no global attributes
    header.extend(if n == 0 { 0u32 } else { 11 }.to_be_bytes());
    header.extend(n.to_be_bytes());
    let mut slots = Vec::new();
    for (name, s) in df.ics.iter().zip(&df.data) {
        let kind = match &s.values {
            DTypeArray::I8(_) => 1,
            DTypeArray::I16(_) => 3,
            DTypeArray::I32(_) => 4,
            DTypeArray::F32(_) => 5,
            DTypeArray::F64(_) => 6,
            DTypeArray::Char(v) if v.iter().all(|&x| x as u32 <= 255) => 2,
            _ => bail!("{name}: unsupported classic values for {}", s.dtype),
        };
        let len = s.len() as u32;
        let bytes = u64::from(len.max(1)) * width(kind)?;
        let size = u32::try_from(padded(bytes))?;
        put_name(&mut header, name);
        for x in [1, dims[&len], 0, 0, kind, size] {
            header.extend(x.to_be_bytes());
        }
        slots.push((header.len(), size, (padded(bytes) - bytes) as usize));
        header.extend(&[0; 8][..if wide { 8 } else { 4 }]);
    }
    // Record storage follows all fixed variables, even when defined first.
    let mut offset = header.len() as u64;
    for record in [false, true] {
        for (&(pos, size, _), s) in slots.iter().zip(&df.data) {
            if s.is_empty() != record {
                continue;
            }
            if wide {
                header[pos..pos + 8].copy_from_slice(&i64::try_from(offset)?.to_be_bytes());
            } else {
                header[pos..pos + 4].copy_from_slice(
                    &i32::try_from(offset)
                        .context("use CDF-2 offsets")?
                        .to_be_bytes(),
                );
            }
            offset = offset
                .checked_add(u64::from(size))
                .context("offset overflow")?;
        }
    }
    let mut out = BufWriter::new(File::create(path)?);
    out.write_all(&header)?;
    for (s, (_, _, pad)) in df.data.iter().zip(slots) {
        if s.is_empty() {
            continue;
        }
        macro_rules! emit {
            ($v:expr) => {
                for x in $v {
                    out.write_all(&x.to_be_bytes())?;
                }
            };
        }
        match &s.values {
            DTypeArray::I8(v) => emit!(v),
            DTypeArray::I16(v) => emit!(v),
            DTypeArray::I32(v) => emit!(v),
            DTypeArray::F32(v) => emit!(v),
            DTypeArray::F64(v) => emit!(v),
            DTypeArray::Char(v) => {
                for &x in v {
                    out.write_all(&[x as u8])?;
                }
            }
            _ => unreachable!(),
        }
        out.write_all(&[0; 3][..pad])?;
    }
    Ok(out.flush()?)
}

struct Header {
    input: BufReader<File>,
    end: u64,
}
impl Header {
    fn word(&mut self) -> Result<u32> {
        let mut b = [0; 4];
        self.input.read_exact(&mut b)?;
        Ok(u32::from_be_bytes(b))
    }
    fn list(&mut self, tag: u32, minimum: u64) -> Result<u32> {
        let code = self.word()?;
        let n = self.word()?;
        ensure!(
            code == tag || (code == 0 && n == 0),
            "invalid classic list tag {code}"
        );
        ensure!(
            u64::from(n) * minimum <= self.end.saturating_sub(self.input.stream_position()?),
            "impossible list length"
        );
        Ok(n)
    }
    fn name(&mut self) -> Result<String> {
        let len = self.word()? as usize;
        ensure!((1..=256).contains(&len), "invalid classic name length");
        let mut buf = [0; 256];
        self.input.read_exact(&mut buf[..len.next_multiple_of(4)])?;
        let name = std::str::from_utf8(&buf[..len])?;
        ensure!(valid_name(name), "invalid classic name");
        Ok(name.to_owned())
    }
    fn attributes(&mut self) -> Result<()> {
        for _ in 0..self.list(12, 16)? {
            self.name()?;
            let bytes = width(self.word()?)? * u64::from(self.word()?);
            let skip = padded(bytes);
            ensure!(
                skip <= self.end.saturating_sub(self.input.stream_position()?),
                "truncated attribute"
            );
            self.input.seek_relative(skip as i64)?;
        }
        Ok(())
    }
}

struct Variable {
    name: String,
    kind: u32,
    len: u32,
    begin: u64,
    size: u64,
    record: bool,
}

pub(super) fn read(file: File, version: u8, names: Option<&[&str]>) -> Result<DataFrame> {
    let end = file.metadata()?.len();
    let mut h = Header {
        input: BufReader::new(file),
        end,
    };
    let records = h.word()?;
    ensure!(records != u32::MAX, "streaming record counts unsupported");
    let mut dims = Vec::new();
    let mut dim_names = HashSet::new();
    let mut unlimited = false;
    for _ in 0..h.list(10, 12)? {
        ensure!(dim_names.insert(h.name()?), "duplicate dimension");
        let len = h.word()?;
        ensure!(len != 0 || !unlimited, "multiple unlimited dimensions");
        unlimited |= len == 0;
        dims.push(len);
    }
    ensure!(
        unlimited || records == 0,
        "records without unlimited dimension"
    );
    h.attributes()?;
    let mut vars = Vec::new();
    for _ in 0..h.list(11, 36)? {
        let name = h.name()?;
        ensure!(h.word()? == 1, "{name}: expected one dimension");
        let dim = *dims
            .get(h.word()? as usize)
            .context("invalid dimension ID")?;
        h.attributes()?;
        let kind = h.word()?;
        let size = padded(width(kind)? * u64::from(dim.max(1)));
        ensure!(
            u64::from(h.word()?) == size,
            "invalid variable size for {name}"
        );
        let high = if version == 2 {
            u64::from(h.word()?) << 32
        } else {
            0
        };
        let begin = high | u64::from(h.word()?);
        ensure!(
            begin % 4 == 0
                && begin
                    <= if version == 2 {
                        i64::MAX as u64
                    } else {
                        i32::MAX as u64
                    },
            "invalid variable offset"
        );
        vars.push(Variable {
            name,
            kind,
            len: if dim == 0 { records } else { dim },
            begin,
            size,
            record: dim == 0,
        });
    }
    let mut index = HashMap::new();
    let mut fixed_end = h.input.stream_position()?;
    for v in &vars {
        ensure!(
            index.insert(v.name.as_str(), v).is_none(),
            "duplicate variable"
        );
        if !v.record {
            ensure!(
                v.begin >= fixed_end && v.size <= end.saturating_sub(v.begin),
                "overlapping or truncated classic variable"
            );
            fixed_end = v.begin + v.size;
        }
    }
    let mut record_vars = vars.iter().filter(|v| v.record);
    let mut stride = 0;
    if let Some(first) = record_vars.next() {
        ensure!(
            first.begin >= fixed_end && first.begin <= end,
            "invalid record offset"
        );
        // A sole byte/char/short record variable is packed without padding.
        stride = width(first.kind)?;
        let mut next = first.begin + first.size;
        for v in record_vars {
            ensure!(v.begin == next, "invalid record layout");
            next = next.checked_add(v.size).context("record offset overflow")?;
            stride = next - first.begin;
        }
        ensure!(
            u64::from(records) <= (end - first.begin) / stride,
            "truncated record data"
        );
    }
    let mut df = DataFrame::new(vec![]);
    let mut remaining = MAX_BYTES;
    let mut load = |v: &Variable| -> Result<()> {
        let n = v.len as usize;
        let bytes = width(v.kind)?;
        charge(
            &mut remaining,
            n,
            if v.kind == 2 { 4 } else { bytes as usize },
        )?;
        if n != 0 {
            h.input.seek(SeekFrom::Start(v.begin))?;
        }
        let skip = if v.record { stride - bytes } else { 0 };
        macro_rules! decode {
            ($t:ty, $convert:expr) => {{
                let mut data = Vec::new();
                data.try_reserve_exact(n)?;
                for i in 0..n {
                    if skip != 0 && i != 0 {
                        h.input.seek_relative(i64::try_from(skip)?)?;
                    }
                    let mut buf = [0; std::mem::size_of::<$t>()];
                    h.input.read_exact(&mut buf)?;
                    data.push($convert(<$t>::from_be_bytes(buf)));
                }
                Series::new(data)
            }};
        }
        let s = match v.kind {
            1 => decode!(i8, i8::from),
            2 => decode!(u8, char::from),
            3 => decode!(i16, i16::from),
            4 => decode!(i32, i32::from),
            5 => decode!(f32, f32::from),
            6 => decode!(f64, f64::from),
            _ => unreachable!(),
        };
        df.ics.push(v.name.clone());
        df.data.push(s);
        Ok(())
    };
    if let Some(names) = names {
        for name in names {
            load(
                index
                    .get(name)
                    .with_context(|| format!("unknown variable {name}"))?,
            )?;
        }
    } else {
        for v in &vars {
            load(v)?;
        }
    }
    Ok(df)
}

#[cfg(all(test, feature = "nc"))]
#[test]
fn libnetcdf_reads_native_files() {
    let path = std::env::temp_dir().join(format!("peroxide-interop-{}.nc", std::process::id()));
    let path = path.to_str().unwrap();
    let df = DataFrame::new(vec![
        Series::new(vec![1i8, -2, 3]),
        Series::new(vec![1i16]),
        Series::new(vec![-2.25f64]),
        Series::new(vec!['ÿ', 'a']),
        Series::new(Vec::<i32>::new()),
    ]);
    for wide in [false, true] {
        write(&df, path, wide).unwrap();
        assert_eq!(super::c::read(path, None).unwrap(), df);
    }
    std::fs::remove_file(path).unwrap();
}
