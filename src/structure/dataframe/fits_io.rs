//! Fixed-width FITS subset. All sizes and offsets are checked before decoding.
use super::{
    DType::{self, *},
    DTypeArray as A, DataFrame, Series, TypedVector,
};
use crate::structure::matrix::{Matrix, Shape};
use anyhow::{bail, ensure, Context, Result};
use std::{
    collections::HashMap,
    convert::{TryFrom, TryInto},
    fs::File,
    io::{BufWriter, Read, Seek, Write},
    path::Path,
};

const BLOCK: usize = 2880;
const LIMIT: usize = 256 << 20;
const MASK: &str = "PER_VALID";
fn product(a: usize, b: usize) -> Result<usize> {
    a.checked_mul(b)
        .filter(|&n| n <= LIMIT)
        .context("FITS size exceeds 256 MiB limit")
}
fn printable(s: &str) -> bool {
    s.bytes().all(|b| (32..=126).contains(&b))
}

// Header records use the fixed value field for numbers and quoted ASCII for strings.
#[derive(Default)]
struct Cards(String);
impl Cards {
    fn add(&mut self, key: &str, value: impl std::fmt::Display) {
        let card = format!("{key:<8}= {value:>20}");
        self.0.push_str(&format!("{card:<80}"));
    }
    fn text(&mut self, key: &str, value: &str) -> Result<()> {
        let value = value.replace('\'', "''");
        ensure!(
            printable(&value) && value.len() <= 68,
            "Invalid FITS string for {key}"
        );
        self.0
            .push_str(&format!("{:<80}", format!("{key:<8}= '{value:<8}'")));
        Ok(())
    }
    fn write(mut self, out: &mut impl Write) -> Result<()> {
        self.0.push_str("END");
        ensure!(self.0.len() <= 256 * BLOCK, "FITS header too large");
        out.write_all(self.0.as_bytes())?;
        out.write_all(&[b' '; BLOCK][..self.0.len().next_multiple_of(BLOCK) - self.0.len()])?;
        Ok(())
    }
}
fn start(path: &Path, image: Option<(usize, usize)>) -> Result<BufWriter<File>> {
    let mut h = Cards::default();
    h.add("SIMPLE", "T");
    if let Some((rows, cols)) = image {
        h.add("BITPIX", -64);
        h.add("NAXIS", 2);
        h.add("NAXIS1", cols);
        h.add("NAXIS2", rows);
    } else {
        h.add("BITPIX", 8);
        h.add("NAXIS", 0);
        h.add("EXTEND", "T");
    }
    let mut out = BufWriter::new(File::create(path)?);
    h.write(&mut out)?;
    Ok(out)
}
fn finish(mut out: BufWriter<File>, size: usize) -> Result<()> {
    out.write_all(&[0; BLOCK][..size.next_multiple_of(BLOCK) - size])?;
    out.flush()?;
    Ok(())
}

struct Header(HashMap<String, String>);
impl Header {
    fn read(file: &mut File, first: &[&str]) -> Result<Self> {
        let mut map = HashMap::new();
        let mut block = [0; BLOCK];
        for page in 0..256 {
            file.read_exact(&mut block)?;
            let text = std::str::from_utf8(&block)?;
            ensure!(printable(text), "Non-ASCII FITS header");
            for i in 0..36 {
                let card = &text[i * 80..(i + 1) * 80];
                let key = card[..8].trim_end();
                if let Some(expected) = first.get(page * 36 + i) {
                    ensure!(key == *expected, "Expected {expected}");
                }
                if key == "END" {
                    ensure!(text[i * 80 + 3..].trim().is_empty(), "Invalid END padding");
                    return Ok(Self(map));
                }
                if matches!(key, "" | "COMMENT" | "HISTORY") {
                    continue;
                }
                ensure!(&card[8..10] == "= ", "Unsupported FITS card {key}");
                ensure!(
                    map.insert(key.to_owned(), card[10..].trim().to_owned())
                        .is_none(),
                    "Duplicate FITS keyword {key}"
                );
            }
        }
        bail!("Missing END or oversized FITS header")
    }
    fn token(&self, k: &str) -> Result<&str> {
        Ok(self
            .0
            .get(k)
            .with_context(|| format!("Missing {k}"))?
            .split('/')
            .next()
            .unwrap()
            .trim())
    }
    fn number(&self, k: &str) -> Result<usize> {
        Ok(self.token(k)?.parse()?)
    }
    fn text(&self, k: &str) -> Result<String> {
        let raw = self.0.get(k).with_context(|| format!("Missing {k}"))?;
        let mut rest = raw
            .strip_prefix('\'')
            .context("Expected quoted FITS text")?;
        let mut value = String::new();
        loop {
            let (part, tail) = rest.split_once('\'').context("Unterminated FITS text")?;
            value.push_str(part);
            if let Some(next) = tail.strip_prefix('\'') {
                value.push('\'');
                rest = next;
            } else {
                ensure!(
                    tail.trim().is_empty() || tail.trim_start().starts_with('/'),
                    "Malformed FITS text"
                );
                return Ok(value.trim_end().to_owned());
            }
        }
    }
    fn reject(&self, key: &str) -> Result<()> {
        ensure!(!self.0.contains_key(key), "Unsupported FITS keyword {key}");
        Ok(())
    }
}
fn primary(file: &mut File) -> Result<Header> {
    let h = Header::read(file, &["SIMPLE", "BITPIX", "NAXIS"])?;
    ensure!(h.token("SIMPLE")? == "T", "Not standard FITS");
    for key in ["GROUPS", "BSCALE", "BZERO", "BLANK"] {
        h.reject(key)?;
    }
    Ok(h)
}
fn payload(file: &mut File, size: usize) -> Result<Vec<u8>> {
    let padded = size.next_multiple_of(BLOCK);
    ensure!(
        file.metadata()?.len().checked_sub(file.stream_position()?) == Some(padded as u64),
        "Truncated FITS data or extra HDUs"
    );
    let mut bytes = vec![0; padded];
    file.read_exact(&mut bytes)?;
    ensure!(
        bytes[size..].iter().all(|&b| b == 0),
        "Invalid FITS data padding"
    );
    bytes.truncate(size);
    Ok(bytes)
}

impl Matrix {
    /// Write a 2D FITS primary image as big-endian doubles (feature `fits`).
    /// Either layout is accepted. Nonempty images up to 256 MiB only.
    /// ```no_run
    /// use peroxide::fuga::*;
    /// matrix(vec![1.,2.,3.,4.],2,2,Col).write_fits("image.fits").unwrap();
    /// ```
    pub fn write_fits(&self, path: impl AsRef<Path>) -> Result<()> {
        let count = product(self.row, self.col)?;
        ensure!(
            count > 0 && count == self.data.len(),
            "Invalid image dimensions"
        );
        let size = product(count, 8)?;
        let mut out = start(path.as_ref(), Some((self.row, self.col)))?;
        for i in 0..self.row {
            for j in 0..self.col {
                out.write_all(&self[(i, j)].to_be_bytes())?;
            }
        }
        finish(out, size)
    }
    /// Read one unscaled 2D FITS primary image into row-major storage.
    /// Supports BITPIX 8, 16, 32, -32 and -64. No BLANK or extra HDUs.
    /// NaN and infinity are retained. Output is limited to 256 MiB.
    /// ```no_run
    /// use peroxide::fuga::*;
    /// let image = Matrix::read_fits("image.fits").unwrap();
    /// ```
    pub fn read_fits(path: impl AsRef<Path>) -> Result<Self> {
        let mut file = File::open(path)?;
        let h = primary(&mut file)?;
        ensure!(h.number("NAXIS")? == 2, "Expected 2D image");
        let (row, col) = (h.number("NAXIS2")?, h.number("NAXIS1")?);
        let count = product(row, col)?;
        ensure!(count > 0, "Empty image");
        product(count, 8)?;
        let bits = h.token("BITPIX")?.parse::<i32>()?;
        ensure!(
            matches!(bits, 8 | 16 | 32 | -32 | -64),
            "Unsupported BITPIX"
        );
        let width = bits.unsigned_abs() as usize / 8;
        let raw = payload(&mut file, count * width)?;
        let data = raw
            .chunks_exact(width)
            .map(|b| match bits {
                8 => b[0] as f64,
                16 => i16::from_be_bytes(b.try_into().unwrap()) as f64,
                32 => i32::from_be_bytes(b.try_into().unwrap()) as f64,
                -32 => f32::from_be_bytes(b.try_into().unwrap()) as f64,
                _ => f64::from_be_bytes(b.try_into().unwrap()),
            })
            .collect();
        Ok(Matrix {
            row,
            col,
            data,
            shape: Shape::Row,
        })
    }
}

struct Field {
    dtype: DType,
    width: usize,
    null: Option<i128>,
}
impl Field {
    fn format(&self) -> (char, u64) {
        match self.dtype {
            U8 => ('B', 0),
            I8 | I16 => ('I', 0),
            U16 => ('I', 1 << 15),
            I32 => ('J', 0),
            U32 => ('J', 1 << 31),
            I64 | ISIZE => ('K', 0),
            U64 | USIZE => ('K', 1 << 63),
            F32 => ('E', 0),
            F64 => ('D', 0),
            Bool => ('L', 0),
            Str => ('A', 0),
            Char => unreachable!(),
        }
    }
    fn new(s: &Series) -> Result<Self> {
        let width = match &s.values {
            A::Str(v) => {
                let mut width = 1;
                for (i, text) in v.iter().enumerate() {
                    if !s.is_null(i) {
                        ensure!(
                            printable(text) && !text.ends_with(' '),
                            "FITS requires printable ASCII without trailing spaces"
                        );
                        width = width.max(text.len());
                    }
                }
                width
            }
            A::Char(_) => bail!("FITS does not support Char; use Str"),
            A::Bool(_) | A::U8(_) => 1,
            A::I8(_) | A::I16(_) | A::U16(_) => 2,
            A::I32(_) | A::U32(_) | A::F32(_) => 4,
            _ => 8,
        };
        Ok(Self {
            dtype: s.dtype,
            width,
            null: None,
        })
    }
    fn read(h: &Header, n: usize) -> Result<Self> {
        for k in ["TSCAL", "TDIM"] {
            h.reject(&format!("{k}{n}"))?;
        }
        let mut form = h.text(&format!("TFORM{n}"))?;
        let code = form.pop().context("Empty TFORM")?;
        let repeat = if form.is_empty() {
            1
        } else {
            form.parse::<usize>()?
        };
        ensure!(
            repeat > 0 && (code == 'A' || repeat == 1),
            "Unsupported FITS vector"
        );
        let zero = format!("TZERO{n}");
        let offset = if h.0.contains_key(&zero) {
            h.token(&zero)?.parse::<u64>()?
        } else {
            0
        };
        let (mut dtype, width) = match (code, offset) {
            ('B', 0) => (U8, 1),
            ('I', 0) => (I16, 2),
            ('J', 0) => (I32, 4),
            ('K', 0) => (I64, 8),
            ('I', 32768) => (U16, 2),
            ('J', 2147483648) => (U32, 4),
            ('K', 9223372036854775808) => (U64, 8),
            ('E', 0) => (F32, 4),
            ('D', 0) => (F64, 8),
            ('L', 0) => (Bool, 1),
            ('A', 0) => (Str, repeat),
            _ => bail!("Unsupported FITS type or offset for column {n}"),
        };
        let tag = format!("PDTYP{n}");
        if h.0.contains_key(&tag) {
            dtype = match (dtype, h.text(&tag)?.as_str()) {
                (I16, "I8") => I8,
                (U64, "USIZE") => USIZE,
                (I64, "ISIZE") => ISIZE,
                _ => bail!("Invalid Peroxide dtype"),
            };
        }
        let key = format!("TNULL{n}");
        let null = if h.0.contains_key(&key) {
            let value = h.token(&key)?.parse::<i128>()?;
            let valid = match code {
                'B' => u8::try_from(value).is_ok(),
                'I' => i16::try_from(value).is_ok(),
                'J' => i32::try_from(value).is_ok(),
                'K' => i64::try_from(value).is_ok(),
                _ => false,
            };
            ensure!(valid, "Invalid TNULL");
            Some(value)
        } else {
            None
        };
        Ok(Self { dtype, width, null })
    }
    fn write(&self, s: &Series, i: usize, b: &mut [u8]) {
        if s.is_null(i) {
            b.fill(0);
            return;
        }
        macro_rules! put {
            ($v:expr) => {
                b.copy_from_slice(&$v.to_be_bytes())
            };
        }
        match &s.values {
            A::Bool(v) => b[0] = if v[i] { b'T' } else { b'F' },
            A::U8(v) => b[0] = v[i],
            A::Str(v) => {
                b.fill(b' ');
                b[..v[i].len()].copy_from_slice(v[i].as_bytes());
            }
            A::I8(v) => put!((v[i] as i16)),
            A::I16(v) => put!(v[i]),
            A::I32(v) => put!(v[i]),
            A::I64(v) => put!(v[i]),
            A::ISIZE(v) => put!((v[i] as i64)),
            A::U16(v) => put!((v[i] ^ (1 << 15))),
            A::U32(v) => put!((v[i] ^ (1 << 31))),
            A::U64(v) => put!((v[i] ^ (1 << 63))),
            A::USIZE(v) => put!(((v[i] as u64) ^ (1 << 63))),
            A::F32(v) => put!(v[i]),
            A::F64(v) => put!(v[i]),
            A::Char(_) => unreachable!(),
        }
    }
    fn decode(
        &self,
        bytes: &[u8],
        stride: usize,
        start: usize,
        mask: Option<usize>,
    ) -> Result<Series> {
        // Width and offsets are derived from the same validated schema as stride.
        macro_rules! column {
            ($t:ty,$b:ident,$value:expr) => {{
                let mut s = Series::new(Vec::<$t>::with_capacity(bytes.len() / stride));
                for (i, row) in bytes.chunks_exact(stride).enumerate() {
                    let $b = &row[start..start + self.width];
                    if mask.is_some_and(|m| row[m] == 0) || (self.dtype == Bool && $b[0] == 0) {
                        s.push(<$t>::default());
                        s.set_null(i);
                    } else {
                        s.push($value);
                    }
                }
                s
            }};
        }
        macro_rules! integer {
            ($raw:ty,$t:ty) => {{
                let mut s = Series::new(Vec::<$t>::with_capacity(bytes.len() / stride));
                let zero = self.format().1 as i128;
                for (i, row) in bytes.chunks_exact(stride).enumerate() {
                    let v =
                        <$raw>::from_be_bytes(row[start..start + self.width].try_into()?) as i128;
                    if mask.is_some_and(|m| row[m] == 0) || self.null == Some(v) {
                        s.push(0 as $t);
                        s.set_null(i);
                    } else {
                        s.push(<$t>::try_from(v + zero)?);
                    }
                }
                s
            }};
        }
        Ok(match self.dtype {
            U8 => integer!(u8, u8),
            I8 => integer!(i16, i8),
            I16 => integer!(i16, i16),
            U16 => integer!(i16, u16),
            I32 => integer!(i32, i32),
            U32 => integer!(i32, u32),
            I64 => integer!(i64, i64),
            U64 => integer!(i64, u64),
            ISIZE => integer!(i64, isize),
            USIZE => integer!(i64, usize),
            F32 => column!(f32, b, f32::from_be_bytes(b.try_into()?)),
            F64 => column!(f64, b, f64::from_be_bytes(b.try_into()?)),
            Bool => column!(
                bool,
                b,
                match b[0] {
                    b'T' => true,
                    b'F' => false,
                    _ => bail!("Invalid FITS logical"),
                }
            ),
            Str => column!(String, b, {
                let text = std::str::from_utf8(b)?
                    .trim_end_matches('\0')
                    .trim_end_matches(' ');
                ensure!(printable(text), "Invalid FITS ASCII string");
                text.to_owned()
            }),
            Char => unreachable!(),
        })
    }
}

impl DataFrame {
    /// Write an empty primary HDU and one fixed-width BINTABLE (`fits`).
    /// Supports all numeric types, Bool and printable ASCII Str without trailing
    /// blanks. Names must be nonempty printable ASCII, at most 68 bytes after
    /// quote escaping, without trailing blanks. `PER_VALID` is reserved.
    /// A nullable table adds a final PER_VALID byte vector (1 present, 0 null)
    /// flagged by PERMASK=T. Other readers must apply it explicitly; null slots
    /// contain zero bytes. PDTYPn records i8/isize/usize, TZEROn unsigned offsets.
    /// At most 999 physical fields; 256 MiB each for payload and typed slots.
    /// ```no_run
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::from_options(vec![Some(3), None])]);
    /// df.write_fits("table.fits").unwrap();
    /// ```
    pub fn write_fits(&self, path: impl AsRef<Path>) -> Result<()> {
        self.validate()?;
        let mask = self.data.iter().any(|s| s.null_count() != 0);
        let count = self.ncol() + usize::from(mask);
        ensure!((1..=999).contains(&count), "Expected 1..=999 FITS columns");
        let fields = self
            .data
            .iter()
            .map(Field::new)
            .collect::<Result<Vec<_>>>()?;
        let rows = self.nrow();
        let width = layout(&fields, mask, rows)?;
        let mut h = Cards::default();
        h.text("XTENSION", "BINTABLE")?;
        h.add("BITPIX", 8);
        h.add("NAXIS", 2);
        h.add("NAXIS1", width);
        h.add("NAXIS2", rows);
        h.add("PCOUNT", 0);
        h.add("GCOUNT", 1);
        h.add("TFIELDS", count);
        for (i, (field, name)) in fields.iter().zip(&self.ics).enumerate() {
            let n = i + 1;
            let (code, zero) = field.format();
            ensure!(
                !name.is_empty() && !name.ends_with(' ') && name != MASK,
                "Invalid or reserved FITS column name"
            );
            h.text(&format!("TTYPE{n}"), name)?;
            let repeat = if code == 'A' { field.width } else { 1 };
            h.text(&format!("TFORM{n}"), &format!("{repeat}{code}"))?;
            if zero != 0 {
                h.add(&format!("TZERO{n}"), zero);
            }
            if matches!(field.dtype, I8 | ISIZE | USIZE) {
                h.text(&format!("PDTYP{n}"), &format!("{:?}", field.dtype))?;
            }
        }
        if mask {
            h.add("PERMASK", "T");
            h.text(&format!("TTYPE{count}"), MASK)?;
            h.text(&format!("TFORM{count}"), &format!("{}B", fields.len()))?;
        }
        let mut out = start(path.as_ref(), None)?;
        h.write(&mut out)?;
        if rows > 0 {
            let mut buf = vec![0; width];
            for i in 0..rows {
                let mut pos = 0;
                for (j, (field, s)) in fields.iter().zip(&self.data).enumerate() {
                    field.write(s, i, &mut buf[pos..pos + field.width]);
                    pos += field.width;
                    if mask {
                        buf[width - fields.len() + j] = u8::from(!s.is_null(i));
                    }
                }
                out.write_all(&buf)?;
            }
        }
        finish(out, width * rows)
    }
    /// Read a named, scalar BINTABLE following an empty primary HDU.
    /// No extra HDUs, scaling (except standard unsigned offsets), heaps,
    /// arrays or compression. Integer TNULL and undefined logical bytes are
    /// nulls; NaN/infinity remain present unless PER_VALID says otherwise.
    /// ASCII strings lose FITS right padding. See `write_fits` for size limits.
    /// ```no_run
    /// use peroxide::fuga::*;
    /// let df = DataFrame::read_fits("table.fits").unwrap();
    /// ```
    pub fn read_fits(path: impl AsRef<Path>) -> Result<Self> {
        let mut file = File::open(path)?;
        let p = primary(&mut file)?;
        ensure!(
            p.number("NAXIS")? == 0
                && matches!(p.token("BITPIX")?, "8" | "16" | "32" | "64" | "-32" | "-64"),
            "Expected empty primary"
        );
        let h = Header::read(
            &mut file,
            &[
                "XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT", "TFIELDS",
            ],
        )?;
        ensure!(
            h.text("XTENSION")? == "BINTABLE"
                && h.number("BITPIX")? == 8
                && h.number("NAXIS")? == 2
                && h.number("PCOUNT")? == 0
                && h.number("GCOUNT")? == 1,
            "Unsupported FITS table"
        );
        for key in ["ZIMAGE", "ZTABLE", "THEAP"] {
            h.reject(key)?;
        }
        let total = h.number("TFIELDS")?;
        let mask = h.0.contains_key("PERMASK");
        ensure!(
            (1..=999).contains(&total) && total > usize::from(mask),
            "Invalid field count"
        );
        let count = total - usize::from(mask);
        if mask {
            ensure!(
                h.token("PERMASK")? == "T"
                    && h.text(&format!("TTYPE{total}"))? == MASK
                    && h.text(&format!("TFORM{total}"))? == format!("{count}B"),
                "Invalid FITS validity column"
            );
            for key in ["TZERO", "TSCAL", "TNULL", "TDIM"] {
                h.reject(&format!("{key}{total}"))?;
            }
        }
        let mut fields = Vec::new();
        let mut ics = Vec::new();
        for n in 1..=count {
            let name = h.text(&format!("TTYPE{n}"))?;
            ensure!(
                !name.is_empty() && name != MASK && !ics.contains(&name),
                "Invalid or duplicate FITS column name"
            );
            ics.push(name);
            fields.push(Field::read(&h, n)?);
        }
        let rows = h.number("NAXIS2")?;
        let width = layout(&fields, mask, rows)?;
        ensure!(width == h.number("NAXIS1")?, "Wrong FITS row width");
        let bytes = payload(&mut file, width * rows)?;
        if mask {
            ensure!(
                bytes
                    .chunks_exact(width)
                    .all(|row| row[width - count..].iter().all(|&b| b <= 1)),
                "Invalid FITS validity byte"
            );
        }
        let mut data = Vec::with_capacity(count);
        let mut pos = 0;
        for (j, f) in fields.iter().enumerate() {
            data.push(f.decode(&bytes, width, pos, mask.then(|| width - count + j))?);
            pos += f.width;
        }
        Ok(Self { data, ics })
    }
}
fn layout(fields: &[Field], mask: bool, rows: usize) -> Result<usize> {
    let mut width = if mask { fields.len() } else { 0 };
    let mut slots = 0;
    for f in fields {
        width = width
            .checked_add(f.width)
            .filter(|&n| n <= LIMIT)
            .context("FITS row too wide")?;
        slots += match f.dtype {
            Str => std::mem::size_of::<String>(),
            USIZE | ISIZE => 8,
            _ => f.width,
        };
    }
    product(rows, slots)?;
    product(rows, width)?;
    Ok(width)
}
