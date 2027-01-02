//! Fixed-width FITS subset. All sizes and offsets are checked before decoding.
use super::{
    DType::{self, *},
    DTypeArray as A, DataFrame, Series, TypedVector, Validity,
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
const TABLE_CHUNK: usize = 64 << 10;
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
fn check_payload_size(file: &mut File, size: usize) -> Result<usize> {
    let padded = size.next_multiple_of(BLOCK);
    ensure!(
        file.metadata()?.len().checked_sub(file.stream_position()?) == Some(padded as u64),
        "Truncated FITS data or extra HDUs"
    );
    Ok(padded - size)
}

fn check_padding(bytes: &[u8]) -> Result<()> {
    ensure!(bytes.iter().all(|&b| b == 0), "Invalid FITS data padding");
    Ok(())
}

fn payload(file: &mut File, size: usize) -> Result<Vec<u8>> {
    let padding = check_payload_size(file, size)?;
    let mut bytes = vec![0; size + padding];
    file.read_exact(&mut bytes)?;
    check_padding(&bytes[size..])?;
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
    null: Option<i64>,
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
            Some(i64::try_from(value)?)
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
    fn allocate(&self, rows: usize) -> Series {
        macro_rules! series {
            ($($dtype:ident => $t:ty),+) => {
                match self.dtype {
                    $($dtype => Series::new(Vec::<$t>::with_capacity(rows)),)+
                    Char => unreachable!(),
                }
            };
        }
        series!(
            U8 => u8, I8 => i8, I16 => i16, U16 => u16, I32 => i32, U32 => u32,
            I64 => i64, U64 => u64, ISIZE => isize, USIZE => usize,
            F32 => f32, F64 => f64, Bool => bool, Str => String
        )
    }

    fn decode_chunk(
        &self,
        bytes: &[u8],
        stride: usize,
        start: usize,
        mask: Option<usize>,
        row_range: std::ops::Range<usize>,
        s: &mut Series,
    ) -> Result<()> {
        // The output bitmap already describes the final length; append directly
        // to the typed vector until all chunks have been decoded.
        let validity = &mut s.validity;
        let end = start + self.width;
        macro_rules! column {
            ($v:ident, $b:ident, $value:expr) => {
                for (i, row) in bytes.chunks_exact(stride).enumerate() {
                    let cell = if mask.is_some_and(|m| row[m] == 0) {
                        None
                    } else {
                        let $b = &row[start..end];
                        $value
                    };
                    $v.push(cell.unwrap_or_else(|| {
                        Validity::mark(validity, row_range.end, row_range.start + i);
                        Default::default()
                    }));
                }
            };
        }
        macro_rules! integer {
            ($v:ident, $raw:ty, $x:ident => $decode:expr) => {
                column!($v, b, {
                    let $x = <$raw>::from_be_bytes(b.try_into()?);
                    if self.null == Some(i64::from($x)) {
                        None
                    } else {
                        Some($decode)
                    }
                })
            };
        }
        // For unsigned FITS fields, adding TZERO to the signed on-disk value
        // is equivalent to flipping its sign bit. TNULL tests the raw value.
        match &mut s.values {
            A::U8(v) => integer!(v, u8, x => x),
            A::I8(v) => integer!(v, i16, x => i8::try_from(x)?),
            A::I16(v) => integer!(v, i16, x => x),
            A::U16(v) => integer!(v, i16, x => (x as u16) ^ (1 << 15)),
            A::I32(v) => integer!(v, i32, x => x),
            A::U32(v) => integer!(v, i32, x => (x as u32) ^ (1 << 31)),
            A::I64(v) => integer!(v, i64, x => x),
            A::U64(v) => integer!(v, i64, x => (x as u64) ^ (1 << 63)),
            A::ISIZE(v) => integer!(v, i64, x => isize::try_from(x)?),
            A::USIZE(v) => integer!(v, i64, x => usize::try_from((x as u64) ^ (1 << 63))?),
            A::F32(v) => column!(v, b, Some(f32::from_be_bytes(b.try_into()?))),
            A::F64(v) => column!(v, b, Some(f64::from_be_bytes(b.try_into()?))),
            A::Bool(v) => column!(
                v,
                b,
                match b[0] {
                    0 => None,
                    b'T' => Some(true),
                    b'F' => Some(false),
                    _ => bail!("Invalid FITS logical"),
                }
            ),
            A::Str(v) => column!(v, b, {
                let text = std::str::from_utf8(b)?
                    .trim_end_matches('\0')
                    .trim_end_matches(' ');
                ensure!(printable(text), "Invalid FITS ASCII string");
                Some(text.to_owned())
            }),
            A::Char(_) => unreachable!(),
        }
        Ok(())
    }
}

fn table_payload(
    file: &mut File,
    fields: &[Field],
    rows: usize,
    width: usize,
    mask: bool,
) -> Result<Vec<Series>> {
    // layout has checked the stride and both allocation limits. Reject short
    // files and extra HDUs before allocating any row or column storage.
    let padding = check_payload_size(file, width * rows)?;
    let mut data: Vec<_> = fields.iter().map(|f| f.allocate(rows)).collect();
    let chunk_rows = (TABLE_CHUNK / width).max(1);
    let mut bytes = vec![0; chunk_rows.min(rows) * width + padding];
    let mask_start = width - fields.len();
    let mut remaining = rows;
    while remaining != 0 {
        let n = remaining.min(chunk_rows);
        let first = rows - remaining;
        remaining -= n;
        let len = n * width;
        let nread = len + if remaining == 0 { padding } else { 0 };
        file.read_exact(&mut bytes[..nread])?;
        check_padding(&bytes[len..nread])?;
        let body = &bytes[..len];
        if mask {
            ensure!(
                body.chunks_exact(width)
                    .all(|row| row[mask_start..].iter().all(|&b| b <= 1)),
                "Invalid FITS validity byte"
            );
        }
        let mut start = 0;
        for (j, (f, s)) in fields.iter().zip(&mut data).enumerate() {
            f.decode_chunk(
                body,
                width,
                start,
                mask.then_some(mask_start + j),
                first..rows,
                s,
            )?;
            start += f.width;
        }
    }
    Ok(data)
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
        let data = table_payload(&mut file, &fields, rows, width, mask)?;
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
