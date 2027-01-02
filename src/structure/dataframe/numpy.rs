//! Restricted NumPy literal grammar. No Python evaluation, objects or pickles.
use super::{DType, DTypeArray, Series, TypedVector};
#[cfg(feature = "complex")]
use crate::complex::matrix::ComplexMatrix;
use crate::structure::matrix::{Matrix, Shape};
use anyhow::{bail, ensure, Context, Result};
use std::{
    fs::File,
    io::{BufReader, BufWriter, Read, Write},
    path::Path,
};

const MAX_HEADER: usize = 64 * 1024;
const MAX_BYTES: usize = 512 * 1024 * 1024;
const MAX_STRINGS: usize = 8 * 1024 * 1024;

struct Header<'a> {
    code: &'a str,
    big: bool,
    order: Shape,
    rows: usize,
    cols: Option<usize>,
}

// Consume only tokens that occur in the three standard NPY fields.
fn eat(input: &mut &str, token: &str) -> bool {
    if let Some(rest) = input.trim_ascii_start().strip_prefix(token) {
        *input = rest;
        true
    } else {
        false
    }
}
fn quoted<'a>(input: &mut &'a str) -> Result<&'a str> {
    let quote = if eat(input, "'") {
        '\''
    } else {
        ensure!(eat(input, "\""), "expected quoted NPY token");
        '"'
    };
    let (value, rest) = input.split_once(quote).context("unterminated NPY token")?;
    *input = rest;
    Ok(value)
}
fn number(s: &str) -> Result<usize> {
    ensure!(s.bytes().all(|b| b.is_ascii_digit()), "invalid NPY number");
    let n = s.parse::<usize>()?;
    ensure!(n <= isize::MAX as usize, "oversized NPY number");
    Ok(n)
}
fn dimension(input: &mut &str) -> Result<usize> {
    let s = input.trim_ascii_start();
    let n = s.bytes().take_while(u8::is_ascii_digit).count();
    *input = &s[n..];
    number(&s[..n])
}
fn parse(mut s: &str) -> Result<Header<'_>> {
    ensure!(
        s.ends_with('\n') && s.is_ascii() && eat(&mut s, "{"),
        "invalid NPY dictionary"
    );
    let (mut descr, mut order, mut shape) = (None, None, None);
    for i in 0..3 {
        ensure!(i == 0 || eat(&mut s, ","), "missing NPY field separator");
        let key = quoted(&mut s)?;
        ensure!(eat(&mut s, ":"), "missing NPY colon");
        match key {
            "descr" => descr = Some(quoted(&mut s)?),
            "fortran_order" => {
                order = Some(if eat(&mut s, "True") {
                    Shape::Col
                } else {
                    ensure!(eat(&mut s, "False"), "invalid NPY order");
                    Shape::Row
                })
            }
            "shape" => {
                ensure!(eat(&mut s, "("), "expected NPY shape tuple");
                let rows = dimension(&mut s)?;
                ensure!(eat(&mut s, ","), "expected NPY shape comma");
                let cols = if eat(&mut s, ")") {
                    None
                } else {
                    let n = dimension(&mut s)?;
                    eat(&mut s, ",");
                    ensure!(eat(&mut s, ")"), "unsupported NPY rank");
                    Some(n)
                };
                shape = Some((rows, cols));
            }
            _ => bail!("unknown NPY key"),
        }
    }
    eat(&mut s, ",");
    ensure!(
        eat(&mut s, "}") && s.trim_ascii().is_empty(),
        "invalid NPY dictionary end"
    );
    let descr = descr.context("missing NPY dtype")?;
    let big = match descr.as_bytes().first() {
        Some(b'>') => true,
        Some(b'<') => false,
        Some(b'=') => cfg!(target_endian = "big"),
        Some(b'|') if matches!(&descr[1..], "u1" | "i1" | "b1") || descr.starts_with("|S") => false,
        _ => bail!("unsupported NPY byte order"),
    };
    let (rows, cols) = shape.context("missing NPY shape")?;
    Ok(Header {
        code: &descr[1..],
        big,
        order: order.context("missing NPY order")?,
        rows,
        cols,
    })
}
fn bytes<const N: usize>(r: &mut impl Read) -> Result<[u8; N]> {
    let mut b = [0; N];
    r.read_exact(&mut b)?;
    Ok(b)
}
fn header(r: &mut impl Read) -> Result<String> {
    ensure!(&bytes::<6>(r)? == b"\x93NUMPY", "bad NPY magic");
    let n = match bytes(r)? {
        [1, 0] => u16::from_le_bytes(bytes(r)?) as usize,
        [2 | 3, 0] => u32::from_le_bytes(bytes(r)?) as usize,
        _ => bail!("unsupported NPY version"),
    };
    ensure!(n <= MAX_HEADER, "NPY header exceeds 64 KiB");
    let mut data = vec![0; n];
    r.read_exact(&mut data)?;
    Ok(String::from_utf8(data)?)
}
fn end(r: &mut impl Read) -> Result<()> {
    ensure!(r.read(&mut [0])? == 0, "trailing NPY data");
    Ok(())
}
fn check_size(count: usize, width: usize) -> Result<()> {
    ensure!(
        width > 0 && width <= MAX_BYTES && count <= MAX_BYTES / width,
        "invalid or oversized NPY payload"
    );
    Ok(())
}
fn write_header(
    w: &mut impl Write,
    dtype: &str,
    rows: usize,
    cols: Option<usize>,
    order: Shape,
) -> Result<()> {
    let flag = if order == Shape::Col { "True" } else { "False" };
    let col = cols.map(|n| n.to_string()).unwrap_or_default();
    let mut s =
        format!("{{'descr': '{dtype}', 'fortran_order': {flag}, 'shape': ({rows},{col}), }}");
    s.push_str(&" ".repeat(63 - (10 + s.len()) % 64));
    s.push('\n');
    w.write_all(b"\x93NUMPY\x01\x00")?;
    w.write_all(&(s.len() as u16).to_le_bytes())?;
    w.write_all(s.as_bytes())?;
    Ok(())
}

trait Element: Sized {
    fn read(r: &mut impl Read, big: bool) -> Result<Self>;
    fn write(&self, w: &mut impl Write) -> Result<()>;
}
macro_rules! numbers {
    ($($t:ty),*) => { $(impl Element for $t {
        fn read(r: &mut impl Read, big: bool) -> Result<Self> {
            let b = bytes(r)?;
            Ok(if big { Self::from_be_bytes(b) } else { Self::from_le_bytes(b) })
        }
        fn write(&self, w: &mut impl Write) -> Result<()> { Ok(w.write_all(&self.to_le_bytes())?) }
    })* };
}
numbers!(i8, i16, i32, i64, u8, u16, u32, u64, f32, f64, isize, usize);
impl Element for bool {
    fn read(r: &mut impl Read, _: bool) -> Result<Self> {
        match bytes(r)? {
            [0] => Ok(false),
            [1] => Ok(true),
            _ => bail!("invalid NPY boolean"),
        }
    }
    fn write(&self, w: &mut impl Write) -> Result<()> {
        Ok(w.write_all(&[*self as u8])?)
    }
}
#[cfg(feature = "complex")]
impl Element for num_complex::Complex64 {
    fn read(r: &mut impl Read, big: bool) -> Result<Self> {
        Ok(Self::new(f64::read(r, big)?, f64::read(r, big)?))
    }
    fn write(&self, w: &mut impl Write) -> Result<()> {
        self.re.write(w)?;
        self.im.write(w)
    }
}
fn elements<T: Element>(r: &mut impl Read, n: usize, big: bool) -> Result<Vec<T>> {
    check_size(n, std::mem::size_of::<T>())?;
    // Grow only as data arrives; an untrusted header alone cannot force a large allocation.
    let mut v = Vec::new();
    for _ in 0..n {
        v.push(T::read(r, big)?);
    }
    Ok(v)
}
fn strings(r: &mut impl Read, h: &Header<'_>) -> Result<Series> {
    ensure!(h.rows <= MAX_STRINGS, "too many NPY strings");
    let width = number(&h.code[1..])?;
    let unicode = h.code.starts_with('U');
    check_size(
        h.rows,
        width
            .checked_mul(if unicode { 4 } else { 1 })
            .context("NPY width overflow")?,
    )?;
    let mut v = Vec::new();
    for _ in 0..h.rows {
        let mut s = if unicode {
            let mut s = String::new();
            for _ in 0..width {
                s.push(char::from_u32(u32::read(r, h.big)?).context("invalid NPY Unicode")?);
            }
            s
        } else {
            String::from_utf8(elements::<u8>(r, width, false)?)?
        };
        s.truncate(s.trim_end_matches('\0').len());
        v.push(s);
    }
    Ok(Series::new(v))
}
fn read_series(r: &mut impl Read) -> Result<Series> {
    let text = header(r)?;
    let h = parse(&text)?;
    ensure!(h.cols.is_none(), "expected rank-one NPY");
    macro_rules! read {
        ($t:ty) => {
            Series::new(elements::<$t>(r, h.rows, h.big)?)
        };
    }
    let s = match h.code {
        "u1" => read!(u8),
        "u2" => read!(u16),
        "u4" => read!(u32),
        "u8" => read!(u64),
        "i1" => read!(i8),
        "i2" => read!(i16),
        "i4" => read!(i32),
        "i8" => read!(i64),
        "f4" => read!(f32),
        "f8" => read!(f64),
        "b1" => read!(bool),
        code if code.starts_with(['U', 'S']) => strings(r, &h)?,
        _ => bail!("unsupported NPY dtype"),
    };
    end(r)?;
    Ok(s)
}
// Check representability before opening the destination. Return the fixed
// byte width, including any padding required for a Unicode column.
fn item_width(s: &Series) -> Result<usize> {
    let (kind, n) = s.values.metadata();
    ensure!(kind == s.dtype, "inconsistent Series dtype");
    use DType::*;
    let width = match kind {
        I8 | U8 | Bool => 1,
        I16 | U16 => 2,
        I32 | U32 | F32 => 4,
        I64 | U64 | F64 => 8,
        ISIZE | USIZE => std::mem::size_of::<usize>(),
        Char | Str => {
            ensure!(n <= MAX_STRINGS, "too many NPY strings");
            let mut width = 1usize;
            match &s.values {
                DTypeArray::Char(v) => ensure!(
                    !v.iter()
                        .enumerate()
                        .any(|(i, &c)| c == '\0' && !s.is_null(i)),
                    "invalid NPY char"
                ),
                DTypeArray::Str(v) => {
                    for (i, x) in v.iter().enumerate() {
                        if !s.is_null(i) {
                            ensure!(!x.ends_with('\0'), "NPY cannot preserve trailing NUL");
                            width = width.max(x.chars().count());
                        }
                    }
                }
                _ => unreachable!(),
            }
            width.checked_mul(4).context("NPY width overflow")?
        }
    };
    check_size(n, width)?;
    Ok(width)
}

fn write_series(w: &mut impl Write, s: &Series, width: usize) -> Result<()> {
    use DTypeArray::*;
    macro_rules! write_values {
        ($v:ident, $ty:ident, $descr:expr) => {{
            write_header(w, $descr, $v.len(), None, Shape::Row)?;
            for (i, x) in $v.iter().enumerate() {
                if s.is_null(i) {
                    w.write_all(&[0; 8][..std::mem::size_of_val(x)])?;
                } else {
                    x.write(w)?;
                }
            }
        }};
    }
    match &s.values {
        U8(v) => write_values!(v, U8, "|u1"),
        U16(v) => write_values!(v, U16, "<u2"),
        U32(v) => write_values!(v, U32, "<u4"),
        U64(v) => write_values!(v, U64, "<u8"),
        I8(v) => write_values!(v, I8, "|i1"),
        I16(v) => write_values!(v, I16, "<i2"),
        I32(v) => write_values!(v, I32, "<i4"),
        I64(v) => write_values!(v, I64, "<i8"),
        F32(v) => write_values!(v, F32, "<f4"),
        F64(v) => write_values!(v, F64, "<f8"),
        Bool(v) => write_values!(v, Bool, "|b1"),
        USIZE(v) => write_values!(v, USIZE, &format!("<u{}", std::mem::size_of::<usize>())),
        ISIZE(v) => write_values!(v, ISIZE, &format!("<i{}", std::mem::size_of::<isize>())),
        Char(v) => {
            write_header(w, "<U1", v.len(), None, Shape::Row)?;
            for (i, &ch) in v.iter().enumerate() {
                // A masked char still needs a single character for restore().
                (if s.is_null(i) { ' ' } else { ch } as u32).write(w)?;
            }
        }
        Str(v) => {
            let width = width / 4;
            write_header(w, &format!("<U{width}"), v.len(), None, Shape::Row)?;
            for (i, x) in v.iter().enumerate() {
                let x = if s.is_null(i) { "" } else { x.as_str() };
                for ch in x.chars().chain(std::iter::repeat('\0')).take(width) {
                    (ch as u32).write(w)?;
                }
            }
        }
    }
    Ok(())
}
impl Series {
    /// Read one rank-one NPY v1/v2/v3 array. Supports signed/unsigned 8–64 bit
    /// integers, f32/f64, bool, Unicode and UTF-8 byte strings. No objects,
    /// structured dtypes or zero-width strings. Limits: 64 KiB header, 512 MiB
    /// payload, 8 Mi strings. Fixed-width trailing NULs are padding.
    pub fn read_npy(path: impl AsRef<Path>) -> Result<Self> {
        read_series(&mut BufReader::new(File::open(path)?))
    }

    /// Write little-endian NPY v1. Char reads back as String, and pointer-sized
    /// integers as fixed-width integers. Trailing NULs and nulls are rejected.
    /// Use NPZ to preserve the validity bitmap.
    /// ```no_run
    /// use peroxide::fuga::*;
    /// Series::new(vec![1i16, -2]).write_npy("x.npy")?;
    /// let x = Series::read_npy("x.npy")?;
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn write_npy(&self, path: impl AsRef<Path>) -> Result<()> {
        ensure!(
            self.null_count() == 0,
            "NPY cannot represent nulls; use NPZ"
        );
        let width = item_width(self)?;
        let mut w = BufWriter::new(File::create(path)?);
        write_series(&mut w, self, width)?;
        Ok(w.flush()?)
    }
}
macro_rules! matrix_io {
    ($matrix:ident, $t:ty, $code:literal, $example:literal) => {
        impl $matrix {
            #[doc = concat!("Read a rank-two `",$code,"` NPY v1/v2/v3 array, preserving C/Fortran layout. Maximum 512 MiB payload and 64 KiB header.")]
            pub fn read_npy(path: impl AsRef<Path>) -> Result<Self> {
                let mut r = BufReader::new(File::open(path)?);
                let text = header(&mut r)?;
                let h = parse(&text)?;
                ensure!(h.code == $code, "wrong NPY matrix dtype");
                let col = h.cols.context("expected rank-two NPY")?;
                let n = h.rows.checked_mul(col).context("NPY shape overflow")?;
                let data = elements::<$t>(&mut r,n,h.big)?;
                end(&mut r)?;
                Ok(Self { data, row:h.rows, col, shape:h.order })
            }
            #[doc = concat!("Write little-endian NPY v1 in the matrix's storage order.\n```no_run\nuse peroxide::fuga::*;\n",$example,"\n# Ok::<(), anyhow::Error>(())\n```")]
            pub fn write_npy(&self, path: impl AsRef<Path>) -> Result<()> {
                ensure!(self.row.checked_mul(self.col)==Some(self.data.len()),"invalid matrix dimensions");
                check_size(self.data.len(),std::mem::size_of::<$t>())?;
                let mut w = BufWriter::new(File::create(path)?);
                write_header(&mut w,concat!("<",$code),self.row,Some(self.col),self.shape)?;
                for x in &self.data { x.write(&mut w)?; }
                Ok(w.flush()?)
            }
        }
    }
}
matrix_io!(
    Matrix,
    f64,
    "f8",
    "Matrix::read_npy(\"in.npy\")?.write_npy(\"out.npy\")?;"
);
#[cfg(feature = "complex")]
matrix_io!(
    ComplexMatrix,
    num_complex::Complex64,
    "c16",
    "ComplexMatrix::read_npy(\"in.npy\")?.write_npy(\"out.npy\")?;"
);

#[cfg(feature = "npz")]
mod archive {
    use super::super::DataFrame;
    use super::*;
    use std::{
        collections::{HashMap, HashSet},
        convert::TryFrom,
    };
    use zip::{write::SimpleFileOptions, CompressionMethod, ZipArchive, ZipWriter};

    // Not an .npy member: even a user column named exactly META cannot collide.
    const META: &str = "__peroxide_frame_v1__";
    const PREFIX: &str = "__peroxide_";
    const ARRAY_EXT: &str = ".npy";
    const MAX_META: usize = 8 * 1024 * 1024;
    const LEGACY_MAX_DIRECT_LABEL: usize = u16::MAX as usize - ARRAY_EXT.len();
    // ZIP limits the combined central-directory header and name to 65535 bytes.
    // Our headers have 46 fixed bytes and no extra fields or comment.
    const MAX_DIRECT_LABEL: usize = LEGACY_MAX_DIRECT_LABEL - 46;

    fn direct_label(name: &str) -> bool {
        !name.is_empty()
            && !name.contains(['/', '\\', '\0', ':'])
            && !name.starts_with(PREFIX)
            && !name.ends_with(ARRAY_EXT)
    }

    fn key(name: &str, i: usize) -> String {
        if name.len() <= MAX_DIRECT_LABEL && direct_label(name) {
            format!("{name}{ARRAY_EXT}")
        } else {
            format!("{PREFIX}{i}{ARRAY_EXT}")
        }
    }

    // Only the three Rust-specific types require a logical dtype override.
    fn restore(s: Series, tag: u8) -> Result<Series> {
        if tag == 0 {
            return Ok(s);
        }
        match (tag, s.values) {
            (1, DTypeArray::Str(v)) => {
                let mut out = Vec::new();
                for s in v {
                    let mut chars = s.chars();
                    out.push(chars.next().context("empty NPZ char")?);
                    ensure!(chars.next().is_none(), "invalid NPZ char");
                }
                Ok(Series::new(out))
            }
            (2, DTypeArray::U64(v)) => Ok(Series::new(
                v.into_iter()
                    .map(usize::try_from)
                    .collect::<Result<Vec<_>, _>>()?,
            )),
            (2, DTypeArray::U32(v)) => Ok(Series::new(
                v.into_iter()
                    .map(usize::try_from)
                    .collect::<Result<Vec<_>, _>>()?,
            )),
            (3, DTypeArray::I64(v)) => Ok(Series::new(
                v.into_iter()
                    .map(isize::try_from)
                    .collect::<Result<Vec<_>, _>>()?,
            )),
            (3, DTypeArray::I32(v)) => Ok(Series::new(
                v.into_iter()
                    .map(isize::try_from)
                    .collect::<Result<Vec<_>, _>>()?,
            )),
            _ => bail!("NPZ logical type disagrees with array"),
        }
    }

    impl DataFrame {
        /// Write deflated NPY columns with independent lengths. The non-array
        /// `__peroxide_frame_v1__` member stores ordered labels and Rust type
        /// overrides and packed null masks (8 MiB maximum). NumPy sees the
        /// physical arrays, not the masks. Select array keys explicitly.
        /// Empty, path-like, reserved and `.npy`-suffixed labels get indexed keys,
        /// as do labels longer than 65,485 UTF-8 bytes.
        /// Headers must be unique. At most 512 MiB of uncompressed arrays including headers.
        /// ```no_run
        /// use peroxide::fuga::*;
        /// let mut df = DataFrame::new(vec![]);
        /// df.push("x", Series::new(vec![2usize, 3]));
        /// df.push("y", Series::new(vec!['a']));
        /// df.write_npz("data.npz")?;
        /// assert_eq!(DataFrame::read_npz("data.npz")?, df);
        /// # Ok::<(), anyhow::Error>(())
        /// ```
        pub fn write_npz(&self, path: impl AsRef<Path>) -> Result<()> {
            ensure!(
                self.ics.len() == self.data.len() && self.data.len() < 65535,
                "invalid NPZ column count"
            );
            self.validate_metadata()?;
            let mut widths = Vec::with_capacity(self.ncol());
            let mut remaining = MAX_BYTES;
            let mut meta = Vec::new();
            for (name, s) in self.ics.iter().zip(&self.data) {
                let width = item_width(s)?;
                // All supported rank-one descriptors and lengths use the
                // same 128-byte, 64-byte-aligned v1 header.
                remaining = remaining
                    .checked_sub(128 + s.len() * width)
                    .context("oversized NPZ")?;
                widths.push(width);
                ensure!(
                    name.len() <= MAX_META && meta.len() + 5 + name.len() <= MAX_META,
                    "oversized NPZ metadata"
                );
                let masked = s.null_count() != 0;
                meta.push(
                    if masked { 0x80 } else { 0 }
                        | match s.dtype {
                            DType::Char => 1,
                            DType::USIZE => 2,
                            DType::ISIZE => 3,
                            _ => 0,
                        },
                );
                meta.extend_from_slice(&(name.len() as u32).to_le_bytes());
                meta.extend_from_slice(name.as_bytes());
                if masked {
                    let bytes = s.len().div_ceil(8);
                    ensure!(bytes + 4 <= MAX_META - meta.len(), "oversized NPZ validity");
                    meta.extend_from_slice(&(s.len() as u32).to_le_bytes());
                    let start = meta.len();
                    meta.resize(start + bytes, 0);
                    for i in 0..s.len() {
                        if s.is_null(i) {
                            meta[start + i / 8] |= 1 << (i % 8);
                        }
                    }
                }
            }
            let mut zip = ZipWriter::new(File::create(path)?);
            let options =
                SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
            for (i, (name, s)) in self.ics.iter().zip(&self.data).enumerate() {
                zip.start_file_with_options(options.name(key(name, i).as_bytes()))?;
                let mut w = BufWriter::new(&mut zip);
                write_series(&mut w, s, widths[i])?;
                w.flush()?;
            }
            zip.start_file_with_options(options.name(META.as_bytes()))?;
            zip.write_all(&meta)?;
            zip.finish()?;
            Ok(())
        }

        /// Read rank-one NPY members from a stored or deflated NPZ without
        /// extracting files. Plain NumPy archives use archive order and array
        /// names. Peroxide metadata restores labels, order and pointer/char
        /// types. Reject other members, duplicate names and oversized archives.
        pub fn read_npz(path: impl AsRef<Path>) -> Result<Self> {
            let mut zip = ZipArchive::new(File::open(path)?)?;
            // ZIP indexes entries by name, so iteration alone cannot detect duplicates.
            ensure!(!zip.has_duplicate_names(), "duplicate NPZ member");
            ensure!(zip.len() <= 65535, "too many NPZ members");
            let mut positions = HashMap::new();
            let mut order = Vec::new();
            let mut total = 0;
            let mut metadata = None;
            for i in 0..zip.len() {
                let mut member = zip.by_index(i)?;
                let name = std::str::from_utf8(member.name_raw())?;
                ensure!(
                    matches!(
                        member.compression(),
                        CompressionMethod::Stored | CompressionMethod::Deflated
                    ),
                    "unsupported NPZ compression"
                );
                if name == META {
                    ensure!(member.size() <= MAX_META as u64, "invalid NPZ metadata");
                    let mut buf = Vec::new();
                    let n = member.size();
                    (&mut member).take(n + 1).read_to_end(&mut buf)?;
                    ensure!(buf.len() as u64 == n, "bad NPZ metadata size");
                    metadata = Some(buf);
                } else {
                    ensure!(member.size() <= (MAX_BYTES - total) as u64, "oversized NPZ");
                    total += member.size() as usize;
                    positions.insert(name.to_owned(), i);
                    order.push((
                        name.strip_suffix(ARRAY_EXT)
                            .context("not an NPY member")?
                            .to_owned(),
                        0,
                        i,
                        None,
                    ));
                }
            }
            if let Some(buf) = &metadata {
                let mut r = buf.as_slice();
                let mut seen = HashSet::new();
                for (i, item) in order.iter_mut().enumerate() {
                    let [tag] = bytes(&mut r)?;
                    let len = u32::from_le_bytes(bytes(&mut r)?) as usize;
                    let name = std::str::from_utf8(r.get(..len).context("truncated NPZ label")?)?;
                    r = &r[len..];
                    ensure!(seen.insert(name), "duplicate NPZ label");
                    let pos = positions
                        .remove(&key(name, i))
                        .or_else(|| {
                            // Peroxide 0.46.0 allowed a longer direct member name.
                            let legacy_lengths = MAX_DIRECT_LABEL + 1..=LEGACY_MAX_DIRECT_LABEL;
                            if legacy_lengths.contains(&name.len()) && direct_label(name) {
                                positions.remove(&format!("{name}{ARRAY_EXT}"))
                            } else {
                                None
                            }
                        })
                        .context("missing NPZ column")?;
                    let mask = if tag & 0x80 != 0 {
                        let rows = u32::from_le_bytes(bytes(&mut r)?) as usize;
                        let n = rows.div_ceil(8);
                        let bits = r.get(..n).context("truncated NPZ mask")?;
                        r = &r[n..];
                        Some((rows, bits))
                    } else {
                        None
                    };
                    *item = (name.to_owned(), tag & 0x7f, pos, mask);
                }
                end(&mut r)?;
            }
            let mut frame = DataFrame::new(vec![]);
            for (name, tag, i, mask) in order {
                let member = zip.by_index(i)?;
                let n = member.size();
                let mut r = BufReader::new(member.take(n + 1));
                let s = read_series(&mut r)?;
                ensure!(r.get_ref().limit() == 1, "bad NPZ array size");
                let mut s = restore(s, tag)?;
                if let Some((rows, bits)) = mask {
                    ensure!(s.len() == rows, "NPZ mask length mismatch");
                    for i in 0..rows {
                        if bits[i / 8] & (1 << (i % 8)) != 0 {
                            s.set_null(i);
                        }
                    }
                }
                frame.data.push(s);
                frame.ics.push(name);
            }
            Ok(frame)
        }
    }
}
