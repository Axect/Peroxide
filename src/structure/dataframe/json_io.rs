//! Flat JSON tables. Missing fields are null; a JSON string is never parsed as a number.
use super::{DType, DTypeArray, DataFrame, Series, TypedVector, Validity};
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use serde_json::Value;
use std::collections::HashMap;
use std::convert::TryFrom;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

/// The two JSON layouts accepted by [`DataFrame::read_json`].
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum JsonLayout {
    /// Array of objects. A ragged column is padded with nulls.
    Rows,
    /// Object of arrays. Retains column lengths, including empty columns.
    Columns,
}

fn write_cell(out: &mut impl Write, s: &Series, i: usize) -> Result<()> {
    if i >= s.len() || s.is_null(i) {
        out.write_all(b"null")?;
        return Ok(());
    }

    macro_rules! emit {
        ($($kind:ident),+) => {
            match &s.values {
                $(DTypeArray::$kind(v) => serde_json::to_writer(out, &v[i])?,)+
                // The old JSON Value conversion widened f32 before formatting.
                DTypeArray::F32(v) => serde_json::to_writer(out, &f64::from(v[i]))?,
            }
        };
    }
    emit!(
        USIZE, U8, U16, U32, U64, ISIZE, I8, I16, I32, I64, F64, Bool, Str, Char
    );
    Ok(())
}

fn infer(values: &[Value]) -> Result<DType> {
    use DType::*;
    let mut kind = None;
    for value in values {
        let next = match value {
            Value::Null => continue,
            Value::Bool(_) => Bool,
            Value::String(_) => Str,
            Value::Number(n) if n.is_i64() => I64,
            Value::Number(n) if n.is_u64() => U64,
            Value::Number(_) => F64,
            _ => bail!("nested JSON values are not table cells"),
        };
        kind = Some(match (kind, next) {
            (None, x) => x,
            (Some(x), y) if x == y => x,
            (Some(I64 | U64 | F64), I64 | U64 | F64) => {
                if next == F64 || kind == Some(F64) {
                    F64
                } else {
                    U64
                }
            }
            _ => bail!("mixed JSON column types"),
        });
    }
    Ok(kind.unwrap_or(Str))
}

fn float(v: &Value) -> Result<f64> {
    let x = v.as_f64().context("expected a number")?;
    if let Some(i) = v.as_i64() {
        ensure!(x as i128 == i as i128, "integer loses precision as f64");
    } else if let Some(i) = v.as_u64() {
        ensure!(x as u128 == i as u128, "integer loses precision as f64");
    }
    Ok(x)
}

fn float32(v: Value) -> Result<f32> {
    let x = float(&v)? as f32;
    ensure!(x.is_finite(), "f32 overflow");
    Ok(x)
}

fn character(v: Value) -> Result<char> {
    let mut chars = v.as_str().context("expected a character")?.chars();
    let c = chars.next().context("empty character")?;
    ensure!(chars.next().is_none(), "expected a single character");
    Ok(c)
}

// Use the same conversions for inferred and explicitly typed columns.
macro_rules! decode_cells {
    ($dtype:expr, $apply:ident) => {{
        use DType::*;
        macro_rules! int {
            ($kind:ty, $get:ident) => {
                $apply!($kind, |v: Value| {
                    Ok(<$kind>::try_from(
                        v.$get().context("expected an in-range integer")?,
                    )?)
                })
            };
        }
        match $dtype {
            USIZE => int!(usize, as_u64),
            U8 => int!(u8, as_u64),
            U16 => int!(u16, as_u64),
            U32 => int!(u32, as_u64),
            U64 => int!(u64, as_u64),
            ISIZE => int!(isize, as_i64),
            I8 => int!(i8, as_i64),
            I16 => int!(i16, as_i64),
            I32 => int!(i32, as_i64),
            I64 => int!(i64, as_i64),
            F64 => $apply!(f64, |v| float(&v)),
            F32 => $apply!(f32, float32),
            Bool => $apply!(bool, |v: Value| v.as_bool().context("expected a boolean")),
            Str => $apply!(String, |v| match v {
                Value::String(s) => Ok(s),
                _ => bail!("expected a string"),
            }),
            Char => $apply!(char, character),
        }
    }};
}

fn build_column(values: Vec<Value>, len: usize, dtype: DType, name: &str) -> Result<Series> {
    fn build<T: Default>(
        values: Vec<Value>,
        len: usize,
        name: &str,
        decode: impl Fn(Value) -> Result<T>,
    ) -> Result<Series>
    where
        Series: TypedVector<T>,
    {
        let mut data = Vec::with_capacity(len);
        let mut validity = None;
        for (i, v) in values.into_iter().enumerate() {
            if v.is_null() {
                Validity::mark(&mut validity, len, i);
                data.push(T::default());
            } else {
                data.push(decode(v).with_context(|| format!("column {name}, row {i}"))?);
            }
        }
        for i in data.len()..len {
            Validity::mark(&mut validity, len, i);
        }
        data.resize_with(len, T::default);
        let mut series = Series::new(data);
        series.validity = validity;
        Ok(series)
    }

    macro_rules! apply {
        ($t:ty, $decode:expr) => {
            build::<$t>(values, len, name, $decode)
        };
    }
    decode_cells!(dtype, apply)
}

fn pad_missing(s: &mut Series, len: usize) {
    let start = s.len();
    if start < len {
        s.values.resize(len);
        if let Some(bits) = &mut s.validity {
            bits.extend(len);
        }
        for i in start..len {
            Validity::mark(&mut s.validity, len, i);
        }
    }
}

fn append_typed(s: &mut Series, v: Value, i: usize) -> Result<()> {
    if v.is_null() {
        pad_missing(s, i + 1);
    } else {
        pad_missing(s, i);
        macro_rules! apply {
            ($t:ty, $decode:expr) => {{
                let decode: fn(Value) -> Result<$t> = $decode;
                s.push(decode(v)?);
            }};
        }
        decode_cells!(s.dtype, apply);
    }
    Ok(())
}

enum Column {
    Values(Vec<Value>),
    // Keep decode errors in their column so finish still reports them in column order.
    Typed(Result<Series, (usize, anyhow::Error)>),
}

struct Table<'a> {
    columns: IndexMap<String, Column>,
    schema: &'a [(&'a str, DType)],
    types: HashMap<&'a str, DType>,
    duplicate: Option<&'a str>,
    rows: usize,
}

impl<'a> Table<'a> {
    fn new(schema: &'a [(&'a str, DType)]) -> Self {
        let mut types = HashMap::new();
        let mut duplicate = None;
        for &(name, kind) in schema {
            if types.insert(name, kind).is_some() && duplicate.is_none() {
                duplicate = Some(name);
            }
        }
        Self {
            columns: IndexMap::new(),
            schema,
            types,
            duplicate,
            rows: 0,
        }
    }

    fn push(&mut self, row: Value) -> Result<()> {
        let Value::Object(object) = row else {
            bail!("expected an object per row")
        };
        let i = self.rows;
        for (key, value) in object {
            let column = match self.columns.entry(key) {
                indexmap::map::Entry::Occupied(e) => e.into_mut(),
                indexmap::map::Entry::Vacant(e) => {
                    let column = match self.types.get(e.key().as_str()) {
                        Some(&dtype) => Column::Typed(Ok(build_column(Vec::new(), 0, dtype, "")?)),
                        None => Column::Values(Vec::new()),
                    };
                    e.insert(column)
                }
            };
            match column {
                Column::Values(values) => {
                    values.resize(i, Value::Null);
                    values.push(value);
                }
                Column::Typed(result) => {
                    if let Ok(s) = result {
                        if let Err(error) = append_typed(s, value, i) {
                            *result = Err((i, error));
                        }
                    }
                }
            }
        }
        self.rows += 1;
        Ok(())
    }

    fn finish(mut self, row_layout: bool) -> Result<DataFrame> {
        if let Some(name) = self.duplicate {
            bail!("duplicate schema field {name}");
        }
        ensure!(
            self.rows == 0 || !self.columns.is_empty() || !self.schema.is_empty(),
            "cannot store rows without columns"
        );
        let mut data = Vec::with_capacity(self.columns.len());
        let mut ics = Vec::with_capacity(self.columns.len());
        for (name, column) in self.columns {
            let series = match column {
                Column::Values(values) => {
                    let kind = match self.types.get(name.as_str()) {
                        Some(&t) => t,
                        None => infer(&values).with_context(|| format!("column {name}"))?,
                    };
                    let len = if row_layout { self.rows } else { values.len() };
                    build_column(values, len, kind, &name)?
                }
                Column::Typed(result) => {
                    let mut s =
                        result.map_err(|(i, e)| e.context(format!("column {name}, row {i}")))?;
                    pad_missing(&mut s, self.rows);
                    s
                }
            };
            self.types.remove(name.as_str());
            data.push(series);
            ics.push(name);
        }
        for &(name, dtype) in self.schema {
            if self.types.contains_key(name) {
                data.push(build_column(Vec::new(), self.rows, dtype, name)?);
                ics.push(name.to_owned());
            }
        }
        Ok(DataFrame { data, ics })
    }
}

impl DataFrame {
    /// Read an array of objects or an object of arrays, in first-seen key order.
    /// Integer columns infer `I64` (or `U64` if needed), decimals `F64`, all-null columns `Str`.
    pub fn read_json(path: impl AsRef<Path>) -> Result<Self> {
        Self::read_json_with_schema(path, &[])
    }

    /// As `read_json`, overriding inference by field name. Unknown fields are inferred.
    pub fn read_json_with_schema(path: impl AsRef<Path>, schema: &[(&str, DType)]) -> Result<Self> {
        let mut table = Table::new(schema);
        match serde_json::from_reader(BufReader::new(File::open(path)?))? {
            Value::Array(rows) => {
                for row in rows {
                    table.push(row)?;
                }
                table.finish(true)
            }
            Value::Object(columns) => {
                table.columns.reserve(columns.len());
                for (name, values) in columns {
                    let Value::Array(data) = values else {
                        bail!("expected array for column {name}")
                    };
                    table.rows = table.rows.max(data.len());
                    table.columns.insert(name, Column::Values(data));
                }
                table.finish(false)
            }
            _ => bail!("expected a JSON table"),
        }
    }
    /// Read one JSON object per line. Blank lines are ignored.
    pub fn read_jsonl(path: impl AsRef<Path>) -> Result<Self> {
        Self::read_jsonl_with_schema(path, &[])
    }
    /// Read JSON Lines with optional type overrides. Missing fields become null.
    pub fn read_jsonl_with_schema(
        path: impl AsRef<Path>,
        schema: &[(&str, DType)],
    ) -> Result<Self> {
        let mut table = Table::new(schema);
        let mut reader = BufReader::new(File::open(path)?);
        let mut line = String::new();
        let mut i = 0;
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            i += 1;
            let text = line
                .strip_suffix('\n')
                .map_or(line.as_str(), |s| s.strip_suffix('\r').unwrap_or(s));
            if text.trim().is_empty() {
                continue;
            }
            let row = serde_json::from_str(text).with_context(|| format!("line {i}"))?;
            table.push(row).with_context(|| format!("line {i}"))?;
        }
        table.finish(true)
    }
    /// Write an array of flat records. Reject NaN and infinity instead of turning them into null.
    pub fn write_json(&self, path: impl AsRef<Path>) -> Result<()> {
        self.write_json_as(path, JsonLayout::Rows)
    }
    /// Write an array of records or an object of column arrays.
    pub fn write_json_as(&self, path: impl AsRef<Path>, layout: JsonLayout) -> Result<()> {
        self.emit_json(path.as_ref(), Some(layout))
    }
    /// Write one object per line without materializing the serialized table.
    pub fn write_jsonl(&self, path: impl AsRef<Path>) -> Result<()> {
        self.emit_json(path.as_ref(), None)
    }
    fn emit_json(&self, path: &Path, layout: Option<JsonLayout>) -> Result<()> {
        self.validate_metadata()?;
        for (name, s) in self.ics.iter().zip(&self.data) {
            let finite = match &s.values {
                DTypeArray::F32(v) => v
                    .iter()
                    .enumerate()
                    .all(|(i, x)| x.is_finite() || s.is_null(i)),
                DTypeArray::F64(v) => v
                    .iter()
                    .enumerate()
                    .all(|(i, x)| x.is_finite() || s.is_null(i)),
                _ => true,
            };
            ensure!(finite, "nonfinite number in column {name}");
        }
        let mut out = BufWriter::new(File::create(path)?);
        if layout == Some(JsonLayout::Columns) {
            out.write_all(b"{")?;
            for (j, (name, s)) in self.ics.iter().zip(&self.data).enumerate() {
                if j != 0 {
                    out.write_all(b",")?;
                }
                serde_json::to_writer(&mut out, name)?;
                out.write_all(b":[")?;
                for i in 0..s.len() {
                    if i != 0 {
                        out.write_all(b",")?;
                    }
                    write_cell(&mut out, s, i)?;
                }
                out.write_all(b"]")?;
            }
            out.write_all(b"}")?;
        } else {
            if layout.is_some() {
                out.write_all(b"[")?;
            }
            for i in 0..self.nrow() {
                if i != 0 && layout.is_some() {
                    out.write_all(b",")?;
                }
                out.write_all(b"{")?;
                for (j, (key, s)) in self.ics.iter().zip(&self.data).enumerate() {
                    if j != 0 {
                        out.write_all(b",")?;
                    }
                    serde_json::to_writer(&mut out, key)?;
                    out.write_all(b":")?;
                    write_cell(&mut out, s, i)?;
                }
                out.write_all(b"}")?;
                if layout.is_none() {
                    out.write_all(b"\n")?;
                }
            }
            if layout.is_some() {
                out.write_all(b"]")?;
            }
        }
        out.flush()?;
        Ok(())
    }
}
