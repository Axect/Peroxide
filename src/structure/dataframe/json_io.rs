//! Flat JSON tables. Missing fields are null; a JSON string is never parsed as a number.
use super::{DType, DTypeValue, DataFrame, Scalar, Series, TypedScalar};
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

fn encode(x: Scalar) -> Value {
    use DTypeValue::*;
    match x.value {
        USIZE(x) => x.into(),
        U8(x) => x.into(),
        U16(x) => x.into(),
        U32(x) => x.into(),
        U64(x) => x.into(),
        ISIZE(x) => x.into(),
        I8(x) => x.into(),
        I16(x) => x.into(),
        I32(x) => x.into(),
        I64(x) => x.into(),
        F32(x) => x.into(),
        F64(x) => x.into(),
        Bool(x) => x.into(),
        Str(x) => x.into(),
        Char(x) => x.to_string().into(),
    }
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

fn decode(v: Value, dtype: DType) -> Result<Option<Scalar>> {
    use DType::*;
    if v.is_null() {
        return Ok(None);
    }
    macro_rules! int {
        ($kind:ty,$get:ident) => {
            Scalar::new(<$kind>::try_from(
                v.$get().context("expected an in-range integer")?,
            )?)
        };
    }
    Ok(Some(match dtype {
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
        F64 => Scalar::new(float(&v)?),
        F32 => {
            let x = float(&v)? as f32;
            ensure!(x.is_finite(), "f32 overflow");
            Scalar::new(x)
        }
        Bool => Scalar::new(v.as_bool().context("expected a boolean")?),
        Str => {
            let Value::String(s) = v else {
                bail!("expected a string")
            };
            Scalar::new(s)
        }
        Char => {
            let mut chars = v.as_str().context("expected a character")?.chars();
            let c = chars.next().context("empty character")?;
            ensure!(chars.next().is_none(), "expected a single character");
            Scalar::new(c)
        }
    }))
}

#[derive(Default)]
struct Table {
    columns: IndexMap<String, Vec<Value>>,
    rows: usize,
}
impl Table {
    fn push(&mut self, row: Value) -> Result<()> {
        let Value::Object(object) = row else {
            bail!("expected an object per row")
        };
        let rows = self.rows;
        for (key, value) in object {
            self.columns
                .entry(key)
                .or_insert_with(|| vec![Value::Null; rows])
                .push(value);
        }
        self.rows += 1;
        for column in self.columns.values_mut() {
            column.resize(self.rows, Value::Null);
        }
        Ok(())
    }
    fn finish(mut self, schema: &[(&str, DType)]) -> Result<DataFrame> {
        let mut types = HashMap::new();
        for &(name, kind) in schema {
            ensure!(
                types.insert(name, kind).is_none(),
                "duplicate schema field {name}"
            );
            if !self.columns.contains_key(name) {
                self.columns
                    .insert(name.to_owned(), vec![Value::Null; self.rows]);
            }
        }
        ensure!(
            self.rows == 0 || !self.columns.is_empty(),
            "cannot store rows without columns"
        );
        let mut data = Vec::with_capacity(self.columns.len());
        let mut ics = Vec::with_capacity(self.columns.len());
        for (name, column) in self.columns {
            let kind = match types.get(name.as_str()) {
                Some(&t) => t,
                None => infer(&column).with_context(|| format!("column {name}"))?,
            };
            let values = column
                .into_iter()
                .enumerate()
                .map(|(i, v)| decode(v, kind).with_context(|| format!("column {name}, row {i}")))
                .collect::<Result<Vec<_>>>()?;
            data.push(Series::from_scalars(kind, values)?);
            ics.push(name);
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
        let mut table = Table::default();
        match serde_json::from_reader(BufReader::new(File::open(path)?))? {
            Value::Array(rows) => {
                for row in rows {
                    table.push(row)?;
                }
            }
            Value::Object(columns) => {
                for (name, values) in columns {
                    let Value::Array(data) = values else {
                        bail!("expected array for column {name}")
                    };
                    table.rows = table.rows.max(data.len());
                    table.columns.insert(name, data);
                }
            }
            _ => bail!("expected a JSON table"),
        }
        table.finish(schema)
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
        let mut table = Table::default();
        for (i, line) in BufReader::new(File::open(path)?).lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let row = serde_json::from_str(&line).with_context(|| format!("line {}", i + 1))?;
            table.push(row).with_context(|| format!("line {}", i + 1))?;
        }
        table.finish(schema)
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
        use super::DTypeArray;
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
                    serde_json::to_writer(&mut out, &s.get(i).map(encode))?;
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
                    serde_json::to_writer(&mut out, &s.get(i).map(encode))?;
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
