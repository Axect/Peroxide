use super::{DType, DTypeArray, DataFrame, Series, TypedVector};
use anyhow::{bail, ensure, Context, Result};
use arrow_array::{
    builder::StringBuilder, types::*, Array, ArrayRef, BooleanArray, PrimitiveArray,
    RecordBatchReader, StringArray,
};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use std::{collections::HashSet, sync::Arc};

// Validate public Series metadata before accessing typed storage or opening a file.
fn column_type(column: &Series) -> Result<DataType> {
    use DType::*;
    use DTypeArray as A;
    Ok(match (column.dtype, &column.values) {
        (U8, A::U8(_)) => DataType::UInt8,
        (U16, A::U16(_)) => DataType::UInt16,
        (U32, A::U32(_)) => DataType::UInt32,
        (U64, A::U64(_)) => DataType::UInt64,
        (I8, A::I8(_)) => DataType::Int8,
        (I16, A::I16(_)) => DataType::Int16,
        (I32, A::I32(_)) => DataType::Int32,
        (I64, A::I64(_)) => DataType::Int64,
        (F32, A::F32(_)) => DataType::Float32,
        (F64, A::F64(_)) => DataType::Float64,
        (Bool, A::Bool(_)) => DataType::Boolean,
        (Str, A::Str(v)) => {
            check_utf8_size(v.iter().map(String::len))?;
            DataType::Utf8
        }
        (Char, A::Char(v)) => {
            check_utf8_size(v.iter().map(|c| c.len_utf8()))?;
            DataType::Utf8
        }
        (USIZE | ISIZE, _) => {
            bail!("convert pointer-sized integers to a fixed width before export")
        }
        _ => bail!("Series dtype does not match storage"),
    })
}

fn check_utf8_size(mut lengths: impl Iterator<Item = usize>) -> Result<()> {
    let total = lengths.try_fold(0usize, usize::checked_add);
    ensure!(
        total.is_some_and(|n| n <= i32::MAX as usize),
        "Arrow Utf8 column exceeds 32-bit offsets"
    );
    Ok(())
}

fn check_names<'a>(names: impl Iterator<Item = &'a String>) -> Result<()> {
    let mut seen = HashSet::new();
    for name in names {
        ensure!(seen.insert(name), "duplicate Arrow field: {name}");
    }
    Ok(())
}

pub(super) fn arrow_schema_for(df: &DataFrame) -> Result<(SchemaRef, usize)> {
    ensure!(df.ics.len() == df.data.len(), "header length mismatch");
    ensure!(!df.data.is_empty(), "expected at least one Arrow column");
    check_names(df.ics.iter())?;
    let mut fields = Vec::with_capacity(df.data.len());
    let mut rows = 0;
    for (name, column) in df.ics.iter().zip(&df.data) {
        let ty = column_type(column).with_context(|| format!("invalid field {name}"))?;
        rows = rows.max(column.len());
        fields.push(Field::new(name, ty, false));
    }
    for (field, column) in fields.iter_mut().zip(&df.data) {
        field.set_nullable(column.len() < rows);
    }
    Ok((Arc::new(Schema::new(fields)), rows))
}

pub(super) fn arrow_column(column: &Series, rows: usize) -> ArrayRef {
    macro_rules! primitive {
        ($v:expr, $ty:ty) => {{
            let array = if $v.len() == rows {
                PrimitiveArray::<$ty>::new($v.clone().into(), None)
            } else {
                (0..rows)
                    .map(|i| $v.get(i).copied())
                    .collect::<PrimitiveArray<$ty>>()
            };
            Arc::new(array)
        }};
    }
    use DTypeArray::*;
    match &column.values {
        U8(v) => primitive!(v, UInt8Type),
        U16(v) => primitive!(v, UInt16Type),
        U32(v) => primitive!(v, UInt32Type),
        U64(v) => primitive!(v, UInt64Type),
        I8(v) => primitive!(v, Int8Type),
        I16(v) => primitive!(v, Int16Type),
        I32(v) => primitive!(v, Int32Type),
        I64(v) => primitive!(v, Int64Type),
        F32(v) => primitive!(v, Float32Type),
        F64(v) => primitive!(v, Float64Type),
        Bool(v) => Arc::new(
            (0..rows)
                .map(|i| v.get(i).copied())
                .collect::<BooleanArray>(),
        ),
        Str(v) => Arc::new(
            (0..rows)
                .map(|i| v.get(i).map(String::as_str))
                .collect::<StringArray>(),
        ),
        Char(v) => {
            let mut builder = StringBuilder::with_capacity(rows, v.len());
            for c in v {
                builder.append_value(c.encode_utf8(&mut [0; 4]));
            }
            for _ in v.len()..rows {
                builder.append_null();
            }
            Arc::new(builder.finish())
        }
        ISIZE(_) | USIZE(_) => unreachable!("checked by column_type"),
    }
}

fn empty_column(ty: &DataType) -> Result<Series> {
    Ok(match ty {
        DataType::UInt8 => Series::new(Vec::<u8>::new()),
        DataType::UInt16 => Series::new(Vec::<u16>::new()),
        DataType::UInt32 => Series::new(Vec::<u32>::new()),
        DataType::UInt64 => Series::new(Vec::<u64>::new()),
        DataType::Int8 => Series::new(Vec::<i8>::new()),
        DataType::Int16 => Series::new(Vec::<i16>::new()),
        DataType::Int32 => Series::new(Vec::<i32>::new()),
        DataType::Int64 => Series::new(Vec::<i64>::new()),
        DataType::Float32 => Series::new(Vec::<f32>::new()),
        DataType::Float64 => Series::new(Vec::<f64>::new()),
        DataType::Boolean => Series::new(Vec::<bool>::new()),
        DataType::Utf8 => Series::new(Vec::<String>::new()),
        _ => bail!("unsupported Arrow type: {ty}"),
    })
}

// A ragged Series can represent only a contiguous prefix of valid rows. Check
// across batch boundaries too, so no value can shift into a previous null slot.
fn valid_prefix(column: &Series, array: &dyn Array, offset: usize) -> Result<usize> {
    let n = array.len() - array.null_count();
    if n > 0 {
        ensure!(column.len() == offset, "value after null in earlier batch");
        if array.null_count() != 0 {
            ensure!(
                (0..n).all(|i| array.is_valid(i)),
                "interior null in Arrow column"
            );
        }
    }
    Ok(n)
}

fn append_column(column: &mut Series, array: &dyn Array, offset: usize) -> Result<()> {
    let n = valid_prefix(column, array, offset)?;
    macro_rules! source {
        ($ty:ty) => {
            array
                .as_any()
                .downcast_ref::<$ty>()
                .context("Arrow array type mismatch")?
        };
    }
    macro_rules! primitive {
        ($dst:expr, $ty:ty) => {
            $dst.extend_from_slice(&source!(PrimitiveArray<$ty>).values()[..n])
        };
    }
    use DTypeArray::*;
    match &mut column.values {
        U8(v) => primitive!(v, UInt8Type),
        U16(v) => primitive!(v, UInt16Type),
        U32(v) => primitive!(v, UInt32Type),
        U64(v) => primitive!(v, UInt64Type),
        I8(v) => primitive!(v, Int8Type),
        I16(v) => primitive!(v, Int16Type),
        I32(v) => primitive!(v, Int32Type),
        I64(v) => primitive!(v, Int64Type),
        F32(v) => primitive!(v, Float32Type),
        F64(v) => primitive!(v, Float64Type),
        Bool(v) => v.extend(source!(BooleanArray).values().iter().take(n)),
        Str(v) => {
            let src = source!(StringArray);
            v.extend((0..n).map(|i| src.value(i).to_owned()));
        }
        _ => bail!("unsupported Series storage"),
    }
    Ok(())
}

pub(super) fn read_batches(reader: impl RecordBatchReader) -> Result<DataFrame> {
    let schema = reader.schema();
    let fields = schema.fields();
    check_names(fields.iter().map(|f| f.name()))?;
    let mut data = fields
        .iter()
        .map(|f| empty_column(f.data_type()))
        .collect::<Result<Vec<_>>>()?;
    let mut rows = 0usize;
    for batch in reader {
        let batch = batch?;
        ensure!(
            batch.num_columns() == data.len(),
            "Arrow column count changed"
        );
        for ((column, array), field) in data.iter_mut().zip(batch.columns()).zip(fields) {
            append_column(column, array.as_ref(), rows)
                .with_context(|| format!("reading {}", field.name()))?;
        }
        rows = rows
            .checked_add(batch.num_rows())
            .context("Arrow row count overflow")?;
    }
    ensure!(
        rows == 0 || data.iter().any(|c| c.len() == rows),
        "cannot represent all-null final row"
    );
    let ics = fields.iter().map(|f| f.name().clone()).collect();
    Ok(DataFrame { data, ics })
}

#[cfg(feature = "arrow-ipc")]
mod ipc {
    use super::*;
    use arrow_array::RecordBatch;
    use arrow_ipc::{
        reader::{FileReader, StreamReader},
        writer::{FileWriter, StreamWriter},
    };
    use std::{
        fs::File,
        io::{Read, Write},
        path::Path,
    };

    fn batch(df: &DataFrame) -> Result<RecordBatch> {
        let (schema, rows) = arrow_schema_for(df)?;
        let arrays = df.data.iter().map(|c| arrow_column(c, rows)).collect();
        Ok(RecordBatch::try_new(schema, arrays)?)
    }

    impl DataFrame {
        /// Write an uncompressed Arrow IPC file (Feather V2). Supports fixed-width
        /// integer and floating types, bool and Utf8. Characters become strings.
        /// Short columns are padded with nulls. Names must be unique.
        ///
        /// ```no_run
        /// use peroxide::fuga::*;
        /// let df = DataFrame::new(vec![Series::new(vec![1i32, 2])]);
        /// df.write_ipc("table.feather")?;
        /// assert_eq!(DataFrame::read_ipc("table.feather")?, df);
        /// # Ok::<(), anyhow::Error>(())
        /// ```
        pub fn write_ipc(&self, path: impl AsRef<Path>) -> Result<()> {
            let batch = batch(self)?;
            let mut writer = FileWriter::try_new(File::create(path)?, &batch.schema())?;
            writer.write(&batch)?;
            writer.finish()?;
            Ok(())
        }

        /// Read all batches of an uncompressed IPC file. See [`Self::write_ipc`]
        /// for supported types and an example. Trailing nulls become shorter
        /// columns; interior nulls and all-null final rows are rejected.
        pub fn read_ipc(path: impl AsRef<Path>) -> Result<Self> {
            read_batches(FileReader::try_new(File::open(path)?, None)?)
        }

        /// Write one uncompressed IPC stream to a sink, with the same type
        /// restrictions as [`Self::write_ipc`]. This is not the file format.
        ///
        /// ```
        /// use peroxide::fuga::*;
        /// let df = DataFrame::new(vec![Series::new(vec![true])]);
        /// let mut bytes = Vec::new();
        /// df.write_ipc_stream(&mut bytes)?;
        /// assert_eq!(DataFrame::read_ipc_stream(bytes.as_slice())?, df);
        /// # Ok::<(), anyhow::Error>(())
        /// ```
        pub fn write_ipc_stream(&self, sink: impl Write) -> Result<()> {
            let batch = batch(self)?;
            let mut writer = StreamWriter::try_new(sink, &batch.schema())?;
            writer.write(&batch)?;
            writer.finish()?;
            Ok(())
        }

        /// Read all batches of one IPC stream without seeking. See
        /// [`Self::write_ipc_stream`] for an example and [`Self::read_ipc`]
        /// for null handling. The resulting frame must fit in memory.
        pub fn read_ipc_stream(source: impl Read) -> Result<Self> {
            read_batches(StreamReader::try_new(source, None)?)
        }
    }
}
