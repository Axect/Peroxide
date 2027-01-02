#![cfg(feature = "arrow-ipc")]

use arrow_array::{Array, ArrayRef, Int32Array, RecordBatch, StringArray};
use arrow_ipc::{
    reader::FileReader,
    writer::{FileWriter, StreamWriter},
};
use arrow_schema::{DataType, Field, Schema};
use peroxide::fuga::*;
use std::{
    fs::{self, File},
    sync::Arc,
};

#[test]
fn ragged_file_has_real_nulls() {
    let path = std::env::temp_dir().join(format!("ragged-{}.feather", std::process::id()));
    let mut df = DataFrame::new(vec![
        Series::new(vec![0u64, u64::MAX, 2]),
        Series::new(vec![false]),
        Series::new(vec![0.0f32]),
        Series::new(vec![String::new(), "λ".to_owned()]),
        Series::new(vec!['字']),
    ]);
    df.write_ipc(&path).unwrap();
    let batch = FileReader::try_new(File::open(&path).unwrap(), None)
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
    for i in 1..5 {
        assert!(batch.column(i).is_valid(0));
        assert!(batch.column(i).is_null(2));
    }
    df[4] = Series::new(vec!["字".to_owned()]);
    assert_eq!(DataFrame::read_ipc(&path).unwrap(), df.pad_nulls());
    df.ics[1] = df.ics[0].clone();
    assert!(df.write_ipc(&path).is_err());
    assert!(DataFrame::read_ipc(&path).is_ok());
    fs::remove_file(path).unwrap();
}

#[test]
fn file_and_stream_combine_batches_in_schema_order() {
    let path = std::env::temp_dir().join(format!("batches-{}.arrow", std::process::id()));
    let batch = RecordBatch::try_from_iter(vec![
        ("z", Arc::new(Int32Array::from(vec![1, 2, 3])) as ArrayRef),
        ("a", Arc::new(StringArray::from(vec!["λ", "", "x"]))),
    ])
    .unwrap();
    let mut bytes = vec![];
    let mut file = FileWriter::try_new(File::create(&path).unwrap(), &batch.schema()).unwrap();
    let mut stream = StreamWriter::try_new(&mut bytes, &batch.schema()).unwrap();
    for part in [batch.slice(0, 1), batch.slice(1, 2)] {
        file.write(&part).unwrap();
        stream.write(&part).unwrap();
    }
    file.finish().unwrap();
    stream.finish().unwrap();
    drop(stream);
    let df = DataFrame::read_ipc_stream(bytes.as_slice()).unwrap();
    assert_eq!(df.header().as_slice(), ["z", "a"]);
    assert_eq!(df[0], Series::new(vec![1, 2, 3]));
    assert_eq!(
        df[1],
        Series::new(vec!["λ".to_owned(), String::new(), "x".to_owned()])
    );
    assert_eq!(DataFrame::read_ipc(&path).unwrap(), df);
    fs::remove_file(path).unwrap();
}

#[test]
fn empty_schema_and_invalid_inputs() {
    let df = DataFrame::new(vec![Series::new(Vec::<i16>::new())]);
    let mut bytes = vec![];
    df.write_ipc_stream(&mut bytes).unwrap();
    assert_eq!(DataFrame::read_ipc_stream(bytes.as_slice()).unwrap(), df);
    assert!(DataFrame::read_ipc_stream(&bytes[..4]).is_err());
    for fields in [
        vec![Field::new("x", DataType::Date32, false)],
        vec![Field::new("x", DataType::Int32, false); 2],
    ] {
        let mut bytes = vec![];
        StreamWriter::try_new(&mut bytes, &Schema::new(fields))
            .unwrap()
            .finish()
            .unwrap();
        assert!(DataFrame::read_ipc_stream(bytes.as_slice()).is_err());
    }
    let mut malformed = df;
    malformed.data[0].dtype = DType::F64;
    assert!(malformed.write_ipc_stream(Vec::new()).is_err());
}

#[test]
fn stream_preserves_value_after_null_across_batches() {
    let schema = Arc::new(Schema::new(vec![Field::new("x", DataType::Int32, true)]));
    let mut bytes = vec![];
    let mut stream = StreamWriter::try_new(&mut bytes, &schema).unwrap();
    for v in [None, Some(1), None] {
        let batch = RecordBatch::try_new(schema.clone(), vec![Arc::new(Int32Array::from(vec![v]))])
            .unwrap();
        stream.write(&batch).unwrap();
    }
    stream.finish().unwrap();
    drop(stream);
    let frame = DataFrame::read_ipc_stream(bytes.as_slice()).unwrap();
    assert_eq!(frame[0].to_options::<i32>(), [None, Some(1), None]);
}

#[test]
fn ipc_keeps_nan_distinct_from_null() {
    let frame = DataFrame::new(vec![
        Series::from_options(vec![Some(f64::NAN), None, Some(2.), None]),
        Series::from_options(vec![Some(false), None, Some(true), None]),
    ]);
    let mut out = vec![];
    frame.write_ipc_stream(&mut out).unwrap();
    let read = DataFrame::read_ipc_stream(out.as_slice()).unwrap();
    assert_eq!(read.shape(), (4, 2));
    let x = read[0].to_options::<f64>();
    assert!(x[0].unwrap().is_nan());
    assert_eq!(&x[1..], &[None, Some(2.), None]);
    assert_eq!(read[1], frame[1]);
}
