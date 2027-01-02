#![cfg(any(feature = "csv", feature = "nc", feature = "parquet-lite"))]

use peroxide::fuga::*;
use std::fs;

fn with_file(name: &str, test: impl FnOnce(&str)) {
    let path = std::env::temp_dir().join(format!("peroxide-{}-{}", std::process::id(), name));
    test(path.to_str().unwrap());
    fs::remove_file(path).unwrap();
}

#[cfg(feature = "csv")]
#[test]
fn csv_escapes_ragged_and_errors() {
    with_file("data.csv", |path| {
        let mut df = DataFrame::new(vec![]);
        df.push(
            "z,1",
            Series::new(vec!["a,\"b\"\nλ".to_owned(), String::new(), "c".into()]),
        );
        df.push("a", Series::new(vec![true, false]));
        df.push("x", Series::new(vec![1.25]));
        df.write_csv(path).unwrap();
        assert_eq!(
            fs::read_to_string(path).unwrap(),
            "\"z,1\",a,x\n\"a,\"\"b\"\"\nλ\",true,1.25\n,false,\nc,,\n"
        );
        let actual = DataFrame::read_csv(path, ',').unwrap();
        assert_eq!(actual.header(), df.header());
        assert_eq!(
            actual[0],
            Series::from_options(vec![Some("a,\"b\"\nλ".to_owned()), None, Some("c".into())])
        );
        assert_eq!(
            actual[1],
            Series::from_options(vec![Some("true".to_owned()), Some("false".into()), None])
        );
        fs::write(path, "a;b\n1;\"x;y\"\n").unwrap();
        assert_eq!(
            DataFrame::read_csv(path, ';').unwrap()[1],
            Series::new(vec!["x;y".to_owned()])
        );
        fs::write(path, "a,b\n1\n,2\n3,\"\"\n").unwrap();
        let mut df = DataFrame::read_csv(path, ',').unwrap();
        df.as_types(vec![I32, I32]);
        assert_eq!(df[0].to_options::<i32>(), [Some(1), None, Some(3)]);
        assert_eq!(df[1].to_options::<i32>(), [None, Some(2), None]);
        df[0].set_null(2);
        df.write_csv(path).unwrap();
        assert_eq!(fs::read_to_string(path).unwrap(), "a,b\n1,\n,2\n,\n");
        assert!(DataFrame::read_csv(path, 'λ').is_err());
        for malformed in ["a,a\n1,2\n", "a,b\n1,2,3\n"] {
            fs::write(path, malformed).unwrap();
            assert!(DataFrame::read_csv(path, ',').is_err());
        }
    });
}

#[cfg(feature = "csv")]
#[test]
fn csv_single_nullable_column() {
    with_file("nullable.csv", |path| {
        let df = DataFrame::new(vec![Series::from_options(vec![
            None,
            Some("x".to_owned()),
            None,
        ])]);
        df.write_csv(path).unwrap();
        assert_eq!(DataFrame::read_csv(path, ',').unwrap(), df);
    });
}

#[cfg(feature = "csv")]
#[test]
fn csv_empty_frame() {
    with_file("empty.csv", |path| {
        let df = DataFrame::new(vec![]);
        df.write_csv(path).unwrap();
        assert_eq!(DataFrame::read_csv(path, ',').unwrap(), df);
    });
}

#[cfg(feature = "nc")]
#[test]
fn netcdf_ragged_and_projected() {
    with_file("data.nc", |path| {
        let mut df = DataFrame::new(vec![]);
        df.push("z", Series::new(vec!["λ\n,\"".to_owned(), String::new()]));
        df.push("a", Series::new(vec![1.25, 2.5, 3.75]));
        df.push("b", Series::new(vec![true, false]));
        df.push("c", Series::new(vec!['x']));
        df.push("u", Series::new(vec![42usize]));
        df.push("i", Series::new(vec![-2isize]));
        df.write_nc(path).unwrap();
        df[2] = Series::new(vec![1u8, 0]);
        df[3] = Series::new(vec![b'x']);
        df[4] = Series::new(vec![42u64]);
        df[5] = Series::new(vec![-2i64]);
        assert_eq!(DataFrame::read_nc(path).unwrap(), df);
        assert_eq!(
            DataFrame::read_nc_by_header(path, vec!["a", "z"]).unwrap(),
            df.select(&["a", "z"])
        );
    });
}

#[cfg(feature = "parquet-lite")]
#[test]
fn parquet_multiple_batches_and_padding() {
    with_file("data.parquet", |path| {
        let n = 16_389;
        let mut df = DataFrame::new(vec![]);
        df.push("z", Series::new((0..n as i32).collect::<Vec<_>>()));
        df.push(
            "a",
            Series::new((0..n).map(|i| format!("λ,\"{}\"\n", i)).collect::<Vec<_>>()),
        );
        df.push("flag", Series::new(vec![true]));
        df.push("num", Series::new(vec![1.25]));
        df.push("char", Series::new(vec!['λ']));
        df.write_parquet(path, SNAPPY).unwrap();
        df[4] = Series::new(vec!["λ".to_owned()]);
        assert_eq!(DataFrame::read_parquet(path).unwrap(), df.pad_nulls());
    });
}

#[cfg(feature = "parquet")]
#[test]
fn parquet_full_codec() {
    with_file("gzip.parquet", |path| {
        let df = DataFrame::new(vec![Series::new(vec![1i64, 2])]);
        df.write_parquet(path, GZIP(Default::default())).unwrap();
        assert_eq!(DataFrame::read_parquet(path).unwrap(), df);
    });
}

#[cfg(feature = "parquet-lite")]
#[test]
fn parquet_external_nulls() {
    use arrow_array::{ArrayRef, BooleanArray, Int32Array, RecordBatch, StringArray};
    use parquet::arrow::ArrowWriter;
    use std::sync::Arc;

    with_file("external.parquet", |path| {
        let batch = RecordBatch::try_from_iter(vec![
            (
                "s",
                Arc::new(StringArray::from(vec![Some(""), None, Some("λ")])) as ArrayRef,
            ),
            (
                "i",
                Arc::new(Int32Array::from(vec![Some(1), None, Some(3)])),
            ),
            (
                "b",
                Arc::new(BooleanArray::from(vec![Some(true), None, Some(false)])),
            ),
        ])
        .unwrap();
        let mut writer =
            ArrowWriter::try_new(fs::File::create(path).unwrap(), batch.schema(), None).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();
        let actual = DataFrame::read_parquet(path).unwrap();
        assert_eq!(
            actual[0].to_options::<String>(),
            [Some(String::new()), None, Some("λ".to_owned())]
        );
        assert_eq!(actual[1].to_options::<i32>(), [Some(1), None, Some(3)]);
        assert_eq!(
            actual[2].to_options::<bool>(),
            [Some(true), None, Some(false)]
        );
        fs::write(path, "invalid").unwrap();
        assert!(DataFrame::read_parquet(path).is_err());
    });
}
