#![cfg(any(feature = "csv", feature = "nc", feature = "parquet"))]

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

#[cfg(feature = "parquet")]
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
        let mut flags = vec![false; n];
        flags[0] = true;
        df[2] = Series::new(flags);
        let mut nums = vec![0.0; n];
        nums[0] = 1.25;
        df[3] = Series::new(nums);
        let mut strings = vec![String::new(); n];
        strings[0] = "λ".into();
        df[4] = Series::new(strings);
        assert_eq!(DataFrame::read_parquet(path).unwrap(), df);
    });
}

#[cfg(feature = "parquet")]
#[test]
fn parquet_external_nulls() {
    use arrow::array::{ArrayRef, BooleanArray, Int32Array, StringArray};
    use arrow::record_batch::RecordBatch;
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
        let df = DataFrame::read_parquet(path).unwrap();
        assert_eq!(df[0], Series::new(vec![String::new(), "λ".to_owned()]));
        // The physical values under Arrow nulls are unspecified, not necessarily zero.
        let decoded = parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(
            fs::File::open(path).unwrap(),
        )
        .unwrap()
        .build()
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
        let ints = decoded
            .column(1)
            .as_any()
            .downcast_ref::<Int32Array>()
            .unwrap();
        let flags = decoded
            .column(2)
            .as_any()
            .downcast_ref::<BooleanArray>()
            .unwrap();
        assert_eq!(df[1], Series::new(ints.values().to_vec()));
        assert_eq!(
            df[2],
            Series::new(flags.values().iter().collect::<Vec<_>>())
        );
        fs::write(path, "invalid").unwrap();
        assert!(DataFrame::read_parquet(path).is_err());
    });
}
