#![cfg(feature = "fits")]
use peroxide::fuga::*;
use std::{fs, path::PathBuf};

fn path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("peroxide-{}-{name}.fits", std::process::id()))
}
#[test]
fn mixed_table() {
    let p = path("mixed");
    macro_rules! extremes {
        ($t:ty) => {
            Series::from_options(vec![Some(<$t>::MIN), None, Some(<$t>::MAX)])
        };
    }
    let mut df = DataFrame::new(vec![
        extremes!(u8),
        extremes!(u16),
        extremes!(u32),
        extremes!(u64),
        extremes!(usize),
        extremes!(i8),
        extremes!(i16),
        extremes!(i32),
        extremes!(i64),
        extremes!(isize),
        extremes!(f32),
        extremes!(f64),
        Series::from_options(vec![None, Some(false), Some(true)]),
        Series::from_options(vec![Some(" abc".to_owned()), Some(String::new()), None]),
    ]);
    df.header_mut()[0] = "star's/flux".into();
    df.write_fits(&p).unwrap();
    assert_eq!(DataFrame::read_fits(&p).unwrap(), df);
    let special = DataFrame::new(vec![Series::from_options(vec![
        Some(f64::NAN),
        None,
        Some(f64::INFINITY),
        Some(f64::NEG_INFINITY),
    ])]);
    special.write_fits(&p).unwrap();
    let read = DataFrame::read_fits(&p).unwrap();
    let values = read[0].to_options::<f64>();
    assert!(values[0].unwrap().is_nan());
    assert_eq!(
        values[1..],
        [None, Some(f64::INFINITY), Some(f64::NEG_INFINITY)]
    );
    let empty = DataFrame::new(vec![Series::new(Vec::<String>::new())]);
    empty.write_fits(&p).unwrap();
    assert_eq!(DataFrame::read_fits(&p).unwrap(), empty);
    fs::remove_file(p).unwrap();
}
#[test]
fn image_layout() {
    let p = path("image");
    for (data, shape) in [
        (vec![1., 2., 3., 4., 5., 6.], Row),
        (vec![1., 4., 2., 5., 3., 6.], Col),
    ] {
        matrix(data, 2, 3, shape).write_fits(&p).unwrap();
        let m = Matrix::read_fits(&p).unwrap();
        assert_eq!((m.nrow(), m.ncol()), (2, 3));
        assert_eq!(m.into_vec(), vec![1., 2., 3., 4., 5., 6.]);
        assert!(DataFrame::read_fits(&p).is_err());
    }
    matrix(vec![f64::NAN, f64::INFINITY], 1, 2, Row)
        .write_fits(&p)
        .unwrap();
    let m = Matrix::read_fits(&p).unwrap();
    assert!(m[(0, 0)].is_nan());
    assert!(m[(0, 1)].is_infinite());
    let mut raw = fs::read(&p).unwrap();
    raw[250..270].copy_from_slice(b"18446744073709551615");
    fs::write(&p, raw).unwrap();
    assert!(Matrix::read_fits(&p).is_err());
    fs::remove_file(p).unwrap();
}
#[test]
fn table_chunks_preserve_values_and_reject_late_corruption() {
    const DATA: usize = 2 * 2880;
    const STRIDE: usize = 17;
    const ROWS: usize = 12_001;
    const TNULL_ROW: usize = 7_000;
    const UNDEFINED_ROW: usize = 8_000;
    let p = path("chunks");
    let df = DataFrame::new(vec![
        Series::from_options(
            (0..ROWS)
                .map(|i| (i % 64 != 63).then_some(if i == TNULL_ROW { -123i16 } else { i as i16 }))
                .collect(),
        ),
        Series::from_options(
            (0..ROWS)
                .map(|i| (i % 5 != 0 || i == UNDEFINED_ROW).then_some(true))
                .collect(),
        ),
        Series::from_options(
            (0..ROWS)
                .map(|i| (i % 7 != 0).then(|| if i % 2 == 0 { "ab" } else { "a" }.to_owned()))
                .collect(),
        ),
        Series::new(
            (0..ROWS)
                .map(|i| if i % 3 == 0 { -0.0 } else { i as f64 })
                .collect(),
        ),
    ]);
    df.write_fits(&p).unwrap();
    let mut raw = fs::read(&p).unwrap();
    let end = raw[2880..DATA]
        .chunks_exact(80)
        .position(|card| card.starts_with(b"END"))
        .unwrap()
        * 80
        + 2880;
    let card = format!("{:<8}= {:>20}", "TNULL1", -123);
    raw[end..end + 3].fill(b' ');
    raw[end..end + card.len()].copy_from_slice(card.as_bytes());
    raw[end + 80..end + 83].copy_from_slice(b"END");
    raw[DATA + UNDEFINED_ROW * STRIDE + 2] = 0;
    // Masked logical and string slots must not be interpreted.
    raw[DATA + 5 * STRIDE + 2] = b'?';
    raw[DATA + 7 * STRIDE + 3] = 0xff;
    fs::write(&p, &raw).unwrap();
    let mut expected = df;
    expected[0].set_null(TNULL_ROW);
    expected[1].set_null(UNDEFINED_ROW);
    let read = DataFrame::read_fits(&p).unwrap();
    read.validate().unwrap();
    assert_eq!(read, expected);
    let values: &[f64] = read[3].as_slice();
    assert_eq!(values[3 * 3855].to_bits(), (-0.0f64).to_bits());

    let last = DATA + (ROWS - 1) * STRIDE;
    for (offset, bad, message) in [
        (last + 13, 2, "Invalid FITS validity byte"),
        (last - 2 * STRIDE + 2, b'?', "Invalid FITS logical"),
        (last + 3, 0x7f, "Invalid FITS ASCII string"),
        (DATA + ROWS * STRIDE, 1, "Invalid FITS data padding"),
    ] {
        let saved = std::mem::replace(&mut raw[offset], bad);
        fs::write(&p, &raw).unwrap();
        assert_eq!(DataFrame::read_fits(&p).unwrap_err().to_string(), message);
        raw[offset] = saved;
    }
    fs::write(&p, &raw[..raw.len() - 1]).unwrap();
    assert!(DataFrame::read_fits(&p).is_err());
    raw.push(0);
    fs::write(&p, &raw).unwrap();
    assert!(DataFrame::read_fits(&p).is_err());
    fs::remove_file(p).unwrap();
}

#[test]
fn table_with_rows_wider_than_the_read_buffer() {
    let p = path("wide");
    let df = DataFrame::new(vec![
        Series::from_options(vec![Some("a".repeat(98_304)), None, Some("b".to_owned())]),
        Series::new(vec![u64::MAX, 1u64 << 63, 0]),
    ]);
    df.write_fits(&p).unwrap();
    let read = DataFrame::read_fits(&p).unwrap();
    read.validate().unwrap();
    assert_eq!(read, df);
    fs::remove_file(p).unwrap();
}

#[test]
fn malformed_and_unsupported() {
    let p = path("errors");
    for df in [
        DataFrame::new(vec![Series::new(vec!['x'])]),
        DataFrame::new(vec![Series::new(vec![1]), Series::new(vec![1, 2])]),
        DataFrame::new(vec![Series::new(vec!["a ".to_string()])]),
        DataFrame::new(vec![Series::new(vec!["π".to_string()])]),
    ] {
        assert!(df.write_fits(&p).is_err());
    }
    DataFrame::new(vec![Series::from_options(vec![Some(1i32), None])])
        .write_fits(&p)
        .unwrap();
    let raw = fs::read(&p).unwrap();
    for (offset, replacement) in [
        (2880 + 4 * 80 + 10, &b"18446744073709551615"[..]),
        (5764, b"\x02"),
        (2880 + 3 * 80 + 29, b"1"),
        (2880 + 9 * 80 + 12, b"P"),
    ] {
        let mut bad = raw.clone();
        bad[offset..offset + replacement.len()].copy_from_slice(replacement);
        fs::write(&p, bad).unwrap();
        assert!(DataFrame::read_fits(&p).is_err());
    }
    for size in [0, 80, 2880, 5761, raw.len() - 1] {
        fs::write(&p, &raw[..size]).unwrap();
        assert!(DataFrame::read_fits(&p).is_err());
        assert!(Matrix::read_fits(&p).is_err());
    }
    fs::remove_file(p).unwrap();
}
