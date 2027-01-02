#![cfg(feature = "hdf5")]

use peroxide::fuga::*;

fn fixture(name: &str, run: impl FnOnce(&str)) {
    let path = std::env::temp_dir().join(format!("peroxide-{name}-{}.h5", std::process::id()));
    run(path.to_str().unwrap());
    std::fs::remove_file(path).unwrap();
}

#[test]
fn frame_schema_and_validity() {
    fixture("schema", |path| {
        let mut frame = DataFrame::new(vec![
            Series::from_options(vec![Some("a\0한".to_owned()), None, Some(String::new())]),
            Series::from_options(vec![None, Some(true), Some(false)]),
            Series::new(vec!['\0', '한', char::MAX]),
            Series::new(vec![usize::MAX, 0, 1]),
            Series::new(vec![isize::MIN, 0, 1]),
            Series::new(vec![u8::MAX, 0, 1]),
            Series::new(vec![u16::MAX, 0, 1]),
            Series::new(vec![u32::MAX, 0, 1]),
            Series::new(vec![u64::MAX, 0, 1]),
            Series::new(vec![i8::MIN, 0, 1]),
            Series::new(vec![i16::MIN, 0, 1]),
            Series::new(vec![i32::MIN, 0, 1]),
            Series::new(vec![i64::MIN, 0, 1]),
            Series::new(vec![f32::MIN, 0., 1.]),
            Series::from_options(vec![Some(f64::NAN), None, Some(f64::NEG_INFINITY)]),
        ]);
        frame.header_mut()[0] = "z/한\0".to_owned();
        frame.header_mut()[1] = "a".to_owned();
        frame.write_hdf5(path).unwrap();
        let copy = DataFrame::read_hdf5(path).unwrap();
        assert_eq!(copy.header(), frame.header());
        for i in 0..14 {
            assert_eq!(copy[i], frame[i]);
        }
        let values = copy[14].to_options::<f64>();
        assert!(values[0].unwrap().is_nan());
        assert_eq!(values[1], None);
        assert_eq!(values[2], Some(f64::NEG_INFINITY));
    });
}

#[test]
fn empty_frames_and_invalid_inputs() {
    fixture("empty", |path| {
        for frame in [
            DataFrame::new(vec![]),
            DataFrame::new(vec![Series::new(Vec::<String>::new())]),
        ] {
            frame.write_hdf5(path).unwrap();
            let copy = DataFrame::read_hdf5(path).unwrap();
            assert_eq!(copy.header(), frame.header());
            if !frame.header().is_empty() {
                assert_eq!(copy[0], frame[0]);
            }
        }
        let ragged = DataFrame::new(vec![Series::new(vec![1]), Series::new(vec![2, 3])]);
        assert!(ragged.write_hdf5(path).is_err());
        assert!(DataFrame::read_hdf5(path).is_ok());
        assert!(Matrix::read_hdf5(path).is_err());
        std::fs::write(path, b"not an HDF5 file").unwrap();
        assert!(Matrix::read_hdf5(path).is_err());
        assert!(DataFrame::read_hdf5(path).is_err());
    });
}

#[cfg(feature = "nc")]
#[test]
fn concurrent_netcdf_and_hdf5_roundtrips() {
    fixture("shared", |path| {
        let nc = format!("{path}.nc");
        let df = DataFrame::new(vec![Series::new(vec![0.5, 1.5, 2.5])]);
        std::thread::scope(|scope| {
            scope.spawn(|| {
                for _ in 0..4 {
                    df.write_nc(&nc).unwrap();
                    assert_eq!(DataFrame::read_nc(&nc).unwrap(), df);
                }
            });
            for _ in 0..4 {
                df.write_hdf5(path).unwrap();
                assert_eq!(DataFrame::read_hdf5(path).unwrap(), df);
            }
        });
        std::fs::remove_file(nc).unwrap();
    });
}

#[test]
fn matrix_layouts_and_zero_extent() {
    fixture("matrix", |path| {
        for m in [
            matrix(vec![1, 2, 3, 4, 5, 6], 2, 3, Row),
            matrix(vec![1, 4, 2, 5, 3, 6], 2, 3, Col),
        ] {
            m.write_hdf5(path).unwrap();
            let copy = Matrix::read_hdf5(path).unwrap();
            assert_eq!(copy.layout(), Row);
            assert_eq!(copy.shape(), (2, 3));
            assert_eq!(copy.as_slice(), &[1., 2., 3., 4., 5., 6.]);
            assert!(DataFrame::read_hdf5(path).is_err());
        }
        matrix(Vec::<f64>::new(), 3, 0, Col)
            .write_hdf5(path)
            .unwrap();
        assert_eq!(Matrix::read_hdf5(path).unwrap().shape(), (3, 0));
    });
}
