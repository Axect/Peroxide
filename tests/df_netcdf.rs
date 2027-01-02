#![cfg(any(feature = "nc-native", feature = "nc"))]
use peroxide::prelude::*;
use std::fs;

fn with_file(name: &str, run: impl FnOnce(&str)) {
    let path = std::env::temp_dir().join(format!("peroxide-{}-{name}.nc", std::process::id()));
    run(path.to_str().unwrap());
    fs::remove_file(path).unwrap();
}

// ncgen -k 5 and ncgen -k netCDF-4 + h5repack -u <512-byte file> -b 512.
// Both fixtures contain the same one-dimensional variable: int x(n) = 1, 2.
const CDF5: &[u8] = include_bytes!("fixtures/netcdf/cdf5.nc");
const USER_BLOCK: &[u8] = include_bytes!("fixtures/netcdf/userblock.nc");

#[test]
fn cdf5_and_hdf5_user_block_require_nc() {
    with_file("dispatch", |path| {
        let mut hdf_prefix = USER_BLOCK.to_vec();
        // An incomplete HDF5 match at offset zero does not mask a real
        // signature at a legal user-block boundary.
        hdf_prefix[..8].copy_from_slice(b"\x89HDFjunk");
        for input in [CDF5, USER_BLOCK, &hdf_prefix] {
            fs::write(path, input).unwrap();
            let read = DataFrame::read_nc(path);
            if cfg!(feature = "nc") {
                let frame = read.unwrap();
                assert_eq!(frame.header().as_slice(), ["x"]);
                assert_eq!(frame["x"], Series::new(vec![1i32, 2]));
                assert_eq!(
                    DataFrame::read_nc_by_header(path, vec!["x"]).unwrap(),
                    frame
                );
            } else {
                assert!(read.is_err(), "native-only NetCDF accepted a C-only file");
            }
        }
    });
}

#[test]
fn rejects_unrecognized_and_truncated_netcdf_signatures() {
    with_file("invalid-dispatch", |path| {
        let mut unaligned = vec![0; 521];
        unaligned[513..].copy_from_slice(b"\x89HDF\r\n\x1a\n");
        let mut hdf4_prefix = USER_BLOCK.to_vec();
        hdf4_prefix[..4].copy_from_slice(b"\x0e\x03\x13\x01");
        for input in [
            &b"not a NetCDF file"[..],
            &b"\x89HDFjunk"[..],
            &unaligned,
            &hdf4_prefix,
            &USER_BLOCK[..519],
        ] {
            fs::write(path, input).unwrap();
            let err = DataFrame::read_nc(path).unwrap_err();
            assert!(
                err.to_string().contains("unsupported NetCDF signature"),
                "{}",
                err
            );
        }

        for input in [
            &CDF5[..12],
            &CDF5[..47],
            &USER_BLOCK[..521],
            &b"\x89HDF\r\n"[..],
        ] {
            fs::write(path, input).unwrap();
            assert!(
                DataFrame::read_nc(path).is_err(),
                "accepted a truncated {}-byte file",
                input.len()
            );
        }
    });
}

#[test]
fn null_export_preserves_existing_file() {
    with_file("nullable", |path| {
        fs::write(path, b"keep").unwrap();
        let df = DataFrame::new(vec![Series::from_options(vec![Some(1i32), None])]);
        assert!(df.write_nc(path).is_err());
        #[cfg(feature = "nc-native")]
        assert!(df.write_nc_classic(path).is_err());
        assert_eq!(fs::read(path).unwrap(), b"keep");
    });
}

// NetCDF-C ncgen output: t = UNLIMITED, byte b(t), short s(t), :title="abc".
// Fill bytes between values are deliberately nonzero.
fn records() -> Vec<u8> {
    [
        0x43444602_u32,
        2,
        10,
        1,
        1,
        0x74000000,
        0,
        12,
        1,
        5,
        0x7469746c,
        0x65000000,
        2,
        3,
        0x61626300,
        11,
        2,
        1,
        0x62000000,
        1,
        0,
        0,
        0,
        1,
        4,
        0,
        148,
        1,
        0x73000000,
        1,
        0,
        0,
        0,
        3,
        4,
        0,
        152,
        0x02818181,
        0xfffc8001,
        0xfd818181,
        0x01018001,
    ]
    .iter()
    .flat_map(|x| x.to_be_bytes())
    .collect()
}

#[test]
fn external_records_and_projection() {
    with_file("records", |path| {
        fs::write(path, records()).unwrap();
        let df = DataFrame::read_nc_by_header(path, vec!["s", "b"]).unwrap();
        assert_eq!(df.header().as_slice(), ["s", "b"]);
        assert_eq!(df[0], Series::new(vec![-4i16, 257]));
        assert_eq!(df[1], Series::new(vec![2i8, -3]));
        assert!(DataFrame::read_nc_by_header(path, vec!["s", "s"]).is_err());
        assert!(DataFrame::read_nc_by_header(path, vec!["missing"]).is_err());
        let mut single: Vec<u8> = [
            0x43444601_u32,
            2,
            10,
            1,
            1,
            0x74000000,
            0,
            0,
            0,
            11,
            1,
            1,
            0x62000000,
            1,
            0,
            0,
            0,
            1,
            4,
            80,
        ]
        .iter()
        .flat_map(|x| x.to_be_bytes())
        .collect();
        single.extend([2, 253]);
        fs::write(path, single).unwrap();
        assert_eq!(DataFrame::read_nc(path).unwrap()[0], df[1]);
    });
}

#[cfg(feature = "nc-native")]
#[test]
fn malformed_classic_headers() {
    with_file("invalid", |path| {
        let valid = records();
        for cut in [0, 3, 4, 16, 64, 144, 163] {
            fs::write(path, &valid[..cut]).unwrap();
            assert!(DataFrame::read_nc(path).is_err(), "cut {}", cut);
        }
        // Signature, count, tag, name, attribute size, rank, dimid, type,
        // vsize, high offset, header overlap, record overlap, record gap.
        for (off, value) in [
            (0, 0x43444603u32),
            (4, u32::MAX),
            (8, 11),
            (12, u32::MAX),
            (16, 300),
            (52, u32::MAX),
            (76, 2),
            (80, 1),
            (92, 9),
            (96, 8),
            (100, u32::MAX),
            (104, 4),
            (144, 148),
            (144, 156),
        ] {
            let mut bad = valid.clone();
            bad[off..off + 4].copy_from_slice(&value.to_be_bytes());
            fs::write(path, bad).unwrap();
            assert!(DataFrame::read_nc(path).is_err(), "offset {}", off);
        }
    });
}

#[cfg(feature = "nc-native")]
#[test]
fn native_classic_types_and_offsets() {
    with_file("classic", |path| {
        let df = DataFrame::new(vec![
            Series::new(vec![i8::MIN, 127]),
            Series::new(Vec::<i32>::new()),
            Series::new(vec![i16::MIN]),
            Series::new(vec![i32::MAX]),
            Series::new(vec![-0.0f32, 1.25, 2.5]),
            Series::new(vec![f64::INFINITY]),
            Series::new(vec!['\0', 'ÿ']),
            Series::new(Vec::<i8>::new()),
        ]);
        df.write_nc_classic(path).unwrap();
        assert_eq!(&fs::read(path).unwrap()[..4], b"CDF\x01");
        assert_eq!(DataFrame::read_nc(path).unwrap(), df);
        df.write_nc_classic_64(path).unwrap();
        assert_eq!(&fs::read(path).unwrap()[..4], b"CDF\x02");
        assert_eq!(DataFrame::read_nc(path).unwrap(), df);
        for bad in [
            Series::new(vec![5u8]),
            Series::new(vec!['λ']),
            Series::new(vec![i64::MAX]),
        ] {
            assert!(DataFrame::new(vec![bad]).write_nc_classic(path).is_err());
        }
        assert_eq!(DataFrame::read_nc(path).unwrap(), df);
        #[cfg(not(feature = "nc"))]
        {
            df.write_nc(path).unwrap();
            assert_eq!(&fs::read(path).unwrap()[..4], b"CDF\x01");
        }
    });
}

#[cfg(feature = "nc")]
#[test]
fn netcdf4_projection_skips_multidimensional_fixture() {
    let path = "test_data/rand_mat/randmat_5.nc";
    assert!(DataFrame::read_nc_by_header(path, vec!["var"]).is_err());
    let df = DataFrame::read_nc_by_header(path, vec!["det", "m"]).unwrap();
    assert_eq!(df[0].len(), 1);
    assert_eq!(df[1].len(), 25);
}

#[cfg(feature = "nc")]
#[test]
fn netcdf4_exact_widths_and_strings() {
    with_file("widths", |path| {
        let df = DataFrame::new(vec![
            Series::new(vec![u8::MAX]),
            Series::new(vec![u16::MAX]),
            Series::new(vec![u32::MAX]),
            Series::new(vec![u64::MAX]),
            Series::new(vec![i64::MIN]),
            Series::new(vec![i32::MIN]),
            Series::new(vec![i16::MIN]),
            Series::new(vec![i8::MIN]),
            Series::new(vec![1.0f32]),
            Series::new(vec![1.0f64]),
            Series::new(vec![String::new(), "λ".to_owned()]),
            Series::new(Vec::<u8>::new()),
        ]);
        df.write_nc(path).unwrap();
        assert_eq!(&fs::read(path).unwrap()[..8], b"\x89HDF\r\n\x1a\n");
        assert_eq!(DataFrame::read_nc(path).unwrap(), df);
        for bad in [Series::new(vec!['λ']), Series::new(vec!["a\0b".to_owned()])] {
            assert!(DataFrame::new(vec![bad]).write_nc(path).is_err());
        }
        assert_eq!(DataFrame::read_nc(path).unwrap(), df);
    });
}
