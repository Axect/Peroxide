#![cfg(feature = "npy")]
use peroxide::fuga::*;
use std::{fs, path::PathBuf};

struct Scratch(PathBuf);
impl Scratch {
    fn new(name: &str) -> Self {
        let p = std::env::temp_dir().join(format!("peroxide-npy-{}-{name}", std::process::id()));
        fs::create_dir(&p).unwrap();
        Self(p)
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn series_roundtrip() -> anyhow::Result<()> {
    let dir = Scratch::new("series");
    let p = dir.0.join("a.npy");
    for s in [
        Series::new(vec![true, false]),
        Series::new(vec![0u8, 255]),
        Series::new(vec![u16::MAX]),
        Series::new(vec![u32::MAX]),
        Series::new(vec![u64::MAX]),
        Series::new(vec![i8::MIN]),
        Series::new(vec![i16::MIN]),
        Series::new(vec![i32::MIN]),
        Series::new(vec![i64::MIN]),
        Series::new(vec![f32::MIN]),
        Series::new(vec![f64::MAX]),
        Series::new(vec!["".to_owned(), "a\0λ𐀀".to_owned()]),
        Series::new(Vec::<i32>::new()),
    ] {
        s.write_npy(&p)?;
        assert_eq!(Series::read_npy(&p)?, s);
        assert!(Matrix::read_npy(&p).is_err());
    }
    fs::write(&p, b"keep")?;
    let invalid = Series::new(vec!["a\0".to_owned()]);
    assert!(invalid.write_npy(&p).is_err());
    #[cfg(feature = "npz")]
    assert!(DataFrame::new(vec![invalid]).write_npz(&p).is_err());
    assert_eq!(fs::read(&p)?, b"keep");
    Ok(())
}

fn fixture(version: u8, desc: &str, shape: &str, payload: &[u8]) -> Vec<u8> {
    let mut b = b"\x93NUMPY".to_vec();
    b.extend([version, 0]);
    let h = format!("{{'shape': {shape}, 'descr': '{desc}', 'fortran_order': True, }}\n");
    if version == 1 {
        b.extend((h.len() as u16).to_le_bytes());
    } else {
        b.extend((h.len() as u32).to_le_bytes());
    }
    b.extend(h.as_bytes());
    b.extend(payload);
    b
}
#[test]
fn versions_and_invalid_input() -> anyhow::Result<()> {
    let dir = Scratch::new("invalid");
    let p = dir.0.join("a.npy");
    for version in 1..=3 {
        fs::write(&p, fixture(version, ">i2", "(1,)", &[255, 254]))?;
        assert_eq!(Series::read_npy(&p)?, Series::new(vec![-2i16]));
    }
    for bad in [
        b"\x93NUMPY\x02\0\xff\xff\xff\xff".to_vec(),
        fixture(4, "|u1", "(1,)", &[0]),
        fixture(1, "|O", "(1,)", &[0]),
        fixture(1, "<f8", "(18446744073709551615,2)", &[]),
        fixture(1, "<f8", "(4294967296,4294967296)", &[]),
        fixture(2, "<i4", "(1,)", &[0]),
        fixture(3, "|u1", "(1,)", &[0, 1]),
        fixture(1, "|b1", "(1,)", &[2]),
        fixture(1, "<U1", "(1,)", &[0, 216, 0, 0]),
        fixture(1, "|S1", "(1,)", &[255]),
        fixture(1, "|u1", "(1,2,3)", &[]),
        fixture(1, "|u1", "(1,), 'shape': (0,)", &[]),
    ] {
        fs::write(&p, bad)?;
        assert!(Series::read_npy(&p).is_err());
        assert!(Matrix::read_npy(&p).is_err());
    }
    Ok(())
}
#[test]
fn matrix_layouts() -> anyhow::Result<()> {
    let dir = Scratch::new("layout");
    let p = dir.0.join("a.npy");
    for layout in [Row, Col] {
        let m = matrix(vec![1., 2., 3., 4., 5., 6.], 2, 3, layout);
        m.write_npy(&p)?;
        let got = Matrix::read_npy(&p)?;
        assert_eq!(got.layout(), layout);
        assert_eq!(got, m);
        assert!(Series::read_npy(&p).is_err());
        #[cfg(feature = "complex")]
        {
            let z = cmatrix(
                vec![
                    num_complex::Complex64::new(1., -2.),
                    num_complex::Complex64::new(3., 4.),
                ],
                1,
                2,
                layout,
            );
            z.write_npy(&p)?;
            let got = ComplexMatrix::read_npy(&p)?;
            assert_eq!(got.layout(), layout);
            assert_eq!(got, z);
        }
    }
    Ok(())
}
#[cfg(feature = "npz")]
#[test]
fn archive_nulls_are_not_nan_or_empty_strings() -> anyhow::Result<()> {
    let dir = Scratch::new("nullable");
    let path = dir.0.join("null.npz");
    let mut df = DataFrame::new(vec![]);
    df.push(
        "x",
        Series::from_options(vec![Some(f64::NAN), None, Some(0.)]),
    );
    df.push("ch", Series::from_options(vec![None, Some('λ')]));
    df.push(
        "label",
        Series::from_options(vec![Some(String::new()), None]),
    );
    let mut ids = Series::new((0..19usize).collect());
    for i in [0, 7, 8, 18] {
        ids.set_null(i);
    }
    df.push("ids", ids);
    df.write_npz(&path)?;
    assert!(df[0].write_npy(&path).is_err());
    let read = DataFrame::read_npz(path)?;
    assert_eq!(read[0].null_count(), 1);
    assert!(read[0].is_null(1));
    let v: f64 = read[0].at(0).unwrap();
    assert!(v.is_nan());
    assert_eq!(read[1], df[1]);
    assert_eq!(read[2], df[2]);
    for i in 0..19 {
        assert_eq!(read[3].get(i), df[3].get(i));
    }
    Ok(())
}

#[cfg(feature = "npz")]
#[test]
fn archive_names_types_and_ragged_lengths() -> anyhow::Result<()> {
    let dir = Scratch::new("archive");
    let p = dir.0.join("a.npz");
    let mut df = DataFrame::new(vec![]);
    df.push("../bad", Series::new(vec![usize::MAX, 0]));
    df.push("__peroxide_0", Series::new(vec!['한']));
    df.push("__peroxide_frame_v1__", Series::new(vec![isize::MIN]));
    df.push("한.npy", Series::new(Vec::<bool>::new()));
    df.push("온도", Series::new(vec![-2i16, 5]));
    df.push("", Series::new(vec![1.0, 2.0, 3.0]));
    df.write_npz(&p)?;
    assert_eq!(DataFrame::read_npz(&p)?, df);
    df.ics[1] = df.ics[0].clone();
    assert!(df.write_npz(&p).is_err());
    use std::io::Write;
    for names in [["x.npy", "__peroxide_frame_v1__"], ["x.npy", "bad.txt"]] {
        let mut z = zip::ZipWriter::new(fs::File::create(&p)?);
        for name in names {
            z.start_file(name, zip::write::SimpleFileOptions::default())?;
            z.write_all(&fixture(1, "|u1", "(1,)", &[1]))?;
        }
        z.finish()?;
        assert!(DataFrame::read_npz(&p).is_err());
    }
    Ok(())
}

#[cfg(feature = "npz")]
#[test]
fn archive_long_label_boundaries() -> anyhow::Result<()> {
    let dir = Scratch::new("long_labels");
    let path = dir.0.join("long.npz");
    let cases = [
        ("a".repeat(65485), false),
        ("a".repeat(65486), true),
        ("a".repeat(65502), true),
        ("a".repeat(65531), true),
        ("a".repeat(65532), true),
        (format!("{}x", "λ".repeat(32742)), false),
        ("λ".repeat(32743), true),
    ];
    let mut df = DataFrame::new(vec![]);
    for (i, (label, _)) in cases.iter().enumerate() {
        df.push(label, Series::new(vec![i as u8]));
    }
    df.write_npz(&path)?;
    let mut zip = zip::ZipArchive::new(fs::File::open(&path)?)?;
    for (i, (label, indexed)) in cases.iter().enumerate() {
        let expected = if *indexed {
            format!("__peroxide_{i}.npy")
        } else {
            format!("{label}.npy")
        };
        anyhow::ensure!(
            zip.by_index(i)?.name_raw() == expected.as_bytes(),
            "unexpected NPZ key for label {i} ({} bytes)",
            label.len()
        );
    }
    anyhow::ensure!(
        DataFrame::read_npz(&path)? == df,
        "long labels did not round-trip"
    );
    Ok(())
}

#[cfg(feature = "npz")]
#[test]
fn archive_reads_legacy_long_direct_key() -> anyhow::Result<()> {
    // Written by Peroxide 0.46.0 with a 65,531-byte UTF-8 label.
    let dir = Scratch::new("legacy_direct");
    let path = dir.0.join("legacy.npz");
    fs::write(
        &path,
        include_bytes!("fixtures/numpy/legacy-long-label.npz"),
    )?;
    let label = format!("{}x", "λ".repeat(32765));
    let frame = DataFrame::read_npz(&path)?;
    assert!(frame.column_names() == [label]);
    assert_eq!(
        frame[0],
        Series::from_options(vec![Some(-7i16), None, Some(11)])
    );
    Ok(())
}

#[cfg(feature = "npz")]
#[test]
fn archive_reads_stored_direct_member() -> anyhow::Result<()> {
    use std::io::Write;
    let dir = Scratch::new("stored");
    let path = dir.0.join("stored.npz");
    let mut zip = zip::ZipWriter::new(fs::File::create(&path)?);
    let options =
        zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored);
    zip.start_file("온도.npy", options)?;
    zip.write_all(&fixture(1, "|u1", "(2,)", &[1, 2]))?;
    zip.finish()?;
    let frame = DataFrame::read_npz(&path)?;
    assert_eq!(frame.column_names(), ["온도"]);
    assert_eq!(frame[0], Series::new(vec![1u8, 2]));
    Ok(())
}

#[cfg(feature = "npz")]
#[test]
fn archive_rejects_duplicate_members() -> anyhow::Result<()> {
    // Python zipfile can write repeated array or metadata names.
    let dir = Scratch::new("duplicate");
    let path = dir.0.join("duplicate.npz");
    for duplicate in [
        include_bytes!("fixtures/numpy/duplicate.npz").as_slice(),
        include_bytes!("fixtures/numpy/duplicate-metadata.npz").as_slice(),
    ] {
        fs::write(&path, duplicate)?;
        assert_eq!(
            DataFrame::read_npz(&path).unwrap_err().to_string(),
            "duplicate NPZ member"
        );
    }
    Ok(())
}

#[cfg(all(feature = "npz", feature = "complex"))]
#[test]
#[ignore = "requires Python 3 and NumPy"]
fn python_numpy() -> anyhow::Result<()> {
    let dir = Scratch::new("python");
    let run = |code: &str| {
        assert!(std::process::Command::new("python3")
            .current_dir(&dir.0)
            .args(["-c", code])
            .status()
            .unwrap()
            .success())
    };
    run(r#"import numpy as np
for v in (1,2,3):
    with open(f'{v}.npy','wb') as f: np.lib.format.write_array(f,np.array(['λ𐀀','a'],dtype='>U2'),version=(v,0))
np.save('m.npy',np.asfortranarray(np.arange(6,dtype='>f8').reshape(2,3)))
np.save('z.npy',np.array([[1+2j,3-4j]],dtype='>c16'))
for f in (np.savez,np.savez_compressed):
    f(f.__name__,z=np.array([5,-2],dtype='>i8'),a=np.array([True]),s=np.array([b'abc']),온도=np.array([7],dtype='i2'))"#);
    let p = |name: &str| dir.0.join(name);
    for v in 1..=3 {
        let s = Series::read_npy(p(&format!("{v}.npy")))?;
        assert_eq!(s, Series::new(vec!["λ𐀀".to_owned(), "a".to_owned()]));
        s.write_npy(p("s.npy"))?;
    }
    let m = Matrix::read_npy(p("m.npy"))?;
    assert_eq!(m.layout(), Col);
    assert_eq!(m[(1, 2)], 5.);
    m.write_npy(p("mr.npy"))?;
    let z = ComplexMatrix::read_npy(p("z.npy"))?;
    assert_eq!(z[(0, 1)].im, -4.);
    z.write_npy(p("zr.npy"))?;
    for name in ["savez.npz", "savez_compressed.npz"] {
        let df = DataFrame::read_npz(p(name))?;
        assert_eq!(df.column_names(), ["z", "a", "s", "온도"]);
        assert_eq!(df["z"], Series::new(vec![5i64, -2]));
        assert_eq!(df["온도"], Series::new(vec![7i16]));
        df.write_npz(p(&format!("r_{name}")))?;
    }
    run(r#"import numpy as np
assert np.load('s.npy').tolist()==['λ𐀀','a']
for name in 'mz': np.testing.assert_array_equal(np.load(name+'.npy'), np.load(name+'r.npy'))
assert np.load('mr.npy').flags.f_contiguous
for name in ('r_savez.npz', 'r_savez_compressed.npz'):
    with np.load(name,allow_pickle=False) as d:
        assert d['z'].tolist()==[5,-2] and d['a'].tolist()==[True] and d['s'].tolist()==['abc']
        assert d['온도'].dtype == np.dtype('<i2') and d['온도'].tolist() == [7]"#);
    Ok(())
}
