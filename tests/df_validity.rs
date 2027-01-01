use peroxide::fuga::*;
use std::panic::catch_unwind;

#[test]
fn typed_and_dynamic_construction() {
    macro_rules! check {
        ($x:expr) => {{
            let x = $x;
            let s = Series::from_options(vec![None, Some(x.clone())]);
            assert_eq!(s.get(1), Some(Scalar::new(x.clone())));
            assert_eq!(
                s,
                Series::from_scalars(s.dtype, vec![None, s.get(1)]).unwrap()
            );
            assert_eq!(s.to_options(), vec![None, Some(x)]);
            assert_eq!(
                Series::from_scalars(s.dtype, vec![]).unwrap().dtype,
                s.dtype
            );
        }};
    }
    check!(1usize);
    check!(1u8);
    check!(1u16);
    check!(1u32);
    check!(1u64);
    check!(1isize);
    check!(1i8);
    check!(1i16);
    check!(1i32);
    check!(1i64);
    check!(1f32);
    check!(1f64);
    check!('π');
    check!(false);
    check!(String::new());
    let mut bad = Scalar::new(1);
    assert!(Series::from_scalars(U8, vec![Some(bad.clone())]).is_err());
    bad.dtype = U8;
    assert!(Series::from_scalars(U8, vec![Some(bad)]).is_err());
}

#[test]
fn bitmap_boundaries_and_raw_access() {
    let mut s = Series::new(vec![7; 64]);
    s.set_null(63);
    s.set_null(63);
    s.push(8);
    s.push(9);
    s.set_null(64);
    assert_eq!(s.null_count(), 2);
    assert_eq!(s.get(66), None);
    assert_eq!(s.get(63), None);
    assert_eq!(s.at(65), Scalar::new(9));
    assert!(catch_unwind(|| s.at(64)).is_err());
    assert!(catch_unwind(|| TypedVector::<i32>::as_slice(&s)).is_err());
    assert!(catch_unwind(|| TypedVector::<i32>::to_vec(&s)).is_err());
    assert!(catch_unwind(|| {
        TypedVector::<i32>::as_slice_mut(&mut s.clone());
    })
    .is_err());
    assert!(s.to_f64_vec().is_err());
    assert_eq!(
        s.select_indices(&[64, 65, 63, 64]),
        Series::from_options(vec![None, Some(9), None, None])
    );
    assert_eq!(s.select_indices(&[65]), Series::new(vec![9]));
    assert_eq!(
        TypedVector::<i32>::skip(&s, 62).to_options::<i32>(),
        [Some(7), None, None, Some(9)]
    );
    assert_eq!(TypedVector::<i32>::take(&s, 64).null_count(), 1);
}

#[test]
fn callbacks_and_casts_skip_hidden_payloads() {
    let mut s = Series::new(vec![2, i32::MAX, 4]);
    s.set_null(1);
    assert_eq!(
        s.map(|x: i32| x + 1).to_options::<i32>(),
        [Some(3), None, Some(5)]
    );
    assert_eq!(s.fold(0i32, |a, b| a + b), 6);
    assert_eq!(s.filter(|_: &i32| true), Series::new(vec![2, 4]));
    assert_eq!(s.take_while(|_: &i32| true), Series::new(vec![2]));
    assert_eq!(s.skip_while(|_: &i32| true), s.select_indices(&[1, 2]));
    let rhs = Series::from_options(vec![None, Some(1), Some(2)]);
    assert_eq!(s.add_vec(&rhs).to_options::<i32>(), [None, None, Some(6)]);
    assert_eq!(s.sub_vec(&rhs).to_options::<i32>(), [None, None, Some(2)]);
    assert_eq!(
        s.mul_scalar(Scalar::new(2)).to_options::<i32>(),
        [Some(4), None, Some(8)]
    );
    s.mut_map(|x: &mut i32| *x += 1);
    assert_eq!(s.to_type(Str).to_type(I32), s);
    let mut text = Series::new(vec!["bad".to_owned(), "7".to_owned()]);
    text.set_null(0);
    assert_eq!(text.to_type(U8).to_options::<u8>(), [None, Some(7)]);
    assert!(!format!("{} {:?}", text, text).contains("bad"));
}

#[test]
fn shape_validation_and_alignment() {
    let mut df = DataFrame::new(vec![
        Series::from_options(vec![None, Some(1)]),
        Series::new(vec![true; 66]),
    ]);
    assert!(df.validate().is_err());
    let padded = df.pad_nulls();
    padded.validate().unwrap();
    assert_eq!(padded[0].null_count(), 65);
    assert_eq!(padded.row(65)[0].get(0), None);
    assert_eq!(df.truncate_to_shortest(), padded.head(2));
    assert_eq!(padded.slice(1, 2)[0].to_options::<i32>(), [Some(1), None]);
    df = df.truncate_to_shortest();
    df.set_header(vec!["a", "a"]);
    assert!(df.validate().is_err());
    df.header_mut().pop();
    assert!(df.validate().is_err());
    df.header_mut().push("b".into());
    df[0].dtype = Str;
    assert!(df.validate().is_err());
    df[0].dtype = I32;
    df[0].values = Series::new(vec![1]).values;
    df[1] = Series::new(vec![true]);
    assert!(df.validate().is_err());
    let empty = DataFrame::new(vec![]);
    assert_eq!(empty.pad_nulls(), empty.truncate_to_shortest());
    assert_eq!(empty.mask(&Series::new(Vec::<bool>::new())).unwrap(), empty);
}

#[test]
fn null_statistics_masks_and_display() {
    let s = Series::from_options(vec![Some(2.), None, Some(4.)]);
    assert_eq!(s.sum().unwrap(), 6.);
    assert_eq!(s.mean().unwrap(), 3.);
    assert_eq!(s.var().unwrap(), 2.);
    assert_eq!(s.sd().unwrap(), 2f64.sqrt());
    assert_eq!(s.min().unwrap(), Scalar::new(2.));
    assert_eq!(s.max().unwrap(), Scalar::new(4.));
    let missing = Series::from_options(vec![None::<i32>; 3]);
    assert!(missing.mean().is_err() && missing.max().is_err());
    assert_eq!(missing.sum().unwrap(), 0.);
    let df = DataFrame::new(vec![s, missing]);
    assert_eq!(df.mean()[1].null_count(), 1);
    assert_eq!(df.describe()[1].at(0), Scalar::new(2.));
    assert_eq!(
        df.describe()[2].to_options::<f64>(),
        [Some(0.), None, None, None, None]
    );
    assert_eq!(
        df.filter_by("0", |_| true).unwrap(),
        df.select_rows(&[0, 2])
    );
    let mut mask = Series::new(vec![true; 3]);
    mask.set_null(0);
    assert_eq!(df.mask(&mask).unwrap(), df.tail(2));
    assert!(df.spread().contains("null"));
    let large = DataFrame::new(vec![Series::from_options(vec![None::<i32>; 101])]);
    assert_eq!(large.spread().matches("null").count(), 10);
    let nan = Series::from_options(vec![None, Some(f64::NAN)]);
    assert_eq!(nan.null_count(), 1);
    assert!(nan.mean().unwrap().is_nan());
}
