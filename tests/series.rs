#[macro_use]
extern crate peroxide;
use peroxide::fuga::*;

#[test]
fn series_map_test() {
    // Int
    let a: Vec<i32> = vec![1, 2, 3, 4, 5];
    let b: Vec<i32> = a.iter().map(|x| 2 * *x + 1).collect();
    let s_a = Series::new(a);
    let s_b = Series::new(b);
    assert_eq!(s_b, s_a.map(|t: i32| 2 * t + 1));

    // F64
    let a: Vec<f64> = vec![1.0, 2.0, 3.0, 4.0, 5.0];
    let b: Vec<f64> = a.iter().map(|x| 2f64 * *x + 1f64).collect();
    let s_a = Series::new(a);
    let s_b = Series::new(b);
    assert_eq!(s_b, s_a.map(|t: f64| 2f64 * t + 1f64));
}

#[test]
fn series_fold_test() {
    // Int
    let a: Vec<i32> = vec![1, 2, 3, 4, 5];
    let b = a.iter().fold(0, |x, y| x + *y);
    let s_a = Series::new(a);
    assert_eq!(b, s_a.fold(0i32, |x, y| x + y));

    // F64
    let a: Vec<f64> = c!(1, 2, 3, 4, 5);
    let b = a.iter().fold(0f64, |x, y| x + *y);
    let s_a = Series::new(a);
    assert_eq!(b, s_a.fold(0f64, |x, y| x + y));
}

#[test]
fn series_filter_test() {
    // Int
    let a: Vec<i32> = vec![1, 2, 3, 4, 5];
    let b: Vec<i32> = a.clone().into_iter().filter(|x| *x % 2 == 0).collect();
    let s_a = Series::new(a);
    let s_b = Series::new(b);
    assert_eq!(s_b, s_a.filter(|x: &i32| *x % 2 == 0));

    // F64
    let a: Vec<f64> = c!(1, 2, 3, 4, 5);
    let b: Vec<f64> = a
        .clone()
        .into_iter()
        .filter(|x| *x % 2f64 == 0f64)
        .collect();
    let s_a = Series::new(a);
    let s_b = Series::new(b);
    assert_eq!(s_b, s_a.filter(|x: &f64| *x % 2f64 == 0f64));
}

#[test]
fn series_zip_with_test() {
    // Int
    let a: Vec<i32> = vec![1, 2, 3, 4, 5];
    let b: Vec<i32> = vec![5, 4, 3, 2, 1];
    let c: Vec<i32> = a.iter().zip(b.iter()).map(|(x, y)| x + y).collect();
    let s_a = Series::new(a);
    let s_b = Series::new(b);
    let s_c = Series::new(c);
    assert_eq!(s_c, s_a.zip_with(|x: i32, y: i32| x + y, &s_b));
}

#[test]
fn string_selection_and_short_zip() {
    let s = Series::new(vec!["a".to_owned(), "bb".to_owned(), "c".to_owned()]);
    let first = Series::new(vec!["a".to_owned()]);
    assert_eq!(TypedVector::<String>::take(&s, 1), first);
    assert_eq!(TypedVector::<String>::take(&s, usize::MAX), s);
    assert!(TypedVector::<String>::skip(&s, usize::MAX).is_empty());
    assert_eq!(s.take_while(|x: &String| x.len() == 1), first);
    assert_eq!(
        s.skip_while(|x: &String| x.len() == 1),
        s.select_indices(&[1, 2])
    );
    assert_eq!(
        s.filter(|x: &String| x.len() == 1),
        s.select_indices(&[0, 2])
    );
    assert_eq!(
        s.zip_with(|x: String, y: String| x + &y, &first),
        Series::new(vec!["aa".to_owned()])
    );
    assert_eq!(s.fold(String::new(), |x, y| x + &y), "abbc");
}

#[test]
fn cast_paths_and_parse_failure() {
    let bytes = Series::new(vec![0u8, 1, 255]);
    assert_eq!(bytes.to_type(Char).to_type(U8), bytes);
    assert_eq!(
        bytes.to_type(Bool).to_type(U8),
        Series::new(vec![0u8, 1, 1])
    );
    assert_eq!(
        bytes.to_type(Str).to_type(F64),
        Series::new(vec![0., 1., 255.])
    );
    let mut invalid = Series::new(vec!["7".to_owned(), "bad".to_owned()]);
    let original = invalid.clone();
    invalid.as_type(Str);
    let error = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| invalid.as_type(I32)))
        .unwrap_err();
    assert!(error
        .downcast_ref::<String>()
        .unwrap()
        .contains("InvalidDigit"));
    assert_eq!(invalid, original);
    assert!(std::panic::catch_unwind(|| Series::new(vec!['x']).as_type(Char)).is_err());
}

#[test]
fn ragged_selection_preserves_bounds_and_headers() {
    let mut df = DataFrame::new(vec![
        Series::new(vec![1, 2, 3]),
        Series::new(vec!["a".to_owned()]),
    ]);
    df.set_header(vec!["n", "s"]);
    assert_eq!(df.shape(), (3, 2));
    assert_eq!(df.row(0), df.head(1));
    assert_eq!(df.slice(2, 0), df.select_rows(&[]));
    assert_eq!(df.slice(5, 1), df.tail(0));
    assert_eq!(df.tail(0).column_names(), vec!["n", "s"]);
    assert_eq!(df.filter_by("s", |_| true).unwrap(), df.head(1));
    assert!(df.mask(&Series::new(vec![true])).is_err());
    assert!(std::panic::catch_unwind(|| df.head(2)).is_err());
    assert!(std::panic::catch_unwind(|| df.tail(1)).is_err());
    assert!(std::panic::catch_unwind(|| df.row(1)).is_err());
    assert!(std::panic::catch_unwind(|| df.select(&["s", "s"])).is_err());
}
