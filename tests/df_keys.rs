use peroxide::structure::dataframe::{DType, DataFrame, RankMethod, Series, TypedVector};

#[test]
fn column_edits_are_checked_and_atomic() -> anyhow::Result<()> {
    let x = Series::from_options(vec![None, Some(2)]);
    let y = Series::new(vec![true, false]);
    let mut df = DataFrame::new(vec![]).with_column("x", x.clone())?;
    df.insert(0, "y", y.clone())?;
    let before = df.clone();
    assert!(df.insert(3, "a", x.clone()).is_err());
    assert!(df.insert(1, "x", x.clone()).is_err());
    assert!(df.replace("x", Series::new(vec![1])).is_err());
    assert!(df.pop("z").is_err());
    assert!(df.rename_many(&[("x", "y")]).is_err());
    assert!(df.rename_many(&[("x", "a"), ("x", "b")]).is_err());
    assert!(df.rename_many(&[("x", "a"), ("z", "b")]).is_err());
    assert!(df.reorder(&["x"]).is_err());
    assert!(df.reorder(&["x", "x"]).is_err());
    assert!(df.select_except(&["y", "y"]).is_err());
    assert!(df.select_except(&["a"]).is_err());
    let mut bad = x.clone();
    bad.dtype = DType::F64;
    assert!(df.insert(1, "z", bad).is_err());
    assert_eq!(df, before);
    df.rename_many(&[("x", "y"), ("y", "x")])?;
    assert_eq!(df.reorder(&["y", "x"])?[0], x);
    assert_eq!(df.select_except(&["x"])?[0], x);
    assert_eq!(df.replace("y", y.clone())?, x);
    assert_eq!(df.pop("y")?, y);
    assert_eq!(df.pop("x")?, y);
    assert_eq!(df.shape(), (0, 0));
    Ok(())
}

#[test]
fn lexicographic_order_preserves_ties_and_rows() -> anyhow::Result<()> {
    let df = DataFrame::new(vec![
        Series::new(vec![
            "a".to_string(),
            "b".into(),
            "a".into(),
            "a".into(),
            "a".into(),
        ]),
        Series::from_options(vec![None, Some(3), Some(2), Some(4), Some(4)]),
        Series::new((0..5).collect::<Vec<i32>>()),
    ]);
    assert_eq!(df.argsort("0", true)?, vec![1, 0, 2, 3, 4]);
    assert_eq!(df.sort_by("1", false)?[2], Series::new(vec![2, 1, 3, 4, 0]));
    let sorted = df.sort_by_many(&[("0", false), ("1", true)])?;
    assert_eq!(sorted[2], Series::new(vec![3, 4, 2, 0, 1]));
    assert!(sorted[1].is_null(3));
    assert_eq!(df.distinct(&["0", "1"])?[2], Series::new(vec![0, 1, 2, 3]));
    assert!(df.argsort_many(&[]).is_err());
    assert!(df.argsort_many(&[("0", false), ("0", true)]).is_err());
    assert!(df.distinct(&["missing"]).is_err());
    let ragged = DataFrame::new(vec![Series::new(vec![1]), Series::new(vec![1, 2])]);
    assert!(ragged.sort_by("0", false).is_err());
    assert!(ragged.distinct(&[]).is_err());
    Ok(())
}

#[test]
fn float_equality_matches_order_hashing_and_counts() -> anyhow::Result<()> {
    let nan = f64::from_bits(0xfff8000000000032);
    let s = Series::from_options(vec![
        Some(nan),
        None,
        Some(-0.),
        Some(f64::INFINITY),
        Some(0.),
        Some(f64::NAN),
        None,
        Some(-1.),
    ]);
    assert_eq!(s.argsort(false), vec![7, 2, 4, 3, 0, 5, 1, 6]);
    assert_eq!(s.argsort(true), vec![0, 5, 3, 2, 4, 7, 1, 6]);
    assert_eq!(s.nunique(), 5);
    assert_eq!(
        s.duplicated(),
        Series::new(vec![false, false, false, false, true, true, true, false])
    );
    let counts = s.value_counts();
    assert_eq!(counts["count"], Series::new(vec![2usize, 2, 2, 1, 1]));
    let df = DataFrame::new(vec![s.clone()]);
    for result in [&s.unique(), &counts["value"], &df.distinct(&[])?[0]] {
        let v = result.to_options::<f64>();
        assert_eq!(v[0].unwrap().to_bits(), nan.to_bits());
        assert_eq!(v[1], None);
        assert_eq!(v[2].unwrap().to_bits(), (-0.0f64).to_bits());
        assert_eq!(v[3..], [Some(f64::INFINITY), Some(-1.)]);
    }
    assert_eq!(
        s.rank(false).to_options::<f64>(),
        [
            Some(5.5),
            None,
            Some(2.5),
            Some(4.),
            Some(2.5),
            Some(5.5),
            None,
            Some(1.)
        ]
    );
    assert_eq!(
        s.top_k(1).to_options::<f64>()[0].unwrap().to_bits(),
        nan.to_bits()
    );
    assert_eq!(
        s.bottom_k(2).to_options::<f64>()[1].unwrap().to_bits(),
        (-0.0f64).to_bits()
    );
    assert_eq!(s.top_k(usize::MAX).null_count(), 2);
    assert!(s.bottom_k(0).is_empty());
    Ok(())
}

#[test]
fn ranks_large_integers_empty_and_nulls() {
    let s = Series::new(vec![u64::MAX - 1, u64::MAX, u64::MAX]);
    for (policy, ranks) in [
        (RankMethod::Dense, vec![2., 1., 1.]),
        (RankMethod::Min, vec![3., 1., 1.]),
        (RankMethod::Max, vec![3., 2., 2.]),
        (RankMethod::Ordinal, vec![3., 1., 2.]),
    ] {
        assert_eq!(s.rank_with(true, policy), Series::new(ranks));
    }
    let empty = Series::new(Vec::<char>::new());
    assert_eq!(empty.value_counts().shape(), (0, 2));
    assert_eq!(empty.top_k(1), empty);
    let nulls = Series::from_options::<i32>(vec![None, None]);
    assert_eq!(nulls.rank(true).null_count(), 2);
    assert_eq!(nulls.nunique(), 1);
    let floats = Series::new(vec![f32::NAN, -0., 0., -f32::NAN]);
    assert_eq!(floats.nunique(), 2);
    assert_eq!(floats.argsort(false), vec![1, 2, 0, 3]);
}

#[cfg(feature = "rand")]
#[test]
fn deterministic_sampling_preserves_alignment() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![
        Series::new(vec![0, 1, 2, 3]),
        Series::from_options(vec![Some(0), None, Some(2), Some(3)]),
    ]);
    let sample = df.sample(3, Some(42))?;
    assert_eq!(sample, df.sample(3, Some(42))?);
    assert_eq!(sample[0].nunique(), 3);
    assert_eq!(df.shuffle(Some(42))?.sort_by("0", false)?, df);
    assert_eq!(df.sample(0, None)?.shape(), (0, 2));
    assert!(df.sample(5, None).is_err());
    df[0].dtype = DType::Char;
    assert!(df.shuffle(None).is_err());
    Ok(())
}
