use peroxide::fuga::*;

#[test]
fn nullable_multi_key_sample_statistics() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![]);
    df.push(
        "id",
        Series::from_options(vec![None, Some(1), None, Some(1), Some(1)]),
    );
    df.push("t", Series::new(vec!['b', 'a', 'b', 'b', 'a']));
    df.push(
        "x",
        Series::from_options(vec![Some(3), None, Some(1), None, Some(6)]),
    );
    let groups = df.group_by(&["t", "id"])?;
    let d = groups.agg(&[
        Agg::Count("x"),
        Agg::Sum("x"),
        Agg::Mean("x"),
        Agg::Var("x"),
        Agg::Std("x"),
        Agg::Sem("x"),
        Agg::Median("x"),
        Agg::Quantile("x", 0.25),
        Agg::Quantile("x", 1.),
        Agg::First("x"),
        Agg::Last("x"),
        Agg::NUnique("x"),
    ])?;
    d.validate()?;
    assert_eq!(groups.agg(&[])?.header(), &["t", "id"]);
    assert_eq!(d["t"], Series::new(vec!['b', 'a', 'b']));
    assert_eq!(d["id"].to_options::<i32>(), [None, Some(1), Some(1)]);
    assert_eq!(d["x_count"], Series::new(vec![2usize, 1, 0]));
    assert_eq!(d["x_nunique"], Series::new(vec![2usize, 2, 1]));
    for (name, x, y) in [
        ("x_sum", 4., 6.),
        ("x_mean", 2., 6.),
        ("x_median", 2., 6.),
        ("x_quantile_0.25", 1.5, 6.),
        ("x_quantile_1", 3., 6.),
    ] {
        assert_eq!(d[name].to_options::<f64>(), [Some(x), Some(y), None]);
    }
    for (name, value) in [("x_var", 2.), ("x_std", 2f64.sqrt()), ("x_sem", 1.)] {
        assert_eq!(d[name].to_options::<f64>(), [Some(value), None, None]);
    }
    assert_eq!(d["x_first"].to_options::<i32>(), [Some(3), None, None]);
    assert_eq!(d["x_last"].to_options::<i32>(), [Some(1), Some(6), None]);
    Ok(())
}

#[test]
fn nan_keys_and_values_are_not_nulls() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![]);
    df.push(
        "k",
        Series::from_options(vec![
            Some(f64::NAN),
            Some(-0.),
            None,
            Some(-f64::NAN),
            Some(0.),
            None,
        ]),
    );
    df.push(
        "x",
        Series::new(vec![f64::NAN, 1., -0., -f64::NAN, f64::NAN, 0.]),
    );
    let d = df.group_by(&["k"])?.agg(&[
        Agg::NUnique("x"),
        Agg::Count("x"),
        Agg::Min("x"),
        Agg::Max("x"),
        Agg::Median("x"),
        Agg::Mean("x"),
        Agg::Var("x"),
        Agg::Sum("x"),
    ])?;
    let keys = d["k"].to_options::<f64>();
    assert!(keys[0].unwrap().is_nan());
    assert!(keys[1].unwrap().is_sign_negative());
    assert_eq!(keys[2], None);
    assert_eq!(d["x_count"], Series::new(vec![2usize; 3]));
    assert_eq!(d["x_nunique"], Series::new(vec![1usize, 2, 1]));
    for name in ["x_min", "x_max", "x_median", "x_mean", "x_var", "x_sum"] {
        let values = d[name].to_options::<f64>();
        assert!(
            values[0].unwrap().is_nan() && values[1].unwrap().is_nan(),
            "{}",
            name
        );
        assert_eq!(values[2], Some(0.));
    }
    Ok(())
}

#[test]
fn exact_extrema_and_compensated_reductions() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![]);
    df.push("k", Series::new(vec![true; 3]));
    df.push("id", Series::new(vec![u64::MAX, u64::MAX - 1, u64::MAX]));
    df.push(
        "s",
        Series::from_options(vec![Some("z".to_owned()), None, Some("a".to_owned())]),
    );
    df.push("x", Series::new(vec![1e16, 1., -1e16]));
    let d = df.group_by(&["k"])?.agg(&[
        Agg::Min("id"),
        Agg::Max("id"),
        Agg::Min("s"),
        Agg::Max("s"),
        Agg::Sum("x"),
        Agg::Mean("x"),
    ])?;
    assert_eq!(d["id_min"], Series::new(vec![u64::MAX - 1]));
    assert_eq!(d["id_max"], Series::new(vec![u64::MAX]));
    assert_eq!(d["s_min"], Series::new(vec!["a".to_owned()]));
    assert_eq!(d["s_max"], Series::new(vec!["z".to_owned()]));
    assert_eq!(d["x_sum"], Series::new(vec![1.]));
    assert_eq!(d["x_mean"], Series::new(vec![1. / 3.]));
    Ok(())
}

#[test]
fn string_keys_keep_nulls_separate_from_empty_and_representatives_in_order() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![]);
    df.push(
        "s",
        Series::from_options(vec![
            None,
            Some("".to_owned()),
            Some("é".into()),
            Some("é".into()),
            None,
            Some("".into()),
        ]),
    );
    df.push(
        "k",
        Series::new(vec![
            u64::MAX,
            u64::MAX - 1,
            u64::MAX,
            u64::MAX,
            u64::MAX,
            u64::MAX,
        ]),
    );
    df.push("i", Series::new(vec![0, 1, 2, 3, 4, 5]));
    let grouped = df.group_by(&["s", "k"])?;
    let out = grouped.agg(&[Agg::NUnique("s"), Agg::Last("i")])?;
    assert_eq!(
        out["s"].to_options::<String>(),
        [None, Some("".into()), Some("é".into()), Some("".into())]
    );
    assert_eq!(
        out["k"],
        Series::new(vec![u64::MAX, u64::MAX - 1, u64::MAX, u64::MAX])
    );
    assert_eq!(out["s_nunique"], Series::new(vec![1usize; 4]));
    assert_eq!(out["i_last"], Series::new(vec![4, 1, 3, 5]));
    assert_eq!(
        df.distinct(&["s", "k"])?["i"],
        Series::new(vec![0, 1, 2, 5])
    );
    Ok(())
}

#[test]
fn empty_schema_and_invalid_requests() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![]);
    df.push("x_mean", Series::new(Vec::<bool>::new()));
    df.push("x", Series::new(Vec::<usize>::new()));
    assert!(df.group_by(&[]).is_err());
    assert!(df.group_by(&["missing"]).is_err());
    assert!(df.group_by(&["x", "x"]).is_err());
    let g = df.group_by(&["x_mean"])?;
    let d = g.agg(&[Agg::Count("x"), Agg::Min("x"), Agg::Std("x")])?;
    assert_eq!(d.header(), &["x_mean", "x_count", "x_min", "x_std"]);
    assert_eq!(d["x_std"], Series::new(Vec::<f64>::new()));
    assert_eq!(d["x_min"], Series::new(Vec::<usize>::new()));
    assert!(g.agg(&[Agg::Mean("x")]).is_err());
    assert!(g.agg(&[Agg::Sum("x"), Agg::Sum("x")]).is_err());
    assert!(g.agg(&[Agg::Sum("x_mean")]).is_err());
    assert!(g.agg(&[Agg::Count("missing")]).is_err());
    for q in [f64::NAN, -0.1, 1.1, f64::INFINITY] {
        assert!(g.agg(&[Agg::Quantile("x", q)]).is_err());
    }
    df.push("long", Series::new(vec![1]));
    assert!(df.group_by(&["x"]).is_err());
    Ok(())
}
