use peroxide::structure::dataframe::{DataFrame, PivotAgg::*, Series, TypedVector};

fn frame(names: Vec<&str>, data: Vec<Series>) -> DataFrame {
    let mut df = DataFrame::new(data);
    df.set_header(names);
    df
}

#[test]
fn sparse_pivot_preserves_order_types_and_null_keys() -> anyhow::Result<()> {
    let df = frame(
        vec!["id", "key", "v"],
        vec![
            Series::from_options(vec![None, Some(2), None, Some(1)]),
            Series::new(vec!['b', 'a', 'a', 'b']),
            Series::from_options(vec![Some(u64::MAX), Some(3), Some(4), None]),
        ],
    );
    let wide = df.pivot(&["id"], "key", "v")?;
    assert_eq!(wide.column_names(), ["id", "b", "a"]);
    assert_eq!(wide["id"].to_options::<i32>(), [None, Some(2), Some(1)]);
    assert_eq!(wide["b"].to_options::<u64>(), [Some(u64::MAX), None, None]);
    assert_eq!(wide["a"].to_options::<u64>(), [Some(4), Some(3), None]);
    Ok(())
}

#[test]
fn string_labels_keep_raw_headers_and_repeated_values_share_a_bucket() -> anyhow::Result<()> {
    let df = frame(
        vec!["key", "x"],
        vec![
            Series::new(vec!["é".to_owned(), "".to_owned(), "é".to_owned()]),
            Series::new(vec![2i32, 7, 3]),
        ],
    );
    let wide = df.pivot_table(&[], "key", "x", Sum)?;
    assert_eq!(wide.column_names(), ["é", ""]);
    assert_eq!(wide["é"], Series::new(vec![5i32]));
    assert_eq!(wide[""], Series::new(vec![7i32]));
    Ok(())
}

#[test]
fn duplicates_nulls_and_reductions() -> anyhow::Result<()> {
    let df = frame(
        vec!["id", "key", "v"],
        vec![
            Series::new(vec![0.0, -0.0, 0.0, f64::NAN, -f64::NAN, 1.]),
            Series::new(vec![1, 1, 1, 2, 2, 1]),
            Series::from_options(vec![None, Some(3i16), Some(6), None, None, Some(0)]),
        ],
    );
    assert!(df.pivot(&["id"], "key", "v").is_err());
    let sums = df.pivot_table(&["id"], "key", "v", Sum)?;
    assert_eq!(sums["1"].to_options::<i16>(), [Some(9), None, Some(0)]);
    assert_eq!(sums["2"].null_count(), 3);
    let means = df.pivot_table(&["id"], "key", "v", Mean)?;
    assert_eq!(means["1"].to_options::<f64>(), [Some(4.5), None, Some(0.)]);
    let mut pair = frame(
        vec!["k", "v"],
        vec![
            Series::new(vec![true, true]),
            Series::new(vec![u64::MAX, 1]),
        ],
    );
    assert!(pair.pivot_table(&[], "k", "v", Sum).is_err());
    assert!(pair.pivot_table(&[], "k", "v", Mean).is_err());
    pair["v"] = Series::new(vec![1.0f32, f32::NAN]);
    assert!(
        pair.pivot_table(&[], "k", "v", Sum)?["true"].to_options::<f32>()[0]
            .unwrap()
            .is_nan()
    );
    pair["v"] = Series::from_options(vec![None::<bool>, None]);
    assert!(pair.pivot(&[], "k", "v").is_err());
    assert!(pair.pivot_table(&[], "k", "v", Sum).is_err());
    Ok(())
}

#[test]
fn stack_round_trip_with_two_keys() -> anyhow::Result<()> {
    let df = frame(
        vec!["id", "sub", "z", "a"],
        vec![
            Series::new(vec![3, 3]),
            Series::new(vec![true, false]),
            Series::from_options(vec![Some("".to_owned()), None]),
            Series::new(vec!["b".to_owned(), "é".to_owned()]),
        ],
    );
    let ids = &["id", "sub"];
    let long = df.stack(ids, "field", "v")?;
    assert_eq!(
        long["field"],
        Series::new(vec![
            "z".to_owned(),
            "z".to_owned(),
            "a".to_owned(),
            "a".to_owned()
        ])
    );
    assert_eq!(long.unstack(ids, "field", "v")?, df);
    assert_eq!(df.unpivot(ids, &["z", "a"], "field", "v")?, long);
    assert_eq!(
        df.melt(ids, &["a", "z"], "field", "v")?["v"].to_options::<String>(),
        [Some("b".into()), Some("é".into()), Some("".into()), None]
    );
    Ok(())
}

#[test]
fn transpose_labels_and_validity() -> anyhow::Result<()> {
    let df = frame(
        vec!["x", "y"],
        vec![
            Series::new(vec![true, false]),
            Series::from_options(vec![None, Some(true)]),
        ],
    );
    let t = df.transpose("field")?;
    assert_eq!(t.column_names(), ["field", "0", "1"]);
    assert_eq!(
        t["field"],
        Series::new(vec!["x".to_owned(), "y".to_owned()])
    );
    assert_eq!(t["0"].to_options::<bool>(), [Some(true), None]);
    assert_eq!(t["1"], Series::new(vec![false, true]));
    assert!(df.transpose("1").is_err());
    Ok(())
}

#[test]
fn typed_empty_and_invalid_inputs() -> anyhow::Result<()> {
    let empty = frame(
        vec!["id", "x"],
        vec![
            Series::new(Vec::<i32>::new()),
            Series::new(Vec::<u64>::new()),
        ],
    );
    let long = empty.stack(&["id"], "key", "v")?;
    assert_eq!(long["v"], empty["x"]);
    assert_eq!(long["key"], Series::new(Vec::<String>::new()));
    assert_eq!(long.pivot(&["id"], "key", "v")?, empty.select(&["id"]));
    assert_eq!(
        empty.select(&["id"]).transpose("name")?["name"],
        Series::new(vec!["id".to_owned()])
    );
    assert_eq!(
        DataFrame::new(vec![]).transpose("name")?["name"],
        long["key"]
    );
    assert!(empty.transpose("name").is_err());
    assert!(empty.stack(&[], "key", "v").is_err());
    assert!(empty.melt(&["id"], &[], "key", "v").is_err());
    assert!(empty.melt(&["id"], &["id"], "key", "v").is_err());
    assert!(empty.stack(&["id"], "id", "v").is_err());
    assert!(empty.stack(&["id"], "v", "v").is_err());
    let mut df = frame(
        vec!["id", "key", "v"],
        vec![
            Series::new(vec![1]),
            Series::new(vec!["id".to_owned()]),
            Series::new(vec![2]),
        ],
    );
    assert!(df.pivot(&["id"], "key", "v").is_err());
    df["key"].set_null(0);
    assert!(df.pivot(&["id"], "key", "v").is_err());
    assert!(df.pivot(&["missing"], "key", "v").is_err());
    df["key"] = Series::new(Vec::<i32>::new());
    assert!(df.stack(&["id"], "k", "v").is_err());
    Ok(())
}
