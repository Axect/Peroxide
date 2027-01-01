use peroxide::fuga::*;
use AsofDirection::*;
use AsofTolerance::*;

#[test]
fn stack_validity_and_schema() -> anyhow::Result<()> {
    let a = DataFrame::new(vec![Series::new(vec![1; 63])]);
    let b = DataFrame::new(vec![Series::from_options(vec![None, None, Some(3)])]);
    let out = DataFrame::concat(&[&a, &b, &a])?;
    out.validate()?;
    assert_eq!(out[0].null_count(), 2);
    assert_eq!(
        out.slice(62, 5)[0].to_options::<i32>(),
        [Some(1), None, None, Some(3), Some(1)]
    );
    assert_eq!(DataFrame::concat(&[])?.shape(), (0, 0));
    assert!(a
        .vstack(&DataFrame::new(vec![Series::new(vec![true])]))
        .is_err());
    let c = DataFrame::new(vec![]).with_column("c", b[0].clone())?;
    assert!(b.vstack(&c).is_err());
    assert!(a.hstack(&c).is_err());
    assert!(b.hstack(&b).is_err());
    assert_eq!(b.hstack(&c)?["c"], b[0]);
    Ok(())
}

#[test]
fn composite_duplicates_and_nulls() -> anyhow::Result<()> {
    let k = u64::MAX;
    let a = DataFrame::new(vec![
        Series::new(vec![k, k - 1, k, k]),
        Series::from_options(vec![Some('a'), Some('a'), Some('a'), None]),
        Series::new(vec![10, 11, 12, 13]),
    ]);
    let b = DataFrame::new(vec![
        Series::new(vec![k, k, k, k]),
        Series::from_options(vec![Some('a'), None, Some('b'), Some('a')]),
        Series::from_options(vec![Some(true), Some(false), Some(true), None]),
    ]);
    let keys = &["1", "0"];
    let inner = a.inner_join(&b, keys)?;
    assert_eq!(inner.column_names(), ["0", "1", "2", "2_right"]);
    assert_eq!(inner[2], Series::new(vec![10, 10, 12, 12]));
    assert_eq!(
        inner[3].to_options::<bool>(),
        [Some(true), None, Some(true), None]
    );
    assert_eq!(a.semi_join(&b, keys)?, a.select_rows(&[0, 2]));
    assert_eq!(a.anti_join(&b, keys)?, a.select_rows(&[1, 3]));
    let full = a.full_join(&b, keys)?;
    full.validate()?;
    assert_eq!(full.head(6), a.left_join(&b, keys)?);
    assert_eq!(
        full[2].to_options::<i32>(),
        [
            Some(10),
            Some(10),
            Some(11),
            Some(12),
            Some(12),
            Some(13),
            None,
            None
        ]
    );
    assert_eq!(full.tail(2)[0], Series::new(vec![k, k]));
    assert_eq!(full.tail(2)[1].to_options::<char>(), [None, Some('b')]);
    assert_eq!(full.tail(2)[3], Series::new(vec![false, true]));
    Ok(())
}

#[test]
fn float_equality_and_empty_products() -> anyhow::Result<()> {
    let a = DataFrame::new(vec![Series::new(vec![-0., f64::NAN])]);
    let b = DataFrame::new(vec![
        Series::new(vec![-f64::NAN, 0.]),
        Series::new(vec![1, 2]),
    ]);
    assert_eq!(a.inner_join(&b, &["0"])?[1], Series::new(vec![2, 1]));
    assert_eq!(a.cross_join(&b)?[2], Series::new(vec![1, 2, 1, 2]));
    assert_eq!(a.cross_join(&b.head(0))?.shape(), (0, 3));
    let out = a.left_join(&b.head(0), &["0"])?;
    assert_eq!(out[1].dtype, I32);
    assert_eq!(out[1].null_count(), 2);
    Ok(())
}

#[test]
fn owned_string_composite_keys_keep_duplicate_and_unmatched_order() -> anyhow::Result<()> {
    let a = DataFrame::new(vec![
        Series::from_options(vec![
            Some("é".to_owned()),
            Some("é".into()),
            Some("é".into()),
            None,
            Some("".into()),
        ]),
        Series::new(vec![u64::MAX, u64::MAX, u64::MAX - 1, u64::MAX, 0]),
        Series::new(vec![-0.0f32, 0., -0., f32::NAN, f32::NAN]),
        Series::new(vec![10, 11, 12, 13, 14]),
    ]);
    let b = DataFrame::new(vec![
        Series::from_options(vec![
            Some("é".to_owned()),
            Some("é".into()),
            None,
            Some("".into()),
            Some("z".into()),
        ]),
        Series::new(vec![u64::MAX, u64::MAX, u64::MAX, 0, 0]),
        Series::new(vec![0.0f32, -0., -f32::NAN, -f32::NAN, 1.]),
        Series::new(vec![20, 21, 22, 23, 24]),
    ]);
    let on = &["0", "1", "2"];
    let semi = a.semi_join(&b, on)?;
    assert_eq!(semi[3].to_options::<i32>(), [Some(10), Some(11), Some(14)]);
    assert_eq!(
        a.anti_join(&b, on)?[3].to_options::<i32>(),
        [Some(12), Some(13)]
    );

    let full = a.full_join(&b, on)?;
    assert_eq!(
        full[3].to_options::<i32>(),
        [
            Some(10),
            Some(10),
            Some(11),
            Some(11),
            Some(12),
            Some(13),
            Some(14),
            None,
            None
        ]
    );
    assert_eq!(
        full["3_right"].to_options::<i32>(),
        [
            Some(20),
            Some(21),
            Some(20),
            Some(21),
            None,
            None,
            Some(23),
            Some(22),
            Some(24)
        ]
    );
    assert_eq!(
        full[0].to_options::<String>()[7..],
        [None, Some("z".into())]
    );
    let z: &[f32] = full[2].as_slice();
    assert_eq!(z[0].to_bits(), (-0.0f32).to_bits());
    assert_eq!(z[2].to_bits(), 0.0f32.to_bits());
    Ok(())
}

#[test]
fn invalid_inputs() -> anyhow::Result<()> {
    let a = DataFrame::new(vec![Series::new(vec![1]), Series::new(vec![true])]);
    let b = a.clone().with_column("1_right", Series::new(vec![false]))?;
    for keys in [&[][..], &["0", "0"], &["missing"], &["0"]] {
        assert!(a.inner_join(&b, keys).is_err());
    }
    assert!(b.cross_join(&a).is_err());
    assert!(a
        .left_join(&DataFrame::new(vec![Series::new(vec![1u32])]), &["0"])
        .is_err());
    let mut broken = a.clone();
    broken.ics[1] = "0".into();
    assert!(broken.semi_join(&a, &["0"]).is_err());
    broken = a.clone();
    broken.data[0] = Series::new(vec![1, 2]);
    assert!(a.full_join(&broken, &["0"]).is_err());
    Ok(())
}

#[test]
fn ordered_integer_extremes() -> anyhow::Result<()> {
    let k = u64::MAX;
    let a = DataFrame::new(vec![Series::from_options(vec![
        Some(k - 4),
        None,
        Some(k - 3),
        Some(k - 2),
        Some(k),
    ])]);
    let b = DataFrame::new(vec![
        Series::from_options(vec![Some(k - 3), None, Some(k - 3), Some(k - 1)]),
        Series::new(vec![1, 2, 3, 4]),
    ]);
    let pick = |dir, t| a.asof_join(&b, "0", dir, t).unwrap()[1].to_options::<i32>();
    assert_eq!(pick(Forward, None), [Some(1), None, Some(1), Some(4), None]);
    assert_eq!(
        pick(Backward, None),
        [None, None, Some(3), Some(3), Some(4)]
    );
    assert_eq!(
        pick(Nearest, Some(Integer(1))),
        [Some(1), None, Some(3), Some(3), Some(4)]
    );
    assert_eq!(
        pick(Nearest, Some(Integer(0))),
        [None, None, Some(3), None, None]
    );
    let lo = DataFrame::new(vec![Series::new(vec![i64::MIN])]);
    let hi = DataFrame::new(vec![Series::new(vec![i64::MAX]), Series::new(vec![true])]);
    assert!(lo.asof_join(&hi, "0", Nearest, Some(Integer(k - 1)))?[1].is_null(0));
    assert_eq!(lo.asof_join(&hi, "0", Nearest, Some(Integer(k)))?[1], hi[1]);
    Ok(())
}

#[test]
fn ordered_float_validation() -> anyhow::Result<()> {
    let a = DataFrame::new(vec![Series::new(vec![0.25, 0.875])]);
    let b = DataFrame::new(vec![Series::new(vec![0., 1.]), Series::new(vec![1, 2])]);
    assert_eq!(
        a.asof_join(&b, "0", Nearest, Some(Float(0.125)))?[1].to_options::<i32>(),
        [None, Some(2)]
    );
    for t in [Float(-1.), Float(f64::NAN), Integer(1)] {
        assert!(a.asof_join(&b, "0", Forward, Some(t)).is_err());
    }
    for v in [f64::INFINITY, f64::NAN, -1.] {
        let bad = DataFrame::new(vec![Series::new(vec![0., v])]);
        assert!(a.head(0).asof_join(&bad, "0", Nearest, None).is_err());
        assert!(bad.asof_join(&b, "0", Backward, None).is_err());
    }
    Ok(())
}
