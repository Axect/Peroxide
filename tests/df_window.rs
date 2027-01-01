use peroxide::fuga::*;

#[test]
fn signed_offsets() -> anyhow::Result<()> {
    let s = Series::from_options(vec![Some(5usize), None, Some(2), Some(6)]);
    assert_eq!(
        s.shift(1).to_options::<usize>(),
        [None, Some(5), None, Some(2)]
    );
    assert_eq!(
        s.shift(-2).to_options::<usize>(),
        [Some(2), Some(6), None, None]
    );
    assert_eq!(s.shift(0), s);
    for p in [isize::MIN, isize::MAX] {
        assert_eq!(s.shift(p).null_count(), 4);
        assert_eq!(s.diff(p)?.null_count(), 4);
    }
    assert_eq!(
        s.diff(2)?.to_options::<f64>(),
        [None, None, Some(-3.), None]
    );
    assert_eq!(
        s.diff(-1)?.to_options::<f64>(),
        [None, None, Some(-4.), None]
    );
    assert_eq!(
        s.diff(0)?.to_options::<f64>(),
        [Some(0.), None, Some(0.), Some(0.)]
    );
    Ok(())
}

#[test]
fn cumulative_state() -> anyhow::Result<()> {
    let s = Series::from_options(vec![None, Some(3), None, Some(-2), Some(5)]);
    for (out, expected) in [
        (s.cumsum()?, [3., 1., 6.]),
        (s.cumprod()?, [3., -6., -30.]),
        (s.cummin()?, [3., -2., -2.]),
        (s.cummax()?, [3., 3., 5.]),
        (s.expanding_mean()?, [3., 0.5, 2.]),
        (s.ewm_mean(0.5)?, [3., 0.5, 2.75]),
    ] {
        assert_eq!(out.is_null_mask(), s.is_null_mask());
        assert_eq!(out.drop_nulls(), Series::new(expected.to_vec()));
    }
    for alpha in [0., -1., 1.1, f64::NAN] {
        assert!(s.ewm_mean(alpha).is_err());
    }
    let n = Series::new(vec![f64::NAN, 1.]);
    assert_eq!(n.ewm_mean(1.)?.get(1), Some(Scalar::new(1.)));
    assert_eq!(n.cummin()?.is_nan()?, Series::new(vec![true, true]));
    assert_eq!(
        Series::new(vec![1e20, 1., -1e20]).cumsum()?.get(2),
        Some(Scalar::new(1.))
    );
    Ok(())
}

#[test]
fn rolling_matches_complete_windows() -> anyhow::Result<()> {
    let xs = [9., 3., 7., 6., 2., 8., 1., 4., 5., 4., 8., 2., 1.];
    let mut s = Series::new(xs.to_vec());
    s.set_null(4);
    for w in 1..=xs.len() + 1 {
        let avg = s.rolling_mean(w)?;
        let lo = s.rolling_min(w)?;
        let hi = s.rolling_max(w)?;
        let sd = if w > 1 { Some(s.rolling_std(w)?) } else { None };
        for i in 0..xs.len() {
            if i + 1 < w || (i >= 4 && i < 4 + w) {
                assert!(avg.is_null(i) && lo.is_null(i) && hi.is_null(i));
                assert!(sd.as_ref().is_none_or(|a| a.is_null(i)));
                continue;
            }
            let v = &xs[i + 1 - w..=i];
            let mean = v.iter().sum::<f64>() / w as f64;
            assert_eq!(avg.at(i), Scalar::new(mean));
            assert_eq!(
                lo.at(i),
                Scalar::new(v.iter().copied().fold(f64::INFINITY, f64::min))
            );
            assert_eq!(
                hi.at(i),
                Scalar::new(v.iter().copied().fold(f64::NEG_INFINITY, f64::max))
            );
            if let Some(sd) = &sd {
                let expected =
                    (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (w - 1) as f64).sqrt();
                let actual: f64 = sd.at_raw(i);
                assert!((actual - expected).abs() < 1e-12);
            }
        }
    }
    assert!(s.rolling_min(0).is_err());
    assert!(s.rolling_std(1).is_err());
    assert_eq!(s.rolling_mean(usize::MAX)?.null_count(), xs.len());
    assert!(Series::new(Vec::<i32>::new()).rolling_std(2)?.is_empty());
    Ok(())
}

#[test]
fn rolling_precision_and_recovery() -> anyhow::Result<()> {
    let s = Series::new(vec![1e200, 1e15, 1e15 + 1., 1e15 + 2., 1e15 + 3.]);
    for i in [3, 4] {
        let x: f64 = s.rolling_std(3)?.at_raw(i);
        assert!((x - 1.).abs() < 1e-14);
    }
    let n = Series::new(vec![f64::NAN, 4., 4., f64::INFINITY, 2., 2.]);
    for x in [
        n.rolling_min(2)?,
        n.rolling_max(2)?,
        n.rolling_mean(2)?,
        n.rolling_std(2)?,
    ] {
        assert!(x.is_null(0));
        assert_eq!(x.is_nan()?.at(1), Scalar::new(true));
        assert_eq!(x.is_finite()?.at(2), Scalar::new(true));
        assert_eq!(x.is_finite()?.at(5), Scalar::new(true));
    }
    assert_eq!(n.rolling_std(2)?.is_nan()?.at(4), Scalar::new(true));
    Ok(())
}

#[test]
fn gap_boundaries() -> anyhow::Result<()> {
    let nan = Some(f64::NAN);
    let s = Series::from_options(vec![
        None,
        Some(1.),
        None,
        None,
        Some(4.),
        nan,
        Some(6.),
        None,
        nan,
        Some(7.),
        None,
        Some(f64::INFINITY),
        nan,
    ]);
    let a = s.interpolate_nulls()?;
    assert_eq!(a.null_count(), 3);
    assert_eq!(a.get(2), Some(Scalar::new(2.)));
    assert_eq!(a.get(3), Some(Scalar::new(3.)));
    assert_eq!(a.is_nan()?, s.is_nan()?);
    let b = s.interpolate()?;
    assert_eq!(b.get(5), Some(Scalar::new(5.)));
    assert_eq!(b.is_null_mask(), s.is_null_mask());
    for i in [8, 12] {
        assert_eq!(b.is_nan()?.at(i), Scalar::new(true));
    }
    let t = Series::from_options(vec![Some(-f64::MAX), None, Some(f64::MAX), None]);
    assert_eq!(
        t.interpolate_nulls()?.to_options::<f64>(),
        [Some(-f64::MAX), Some(0.), Some(f64::MAX), None]
    );
    Ok(())
}

#[test]
fn typed_missing_data() -> anyhow::Result<()> {
    let t = Series::from_options(vec![
        None,
        Some(String::from("a")),
        None,
        None,
        Some(String::from("b")),
        None,
    ]);
    assert_eq!(t.forward_fill(), t.select_indices(&[0, 1, 1, 1, 4, 4]));
    assert_eq!(t.backward_fill(), t.select_indices(&[1, 1, 4, 4, 4, 5]));
    assert_eq!(t.shift(-1), t.select_indices(&[1, 2, 3, 4, 5, 5]));
    assert_eq!(t.fill_null(Scalar::new(String::from("x")))?.null_count(), 0);
    assert!(t.fill_null(Scalar::new(1)).is_err());
    assert!(t.rolling_mean(2).is_err());
    assert!(!t.is_not_null(6));
    let s = Series::from_options(vec![None, Some(f32::NAN), Some(f32::INFINITY), Some(3.)]);
    assert_eq!(
        s.is_not_null_mask(),
        Series::new(vec![false, true, true, true])
    );
    assert_eq!(s.is_finite()?, Series::new(vec![false, false, false, true]));
    assert_eq!(s.is_nan()?, Series::new(vec![false, true, false, false]));
    assert_eq!(
        s.fill_nan(Scalar::new(0f32))?.to_options::<f32>(),
        [None, Some(0.), Some(f32::INFINITY), Some(3.)]
    );
    assert!(s.fill_nan(Scalar::new(0f64)).is_err());
    Ok(())
}

#[test]
fn frame_selection() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![]);
    df.push(
        "x",
        Series::from_options(vec![Some(f64::NAN), None, Some(2.)]),
    );
    df.push(
        "y",
        Series::from_options(vec![Some(true), Some(false), None]),
    );
    assert_eq!(df.null_counts()?, [1, 1]);
    assert_eq!(df.drop_nulls(&[])?.shape(), (1, 2));
    assert_eq!(
        df.drop_nulls(&["x"])?["y"].to_options::<bool>(),
        [Some(true), None]
    );
    assert!(df.drop_nulls(&["z"]).is_err());
    assert_eq!(
        df.fill_nan("x", Scalar::new(3.))?["x"].at(0),
        Scalar::new(3.)
    );
    assert_eq!(
        df.fill_null("y", Scalar::new(false))?.null_counts()?,
        [1, 0]
    );
    assert_eq!(df.forward_fill()?.null_counts()?, [0, 0]);
    assert_eq!(df.backward_fill()?.null_counts()?, [0, 1]);
    assert_eq!(df.null_counts()?, [1, 1]);
    df.push("short", Series::new(vec![1]));
    assert!(df.drop_nulls(&[]).is_err());
    assert!(df.forward_fill().is_err());
    Ok(())
}
