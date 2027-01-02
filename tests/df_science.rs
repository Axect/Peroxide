use peroxide::fuga::*;
use peroxide::structure::dataframe::DescribeStat::*;

fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-12, "{} != {}", a, b);
}

#[test]
fn ordered_and_moment_statistics() -> anyhow::Result<()> {
    let x = Series::from_options(vec![Some(3), None, Some(1), Some(2)]);
    assert_eq!(x.quantile(0.25)?, 1.5);
    assert_eq!(x.median()?, 2.);
    assert_eq!(x.mad()?, 1.);
    near(x.sem()?, 1. / 3f64.sqrt());
    near(x.skewness()?, 0.);
    near(x.kurtosis()?, -1.5);
    assert_eq!(x.histogram(&[1., 2., 3.])?, [1, 2]);
    for edges in [&[1., 2., 2.], &[1., 2., 2.5], &[1., f64::NAN, 3.]] {
        assert!(x.histogram(edges).is_err());
    }
    for p in [-0.1, 1.1, f64::NAN] {
        assert!(x.quantile(p).is_err());
    }
    assert!(Series::from(vec![1]).sem().is_err());
    assert!(Series::from(vec![1, 1]).skewness().is_err());
    assert!(Series::from(vec![f64::NAN, 1.]).median().is_err());
    assert!(Series::from_options(vec![None::<usize>]).median().is_err());
    assert!(Series::from(vec![u64::MAX]).median().is_err());
    Ok(())
}

#[test]
fn relative_weights_pairwise_and_shifted() -> anyhow::Result<()> {
    let x = Series::from_options(vec![Some(1), None, Some(3), Some(150), Some(200)]);
    let w = Series::from_options(vec![Some(1), Some(8), Some(3), None, Some(0)]);
    near(x.weighted_mean(&w)?, 2.5);
    near(x.weighted_var(&w)?, 0.75);
    let z = Series::from(vec![1e16, 1e16 + 2.]);
    near(z.weighted_var(&Series::from(vec![f64::MAX; 2]))?, 1.);
    for weights in [vec![0., 0.], vec![1.], vec![-1., 2.], vec![f64::NAN, 1.]] {
        assert!(z.weighted_mean(&Series::from(weights)).is_err());
    }
    Ok(())
}

#[test]
fn pairwise_rows_and_summary() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![
        Series::from_options(vec![Some(1), None, Some(3), Some(2)]),
        Series::from(vec![true; 4]),
        Series::from_options(vec![Some(4), Some(8), Some(2), None]),
    ]);
    df.set_header(vec!["x", "flag", "y"]);
    let cov = df.cov()?;
    assert_eq!(cov.ncol(), 2);
    near(cov[(0, 0)], 1.);
    near(cov[(0, 1)], -2.);
    near(cov[(1, 0)], -2.);
    near(df.corr()?[(1, 0)], -1.);
    let summary = df.describe_with(&[Count, Median, Quantile(0.75), Mad])?;
    assert_eq!(summary.column_names(), ["stat", "x", "y"]);
    assert_eq!(summary["x"].to_f64_vec()?, [3., 2., 2.5, 1.]);
    assert!(DataFrame::new(vec![Series::from(vec![0; 2])])
        .corr()
        .is_err());
    df["x"].set_null(0);
    assert!(df.cov().is_err());
    Ok(())
}

#[test]
fn summary_reuses_reductions_without_changing_request_order() -> anyhow::Result<()> {
    for len in [8, 260] {
        let sample: Vec<_> = (0..len)
            .map(|i| 1e16 + ((37 * i % 53) as f64) * 2.)
            .collect();
        let series = Series::from_options(sample.iter().flat_map(|&x| [None, Some(x)]).collect());
        let mut df = DataFrame::new(vec![series.clone()]);
        df.set_header(vec!["x"]);
        let summary = df.describe_with(&[
            Quantile(0.9),
            Sem,
            Median,
            Mad,
            Sd,
            Skewness,
            Count,
            Quantile(0.1),
            Kurtosis,
            Mean,
            Quantile(0.9),
            Sd,
            Median,
            Mad,
            Kurtosis,
            Skewness,
        ])?;
        assert_eq!(
            summary["stat"].clone().into_vec::<String>()?,
            [
                "quantile(0.9)",
                "sem",
                "median",
                "mad",
                "sd",
                "skewness",
                "count",
                "quantile(0.1)",
                "kurtosis",
                "mean",
                "quantile(0.9)",
                "sd",
                "median",
                "mad",
                "kurtosis",
                "skewness",
            ]
        );
        let (p90, p10, median, mad) = (
            series.quantile(0.9)?,
            series.quantile(0.1)?,
            series.median()?,
            series.mad()?,
        );
        let (skewness, kurtosis) = (series.skewness()?, series.kurtosis()?);
        let expected = [
            p90,
            series.sem()?,
            median,
            mad,
            sample.sd(),
            skewness,
            len as f64,
            p10,
            kurtosis,
            sample.mean(),
            p90,
            sample.sd(),
            median,
            mad,
            kurtosis,
            skewness,
        ];
        for (actual, expected) in summary["x"].to_f64_vec()?.into_iter().zip(expected) {
            assert_eq!(actual.to_bits(), expected.to_bits());
        }
    }
    Ok(())
}

#[test]
fn summary_quantiles_preserve_signed_zero_and_integer_conversion() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![
        Series::from(vec![0., -0., 0., -0.]),
        Series::from_options(vec![
            Some(1u64 << 63),
            None,
            Some((1u64 << 63) + 2048),
            None,
        ]),
    ]);
    df.set_header(vec!["zeros", "integers"]);
    let summary = df.describe_with(&[
        Quantile(1.),
        Quantile(0.),
        Median,
        Quantile(0.5),
        Quantile(-0.),
    ])?;
    assert_eq!(
        summary["zeros"]
            .to_f64_vec()?
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>(),
        [0., -0., -0., -0., -0.].map(f64::to_bits)
    );
    let base = (1u64 << 63) as f64;
    assert_eq!(
        summary["integers"].to_f64_vec()?,
        [base + 2048., base, base, base, base]
    );
    Ok(())
}

#[test]
fn summary_count_bypasses_numeric_validation_but_other_stats_do_not() -> anyhow::Result<()> {
    let mut df = DataFrame::new(vec![
        Series::from_options(vec![None::<i32>]),
        Series::from(vec![f64::NAN]),
        Series::from(vec![u64::MAX]),
    ]);
    df.set_header(vec!["missing", "nan", "inexact"]);
    let summary = df.describe_with(&[Count, Count])?;
    assert_eq!(summary["missing"].to_f64_vec()?, [0., 0.]);
    assert_eq!(summary["nan"].to_f64_vec()?, [1., 1.]);
    assert_eq!(summary["inexact"].to_f64_vec()?, [1., 1.]);
    assert_eq!(df.describe_with(&[])?.nrow(), 0);
    assert_eq!(
        df.describe_with(&[Median, Quantile(f64::NAN)])
            .unwrap_err()
            .to_string(),
        "Invalid probability"
    );
    for name in ["missing", "nan", "inexact"] {
        let single = DataFrame::new(vec![df[name].clone()]);
        assert!(single
            .describe_with(&[Count, Quantile(0.), Median])
            .is_err());
    }
    let single = DataFrame::new(vec![Series::from(vec![1.])]);
    for (stat, error) in [
        (Sd, "SD needs two observations"),
        (Sem, "SEM needs two observations"),
        (Kurtosis, "Constant sample"),
    ] {
        assert_eq!(
            single
                .describe_with(&[stat, Quantile(0.75), Median])
                .unwrap_err()
                .to_string(),
            error
        );
    }
    let extreme = DataFrame::new(vec![Series::from(vec![f64::MAX, -f64::MAX, f64::MAX])]);
    assert!(extreme.describe_with(&[Quantile(1.), Mad]).is_err());
    Ok(())
}

#[test]
fn ownership_and_matrix_layouts() -> anyhow::Result<()> {
    let v = vec![String::from("hi")];
    let ptr = v.as_ptr();
    let moved = Series::from(v).into_vec::<String>()?;
    assert_eq!(moved.as_ptr(), ptr);
    assert!(Series::from(vec![1]).into_vec::<u32>().is_err());
    assert!(Series::from_options(vec![None::<u32>])
        .into_vec::<u32>()
        .is_err());
    for layout in [Row, Col] {
        let m = matrix(vec![1., 2., 3., 4., 5., 6.], 3, 2, layout);
        let df = DataFrame::from_matrix(&m, &["a", "b"])?;
        let y = df.design_matrix(&["b", "a"], true)?;
        for i in 0..3 {
            assert_eq!(
                [y[(i, 0)], y[(i, 1)], y[(i, 2)]],
                [1., m[(i, 1)], m[(i, 0)]]
            );
        }
        assert_eq!(df.to_matrix(&["a", "b"])?, m);
        assert!(df.to_matrix(&["c"]).is_err());
        assert!(df.to_matrix(&["a", "a"]).is_err());
        assert!(DataFrame::from_matrix(&m, &["a", "a"]).is_err());
    }
    let mut df = DataFrame::new(vec![
        Series::from(vec![u64::MAX]),
        Series::from(vec![f64::NAN]),
        Series::from_options(vec![None::<i32>]),
    ]);
    df.set_header(vec!["large", "nan", "null"]);
    assert!(df.to_matrix(&["large"]).is_err());
    assert!(df.to_matrix(&["nan"])?[(0, 0)].is_nan());
    assert!(df.to_matrix(&["null"]).is_err());
    Ok(())
}

#[test]
fn scaling_and_categories_preserve_nulls() -> anyhow::Result<()> {
    let x = Series::from_options(vec![None, Some(2), Some(4), None, Some(6)]);
    assert_eq!(
        x.standardize()?,
        Series::from_options(vec![None, Some(-1.), Some(0.), None, Some(1.)])
    );
    assert_eq!(
        x.normalize()?,
        Series::from_options(vec![None, Some(0.), Some(0.5), None, Some(1.)])
    );
    assert!(Series::from(vec![2, 2]).normalize().is_err());
    let mut df = DataFrame::new(vec![Series::from_options(vec![
        Some('z'),
        None,
        Some('a'),
        Some('z'),
    ])]);
    df.set_header(vec!["tag"]);
    let encoded = df.one_hot("tag")?;
    assert_eq!(encoded.column_names(), ["tag=z", "tag=a"]);
    assert_eq!(
        encoded[0],
        Series::from_options(vec![Some(1u8), None, Some(0), Some(1)])
    );
    Ok(())
}

#[cfg(feature = "rand")]
#[test]
fn split_reproducible_complete_and_aligned() -> anyhow::Result<()> {
    let df = DataFrame::new(vec![
        Series::from((0..10).collect::<Vec<i32>>()),
        Series::from_options((0..10).map(|i| (i % 2 == 0).then_some(i)).collect()),
    ]);
    let (a, b) = df.train_test_split(0.3, 17)?;
    assert_eq!((a.nrow(), b.nrow()), (7, 3));
    assert_eq!(a[0], df.train_test_split(0.3, 17)?.0[0]);
    let mut ids = Vec::new();
    for part in [a, b] {
        for (i, id) in part[0].to_f64_vec()?.into_iter().enumerate() {
            assert_eq!(part[1].is_null(i), id as usize % 2 == 1);
            ids.push(id as usize);
        }
    }
    ids.sort_unstable();
    assert_eq!(ids, (0..10).collect::<Vec<_>>());
    for f in [0., 1., 0.001, f64::NAN] {
        assert!(df.train_test_split(f, 17).is_err());
    }
    Ok(())
}
