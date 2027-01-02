use peroxide::prelude::*;

#[test]
fn missing_measurements_stay_with_their_run() -> anyhow::Result<()> {
    let mut measurements = DataFrame::new(vec![]);
    measurements.push("run", Series::new(vec![3, 1, 2, 1, 3]));
    measurements.push(
        "energy",
        Series::from_options(vec![Some(5.), None, None, Some(4.), Some(1.)]),
    );
    let mut mapping = DataFrame::new(vec![]);
    mapping.push("run", Series::new(vec![1, 2, 3, 4]));
    mapping.push("model", Series::new(vec!['a', 'a', 'b', 'b']));
    let summary = measurements
        .group_by(&["run"])?
        .agg(&[Agg::Mean("energy"), Agg::Count("energy")])?;
    let data = mapping
        .left_join(&summary, &["run"])?
        .sort_by("run", false)?;
    assert_eq!(
        data["energy_count"].to_options::<usize>(),
        [Some(1), Some(0), Some(2), None]
    );
    assert_eq!(
        data["energy_mean"].to_options::<f64>(),
        [Some(4.), None, Some(3.), None]
    );
    let wide = data.pivot(&["run"], "model", "energy_mean")?;
    assert_eq!(wide["a"].to_options::<f64>(), [Some(4.), None, None, None]);
    assert_eq!(wide["b"].to_options::<f64>(), [None, None, Some(3.), None]);
    let long = wide
        .melt(&["run"], &["a", "b"], "label", "value")?
        .drop_nulls(&["value"])?
        .sort_by("run", false)?;
    let matrix = long.to_matrix(&["run", "value"])?;
    assert_eq!(matrix[(0, 1)], 4.);
    assert_eq!(matrix[(1, 0)], 3.);
    assert_eq!(matrix[(1, 1)], 3.);
    assert!(data.to_matrix(&["energy_mean"]).is_err());
    let interpolated = data["energy_mean"].interpolate_nulls()?;
    assert_eq!(
        interpolated.rolling_mean(2)?.to_options::<f64>(),
        [None, Some(3.75), Some(3.25), None]
    );
    Ok(())
}
