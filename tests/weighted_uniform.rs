#![cfg(feature = "rand")]

extern crate peroxide;
use peroxide::fuga::*;

#[test]
fn test_stats() -> Result<(), Box<dyn std::error::Error>> {
    let intervals = vec![0f64, 3f64, 6f64];
    let weights = vec![2f64, 1f64];
    let unif = WeightedUniform::new(weights, intervals)?;
    assert_eq!(unif.mean(), 2.5);
    assert_eq!(unif.var(), 2.75);

    Ok(())
}

#[test]
fn test_cdf_inside_interval() -> Result<(), Box<dyn std::error::Error>> {
    let unif = WeightedUniform::new(vec![2f64, 1f64], vec![0f64, 3f64, 6f64])?;
    let x = [-1f64, 0f64, 1.5, 3f64, 4.5, 6f64, 7f64];
    let expected = [0f64, 0f64, 3f64 / 9f64, 6f64 / 9f64, 7.5 / 9f64, 1f64, 1f64];
    for (x, y) in x.iter().zip(expected.iter()) {
        assert!((unif.cdf(*x) - y).abs() < 1e-15, "cdf({})", x);
    }

    Ok(())
}

#[test]
fn test_zero_weight_gap() -> Result<(), Box<dyn std::error::Error>> {
    let unif = WeightedUniform::new(vec![1f64, 0f64, 3f64], vec![0f64, 1f64, 2f64, 3f64])?;
    assert_eq!(unif.pdf(0.5), 0.25);
    assert_eq!(unif.pdf(1.5), 0f64);
    assert_eq!(unif.pdf(2.5), 0.75);
    assert_eq!(unif.cdf(1.5), 0.25);
    assert_eq!(unif.cdf(2.5), 0.625);

    Ok(())
}

#[test]
fn cumulative_mass_tracks_gaps_and_mutations() -> Result<(), Box<dyn std::error::Error>> {
    fn check(d: &WeightedUniform<f64>) {
        for x in [
            -1.,
            0.,
            0.4,
            1.,
            2.,
            2.5,
            3.,
            4.,
            5.,
            8.,
            12.,
            f64::INFINITY,
        ] {
            let mass = d
                .weights()
                .iter()
                .zip(d.intervals())
                .fold(0., |s, (w, (a, b))| s + w * (x.max(*a).min(*b) - a));
            assert_eq!(d.cdf(x), mass / d.sum());
        }
    }
    let mut d = WeightedUniform::new(
        vec![0., 2., 0., 0., 1., 3.],
        vec![-1., 0., 1., 2., 3., 5., 8.],
    )?;
    check(&d);
    d.update_weights(vec![1., 0., 4.]);
    check(&d);
    d.update_intervals(vec![0., 2., 4., 12.]);
    check(&d);
    d.update_intervals(vec![0., 3., 1., 5.]);
    check(&d);
    Ok(())
}

#[test]
fn test_sample_unequal_widths() -> Result<(), Box<dyn std::error::Error>> {
    // Equal densities on [0, 1] and [1, 10] are the uniform distribution on [0, 10]
    let unif = WeightedUniform::new(vec![1f64, 1f64], vec![0f64, 1f64, 10f64])?;
    let mut rng = smallrng_from_seed(42);
    let sample = unif.sample_with_rng(&mut rng, 100_000);
    let frac = sample.iter().filter(|&&x| x < 1f64).count() as f64 / 1e5;
    assert!((frac - unif.cdf(1f64)).abs() < 0.01, "frac: {}", frac);
    assert!((sample.mean() - unif.mean()).abs() < 0.05);

    Ok(())
}

#[test]
fn test_max_pool_1d() -> Result<(), Box<dyn std::error::Error>> {
    let w = WeightedUniform::from_max_pool_1d(f, (-2f64, 3f64), 10, 1e-5)?;
    println!("{:?}", w.intervals());
    let x = linspace(w.intervals()[0].0, w.intervals()[8].1, 11);
    let y1 = x.fmap(f);
    let y2 = x.fmap(|t| w.weight_at(t));
    for (a, b) in y1.iter().zip(y2.iter()) {
        println!("a: {}, b: {}", a, b);
        assert!(a <= b);
    }

    Ok(())
}

fn f(x: f64) -> f64 {
    if x.abs() < 1f64 {
        1f64 - x.abs()
    } else {
        0f64
    }
}
