use peroxide::fuga::*;

#[test]
fn phi_keeps_small_lower_tail() {
    assert!((phi(-10.) / 7.619853024160527e-24 - 1.).abs() < 1e-12);
    assert_eq!(phi(0.), 0.5);
    assert_eq!(phi(f64::NEG_INFINITY), 0.);
    assert_eq!(phi(f64::INFINITY), 1.);
    assert!(phi(f64::NAN).is_nan());
}

#[test]
fn gaussian_avoids_premature_overflow_and_underflow() {
    // High-precision normal densities, including a subnormal result.
    for (x, mu, sigma, expected) in [
        (0., 0., 1e308, 3.989422804014327e-309),
        (1e308, -1e308, 1e308, 5.3990966513188e-310),
        (40e-310, 0., 1e-310, 1.4632702508383032e-38),
        (3.9e-299, 0., 1e-300, 2.089087249429276e-31),
    ] {
        let p = gaussian(x, mu, sigma);
        assert!((p / expected - 1.).abs() < 1e-11, "{} vs {}", p, expected);
        #[cfg(feature = "rand")]
        {
            let normal = Normal(mu, sigma);
            assert_eq!(normal.pdf(x), p);
            assert_eq!(normal.pdf_vec(&[x]), [p]);
        }
    }
}

#[test]
fn gaussian_is_continuous_across_the_rescaled_tail() {
    // exp(-708) is the switch to log space for normalizers above one.
    let sigma = 1e-300;
    let log_norm = -sigma.ln() - 0.5 * (2. * std::f64::consts::PI).ln();
    for z in [37.62, 37.6297, 37.63, 37.65] {
        let expected = (log_norm - 0.5 * z * z).exp();
        let p = gaussian(z * sigma, 0., sigma);
        assert!(
            (p / expected - 1.).abs() < 1e-11,
            "z={} {} vs {}",
            z,
            p,
            expected
        );
    }
}

#[test]
fn gaussian_keeps_density_at_unit_normalizer_boundary() {
    let unit_scale = 0.3989422804014327f64;
    let tail = (-0.5 * 37.65 * 37.65f64).exp();
    for scale in [unit_scale.next_down(), unit_scale, unit_scale.next_up()] {
        for sign in [1., -1.] {
            let sigma = sign * scale;
            let peak = sign * (unit_scale / scale);
            assert_eq!(gaussian(0., 0., sigma), peak);

            let x = 37.65 * scale;
            let p = gaussian(x, 0., sigma);
            assert!((p / (peak * tail) - 1.).abs() < 1e-12, "sigma={}", sigma);
            assert_eq!(
                gaussian(40. * scale, 0., sigma).to_bits(),
                (sign * 0.).to_bits()
            );

            #[cfg(feature = "rand")]
            {
                let normal = Normal(0., sigma);
                assert_eq!(normal.pdf(x), p);
                assert_eq!(normal.pdf_vec(&[0., x]), [peak, p]);
            }
        }
    }
}

#[test]
fn gaussian_keeps_nonpositive_sigma_behavior() {
    assert_eq!(gaussian(1., 0., -2.), -gaussian(1., 0., 2.));
    for sigma in [0., -0.] {
        assert!(gaussian(0., 0., sigma).is_nan());
        assert!(gaussian(1., 0., sigma).is_nan());
    }
    assert_eq!(gaussian(40., 0., -1.).to_bits(), (-0.0f64).to_bits());
    assert!(gaussian(40e-310, 0., -1e-310).is_nan());

    // The existing negative-scale behavior retains the signed, finite density
    // when the exponential is subnormal but has not rounded itself to zero.
    let p = gaussian(37.65e-300, 0., -1e-300);
    assert!((p / -6.1632559545533e-9 - 1.).abs() < 1e-12);
}

#[test]
fn gaussian_keeps_signed_zeros_and_nonfinite_results() {
    let max = f64::MAX;
    let inf = f64::INFINITY;
    // Overflowed subtraction and far tails must keep the sign of the density.
    // Infinite scales also need the overflow-safe subtraction for finite inputs.
    for scale in [0.75, 1., 1f64.next_up(), inf] {
        for (sigma, zero) in [(scale, 0.0f64), (-scale, -0.0)] {
            let inputs = [max, -max, 0., f64::NAN];
            let points = inputs.map(|x| gaussian(x, -max, sigma));
            let peak = 0.3989422804014327f64 / sigma;
            assert_eq!(points[0].to_bits(), zero.to_bits());
            assert_eq!(points[1].to_bits(), peak.to_bits());
            assert_eq!(points[2].to_bits(), zero.to_bits());
            assert!(points[3].is_nan());

            #[cfg(feature = "rand")]
            {
                let normal = Normal(-max, sigma);
                let vector = normal.pdf_vec(&inputs);
                for ((&x, expected), batch) in inputs.iter().zip(points).zip(vector) {
                    let scalar = normal.pdf(x);
                    if expected.is_nan() {
                        assert!(scalar.is_nan());
                        assert!(batch.is_nan());
                    } else {
                        assert_eq!(scalar.to_bits(), expected.to_bits());
                        assert_eq!(batch.to_bits(), expected.to_bits());
                    }
                }
            }
        }
    }
    assert!(gaussian(inf, 0., inf).is_nan());
    assert!(gaussian(inf, inf, 0.75).is_nan());
    assert_eq!(gaussian(0., 0., -inf).to_bits(), (-0.0f64).to_bits());
}

#[cfg(feature = "rand")]
#[test]
fn normal_cdf_scales_before_overflowing_subtraction() {
    assert_eq!(Normal(-1e308, 1e308).cdf(1e308), phi(2.));
    assert_eq!(Normal(1e308, 1e308).cdf(-1e308), phi(-2.));
}
