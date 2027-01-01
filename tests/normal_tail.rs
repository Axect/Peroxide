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

#[cfg(feature = "rand")]
#[test]
fn normal_cdf_scales_before_overflowing_subtraction() {
    assert_eq!(Normal(-1e308, 1e308).cdf(1e308), phi(2.));
    assert_eq!(Normal(1e308, 1e308).cdf(-1e308), phi(-2.));
}
