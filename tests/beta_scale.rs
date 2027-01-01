use peroxide::fuga::*;

#[test]
fn beta_avoids_cancelling_large_log_gamma_terms() {
    // mpmath, 80 decimal digits. The cases straddle the Stirling switch.
    for (a, b, reference) in [
        (1e-20, 1e-20, 2e20),
        (2.25, 1e16, 1.1330030963193462e-36),
        (0.5, 1e24, 1.772453850905516e-12),
        (10.5, 64., 5.852919211861749e-14),
        (8., 8., 1.9425019425019425e-5),
        (1.5, 2.25, 0.2270179700685818),
    ] {
        let v = beta(a, b);
        assert_eq!(v, beta(b, a));
        assert!(
            (v / reference - 1.).abs() < 1e-10,
            "B({}, {}) = {}",
            a,
            b,
            v
        );
    }
    for a in [8f64.next_down(), 8., 8f64.next_up()] {
        assert!((beta(a, 8.) * 51480. - 1.).abs() < 1e-10);
    }
    let h = 2f64.powi(56);
    assert_eq!(beta(h, 1.), h.recip());
    assert_eq!(beta(1., h), h.recip());
    assert_eq!(beta(f64::MAX, f64::MAX), 0.);
}

#[test]
fn small_noninteger_shapes_keep_full_precision() {
    // mpmath, 50 decimal digits.
    for (a, b, reference) in [
        (1.5, 2.25, 0.2270179700685818),
        (0.1, 0.2, 14.59937149276483),
        (0.5, 0.5, std::f64::consts::PI),
        (2.5, 7.5, 0.006854976645863959),
        (7.9, 7.99, 2.1044452817242284e-05),
        (1e-3, 7.5, 997.4799582627887),
        (1e-8, 0.3, 100000002.92530854),
        (1e-300, 1e-300, 1.9999999999999998e300),
        (1e-300, 2.5, 9.999999999999999e299),
        (0.25, 8f64.next_down(), 2.1814656472668643),
        (3.75, 6.125, 0.002400194318932302),
    ] {
        let v = beta(a, b);
        assert_eq!(v, beta(b, a));
        assert!(
            (v / reference - 1.).abs() < 1e-14,
            "B({}, {}) = {}",
            a,
            b,
            v
        );
    }
    // Individual Lanczos sums overflow here even when B is finite.
    for (x, y, want) in [
        (1e-308, 2.5, 1e308),
        (1e-308, 2e-308, 1.5e308),
        (1e-305, 1e-305, 2e305),
    ] {
        assert!((beta(x, y) / want - 1.).abs() < 1e-14);
        assert_eq!(beta(x, y), beta(y, x));
    }
    assert_eq!(beta(1e-308, 1e-308), f64::INFINITY);
    assert_eq!(beta(5e-324, 2.5), f64::INFINITY);
}

#[test]
fn short_integer_shapes_match_the_factorial_identity() {
    // (k-1)! 19! / (k+19)! from exact integer factorials.
    for (k, expected) in [
        (1, 0.05),
        (2, 0.002380952380952381),
        (8, 5.6304404130491086e-8),
        (16, 1.5394358071216984e-11),
        (17, 6.841936920540883e-12),
    ] {
        let v = beta(k as f64, 20.);
        assert!((v / expected - 1.).abs() < 1e-12);
        assert_eq!(v, beta(20., k as f64));
    }
    assert_eq!(beta(2., 2f64.powi(515)), f64::from_bits(1 << 44));
}

#[test]
#[should_panic(expected = "must be positive")]
fn rejects_nonpositive_shapes() {
    beta(0., 2.);
}

#[cfg(feature = "rand")]
#[test]
fn beta_density_at_large_shapes() {
    let h = 2f64.powi(64);
    for (a, b, x, expected) in [
        (h, h, 0.5, 4846351620.162946),
        (h, h, 0.5 + 2f64.powi(-34), 3774342436.822274),
        (h, 3. * h, 0.25, 7914059055.673182),
        (8., 1e16, 8e-16, 1395865319505969.8),
        (1e16, 8., 1. - 8e-16, 1432125967116463.2),
        (8., 1e16, 1e-17, 179531.23373729415),
        (8., 1e16, 3e-15, 4060539966.83585),
        (1e6, 1e6, 0.501, 20.66690010267759),
    ] {
        let d = Beta(a, b);
        let y = d.pdf(x);
        assert!(
            (y / expected - 1.).abs() < 1e-12,
            "a={}, b={}, x={}, pdf={}",
            a,
            b,
            x,
            y
        );
        assert_eq!(d.pdf_vec(&[0., x, 1.]), [0., y, 0.]);
        assert!(d.pdf(f64::NAN).is_nan());
    }
}

#[cfg(feature = "rand")]
#[test]
fn concentrated_density_keeps_one_ulp_displacement() {
    let h = 2f64.powi(106);
    let d = Beta(h, h);
    // f(x)/f(1/2) = (1 - 2^-106)^(2^106 - 1).
    let ratio = d.pdf(0.5f64.next_down()) / d.pdf(0.5);
    assert!((ratio / (-1f64).exp() - 1.).abs() < 1e-12);
    for a in [1e5f64.next_down(), 1e5, 1e5f64.next_up()] {
        for b in [8., 1e5f64.next_down()] {
            let x = a / (a + b);
            let center = Beta(1e5, b).pdf(x);
            assert!((Beta(a, b).pdf(x) / center - 1.).abs() < 1e-9);
        }
    }
}

#[cfg(feature = "rand")]
#[test]
fn asymmetric_pdf_keeps_the_small_complement() {
    let b = 2f64.powi(56);
    let d = Beta(1., b);
    let p = d.pdf_vec(&[0., 1. / b, 1.]);
    assert!((p[0] / b - 1.).abs() < 1e-13);
    assert!((p[1] / b - (-1f64).exp()).abs() < 1e-13);
    assert_eq!(p[1], d.pdf(1. / b));
    assert_eq!(p[2], 0.);
}
