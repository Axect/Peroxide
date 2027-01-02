use peroxide::fuga::*;

#[test]
fn exact_polynomial_moments_in_both_directions() {
    for n in 1..=10 {
        let degree = n + usize::from(n % 2 == 0);
        for d in 0..=degree {
            for (a, b) in [(0., 1.), (1., 0.)] {
                let got = integrate(|x: f64| x.powi(d as i32), (a, b), NewtonCotes(n));
                assert!(
                    (got * (d + 1) as f64 - (b - a)).abs() < 2e-14,
                    "n={}, d={}: {}",
                    n,
                    d,
                    got
                );
            }
        }
    }
}

#[test]
fn ordered_samples_are_in_range_and_include_exact_endpoints() {
    for n in 1..=10 {
        for (a, b) in [(0.1, 0.4), (0.4, 0.1), (-1e308, 1e308), (1.2e308, 1.5e308)] {
            let calls = std::cell::RefCell::new(Vec::new());
            let y = newton_cotes_quadrature(
                |x| {
                    calls.borrow_mut().push(x);
                    1e-308
                },
                n,
                (a, b),
            );
            let points = calls.into_inner();
            assert_eq!(points.len(), n + 1);
            assert_eq!(points[0], a);
            assert_eq!(points[n], b);
            assert!(points
                .windows(2)
                .all(|p| if b > a { p[1] > p[0] } else { p[1] < p[0] }));
            assert!((y - (b * 1e-308 - a * 1e-308)).abs() < 2e-14);
        }
    }
}

#[test]
fn extreme_constant_and_odd_moments() {
    for n in 1..=10 {
        let v = integrate(|_| 1e308, (0., 1e-308), NewtonCotes(n));
        assert!((v - 1.).abs() < 1e-14);
        let z = integrate(|x: f64| x, (-1., 1.), NewtonCotes(n));
        assert!(z.abs() < 1e-14);
    }
}

#[test]
fn small_contributions_survive_cancellation_and_rescaling() {
    let h = 2f64.powi(500);
    let big = 2f64.powi(1000);
    let tiny = f64::from_bits(1 << 24);
    let expected = (4. / 3.) * 2f64.powi(-550);
    for v in [big, 1.] {
        let f = |x: f64| {
            let t = x / h;
            v * t + tiny * (1. - t * t)
        };
        let r = integrate(f, (-h, h), NewtonCotes(2));
        assert!((r / expected - 1.).abs() < 1e-13);
    }
}

#[test]
fn narrow_interval_does_not_lose_the_scaled_product() {
    let h = 2f64.powi(-1001);
    let big = 2f64.powi(1000);
    let small = 3. * 2f64.powi(-51);
    let f = |x: f64| {
        let t = x / h;
        big * t + small * (1. - t * t)
    };
    assert_eq!(
        integrate(f, (-h, h), NewtonCotes(2)),
        f64::from_bits(1 << 24)
    );
}

#[cfg(feature = "complex")]
#[test]
fn complex_components_keep_independent_scales() {
    let calls = std::cell::Cell::new(0);
    let z = integrate(
        |x: f64| {
            calls.set(calls.get() + 1);
            C64::new(1e308 * x * x, 1e-308 * x)
        },
        (0., 1.),
        NewtonCotes(4),
    );
    assert_eq!(calls.get(), 5);
    assert!((z.re / 1e308 - 1. / 3.).abs() < 1e-14);
    assert!((z.im / 1e-308 - 0.5).abs() < 1e-14);
}
