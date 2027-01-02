use std::cell::Cell;
use std::f64::consts::{E, FRAC_PI_2, PI};

use peroxide::fuga::*;

const TOL: f64 = 1e-10;

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() < TOL,
        "actual = {:.17e}, expected = {:.17e}, diff = {:.3e}",
        actual,
        expected,
        (actual - expected).abs()
    );
}

fn gk_methods(tol: f64) -> [Integral; 6] {
    [
        G7K15R(tol, 20),
        G10K21R(tol, 20),
        G15K31R(tol, 20),
        G20K41R(tol, 20),
        G25K51R(tol, 20),
        G30K61R(tol, 20),
    ]
}

#[test]
fn test_polynomial() {
    // int_0^1 x^3 dx = 1/4
    for m in gk_methods(1e-8) {
        let r: f64 = integrate(|x: f64| x.powi(3), (0.0, 1.0), m);
        assert_close(r, 0.25);
    }
}

#[test]
fn test_trig() {
    // int_0^1 cos x dx = sin(1)
    for m in gk_methods(1e-8) {
        let r: f64 = integrate(|x: f64| x.cos(), (0.0, 1.0), m);
        assert_close(r, 1f64.sin());
    }
    // int_0^pi sin x dx = 2
    for m in gk_methods(1e-8) {
        let r: f64 = integrate(|x: f64| x.sin(), (0.0, PI), m);
        assert_close(r, 2.0);
    }
}

#[test]
fn test_exponential() {
    // int_0^2 exp(x) dx = e^2 - 1
    for m in gk_methods(1e-8) {
        let r: f64 = integrate(|x: f64| x.exp(), (0.0, 2.0), m);
        assert_close(r, E * E - 1.0);
    }
}

#[test]
fn test_gaussian() {
    // int_0^1 exp(-x^2) dx = (sqrt(pi)/2) * erf(1) = 0.746824132812427...
    let expected = 0.746_824_132_812_427_f64;
    for m in gk_methods(1e-10) {
        let r: f64 = integrate(|x: f64| (-x * x).exp(), (0.0, 1.0), m);
        assert_close(r, expected);
    }
}

#[test]
fn test_rational_symmetric() {
    // int_{-1}^{1} 1 / (1 + x^2) dx = pi/2
    for m in gk_methods(1e-10) {
        let r: f64 = integrate(|x: f64| 1.0 / (1.0 + x * x), (-1.0, 1.0), m);
        assert_close(r, FRAC_PI_2);
    }
}

#[test]
fn test_oscillatory() {
    // int_0^{2 pi} sin(5 x) dx = 0
    // Target value is zero, so the relative-tolerance variants would not
    // converge; use the absolute-tolerance ones.
    let abs_methods = [
        G7K15(1e-10, 20),
        G10K21(1e-10, 20),
        G15K31(1e-10, 20),
        G20K41(1e-10, 20),
        G25K51(1e-10, 20),
        G30K61(1e-10, 20),
    ];
    for m in abs_methods {
        let r: f64 = integrate(|x: f64| (5.0 * x).sin(), (0.0, 2.0 * PI), m);
        assert_close(r, 0.0);
    }
}

#[test]
fn test_early_exit_on_low_degree_polynomials() {
    // A G_gK_k rule integrates polynomials of degree <= 2g - 1 exactly, so the
    // very first |G - K| check must pass and the whole integration must finish
    // with exactly k function evaluations (one interval, no subdivision).
    // Regression test for #93: the even-order rules (G10K21, G20K41, G30K61
    // and their R variants) never early-exited and subdivided to max_iter.
    use std::cell::Cell;
    let methods = [
        (G7K15(1e-8, 20), 15),
        (G10K21(1e-8, 20), 21),
        (G15K31(1e-8, 20), 31),
        (G20K41(1e-8, 20), 41),
        (G25K51(1e-8, 20), 51),
        (G30K61(1e-8, 20), 61),
        (G7K15R(1e-8, 20), 15),
        (G10K21R(1e-8, 20), 21),
        (G15K31R(1e-8, 20), 31),
        (G20K41R(1e-8, 20), 41),
        (G25K51R(1e-8, 20), 51),
        (G30K61R(1e-8, 20), 61),
    ];
    for (m, k) in methods {
        let count = Cell::new(0u32);
        let f = |x: f64| {
            count.set(count.get() + 1);
            x.powi(3)
        };
        let r: f64 = integrate(f, (0.0, 1.0), m);
        assert_close(r, 0.25);
        assert_eq!(
            count.get(),
            k,
            "{:?} did not early-exit on a cubic: {} evaluations instead of {}",
            m,
            count.get(),
            k
        );
    }
}

#[test]
fn shared_evaluations_match_the_independent_gauss_rule() {
    for method in gk_methods(1e-10) {
        let (g, k) = method.get_gauss_kronrod_order();
        let count = Cell::new(0);
        let f = |x: f64| (2. * x).sin() * (-x).exp();
        let r = gauss_kronrod_quadrature(
            |x| {
                count.set(count.get() + 1);
                f(x)
            },
            (-0.25, 2.),
            method.change_max_iter(0),
        );
        let separate = gauss_legendre_quadrature(f, g as usize, (-0.25, 2.));
        assert_eq!(count.get(), k as usize);
        assert!((r - separate).abs() < 2e-15);
    }
}

#[test]
fn legacy_gk_stops_when_midpoint_rounds_to_endpoint() {
    let calls = Cell::new(0);
    let r = gauss_kronrod_quadrature(
        |_: f64| {
            calls.set(calls.get() + 1);
            1.
        },
        (1., 1f64.next_up()),
        G7K15(0., 8),
    );
    assert_eq!(calls.get(), 15);
    assert!((r / f64::EPSILON - 1.).abs() < 1e-14);
}

#[test]
fn test_optimized_matches_reference_gauss_kronrod() {
    // Compare adaptive subdivision strategies sharing a panel evaluator.
    let f = |x: f64| (2.0 * x).sin() * (-x).exp();
    for m in gk_methods(1e-10) {
        let opt: f64 = gauss_kronrod_quadrature_optimized(f, (0.0, 2.0), m);
        let reference: f64 = gauss_kronrod_quadrature(f, (0.0, 2.0), m);
        assert!(
            (opt - reference).abs() < 1e-9,
            "{:?}: optimized = {:.17e}, reference = {:.17e}",
            m,
            opt,
            reference
        );
    }
}

#[test]
fn test_endpoint_independence() {
    let m = || G10K21R(1e-10, 20);
    let f = |x: f64| (-x).exp() + x.sin();
    let full: f64 = integrate(f, (0.0, 3.0), m());
    let left: f64 = integrate(f, (0.0, 1.7), m());
    let right: f64 = integrate(f, (1.7, 3.0), m());
    assert_close(full, left + right);
}

#[test]
fn test_infinite_intervals() {
    let inf = f64::INFINITY;
    type Case = (fn(f64) -> f64, (f64, f64), f64);
    let cases: [Case; 7] = [
        (|x| (-x * x).exp(), (-inf, inf), PI.sqrt()),
        (|x| (-x).exp(), (0.0, inf), 1.0),
        (|x| (-x).exp(), (3.0, inf), (-3f64).exp()),
        (|x| x.exp(), (-inf, -1.0), (-1f64).exp()),
        // Slowly decaying
        (|x| 1.0 / (1.0 + x * x), (-inf, inf), PI),
        (|x| 1.0 / (x * x), (2.0, inf), 0.5),
        // Reversed
        (|x| (-x).exp(), (inf, 0.0), -1.0),
    ];
    for (f, interval, expected) in cases {
        for m in gk_methods(1e-10) {
            assert_close(integrate(f, interval, m), expected);
            assert_close(gauss_kronrod_quadrature(f, interval, m), expected);
        }
        assert_close(integrate(f, interval, G7K15(1e-12, 20)), expected);
    }
    assert_eq!(integrate(|x: f64| x, (inf, inf), G7K15(1e-8, 20)), 0.0);
}

#[test]
fn test_infinite_interval_propagates_non_finite_values() {
    // NaN only far from the origin, and everywhere
    let fs: [fn(f64) -> f64; 2] = [|x| x.exp() * (-x * x).exp(), |_| f64::NAN];
    for f in fs {
        for m in [G7K15R(1e-8, 50), G7K15(1e-8, 50)] {
            let interval = (0.0, f64::INFINITY);
            assert!(integrate(f, interval, m).is_nan());
            assert!(gauss_kronrod_quadrature(f, interval, m).is_nan());
        }
    }
}

#[test]
fn test_values_close_to_overflow() {
    for m in gk_methods(1e-10) {
        let r = integrate(
            |x: f64| 1e308 / (1.0 + x) / (1.0 + x),
            (0.0, f64::INFINITY),
            m,
        );
        assert_close(r / 1e308, 1.0);
        assert_close(integrate(|_: f64| 1e308, (0.0, 1.0), m) / 1e308, 1.0);
    }
}

#[test]
#[should_panic(expected = "NaN")]
fn test_infinite_interval_rejects_nan_bound() {
    integrate(
        |x: f64| (-x * x).exp(),
        (f64::NAN, f64::INFINITY),
        G7K15(1e-8, 20),
    );
}

#[cfg(feature = "complex")]
#[test]
fn test_infinite_interval_complex() {
    // Fourier transform of a Gaussian
    let f = |x: f64| C64::new(0.0, 2.0 * x).exp() * (-x * x).exp();
    let interval = (f64::NEG_INFINITY, f64::INFINITY);
    let r: C64 = integrate(f, interval, G15K31(1e-12, 20));
    assert_close(r.re, PI.sqrt() / E);
    assert_close(r.im, 0.0);
}

#[test]
fn test_qags_singularities() {
    let inf = f64::INFINITY;
    type Case = (fn(f64) -> f64, (f64, f64), f64);
    let cases: [Case; 12] = [
        (|x| 1.0 / x.sqrt(), (0.0, 1.0), 2.0),
        (|x| x.ln() / x.sqrt(), (0.0, 1.0), -4.0),
        (|x| x.powf(-0.9), (0.0, 1.0), 10.0),
        // At the upper end, at both ends, and away from 0
        (|x| 1.0 / (1.0 - x).sqrt(), (0.0, 1.0), 2.0),
        (|x| 1.0 / (x * (1.0 - x)).sqrt(), (0.0, 1.0), PI),
        (|x| 1.0 / (x - 1.0).sqrt(), (1.0, 2.0), 2.0),
        // Reversed
        (|x| 1.0 / x.sqrt(), (1.0, 0.0), -2.0),
        // Slowly decaying
        (|x| x.powf(-1.5), (1.0, inf), 2.0),
        (|x| (-x).exp() / x.sqrt(), (0.0, inf), 1.772453850905516),
        // Smooth, oscillating, and with a jump
        (|x| (-x * x).exp(), (-inf, inf), 1.772453850905516),
        (|x| (50.0 * x).sin(), (0.0, 3.0), 0.006014983870432491),
        (|x| if x < 0.3 { 0.0 } else { 1.0 }, (0.0, 1.0), 0.7),
    ];
    for (f, interval, expected) in cases {
        for m in [QAGSR(1e-10, 100), QAGS(1e-10, 100)] {
            assert_close(integrate(f, interval, m), expected);
            assert_close(gauss_kronrod_quadrature(f, interval, m), expected);
        }
    }
}

#[test]
fn test_qags_limits() {
    let count = Cell::new(0);
    let f = |x: f64| {
        count.set(count.get() + 1);
        1.0 / x
    };
    // Diverges: 21 evaluations for the first interval, and 42 for each bisection
    let r: f64 = gauss_kronrod_quadrature_optimized(f, (0.0, 1.0), QAGS(1e-10, 10));
    assert!(r.is_finite());
    assert_eq!(count.get(), 21 + 9 * 42);

    let r = integrate(|_: f64| f64::NAN, (0.0, 1.0), QAGS(1e-10, 100));
    assert!(r.is_nan());
    assert_eq!(integrate(|_: f64| 0.0, (0.0, 1.0), QAGSR(1e-10, 100)), 0.0);

    // Empty interval at a singularity
    let f = |x: f64| 1.0 / x.sqrt();
    assert_eq!(integrate(f, (0.0, 0.0), QAGS(1e-10, 100)), 0.0);
    assert_eq!(
        gauss_kronrod_quadrature(f, (0.0, 0.0), QAGS(1e-10, 100)),
        0.0
    );

    // Every limit
    for limit in (0..50).chain([u32::MAX]) {
        for m in [QAGS(1e-10, limit), QAGSR(1e-10, limit)] {
            let r = integrate(|x: f64| 1.0 / (x * (1.0 - x)).sqrt(), (0.0, 1.0), m);
            let tol = if limit < 20 { 1.0 } else { 1e-9 };
            assert!((r - PI).abs() < tol, "limit {}: {}", limit, r);
        }
    }
}

#[test]
fn test_qags_close_to_overflow() {
    let m = QAGSR(1e-10, 100);
    assert_close(integrate(|_: f64| 1e308, (0.0, 1.0), m) / 1e308, 1.0);

    // Only the error estimate overflows
    let r = integrate(|x: f64| 1e308 * (1000.0 * (x - 0.48)).tanh(), (0.0, 1.0), m);
    assert_close(r / 1e308, 0.04);

    // The sum of the ends overflows, and then their difference
    let r = integrate(|x: f64| 1.0 / x, (1e308, 1.5e308), m);
    assert_close(r, 1.5f64.ln());
    let r = integrate(|x: f64| (x / 1e308).powi(2) / 1e308, (-1e308, 1e308), m);
    assert_close(r, 2.0 / 3.0);
}

#[cfg(feature = "complex")]
#[test]
fn test_qags_complex() {
    // Fresnel integrals. Reference values from scipy
    let f = |x: f64| C64::new(0.0, x).exp() / x.sqrt();
    let r: C64 = integrate(f, (0.0, 1.0), QAGSR(1e-12, 100));
    assert_close(r.re, 1.809048475800544);
    assert_close(r.im, 0.620536603446763);
}

fn count_evaluations(
    f: impl Fn(f64) -> f64,
    interval: (f64, f64),
    method: Integral,
) -> (f64, usize) {
    let count = Cell::new(0usize);
    let g = |x: f64| {
        count.set(count.get() + 1);
        f(x)
    };
    let result = integrate(g, interval, method);
    (result, count.get())
}

#[test]
fn test_tolerance_below_rounding_errors() {
    // These used to bisect up to 2^20 times
    for m in gk_methods(1e-16) {
        let (s, n) = count_evaluations(|x| x.powi(3), (-1.0, 1.1), m);
        assert_close(s, (1.1f64.powi(4) - 1.0) / 4.0);
        assert!(n < 1000, "{:?}: {} evaluations", m, n);
        // The integral is 0, so the relative tolerance is as well
        let (s, n) = count_evaluations(f64::sin, (0.0, 2.0 * PI), m);
        assert_close(s, 0.0);
        assert!(n < 1000, "{:?}: {} evaluations", m, n);
        let (s, n) = count_evaluations(|x| 1.0 / (1e-6 + x * x), (-1.0, 1.0), m);
        assert!((s / (2e3 * 1e3f64.atan()) - 1.0).abs() < 1e-14);
        assert!(n < 10000, "{:?}: {} evaluations", m, n);
    }
}

#[test]
fn test_tails_do_not_need_relative_precision() {
    let inf = f64::INFINITY;
    for m in gk_methods(1e-10) {
        for interval in [(-10.0, 10.0), (-inf, inf)] {
            let (s, n) = count_evaluations(|x| (-x * x).exp(), interval, m);
            assert_close(s, PI.sqrt());
            assert!(n < 1000, "{:?}, {:?}: {} evaluations", interval, m, n);
        }
    }
}

#[test]
fn test_reversed_interval() {
    // Reversed intervals used to be never bisected
    for m in gk_methods(1e-12) {
        let forward: f64 = integrate(|x: f64| (50.0 * x).cos(), (0.0, 1.0), m);
        let backward: f64 = integrate(|x: f64| (50.0 * x).cos(), (1.0, 0.0), m);
        assert_close(forward, 50f64.sin() / 50.0);
        assert_close(backward, -forward);
    }
}

#[test]
fn test_error_after_a_large_cancelled_estimate() {
    // The first estimate is dominated by a peak that is much larger than the integral
    let f = |x: f64| 1e12 * (50.0 * PI * x).cos() + x.sqrt();
    for m in gk_methods(1e-6) {
        let s: f64 = integrate(f, (0.0, 1.0), m);
        assert!((s - 2.0 / 3.0).abs() < 1e-2, "{:?}: {}", m, s);
    }
}

#[test]
fn test_isolated_non_finite_value() {
    // The midpoint is a node, but not after the first bisection
    let f = |x: f64| if x == 0.5 { f64::NAN } else { x };
    for m in gk_methods(1e-10) {
        assert_close(integrate(f, (0.0, 1.0), m), 0.5);
    }
}

#[test]
fn test_error_estimate_around_a_kink() {
    // Gauss and Kronrod sums agree by chance for some positions of the kink
    for tol in [1e-4, 1e-6, 1e-8] {
        for m in gk_methods(tol) {
            let missed = (0..1000)
                .map(|i| (i as f64 + 0.1234) / 1000.0)
                .filter(|&c| {
                    let s: f64 = integrate(|x: f64| (x - c).abs(), (0.0, 1.0), m);
                    let exact = (c * c + (1.0 - c) * (1.0 - c)) / 2.0;
                    (s - exact).abs() > tol * exact
                })
                .count();
            assert!(missed < 40, "{:?}: {} of 1000", m, missed);
        }
    }
}

#[test]
fn test_oscillation_close_to_overflow() {
    // The integral of |f| over the weights overflows, but not the integral of f
    let exact = 1.7e308 * (50f64.sin() / 50.0);
    for m in gk_methods(1e-10) {
        let s: f64 = integrate(|x: f64| 1.7e308 * (50.0 * x).cos(), (0.0, 1.0), m);
        assert!((s / exact - 1.0).abs() < 1e-9, "{:?}: {:e}", m, s);
    }
}

#[test]
fn test_huge_values_and_bounds() {
    for m in gk_methods(1e-10) {
        // The integral of |f| overflows
        let f = |x: f64| if x < 0.3 { -6e307 } else { 6e307 };
        let s: f64 = integrate(f, (-2.0, 2.0), m);
        assert!((s / (-0.6 * 6e307) - 1.0).abs() < 1e-5, "{:?}: {:e}", m, s);
        // a + b or b - a overflows
        assert_close(
            integrate(|x: f64| 1.0 / x, (1e308, 1.1e308), m),
            1.1f64.ln(),
        );
        let f = |x: f64| 1e-308 * (x / 1e308).cos();
        assert_close(
            integrate(f, (-1e308, 1.5e308), m),
            1f64.sin() + 1.5f64.sin(),
        );
    }
}

#[test]
fn test_noise_does_not_exhaust_memory() {
    // Every subinterval would need more bisections, up to 2^40 in total
    let noise = |x: f64| ((x * 1e6).sin() * 43758.5453).fract();
    let (s, n) = count_evaluations(noise, (0.0, 1.0), G7K15(1e-12, 40));
    assert!(s.is_finite());
    assert!(n < 40_000_000, "{} evaluations", n);
}

#[test]
fn test_tiny_interval() {
    for i in [1, 3] {
        let a = f64::from_bits((1 << 52) + i);
        let b = f64::from_bits(a.to_bits() + 2);
        let s: f64 = integrate(|_: f64| 1e307, (a, b), G7K15R(1e-10, 20));
        assert!(
            (s / ((b - a) * 1e307) - 1.0).abs() < 1e-12,
            "{}: {:e}",
            i,
            s
        );
    }
}

#[test]
fn test_newton_cotes_away_from_zero() {
    // The interpolating polynomial used to lose all digits on these intervals
    for (a, b) in [
        (1f64, 2f64),
        (10f64, 11f64),
        (-101f64, -100f64),
        (2f64, 1f64),
    ] {
        let exact = a.cos() - b.cos();
        for n in [8, 10, 12] {
            let r: f64 = integrate(|x: f64| x.sin(), (a, b), NewtonCotes(n));
            assert!(
                (r - exact).abs() < 1e-10,
                "({}, {}), n = {}: {:e}",
                a,
                b,
                n,
                r - exact
            );
        }
    }
}

#[test]
fn test_newton_cotes_stays_in_the_interval() {
    // 0.25 - 0.15 is less than 0.1, where the square root is NaN
    let f = |x: f64| (x - 0.1).sqrt() + (0.4 - x).sqrt();
    for interval in [(0.1, 0.4), (0.4, 0.1)] {
        for n in 1..12 {
            let r: f64 = integrate(f, interval, NewtonCotes(n));
            assert!(r.is_finite(), "{:?}, n = {}", interval, n);
        }
    }
}

#[test]
fn test_gauss_legendre_is_exact_to_rounding() {
    // The previous tables contained transcription errors in the 11- and 12-point rules, including a
    // node error of about 1e-4
    for n in 2..=30 {
        for d in 0..2 * n {
            let r: f64 = integrate(|x: f64| x.powi(d as i32), (0.0, 1.0), GaussLegendre(n));
            let error = (r * (d + 1) as f64 - 1.0).abs();
            // x^d amplifies the rounding of the nodes
            let tol = (d + 4) as f64 * f64::EPSILON;
            assert!(error < tol, "n = {}, degree {}: {:e}", n, d, error);
        }
    }
}

#[test]
fn test_zero_span() {
    let unused = |_: f64| -> f64 { panic!("f must not be evaluated") };
    for method in [
        GaussLegendre(5),
        NewtonCotes(4),
        G7K15(1e-10, 20),
        QAGS(1e-10, 20),
    ] {
        let r: f64 = integrate(unused, (1.5, 1.5), method);
        assert_eq!(r, 0.0, "{:?}", method);
    }
    let inv = |x: f64| 1.0 / x;
    let r: f64 = gauss_legendre_quadrature(inv, 5, (0.0, 0.0));
    assert_eq!(r, 0.0);
    let r: f64 = gauss_kronrod_quadrature(inv, (0.0, 0.0), G7K15(1e-10, 20));
    assert_eq!(r, 0.0);
    let r: f64 = kronrod_quadrature(inv, 15, (0.0, 0.0));
    assert_eq!(r, 0.0);
    // Newton-Cotes has no zero without evaluating f, and used to panic
    let r: f64 = newton_cotes_quadrature(|x: f64| x * x, 4, (1.5, 1.5));
    assert_eq!(r, 0.0);
    let r: f64 = newton_cotes_quadrature(inv, 4, (0.0, 0.0));
    assert!(r.is_nan());
}

#[test]
fn test_gauss_legendre_huge_bounds() {
    // b - a overflows, but the integral doesn't
    let (a, b) = (-1.5e308, 1.5e308);
    let f = |x: f64| if x.abs() <= 1.5e308 { 1e-10 } else { f64::NAN };
    let exact = 1e-10 * 1.5e308 * 2.0;
    let r: f64 = integrate(f, (a, b), GaussLegendre(5));
    assert!((r / exact - 1.0).abs() < 1e-14, "{:e}", r);
    let r: f64 = kronrod_quadrature(f, 15, (a, b));
    assert!((r / exact - 1.0).abs() < 1e-14, "{:e}", r);
}

#[test]
fn test_gauss_kronrod_bisection_with_huge_bounds() {
    // a + b overflows, so the midpoint used to be infinite
    let a = 2f64.powi(1023);
    let (b, mid) = (1.5 * a, 1.25 * a);
    let f = |x: f64| {
        assert!(x.is_finite() && a <= x && x <= b, "x = {:e}", x);
        if x < mid {
            0.0
        } else {
            1.0
        }
    };
    let exact = 2f64.powi(1021);
    for r in [
        gauss_kronrod_quadrature(f, (a, b), G7K15(1e-10, 4)),
        gauss_kronrod_quadrature_optimized(f, (a, b), G7K15(1e-10, 4)),
    ] {
        let r: f64 = r;
        assert!((r / exact - 1.0).abs() < 1e-14, "{:e}", r);
    }
}
