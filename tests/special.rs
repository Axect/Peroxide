use peroxide::fuga::{LambertWAccuracyMode::*, *};
use std::f64::consts::{LN_2, PI};

#[test]
fn lambert_w_test() {
    assert_eq!(lambert_w0(1.0, Precise), 0.567143290409784);
    assert!(nearly_eq(lambert_w0(1.0, Simple), 0.567143290409784));
}

#[test]
fn lower_gamma_tail_for_large_shapes() {
    // Regularized lower incomplete gamma, mpmath at 70 decimal digits.
    for (a, x, expected) in [
        (100., 10., 5.3985897281395815e-63),
        (100.5, 35., 1.5466988642999386e-19),
        (1000., 250., 7.699989995931592e-279),
        (1000., 800., 5.501419776179228e-12),
        (30000., 24000., 3.369228095221868e-304),
    ] {
        let p = inc_gamma(a, x);
        assert!(
            (p / expected - 1.).abs() < 3e-12,
            "a={}, x={}, p={}",
            a,
            x,
            p
        );
    }
    let a = 131200f64;
    let x = 0.9 * a;
    let p = inc_gamma(a, x);
    let q = inc_gamma(a, x.next_up());
    assert!(p > 0. && q >= p && (q / p - 1.).abs() < 1e-8);
    assert_eq!(inc_gamma(1000., 0.), 0.);
    assert_eq!(inc_gamma(1000., 1.), 0.);
}

#[test]
fn test_gamma_poles_and_undefined() {
    // Gamma(0) approaches infinity
    assert!(gamma(0.0).is_infinite());
    assert!(gamma(0.0).is_sign_positive());

    // Gamma(-0.0) diverges to negative infinity: tgamma(+0.0) is +inf and
    // tgamma(-0.0) is -inf in C99, and `z == 0.0` matches both zeros.
    assert!(gamma(-0.0).is_infinite());
    assert!(gamma(-0.0).is_sign_negative());

    // Gamma for negative integers is mathematically undefined (diverges)
    assert!(gamma(-1.0).is_nan());
    assert!(gamma(-2.0).is_nan());
    assert!(gamma(-10.0).is_nan());

    // Log-Gamma goes to positive infinity for all poles
    assert!(ln_gamma(0.0).is_infinite());
    assert!(ln_gamma(-1.0).is_infinite());
    assert!(ln_gamma(-10.0).is_infinite());
    assert!(ln_gamma(-0.0).is_infinite());
    assert!(ln_gamma(-0.0).is_sign_positive());
}

#[test]
fn test_gamma_integer_fast_path() {
    // Standard small factorials: Gamma(n) = (n-1)!
    assert_eq!(gamma(1.0), 1.0); // 0!
    assert_eq!(gamma(2.0), 1.0); // 1!
    assert_eq!(gamma(4.0), 6.0); // 3!
    assert_eq!(gamma(5.0), 24.0); // 4!
    assert_eq!(gamma(10.0), 362_880.0); // 9!

    // Wolfram Alpha high-precision check (21!)
    // f64 can exactly represent this without precision loss
    assert_eq!(gamma(22.0), 51_090_942_171_709_440_000.0);

    // Maximum limit of f64 float representation (~171.6)
    // Ensure it doesn't panic on overflow, but correctly yields Infinity
    assert!(gamma(172.0).is_infinite());
}

#[test]
fn test_gamma_positive_floats() {
    let sqrt_pi = PI.sqrt();

    // Gamma(0.5) = sqrt(PI)
    assert!(nearly_eq(gamma(0.5), sqrt_pi));

    // Gamma(1.5) = 0.5 * sqrt(PI)
    assert!(nearly_eq(gamma(1.5), 0.5 * sqrt_pi));

    // Gamma(2.5) = 1.329340388179...
    assert!(nearly_eq(gamma(2.5), 0.75 * sqrt_pi));
}

#[test]
fn test_gamma_negative_floats_reflection() {
    let sqrt_pi = PI.sqrt();

    // Gamma(-0.5) = -2 * sqrt(PI)
    // This validates that .abs() is NOT used on the sine in gamma_approx
    assert!(nearly_eq(gamma(-0.5), -2.0 * sqrt_pi));
    assert!(gamma(-0.5).is_sign_negative());

    // Gamma(-1.5) = (4/3) * sqrt(PI)
    assert!(nearly_eq(gamma(-1.5), (4.0 / 3.0) * sqrt_pi));
    assert!(gamma(-1.5).is_sign_positive());

    // Gamma(-2.5) = -(8/15) * sqrt(PI)
    assert!(nearly_eq(gamma(-2.5), -(8.0 / 15.0) * sqrt_pi));
    assert!(gamma(-2.5).is_sign_negative());
}

#[test]
fn test_ln_gamma_consistency() {
    // ln_gamma(x) should equal ln(|Gamma(x)|) across the board
    let test_values = vec![0.5, 1.5, 2.5, 10.5];

    for &val in &test_values {
        let expected = gamma(val).ln();
        let actual = ln_gamma(val);
        assert!(
            nearly_eq(expected, actual),
            "Failed at positive float: val={}, expected={}, actual={}",
            val,
            expected,
            actual
        );
    }

    // Test Negative Floats to ensure `.abs()` prevents NaN
    let negative_test_values = vec![-0.5, -1.5, -2.5, -10.5];

    for &val in &negative_test_values {
        let expected = gamma(val).abs().ln();
        let actual = ln_gamma(val);
        assert!(
            nearly_eq(expected, actual),
            "Failed at negative float: val={}, expected={}, actual={}",
            val,
            expected,
            actual
        );
    }
}

#[test]
fn test_ln_gamma_exact_at_small_integers() {
    // Gamma(1) = Gamma(2) = 1, so the log is exactly zero. The Lanczos series on
    // its own lands near -5e-12 here, and that leaks into any caller that forms a
    // difference of log-gammas, such as a log-space binomial coefficient.
    assert_eq!(ln_gamma(1.0), 0.0);
    assert_eq!(ln_gamma(2.0), 0.0);

    // Reference values computed with mpmath at 40 digits, rounded to f64. The
    // tolerance is tight enough to fail if the integer path is removed, since the
    // Lanczos series alone is only good to about 4e-13 relative here.
    let cases: [(f64, f64); 3] = [
        (3.0, LN_2),
        (16.0, 27.89927138384089),
        (23.0, 48.47118135183523),
    ];

    for &(z, expected) in &cases {
        let got = ln_gamma(z);
        let rel = (got - expected).abs() / expected.abs();
        assert!(
            rel < 1e-14,
            "ln_gamma({}) = {}, expected {}, relative error {:e}",
            z,
            got,
            expected,
            rel
        );
    }
}

#[test]
fn test_ln_gamma_against_reference() {
    // Independent reference values (mpmath, 40 digits, rounded to f64).
    // Comparing ln_gamma(x) with gamma(x).abs().ln(), as test_ln_gamma_consistency
    // does, is not an independent reference because the implementations share
    // approximation components, so these pin the actual values instead. Note
    // nearly_eq compares magnitudes and cannot catch a sign flip, hence the
    // explicit signed comparison.
    let cases: [(f64, f64); 8] = [
        (0.5, 0.5723649429247001),
        (1.5, -0.12078223763524522),
        (2.5, 0.2846828704729192),
        (10.5, 13.940625219403763),
        (-0.5, 1.2655121234846454),
        (-1.5, 0.860047015376481),
        (-2.5, -0.056243716497674054),
        (-10.5, -15.147270590717842),
    ];

    for &(z, expected) in &cases {
        let got = ln_gamma(z);
        let tol = 1e-9 * expected.abs().max(1.0);
        assert!(
            (got - expected).abs() <= tol,
            "ln_gamma({}) = {}, expected {} (tolerance {:e})",
            z,
            got,
            expected,
            tol
        );
    }
}

fn assert_rel(name: &str, x: f64, got: f64, expected: f64, tol: f64) {
    let rel = ((got - expected) / expected).abs();
    assert!(
        rel <= tol,
        "{}({:e}) = {:e}, expected {:e}, relative error {:e} > {:e}",
        name,
        x,
        got,
        expected,
        rel,
        tol
    );
}

#[test]
fn gamma_full_double_accuracy() {
    // mpmath at 40 digits for the exact f64 inputs, rounded to f64. The neighbors
    // of the poles at -1 and -121 exercise the exact reduction of sin(pi x), and
    // -63.75... the reflection through Gamma(-x), since 1 - x would round across
    // the binade at 64.
    let cases: [(f64, f64); 12] = [
        (0.1, 9.51350769866873),
        (7.3, 1271.4236336639087),
        (63.8137, 9.151623481257362e86),
        (150.25, 1.3321507761951635e261),
        (171.5, 9.4833675668248e307),
        (1e-7, 9999999.422784435),
        (-0.999999999999, -1000022122209.9257),
        (-120.99999999999999, -8.693618595601721e-188),
        (-63.75000000000001, 9.918095987168064e-89),
        (-170.5, -3.3127395215386074e-308),
        (-1e-12, -1000000000000.5773),
        (-0.3, -4.326851108825193),
    ];
    for &(x, expected) in &cases {
        assert_rel("gamma", x, gamma(x), expected, 4e-15);
    }

    // Integer arguments return (n - 1)! rounded to f64.
    assert_eq!(gamma(100.0), 9.332621544394415e155);
    assert_eq!(gamma(171.0), 7.257415615307999e306);
}

#[test]
fn gamma_special_values() {
    assert_eq!(gamma(f64::INFINITY), f64::INFINITY);
    assert!(gamma(f64::NEG_INFINITY).is_nan());
    assert!(gamma(f64::NAN).is_nan());
    assert_eq!(gamma(171.7), f64::INFINITY);
    assert_eq!(gamma(1e10), f64::INFINITY);

    // Past x = -200, |Gamma| is below 1e-360 and underflows to a zero that keeps
    // the sign of Gamma: negative on (-251, -250), positive on (-252, -251).
    let a = gamma(-250.5);
    assert!(a == 0.0 && a.is_sign_negative());
    let b = gamma(-251.5);
    assert!(b == 0.0 && b.is_sign_positive());
}

#[test]
fn ln_gamma_full_double_accuracy() {
    // mpmath at 40 digits, rounded to f64, including points next to the zeros at
    // 1 and 2 where only relative accuracy is informative.
    let cases: [(f64, f64); 11] = [
        (1.0000000001, -5.772157125783244e-11),
        (1.999999999, -4.227843697573328e-10),
        (1.4616321449683622, -0.12148629053584961),
        (0.7, 0.26086724653166654),
        (3.2, 0.8854048271549091),
        (17.5, 32.08111489594735),
        (1e10, 220258509288.81058),
        (1e300, 6.897755278982137e302),
        (-100.3, -363.7662061826763),
        (-0.25, 1.589575312551186),
        (1e-300, 690.7755278982137),
    ];
    for &(x, expected) in &cases {
        assert_rel("ln_gamma", x, ln_gamma(x), expected, 2e-15);
    }

    // Four ulps above the pole at -17, where sin(pi x) needs exact reduction.
    let x = -17.0 + 4.0 * 2f64.powi(-48);
    assert!((ln_gamma(x) - -1.620303144379364).abs() < 2e-14);

    assert_eq!(ln_gamma(f64::INFINITY), f64::INFINITY);
    assert_eq!(ln_gamma(f64::NEG_INFINITY), f64::INFINITY);
    assert!(ln_gamma(f64::NAN).is_nan());
}

#[test]
fn gamma_branch_neighbors() {
    // Both f64 neighbors of each branch point (2^-30, -2^-30, -1/2 and the
    // power split at 140), against mpmath at 40 digits rounded to f64.
    let cases: [(f64, f64); 8] = [
        (9.313225746154784e-10, 1073741823.4227844),
        (9.313225746154787e-10, 1073741823.4227841),
        (-9.313225746154787e-10, -1073741824.5772154),
        (-9.313225746154784e-10, -1073741824.5772157),
        (-0.5000000000000001, -3.544907701811032),
        (-0.49999999999999994, -3.544907701811032),
        (139.99999999999997, 9.61572319693974e238),
        (140.00000000000003, 9.615723196942438e238),
    ];
    for &(x, expected) in &cases {
        assert_rel("gamma", x, gamma(x), expected, 4e-15);
    }
}

#[test]
fn ln_gamma_branch_neighbors() {
    // Both f64 neighbors of each branch point (-1/2, 1/2, 3/2, 5/2, 8 and 1e15).
    let cases: [(f64, f64); 12] = [
        (0.49999999999999994, 0.5723649429247002),
        (0.5000000000000001, 0.5723649429246999),
        (-0.5000000000000001, 1.2655121234846454),
        (-0.49999999999999994, 1.2655121234846454),
        (1.4999999999999998, -0.12078223763524523),
        (1.5000000000000002, -0.12078223763524522),
        (2.4999999999999996, 0.28468287047291885),
        (2.5000000000000004, 0.28468287047291946),
        (7.999999999999999, 8.525161361065413),
        (8.000000000000002, 8.525161361065418),
        (999999999999999.9, 3.3538776394910664e16),
        (1000000000000000.1, 3.353877639491067e16),
    ];
    for &(x, expected) in &cases {
        assert_rel("ln_gamma", x, ln_gamma(x), expected, 2e-15);
    }
}
