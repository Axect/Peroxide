// #[macro_use]
extern crate peroxide;
use peroxide::fuga::*;

#[test]
fn test_horner_division() {
    let a = Polynomial::new(vec![1f64, -4f64, 4f64, 3f64, -8f64, 4f64]);
    let b = Polynomial::new(vec![1f64, -2f64]);

    let (c, remainder) = a.horner_division(&b);
    assert_eq!(c.coef, vec![1f64, -2f64, 0f64, 3f64, -2f64]);
    assert_eq!(remainder, 0f64);
}

#[test]
fn test_translate_x() {
    let a = Polynomial::new(vec![1f64, -4f64, 4f64, 3f64, -8f64, 4f64]);
    let b = a.translate_x(-6);

    for i in -10..10 {
        assert_eq!(a.eval(i), b.eval(i - 6));
    }
}

#[test]
fn test_derivative_of_constant() {
    let d = poly(vec![3f64]).derivative();
    assert_eq!(d.coef, vec![0f64]);
    assert_eq!(d.eval(2), 0f64);
    assert_eq!(
        poly(vec![2f64, 1f64]).derivative().derivative().eval(2),
        0f64
    );
}

#[test]
fn test_translate_x_of_constant() {
    assert_eq!(poly(vec![3f64]).translate_x(2).coef, vec![3f64]);
}

#[test]
fn test_powi_exponents() {
    let a = poly(vec![1f64, 2f64]);
    assert_eq!(a.powi(0).coef, vec![1f64]);
    assert_eq!(a.powi(1).coef, vec![1f64, 2f64]);
    assert_eq!(a.powi(3).coef, vec![1f64, 6f64, 12f64, 8f64]);
}

#[test]
#[should_panic(expected = "negative powers")]
fn test_powi_negative_exponent() {
    let _ = poly(vec![1f64, 2f64]).powi(-1);
}

#[test]
fn test_division_by_constant() {
    let (q, r) = poly(vec![2f64, 4f64, 6f64]) / poly(vec![2f64]);
    assert_eq!(q.coef, vec![1f64, 2f64, 3f64]);
    assert_eq!(r.eval(5), 0f64);
}

#[test]
fn test_division_by_higher_degree() {
    let (q, r) = poly(vec![1f64, 2f64]) / poly(vec![1f64, 0f64, 0f64]);
    assert_eq!(q.eval(5), 0f64);
    assert_eq!(r.coef, vec![1f64, 2f64]);
}

#[test]
fn division_preserves_rounding_and_remainder_width() {
    // A fused subtraction would retain a nonzero residual here.
    let x = 1.0 + f64::EPSILON;
    let (q, r) = poly(vec![2.0 * x, x * x, -0.0]) / poly(vec![2.0, x, 0.0]);
    assert_eq!(q.coef, vec![x]);
    assert_eq!(r.coef.len(), 2);
    assert_eq!(r.coef[0].to_bits(), 0);
    assert_eq!(r.coef[1].to_bits(), (-0.0f64).to_bits());
}

#[test]
fn division_keeps_zero_terms_and_ieee_signs() {
    let (q, r) = poly(vec![-0.0, 0.0, -0.0, -0.0]) / poly(vec![2.0, 0.0]);
    assert_eq!(q.coef.len(), 3);
    assert_eq!(q.coef[0].to_bits(), (-0.0f64).to_bits());
    assert_eq!(q.coef[1].to_bits(), 0);
    assert_eq!(q.coef[2].to_bits(), (-0.0f64).to_bits());
    assert_eq!(r.coef[0].to_bits(), 0);

    let (q, r) = poly(vec![0.0, -0.0]) / poly(vec![-2.0]);
    assert_eq!(q.coef[0].to_bits(), (-0.0f64).to_bits());
    assert_eq!(q.coef[1].to_bits(), 0);
    assert_eq!(r.coef[0].to_bits(), 0);
}

#[test]
fn division_with_zero_leading_coefficient_uses_ieee_arithmetic() {
    let (q, r) = poly(vec![1.0, 2.0, 3.0]) / poly(vec![-0.0, 0.0]);
    assert_eq!(q.coef[0], f64::NEG_INFINITY);
    assert!(q.coef[1].is_nan());
    assert!(r.coef[0].is_nan());
}

#[test]
fn test_eval_vec_matches_eval_across_lane_boundaries() {
    let p = poly(vec![0.3, -1.7, 2.9, 0.1, -4.2]);
    for n in 0..=17 {
        let x: Vec<f64> = (0..n).map(|i| i as f64 * 0.37 - 1.3).collect();
        let y = p.eval_vec(x.clone());
        assert_eq!(y.len(), n);
        for (xi, yi) in x.iter().zip(&y) {
            assert_eq!(yi.to_bits(), p.eval(*xi).to_bits());
        }
    }
    let special = vec![
        0.,
        -0.,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        1.,
        2.,
        3.,
        -0.,
    ];
    for (&x, y) in special.iter().zip(p.eval_vec(special.clone())) {
        let v = p.eval(x);
        assert!(y.to_bits() == v.to_bits() || y.is_nan() && v.is_nan());
    }
    let c = poly(vec![2.5]);
    assert_eq!(c.eval_vec(vec![1.0; 9]), vec![2.5; 9]);
    assert!(Polynomial::default().eval_vec(vec![]).is_empty());
}

#[test]
fn test_translate_x_matches_repeated_horner_division() {
    for len in 1..=9 {
        let p = poly((0..len).map(|i| (i as f64 * 0.7).sin() + 0.2).collect());
        let d = poly(vec![1f64, 0.45]);
        let mut expected = vec![0f64; len];
        let mut q = p.clone();
        for slot in expected.iter_mut().rev() {
            if q.coef.len() == 1 {
                *slot = q.coef[0];
                break;
            }
            let (next, r) = q.horner_division(&d);
            *slot = r;
            q = next;
        }
        assert_eq!(p.translate_x(0.45).coef, expected);
    }
}

#[test]
fn test_powi_matches_repeated_product() {
    for len in [1usize, 2, 5, 127, 128, 130] {
        let p = poly((0..len).map(|i| 1.0 / (i as f64 + 1.5)).collect());
        let mut expected = poly(vec![1f64]);
        for n in 0..5 {
            assert_eq!(p.powi(n).coef, expected.coef);
            expected = expected * p.clone();
        }
    }
}

#[test]
fn paired_horner_matches_integrated_polynomial() {
    for n in 0..=17 {
        let p = poly((0..n).map(|i| (i as f64 + 0.25).cos()).collect());
        let integral = p.integral();
        for (a, b) in [(-0.2, 0.7), (1., -2.), (0., -0.), (0.5, 0.5)] {
            let expected = integral.eval(b) - integral.eval(a);
            assert_eq!(p.integrate((a, b)).to_bits(), expected.to_bits());
        }
    }
}

#[test]
fn test_special_polynomials_closed_forms() {
    assert_eq!(
        legendre_polynomial(4).coef,
        vec![4.375, 0.0, -3.75, 0.0, 0.375]
    );
    assert_eq!(
        legendre_polynomial(5).coef,
        vec![7.875, 0.0, -8.75, 0.0, 1.875, 0.0]
    );
    let p30 = legendre_polynomial(30);
    assert_eq!(p30.coef.len(), 31);
    assert!((p30.eval(1) - 1.0).abs() < 1e-6);
    assert!((p30.eval(-1) - 1.0).abs() < 1e-6);

    assert_eq!(
        hermite_polynomial(4).coef,
        vec![16.0, 0.0, -48.0, 0.0, 12.0]
    );
    assert_eq!(bessel_polynomial(3).coef, vec![15.0, 15.0, 6.0, 1.0]);
    assert_eq!(
        chebyshev_polynomial(4, SpecialKind::First).coef,
        vec![8.0, 0.0, -8.0, 0.0, 1.0]
    );
    assert_eq!(
        chebyshev_polynomial(3, SpecialKind::Second).coef,
        vec![8.0, 0.0, -4.0, 0.0]
    );
    let t = chebyshev_polynomial(12, SpecialKind::First);
    for k in 0..10 {
        let theta = k as f64 * 0.3;
        assert!((t.eval(theta.cos()) - (12.0 * theta).cos()).abs() < 1e-10);
    }
}

#[test]
fn test_lagrange_polynomial_reproduces_cubic() {
    let cubic = poly(vec![2.0, -1.0, 0.5, 3.0]);
    let x = vec![-1.0, 0.0, 1.5, 2.0, 3.0];
    let y = cubic.eval_vec(x.clone());
    let p = lagrange_polynomial(x, y);
    assert_eq!(p.coef.len(), 5);
    assert!(p.coef[0].abs() < 1e-12);
    for (a, b) in p.coef[1..].iter().zip(&cubic.coef) {
        assert!((a - b).abs() < 1e-12);
    }
}

#[test]
#[should_panic(expected = "distinct")]
fn test_lagrange_polynomial_repeated_nodes() {
    let _ = lagrange_polynomial(vec![0.0, 1.0, 1.0, 2.0], vec![1.0; 4]);
}
