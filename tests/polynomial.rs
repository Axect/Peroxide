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
