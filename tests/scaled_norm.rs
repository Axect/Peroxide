use peroxide::fuga::*;

#[test]
fn finite_norms_even_when_squares_are_out_of_range() {
    for scale in [1e200, 1e-200, 1e-160, 1e-300, 1.] {
        let mut v = vec![0.; 8195];
        v[0] = 3. * scale;
        v[8194] = -4. * scale;
        let m = matrix(v.clone(), 5, 1639, Col);
        let check = |x: f64| assert!((x / scale - 5.).abs() < 1e-13);
        check(m.norm(Norm::F));
        check(v.norm(Norm::L2));
        #[cfg(feature = "parallel")]
        {
            check(m.par_norm(Norm::F));
            check(v.par_norm(Norm::L2));
        }
    }
}

#[test]
fn tiny_terms_after_a_large_term() {
    let mut data = vec![1e192; 10001];
    data[0] = 1e200;
    let a = matrix(data, 1, 10001, Row);
    assert!((a.norm(Norm::F) / 1e200 - (1. + 1e-12f64).sqrt()).abs() < 1e-15);
}

#[test]
fn frobenius_nonfinite_and_zero() {
    assert_eq!(zeros(0, 3).norm(Norm::F), 0.);
    assert_eq!(zeros(4, 5).norm(Norm::F), 0.);
    let mut m = matrix(vec![f64::INFINITY, 1.], 2, 1, Row);
    assert_eq!(m.norm(Norm::F), f64::INFINITY);
    m[(1, 0)] = f64::NAN;
    assert!(m.norm(Norm::F).is_nan());
}
