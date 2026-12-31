use peroxide::fuga::*;

#[test]
fn signed_tolerances() {
    assert!(!nearly_eq(1., -1.));
    assert!(nearly_eq(-1e-9, 1e-9));
    assert!(nearly_eq(-1e8, -1e8 - 1.));
    assert!(!nearly_eq(f64::MAX, -f64::MAX));
    assert!(nearly_eq(f64::INFINITY, f64::INFINITY));
    assert!(!nearly_eq(f64::INFINITY, f64::NEG_INFINITY));
    assert!(!nearly_eq(f64::NAN, f64::NAN));
}

#[test]
fn shape_and_sign_matter_in_both_layouts() {
    let a = ml_matrix("1 2; 3 4");
    for m in [&a, &a.change_shape()] {
        assert_eq!(&a, m);
        assert_ne!(*m, ml_matrix("1 -2; 3 4"));
        assert_ne!(*m, ml_matrix("1 2 3; 4 5 6"));
        assert!(!ml_matrix("1 2; -2 1").is_symmetric());
    }
    assert_ne!(zeros(0, 2), zeros(0, 3));
    assert_ne!(ml_matrix("1 2"), ml_matrix("1 2 3"));
}

#[cfg(feature = "complex")]
#[test]
fn symmetry_checks_both_components_without_conjugating() {
    let z = C64::new(1., 2.);
    let a = cmatrix(vec![z; 4], 2, 2, Col);
    assert!(a.is_symmetric());
    for v in [z.conj(), -z.conj(), -z] {
        let mut b = a.change_shape();
        b[(0, 1)] = v;
        assert_ne!(a, b);
        assert!(!b.is_symmetric());
    }
}
