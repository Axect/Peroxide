use peroxide::fuga::*;

fn close(x: f64, y: f64) {
    assert!((x - y).abs() <= 1e-14 * y.abs(), "{:e} != {:e}", x, y);
}

/// Checks a norm for both layouts
fn check(a: &Matrix, kind: Norm, expected: f64) {
    close(a.norm(kind), expected);
    close(a.change_shape().norm(kind), expected);
    #[cfg(feature = "parallel")]
    {
        close(a.par_norm(kind), expected);
        close(a.change_shape().par_norm(kind), expected);
    }
}

#[test]
fn matrix_norms_with_negative_elements() {
    let a = ml_matrix("1 -5;-3 2");
    check(&a, Norm::F, 39f64.sqrt());
    check(&a, Norm::L1, 7f64);
    check(&a, Norm::LInf, 6f64);
    // Eigenvalues of A^T A: (39 +- sqrt(39^2 - 4 * 13^2)) / 2
    check(&a, Norm::L2, ((39f64 + 845f64.sqrt()) / 2f64).sqrt());
    check(&a, Norm::Lpq(1f64, 1f64), 11f64);
    check(&a, Norm::Lpq(2f64, 1f64), 10f64.sqrt() + 29f64.sqrt());
    check(
        &a,
        Norm::Lpq(1.5, 1.5),
        (1f64 + 5f64.powf(1.5) + 3f64.powf(1.5) + 2f64.powf(1.5)).powf(1f64 / 1.5),
    );
}

#[test]
fn matrix_norms_of_rectangular_matrices() {
    let a = ml_matrix("3 0 -4");
    let b = a.t();
    check(&a, Norm::L1, 4f64);
    check(&a, Norm::LInf, 7f64);
    check(&a, Norm::L2, 5f64);
    check(&b, Norm::L1, 7f64);
    check(&b, Norm::LInf, 4f64);
    check(&b, Norm::L2, 5f64);
}

#[test]
fn matrix_norms_of_extreme_elements() {
    for &s in [1e200, 1e-200].iter() {
        check(&(ml_matrix("3 0;0 -4") * s), Norm::L2, 4f64 * s);
    }
    for &kind in [Norm::L1, Norm::LInf, Norm::L2].iter() {
        assert_eq!(zeros(2, 3).norm(kind), 0f64);
        assert!(ml_matrix("1 NaN;3 4").norm(kind).is_nan());
        assert_eq!(
            matrix(vec![1f64, f64::NEG_INFINITY], 1, 2, Row).norm(kind),
            f64::INFINITY
        );
    }
}

#[test]
fn vector_lp_norm_with_negative_elements() {
    let v = vec![-1f64, 2f64, -2f64];
    close(v.norm(Norm::Lp(3f64)), 17f64.cbrt());
    #[cfg(feature = "parallel")]
    close(v.par_norm(Norm::Lp(3f64)), 17f64.cbrt());
}

#[cfg(feature = "complex")]
#[test]
fn complex_matrix_norms() {
    use peroxide::complex::matrix::cmatrix;

    // Absolute values: 5 1; 13 2
    let z = |re, im| C64::new(re, im);
    let data = vec![
        z(3f64, -4f64),
        z(0f64, 1f64),
        z(-5f64, 12f64),
        z(-2f64, 0f64),
    ];
    let a = cmatrix(data, 2, 2, Row);
    for m in [a.clone(), a.change_shape()].iter() {
        close(m.norm(Norm::F), 199f64.sqrt());
        close(m.norm(Norm::L1), 18f64);
        close(m.norm(Norm::LInf), 15f64);
        close(m.norm(Norm::Lpq(1f64, 1f64)), 21f64);
    }
}

#[cfg(feature = "O3")]
#[test]
fn reciprocal_condition_number() {
    // Row swaps are needed, and L1 norms are 8 and 1.5 for A and its inverse
    let a = ml_matrix("1 -2;-4 6");
    let rcond = 1f64 / (a.norm(Norm::L1) * a.inv().norm(Norm::L1));
    for m in [a.clone(), a.change_shape()].iter() {
        close(lapack_dgetrf(m).unwrap().get_cond().unwrap(), rcond);
    }

    for a in [ml_matrix("1 0;0 1;1 1"), ml_matrix("1 0 1;0 1 1")].iter() {
        assert!(lapack_dgetrf(a).unwrap().get_cond().is_none());
    }
}
