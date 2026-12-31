// These exact factor and panic contracts belong to the native algorithm.
#![cfg(not(feature = "O3"))]

use peroxide::fuga::*;
use peroxide::traits::matrix::SVD;

fn sample(m: usize, n: usize, shape: Shape) -> Matrix {
    let mut a = zeros_shape(m, n, shape);
    for i in 0..m {
        for j in 0..n {
            let (x, y) = (i as f64, j as f64);
            a[(i, j)] = (1.7 * x * x + 0.3 * y * y + 0.13 * x * y + 0.5).sin();
        }
    }
    a
}

fn max_abs_diff(a: &Matrix, b: &Matrix) -> f64 {
    assert_eq!((a.nrow(), a.ncol()), (b.nrow(), b.ncol()));
    let mut d = 0f64;
    for i in 0..a.nrow() {
        for j in 0..a.ncol() {
            let diff = (a[(i, j)] - b[(i, j)]).abs();
            assert!(diff.is_finite(), "non-finite difference at ({}, {})", i, j);
            d = d.max(diff);
        }
    }
    d
}

fn check(a: &Matrix, svd: &SVD<Matrix>, u_col: usize, vt_row: usize) {
    assert_eq!((svd.u.nrow(), svd.u.ncol()), (a.nrow(), u_col));
    assert_eq!((svd.vt.nrow(), svd.vt.ncol()), (vt_row, a.ncol()));
    assert_eq!((svd.u.layout(), svd.vt.layout()), (Col, Col));
    assert!(svd.s.windows(2).all(|w| w[0] >= w[1]));
    assert!(svd.s.iter().all(|&s| s >= 0f64));
    let tol = 1e-12 * (a.nrow().max(a.ncol()) as f64);
    assert!(max_abs_diff(&(&svd.u.t() * &svd.u), &eye(u_col)) < tol);
    assert!(max_abs_diff(&(&svd.vt * &svd.vt.t()), &eye(vt_row)) < tol);
    let usv = &(&svd.u * &svd.s_mat()) * &svd.vt;
    assert!(max_abs_diff(&usv, a) <= tol * svd.s[0]);
}

/// Row counts that aren't multiples of the rotation block, and enough columns for long sweeps
#[test]
fn svd_wave_full_thin_consistency() {
    for &(m, n) in &[
        (37, 23),
        (23, 37),
        (50, 50),
        (97, 96),
        (96, 97),
        (130, 9),
        (9, 130),
        (17, 1),
        (1, 17),
    ] {
        for shape in [Row, Col] {
            let a = sample(m, n, shape);
            let k = m.min(n);
            let full = a.svd();
            let thin = a.thin_svd();
            check(&a, &full, m, n);
            check(&a, &thin, k, k);
            // The thin factors are exactly the leading part of the full ones
            assert_eq!(full.s, thin.s);
            for i in 0..m {
                for j in 0..thin.u.ncol() {
                    assert_eq!(full.u[(i, j)], thin.u[(i, j)]);
                }
            }
            for i in 0..thin.vt.nrow() {
                for j in 0..n {
                    assert_eq!(full.vt[(i, j)], thin.vt[(i, j)]);
                }
            }
        }
    }
}

/// Scaling by a power of two is exact, so the factors must scale exactly
#[test]
fn svd_wave_extreme_scale_exact() {
    for &(m, n) in &[(12, 7), (7, 12), (9, 9)] {
        let a = sample(m, n, Col);
        let base = a.svd();
        for p in [-1000, 1000] {
            let f = 2f64.powi(p);
            let b = a.clone() * f;
            let svd = b.svd();
            let expected: Vec<f64> = base.s.iter().map(|s| s * f).collect();
            assert_eq!(svd.s, expected);
            assert_eq!(svd.u.into_vec(), base.u.clone().into_vec());
            assert_eq!(svd.vt.into_vec(), base.vt.clone().into_vec());
        }
    }
}

/// Singular values spanning hundreds of orders of magnitude must be recovered exactly
#[test]
fn svd_wave_small_singular_block() {
    let a = ml_matrix("0 1e-200 0;3 0 0;0 0 -2e-250");
    let at = a.t();
    for (b, svd) in [(&a, a.svd()), (&a, a.thin_svd()), (&at, at.svd())] {
        assert_eq!(svd.s, vec![3f64, 1e-200, 2e-250]);
        let usv = &(&svd.u * &svd.s_mat()) * &svd.vt;
        for i in 0..3 {
            for j in 0..3 {
                assert_eq!(usv[(i, j)], b[(i, j)]);
            }
        }
    }
}

#[test]
#[should_panic(expected = "NaN or infinity")]
fn svd_wave_rejects_nan() {
    let mut a = sample(4, 3, Row);
    a[(2, 1)] = f64::NAN;
    a.svd();
}
