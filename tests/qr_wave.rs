// Native backend only: the O3 backend returns a thin Q for tall input
#![cfg(not(feature = "O3"))]

use peroxide::fuga::*;
use peroxide::prelude::QR;

fn max_abs(m: &Matrix) -> f64 {
    m.as_slice().iter().fold(0f64, |acc, x| acc.max(x.abs()))
}

fn sample(m: usize, n: usize, shape: Shape) -> Matrix {
    let mut a = matrix(vec![0f64; m * n], m, n, shape);
    for i in 0..m {
        for j in 0..n {
            a[(i, j)] = ((3 * i + 7 * j + 1) % 11) as f64 - 5.0 + 0.25 * (i * j) as f64;
        }
    }
    a
}

/// Checks shapes, orthogonality of Q, exact zeros below the diagonal of R and A = QR,
/// all relative to the largest element of `a`
fn check_qr(a: &Matrix, qr: &QR<Matrix>) {
    let (m, n) = (a.nrow(), a.ncol());
    let (q, r) = (&qr.q, &qr.r);
    assert_eq!((q.nrow(), q.ncol()), (m, m));
    assert_eq!((r.nrow(), r.ncol()), (m, n));
    assert!(q
        .as_slice()
        .iter()
        .chain(r.as_slice().iter())
        .all(|x| x.is_finite()));

    let qtq = &q.t() * q;
    assert!(max_abs(&(qtq - eye(m))) < 1e-13 * m as f64);

    for i in 0..m {
        for j in 0..n.min(i) {
            assert_eq!(r[(i, j)], 0f64, "r[({}, {})] = {}", i, j, r[(i, j)]);
        }
    }

    let scale = max_abs(a).max(f64::MIN_POSITIVE);
    // Compare scaled values so the product neither overflows nor underflows
    let a_s = a.fmap(|x| x / scale);
    let r_s = r.fmap(|x| x / scale);
    assert!(max_abs(&(q * &r_s - a_s)) < 1e-13 * (m + n) as f64);
}

#[test]
fn qr_wave_reduces_evolving_r() {
    let a = ml_matrix("12 -51 4;6 167 -68; -4 24 -41");
    let qr = a.qr();
    check_qr(&a, &qr);

    let expected = ml_matrix("-14 -21 14; 0 -175 70; 0 0 -35");
    let q_expected = ml_matrix(
        "-0.8571428571428571 0.3942857142857143 0.3314285714285714;
         -0.4285714285714286 -0.9028571428571428 -0.03428571428571429;
          0.2857142857142857 -0.17142857142857143 0.9428571428571428",
    );
    for i in 0..3 {
        for j in 0..3 {
            assert!(
                (qr.r[(i, j)] - expected[(i, j)]).abs() < 1e-12,
                "r = {:?}",
                qr.r
            );
            assert!(
                (qr.q[(i, j)] - q_expected[(i, j)]).abs() < 1e-14,
                "q = {:?}",
                qr.q
            );
        }
    }
}

#[test]
fn qr_wave_rectangular_and_layouts() {
    for &(m, n) in &[(5, 3), (3, 5), (4, 4), (6, 1), (2, 6), (7, 7)] {
        let a_row = sample(m, n, Row);
        let a_col = a_row.change_shape();
        let qr_row = a_row.qr();
        let qr_col = a_col.qr();
        check_qr(&a_row, &qr_row);
        check_qr(&a_col, &qr_col);
        assert_eq!(qr_row.q.layout(), Row);
        assert_eq!(qr_row.r.layout(), Row);
        for i in 0..m {
            for j in 0..m {
                assert_eq!(qr_row.q[(i, j)], qr_col.q[(i, j)]);
            }
            for j in 0..n {
                assert_eq!(qr_row.r[(i, j)], qr_col.r[(i, j)]);
            }
        }
    }
}

#[test]
fn qr_wave_trivial_sizes() {
    let a = ml_matrix("-3");
    let qr = a.qr();
    assert_eq!(qr.q, eye(1));
    assert_eq!(qr.r, a);

    let a = ml_matrix("1 -2 3");
    let qr = a.qr();
    assert_eq!(qr.q, eye(1));
    assert_eq!(qr.r.as_slice(), &[1f64, -2f64, 3f64]);
}

#[test]
fn qr_wave_zero_and_rank_deficient() {
    let a = zeros(4, 3);
    let qr = a.qr();
    check_qr(&a, &qr);
    assert_eq!(qr.q, eye(4));
    assert!(qr.r.as_slice().iter().all(|&x| x == 0f64));

    // Zero first column, then identical columns
    let a = ml_matrix("0 1 1 2; 0 2 2 -1; 0 -3 -3 4; 0 4 4 0");
    let qr = a.qr();
    check_qr(&a, &qr);
    assert_eq!(qr.r[(0, 0)], 0f64);
    // The third column equals the second one, so it has no component beyond Q[:, ..2]
    assert!(qr.r[(2, 2)].abs() < 1e-14 * max_abs(&a));

    // Already upper triangular: reflections are skipped and R keeps signed values
    let a = ml_matrix("2 -1 3; 0 -4 5; 0 0 -6");
    let qr = a.qr();
    check_qr(&a, &qr);
    assert_eq!(qr.q, eye(3));
    assert_eq!(qr.r, a);
}

#[test]
fn qr_wave_extreme_scales() {
    for &scale in &[1e-300, 1e-160, 1e160, 1e300] {
        let a = sample(5, 4, Col).fmap(|x| x * scale);
        let qr = a.qr();
        check_qr(&a, &qr);
        let diag_ref = sample(5, 4, Col).qr();
        for j in 0..4 {
            let rel = qr.r[(j, j)] / scale / diag_ref.r[(j, j)] - 1f64;
            assert!(rel.abs() < 1e-13, "scale {}: rel {}", scale, rel);
        }
    }
}

#[test]
fn qr_wave_no_intermediate_overflow() {
    // tau·(v·x) = 1.92e308 overflows, but R is finite
    let a_row = ml_matrix("3 1.2e308;4 0");
    for a in [a_row.clone(), a_row.change_shape()] {
        let qr = a.qr();
        check_qr(&a, &qr);
        let expected = [-5f64, -7.2e307, 0f64, -9.6e307];
        for (i, e) in expected.iter().enumerate() {
            let x = qr.r[(i / 2, i % 2)];
            assert!((x - e).abs() <= 1e-15 * e.abs(), "r = {:?}", qr.r);
        }
        assert!((qr.q[(0, 0)] + 0.6).abs() < 1e-15);
        assert!((qr.q[(1, 0)] + 0.8).abs() < 1e-15);
    }
}
