extern crate peroxide;
#[allow(unused_imports)]
use peroxide::fuga::*;
use peroxide::traits::matrix::SVD;

#[test]
fn test_solve_mat() {
    // Complete pivoting swaps the columns 0 and 1, and then 1 and 2
    let a = ml_matrix("1 9 2;3 1 8;4 2 1");
    let x = ml_matrix("1 -2;3 4;-5 6");
    let b = &a * &x;
    for a in [a.clone(), a.change_shape()] {
        for sk in [LU, WAZ] {
            assert_eq!(a.solve_mat(&b, sk), x);
        }
    }

    for n in 1..=10 {
        let a = svd_sample(n, n, Row);
        let x = svd_sample(n, 3, Col);
        let diff = a.solve_mat(&(&a * &x), LU) - x;
        assert!(diff.norm(Norm::F) < 1e-10, "n = {}", n);
    }
}

#[cfg(feature = "complex")]
#[test]
fn test_complex_solve_mat() {
    use peroxide::complex::matrix::cmatrix;

    let complex = |re: &str, im: &str| {
        let (re, im) = (ml_matrix(re), ml_matrix(im));
        let data = re.as_slice().iter().zip(im.as_slice());
        let data: Vec<C64> = data.map(|(&re, &im)| C64::new(re, im)).collect();
        cmatrix(data, re.nrow(), re.ncol(), re.layout())
    };
    let a = complex("1 9 2;3 1 8;4 2 1", "0 1 -1;2 0 1;1 -1 0");
    let x = complex("1 -2;3 4;-5 6", "2 0;-1 1;0 3");
    assert_eq!(a.solve_mat(&(&a * &x), LU), x);
}

/// Checks everything that defines a full SVD
///
/// The error is relative to the largest singular value, so this says nothing about the accuracy of
/// much smaller ones. The thin SVD is checked as well.
fn check_svd(a: &Matrix) -> Vec<f64> {
    let (m, n) = (a.col(0).len(), a.row(0).len());
    let k = std::cmp::min(m, n);
    let s = check_factors(a, a.svd(), m, n);
    let s_thin = check_factors(a, a.thin_svd(), k, k);
    assert!(eq_vec(
        &s,
        &s_thin,
        1e-14 * std::cmp::max(m, n) as f64 * s[0]
    ));
    s
}

fn check_factors(a: &Matrix, svd: SVD<Matrix>, u_col: usize, vt_row: usize) -> Vec<f64> {
    let dim = |x: &Matrix| (x.col(0).len(), x.row(0).len());
    let (m, n) = dim(a);
    assert_eq!(dim(&svd.u), (m, u_col));
    assert_eq!(dim(&svd.vt), (vt_row, n));
    assert_eq!((svd.u.layout(), svd.vt.layout()), (Col, Col));
    assert_eq!(svd.s.len(), std::cmp::min(m, n));
    assert!(svd.s.iter().all(|&s| s >= 0f64 && s.is_finite()));
    assert!(svd.s.windows(2).all(|w| w[0] >= w[1]));

    let max_diff = |x: &Matrix, y: &Matrix| {
        let mut diff = 0f64;
        assert_eq!(dim(x), dim(y));
        for i in 0..dim(x).0 {
            for j in 0..dim(x).1 {
                let d = (x[(i, j)] - y[(i, j)]).abs();
                assert!(d.is_finite());
                diff = diff.max(d);
            }
        }
        diff
    };
    let tol = 1e-14 * std::cmp::max(m, n) as f64;
    assert!(max_diff(&(&svd.u.t() * &svd.u), &eye(u_col)) < tol);
    assert!(max_diff(&(&svd.vt * &svd.vt.t()), &eye(vt_row)) < tol);
    let usv = &(&svd.u * &svd.s_mat()) * &svd.vt;
    assert!(max_diff(&usv, a) <= tol * svd.s[0]);
    svd.s
}

fn svd_sample(m: usize, n: usize, shape: Shape) -> Matrix {
    let mut a = zeros_shape(m, n, shape);
    for i in 0..m {
        for j in 0..n {
            let (x, y) = (i as f64, j as f64);
            a[(i, j)] = (1.3 * x * x + 0.7 * y + 0.11 * x * y + 1f64).sin();
        }
    }
    a
}

#[test]
fn test_svd_shapes() {
    for m in 1..9 {
        for n in 1..9 {
            let by_row = check_svd(&svd_sample(m, n, Row));
            let by_col = check_svd(&svd_sample(m, n, Col));
            assert!(eq_vec(&by_row, &by_col, 1e-13));
        }
    }
    check_svd(&svd_sample(60, 40, Col));
    check_svd(&svd_sample(40, 60, Row));
    check_svd(&svd_sample(300, 4, Row));
    check_svd(&svd_sample(4, 300, Col));
}

#[test]
fn test_svd_reference_values() {
    // Reference: numpy.linalg.svd
    let a = ml_matrix("1 2 3;4 5 6;7 8 10;2 0 1");
    let s = vec![17.488318893441512, 1.6812882949946584, 0.5761700707347801];
    assert!(eq_vec(&check_svd(&a), &s, 1e-13));
    assert!(eq_vec(&check_svd(&a.t()), &s, 1e-13));

    let mut hilbert = zeros(5, 5);
    for i in 0..5 {
        for j in 0..5 {
            hilbert[(i, j)] = 1f64 / (i + j + 1) as f64;
        }
    }
    let s = vec![
        1.567050691098231,
        0.20853421861101346,
        0.011407491623419832,
        0.0003058980401511888,
        3.2879287721840184e-06,
    ];
    assert!(eq_vec(&check_svd(&hilbert), &s, 1e-14));
}

#[test]
fn test_svd_rank_deficient() {
    assert_eq!(check_svd(&zeros(3, 2)), vec![0f64; 2]);
    assert!(eq_vec(&check_svd(&eye(4)), &[1f64; 4], 1e-14));

    let zero_col = ml_matrix("0 1 2;0 3 4;0 5 6");
    let s = vec![9.525518091565107, 0.514300580658644, 0f64];
    assert!(eq_vec(&check_svd(&zero_col), &s, 1e-13));
    check_svd(&zero_col.t());
    check_svd(&ml_matrix("1 2 0;3 4 0;5 6 0"));
    check_svd(&ml_matrix("1 0 2;3 0 4;5 0 6"));

    // Bidiagonal matrices with zeros on the diagonal
    check_svd(&ml_matrix("1 1 0 0;0 0 1 0;0 0 1 1;0 0 0 1"));
    check_svd(&ml_matrix("1 1 0 0;0 1 1 0;0 0 1 1;0 0 0 0"));
    check_svd(&ml_matrix("0 1 0 0;0 0 1 0;0 0 0 1;0 0 0 0"));

    let ones = check_svd(&matrix(vec![1f64; 30], 6, 5, Row));
    assert!((ones[0] - 30f64.sqrt()).abs() < 1e-13);
    assert!(ones[1..].iter().all(|&s| s < 1e-13));
}

#[test]
fn test_svd_extreme_scales() {
    for scale in [1e300, 1e-300] {
        let s = check_svd(&(ml_matrix("3 2 2;2 3 -2") * scale));
        assert!((s[0] / scale - 5f64).abs() < 1e-13);
        assert!((s[1] / scale - 3f64).abs() < 1e-13);
    }
    check_svd(&ml_matrix(
        "1 1e-170 1e-300;1e-170 1e-300 1e-310;1e-160 1e-200 1e-320",
    ));
}

#[test]
fn test_svd_independent_blocks() {
    // Small blocks separate from a large element, above the absolute deflation floor
    for t in [1e-20, 1e-100, 1e-200, 1e-275, 1e-290] {
        for ratio in [1f64, 4e-2, 1e-5] {
            // Singular values of t * [1 ratio; 0 1]
            let h = ratio / 2f64;
            let q = 1f64.hypot(h);
            let first = matrix(
                vec![1f64, 0f64, 0f64, 0f64, t, t * ratio, 0f64, 0f64, t],
                3,
                3,
                Row,
            );
            let last = matrix(
                vec![0f64, t, t * ratio, 0f64, 0f64, t, 1f64, 0f64, 0f64],
                3,
                3,
                Row,
            );
            for a in [first, last] {
                let s = check_svd(&a);
                assert!((s[1] / t - (q + h)).abs() < 1e-14);
                assert!((s[2] / t - (q - h)).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn test_svd_graded() {
    // The smallest elements underflow, which must not break the orthogonality
    let mut a = svd_sample(200, 200, Col);
    for i in 0..200 {
        for j in 0..200 {
            a[(i, j)] *= 10f64.powi(-3 * (i + j) as i32);
        }
    }
    check_svd(&a);
}

#[test]
fn test_svd_sparse() {
    // Zeros in many positions, so that the bidiagonal matrix splits and has zeros on the diagonal
    for m in 1..13 {
        for n in 1..13 {
            for threshold in [0f64, 0.4, 0.8] {
                let a = svd_sample(m, n, Col);
                check_svd(&a.fmap(|x| if x < threshold { 0f64 } else { x }));
                check_svd(&a.fmap(|x| if x < threshold { 0f64 } else { 1f64 }));
            }
        }
    }
}

// LAPACK may return NaN instead
#[cfg(not(feature = "O3"))]
#[test]
#[should_panic(expected = "NaN")]
fn test_svd_rejects_nan() {
    matrix(vec![1f64, f64::NAN, 2f64, 3f64], 2, 2, Row).svd();
}

#[cfg(feature = "nc")]
#[test]
fn test_inverse() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "inv"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let b_vec: Vec<f64> = df["inv"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Matrix = matrix(b_vec, i, i, Col);
        let c = a.inv();
        assert_eq!(b, c);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_matmul() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "mm"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let b_vec: Vec<f64> = df["mm"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Matrix = matrix(b_vec, i, i, Col);
        let c = &a * &a;
        assert_eq!(b, c);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_matvecmul() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "v", "mv"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Vec<f64> = df["v"].to_vec();
        let c: Vec<f64> = df["mv"].to_vec();
        let d = &a * &b;
        assert!(eq_vec(&c, &d, 1e-8));
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_det() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "det"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: f64 = df["det"].at(0).unwrap();
        let c = a.det();
        assert!((b - c).abs() <= 1e-10);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_pinv() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["pm", "pinv"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["pm"].to_vec();
        let b_vec: Vec<f64> = df["pinv"].to_vec();
        let a: Matrix = matrix(a_vec, i + 1, i - 1, Col);
        let b: Matrix = matrix(b_vec, i - 1, i + 1, Col);
        let c = a.pseudo_inv();
        assert_eq!(b, c);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_solve() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "v", "sol"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Vec<f64> = df["v"].to_vec();
        let x: Vec<f64> = df["sol"].to_vec();
        let c = a.solve(&b, LU);
        let d = a.solve(&b, WAZ);
        x.print();
        c.print();
        d.print();
        assert!(eq_vec(&x, &c, 1e-6));
        assert!(eq_vec(&x, &d, 1e-6));
    }
}

fn assert_expm(a: &Matrix, expected: &[f64], tol: f64) {
    for a in [a.clone(), a.change_shape()] {
        for (x, e) in a.expm().iter().zip(expected) {
            assert!((x - e).abs() <= tol * e.abs(), "{} != {}", x, e);
        }
    }
}

#[test]
fn test_expm_rotation() {
    // Every order of the approximant, and squaring
    for t in [1e-3, 0.1, 0.5, 1.5, 3f64, 50f64] {
        let (s, c) = t.sin_cos();
        let a = matrix(vec![0f64, -t, t, 0f64], 2, 2, Row);
        assert_expm(&a, &[c, -s, s, c], 1e-13);
    }
}

#[test]
fn test_expm_reference_values() {
    // Reference values from mpmath
    let a = ml_matrix("1 9 2;3 1 8;4 2 1");
    let expected = [
        8683.604657258258,
        11066.707148642452,
        11570.16732579419,
        7617.977607051326,
        9708.580802694043,
        10150.260176565336,
        5459.496142821087,
        6957.774671333156,
        7274.262457284054,
    ];
    assert_expm(&a, &expected, 1e-13);
}

#[test]
fn test_expm_special_matrices() {
    assert_expm(&zeros(3, 3), eye(3).as_slice(), 0f64);
    assert_expm(&ml_matrix("2"), &[2f64.exp()], 1e-15);

    // Nilpotent: I + A + A^2 / 2
    let a = ml_matrix("0 1 2;0 0 3;0 0 0");
    let expected = [1f64, 1f64, 3.5, 0f64, 1f64, 3f64, 0f64, 0f64, 1f64];
    assert_expm(&a, &expected, 1e-15);

    // The norm is much larger than the eigenvalues
    let a = matrix(vec![1f64, 1e6, 0f64, -1f64], 2, 2, Row);
    let (e, s) = (1f64.exp(), 1f64.sinh());
    assert_expm(&a, &[e, 1e6 * s, 0f64, 1f64 / e], 1e-14);

    // The powers overflow
    assert_expm(&(eye(2) * -1e60), &[0f64; 4], 0f64);

    // Many squarings are needed for only one of the elements
    let a = matrix(vec![-1e30, 0f64, 0f64, 1f64], 2, 2, Row);
    assert_expm(&a, &[0f64, 0f64, 0f64, 1f64.exp()], 1e-15);

    // The elements of A^8 are finite, but not its norm
    let a = ml_matrix("-1 0 16;0 -1 16;0 0 -1") * 2f64.powi(127);
    assert_expm(&a, &[0f64; 9], 0f64);

    // Close to the largest number: nilpotent, and with an infinite norm
    let a = matrix(vec![0f64, 1e308, 0f64, 0f64], 2, 2, Row);
    assert_expm(&a, &[1f64, 1e308, 0f64, 1f64], 1e-15);
    let a = matrix(vec![-1e308, 0f64, 1e308, 0f64], 2, 2, Row);
    assert_expm(&a, &[0f64, 0f64, 1f64, 1f64], 1e-13);
}

#[test]
#[should_panic(expected = "square")]
fn test_expm_rejects_non_square() {
    zeros(2, 3).expm();
}

#[test]
#[should_panic(expected = "NaN")]
fn test_expm_rejects_nan() {
    matrix(vec![1f64, f64::NAN, 2f64, 3f64], 2, 2, Row).expm();
}

#[cfg(feature = "complex")]
#[test]
fn test_complex_expm() {
    use peroxide::complex::matrix::cmatrix;

    // exp(-i t (X + Z) / sqrt(2)) = cos(t) I - i sin(t) (X + Z) / sqrt(2) for Pauli matrices
    for t in [1e-3, 0.5, 3f64, 50f64] {
        let r = 0.5f64.sqrt();
        let h = |c: f64| C64::new(0f64, -c * r);
        let a = cmatrix(vec![h(t), h(t), h(t), h(-t)], 2, 2, Col);
        let (s, c) = t.sin_cos();
        let c = C64::new(c, 0f64);
        let expected = [c + h(s), h(s), h(s), c + h(-s)];
        for (x, e) in a.expm().iter().zip(&expected) {
            assert!((x - e).norm() < 1e-13, "t = {}: {} != {}", t, x, e);
        }
    }
}

#[test]
fn test_concurrent_operations() {
    // OpenBLAS isn't thread-safe if it is built with `OPENBLAS_NUM_THREADS=1`
    let threads: Vec<_> = (0..8)
        .map(|t| {
            std::thread::spawn(move || {
                for i in 0..2000 {
                    let (m, n) = (1 + (i + t) % 9, 1 + (i / 9) % 9);
                    let a = svd_sample(m, n, if i % 2 == 0 { Row } else { Col });
                    let v: Vec<f64> = (0..n).map(|j| (i + j) as f64 / 1e3).collect();
                    let gram = a.t() * a.clone();
                    let av = &a * &v;
                    for j in 0..n {
                        for k in 0..n {
                            let s: f64 = (0..m).map(|l| a[(l, j)] * a[(l, k)]).sum();
                            assert!((gram[(j, k)] - s).abs() < 1e-13);
                        }
                    }
                    for j in 0..m {
                        let s: f64 = (0..n).map(|k| a[(j, k)] * v[k]).sum();
                        assert!((av[j] - s).abs() < 1e-13);
                    }
                }
            })
        })
        .collect();
    for thread in threads {
        thread.join().unwrap();
    }
}
