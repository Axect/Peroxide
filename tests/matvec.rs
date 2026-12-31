extern crate peroxide;
use peroxide::fuga::*;

/// Matrix with entry (i, j) = f(i, j) in the given layout
fn build(r: usize, c: usize, shape: Shape, f: impl Fn(usize, usize) -> f64) -> Matrix {
    let mut v = Vec::with_capacity(r * c);
    match shape {
        Row => (0..r).for_each(|i| (0..c).for_each(|j| v.push(f(i, j)))),
        Col => (0..c).for_each(|j| (0..r).for_each(|i| v.push(f(i, j)))),
    }
    matrix(v, r, c, shape)
}

#[test]
fn cancellation_across_dot_lanes() {
    let h = 1e308;
    let a = matrix(
        vec![h, -h, 0., 0., 0., 0., 0., 0., h, -h, 1., 0., 0., 0., 0., 0.],
        1,
        16,
        Row,
    );
    let x = vec![1.; 16];
    for m in [&a, &a.change_shape()] {
        assert_eq!(m * &x, vec![1.]);
        assert_eq!(&x * &m.t(), vec![1.]);
    }
}

#[test]
fn scale_after_dot_product() {
    for layout in [Row, Col] {
        let m = matrix(vec![1e-200], 1, 1, layout);
        let x = [1e200];
        let mut y = [2.];
        gemv(1e200, &m, &x, 0., &mut y);
        close(&y, &[1e200]);
        gevm(1e200, &x, &m, -0.5, &mut y);
        close(&y, &[5e199]);
    }
}

fn entry(i: usize, j: usize) -> f64 {
    ((i * 7 + j * 3) % 11) as f64 - 5.0 + 0.25 * j as f64
}

fn close(a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert!((x - y).abs() <= 1e-12 * (1.0 + y.abs()), "{} vs {}", x, y);
    }
}

#[test]
fn matvec_both_layouts_match_reference() {
    // Sizes cover the 8-wide unrolled body, its tail, and single rows/columns
    for &(r, c) in &[(1, 1), (1, 9), (9, 1), (3, 8), (8, 3), (13, 17), (17, 13)] {
        let x: Vec<f64> = (0..c).map(|j| 0.5 * j as f64 - 1.0).collect();
        let y: Vec<f64> = (0..r).map(|i| 1.0 - 0.25 * i as f64).collect();
        let ax: Vec<f64> = (0..r)
            .map(|i| (0..c).map(|j| entry(i, j) * x[j]).sum())
            .collect();
        let ya: Vec<f64> = (0..c)
            .map(|j| (0..r).map(|i| y[i] * entry(i, j)).sum())
            .collect();
        for shape in [Row, Col] {
            let a = build(r, c, shape, entry);
            close(&(&a * &x), &ax);
            close(&(a.clone() * x.clone()), &ax);
            close(&a.apply(&x), &ax);
            close(&(&y * &a), &ya);
            close(&(y.clone() * a.clone()), &ya);

            let mut c1 = vec![2.0; r];
            gemv(-1.5, &a, &x, 0.5, &mut c1);
            let e1: Vec<f64> = ax.iter().map(|v| -1.5 * v + 1.0).collect();
            close(&c1, &e1);

            let mut c2 = vec![2.0; c];
            gevm(3.0, &y, &a, 1.0, &mut c2);
            let e2: Vec<f64> = ya.iter().map(|v| 3.0 * v + 2.0).collect();
            close(&c2, &e2);
        }
    }
}

#[test]
fn matvec_zero_dimensions() {
    for shape in [Row, Col] {
        // No output rows: nothing to do
        let a = build(0, 3, shape, entry);
        assert!((&a * &vec![1.0; 3]).is_empty());
        assert_eq!(&Vec::<f64>::new() * &a, vec![0.0; 3]);
        let mut c = vec![f64::NAN; 3];
        gevm(1.0, &[], &a, 0.0, &mut c);
        assert_eq!(c, vec![0.0; 3]);
        let mut c = vec![1.0, -2.0, 4.0];
        gevm(f64::INFINITY, &[], &a, 2.0, &mut c);
        assert_eq!(c, vec![2.0, -4.0, 8.0]);

        // Empty inner dimension: c <- beta * c, alpha never multiplies anything
        let a = build(3, 0, shape, entry);
        assert_eq!(&a * &Vec::<f64>::new(), vec![0.0; 3]);
        assert!((&vec![1.0; 3] * &a).is_empty());
        let mut c = vec![f64::NAN; 3];
        gemv(1.0, &a, &[], 0.0, &mut c);
        assert_eq!(c, vec![0.0; 3]);
        let mut c = vec![1.0, -2.0, 4.0];
        gemv(f64::INFINITY, &a, &[], 2.0, &mut c);
        assert_eq!(c, vec![2.0, -4.0, 8.0]);

        let a = build(0, 0, shape, entry);
        assert!((&a * &Vec::<f64>::new()).is_empty());
        assert!((&Vec::<f64>::new() * &a).is_empty());
    }
}

#[test]
fn matvec_alpha_beta_zero_follow_blas() {
    for shape in [Row, Col] {
        let a = build(4, 9, shape, |i, j| if i == j { f64::NAN } else { 1.0 });
        let x = vec![f64::INFINITY; 9];
        let y = vec![f64::NAN; 4];

        // alpha == 0: a and the input vector are not read
        let mut c = vec![1.0, 2.0, 3.0, 4.0];
        gemv(0.0, &a, &x, -1.0, &mut c);
        assert_eq!(c, vec![-1.0, -2.0, -3.0, -4.0]);
        let mut c = vec![f64::NAN; 9];
        gevm(0.0, &y, &a, 0.0, &mut c);
        assert_eq!(c, vec![0.0; 9]);

        // beta == 0: NaN and infinity already in c are overwritten
        let b = build(4, 9, shape, |i, j| (i + j) as f64);
        let mut c = vec![f64::NAN, f64::INFINITY, f64::NEG_INFINITY, f64::NAN];
        gemv(1.0, &b, &[1.0; 9], 0.0, &mut c);
        assert_eq!(c, vec![36.0, 45.0, 54.0, 63.0]);
        let mut c = vec![f64::NAN; 9];
        gevm(1.0, &[1.0; 4], &b, 0.0, &mut c);
        assert_eq!(c, (0..9).map(|j| (4 * j + 6) as f64).collect::<Vec<_>>());

        // beta == 1 keeps a nonfinite c
        let mut c = vec![f64::INFINITY; 4];
        gemv(1.0, &b, &[1.0; 9], 1.0, &mut c);
        assert!(c.iter().all(|v| *v == f64::INFINITY));
    }
}

#[test]
fn matvec_propagates_nonfinite_values() {
    for shape in [Row, Col] {
        let a = build(5, 11, shape, |i, j| {
            if (i, j) == (2, 10) {
                f64::INFINITY
            } else {
                1.0
            }
        });
        let ax = &a * &vec![1.0; 11];
        assert_eq!(ax[2], f64::INFINITY);
        assert!(ax.iter().enumerate().all(|(i, v)| i == 2 || *v == 11.0));
        let ya = &vec![1.0; 5] * &a;
        assert_eq!(ya[10], f64::INFINITY);
        assert!(ya.iter().enumerate().all(|(j, v)| j == 10 || *v == 5.0));

        let b = build(5, 11, shape, entry);
        let mut x = vec![1.0; 11];
        x[3] = f64::NAN;
        assert!((&b * &x).iter().all(|v| v.is_nan()));
        let mut y = vec![1.0; 5];
        y[4] = f64::NAN;
        assert!((&y * &b).iter().all(|v| v.is_nan()));
    }
}

#[test]
#[should_panic(expected = "gemv: b.len() must equal a.col")]
fn matvec_rejects_wrong_vector_length() {
    let a = build(2, 3, Row, entry);
    let _ = &a * &vec![1.0; 2];
}

#[test]
#[should_panic(expected = "gevm: c.len() must equal b.col")]
fn gevm_rejects_wrong_output_length() {
    let a = build(2, 3, Col, entry);
    let mut c = vec![0.0; 2];
    gevm(1.0, &[1.0, 1.0], &a, 0.0, &mut c);
}
