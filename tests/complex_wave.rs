#![cfg(feature = "complex")]

use peroxide::complex::matrix::{cgemv, cmatrix, complex_gevm, ComplexMatrix};
use peroxide::fuga::*;
use peroxide::traits::matrix::SolveKind;

#[test]
fn empty_right_hand_side_preserves_solution_rows() {
    let a = cmatrix(vec![1., 0., 0., 1.], 2, 2, Col);
    let b = cmatrix(Vec::<C64>::new(), 0, 0, Row);
    assert_eq!(a.solve_mat(&b, SolveKind::LU).shape(), (2, 0));
}

fn c(re: f64, im: f64) -> C64 {
    C64::new(re, im)
}

/// r x cols matrix with integer entries, element (i, j) = (i*cols+j+1) + (j-2i)i
fn sample(r: usize, cols: usize, shape: Shape) -> ComplexMatrix {
    let entry = |i: usize, j: usize| c((i * cols + j + 1) as f64, j as f64 - 2.0 * i as f64);
    let mut data = Vec::with_capacity(r * cols);
    match shape {
        Row => (0..r).for_each(|i| (0..cols).for_each(|j| data.push(entry(i, j)))),
        Col => (0..cols).for_each(|j| (0..r).for_each(|i| data.push(entry(i, j)))),
    }
    cmatrix(data, r, cols, shape)
}

fn naive_mv(a: &ComplexMatrix, x: &[C64]) -> Vec<C64> {
    (0..a.nrow())
        .map(|i| (0..a.ncol()).fold(c(0., 0.), |s, j| s + a[(i, j)] * x[j]))
        .collect()
}

fn naive_vm(x: &[C64], a: &ComplexMatrix) -> Vec<C64> {
    (0..a.ncol())
        .map(|j| (0..a.nrow()).fold(c(0., 0.), |s, i| s + x[i] * a[(i, j)]))
        .collect()
}

#[test]
fn matvec_zero_beta_overwrites_nonfinite_output() {
    let alpha = c(2.0, -1.0);
    let nan = c(f64::NAN, f64::INFINITY);
    for shape in [Row, Col] {
        let a = sample(5, 3, shape);
        let x = vec![c(1.0, 2.0), c(-3.0, 0.5), c(0.0, -1.0)];
        let y = vec![
            c(0.5, 1.0),
            c(2.0, 0.0),
            c(-1.0, 1.0),
            c(0.0, 3.0),
            c(1.0, -2.0),
        ];

        let mut out = vec![nan; 5];
        cgemv(alpha, &a, &x, c(0., 0.), &mut out);
        let expect: Vec<C64> = naive_mv(&a, &x).into_iter().map(|s| alpha * s).collect();
        assert_eq!(out, expect);

        let mut out = vec![nan; 3];
        complex_gevm(alpha, &y, &a, c(0., 0.), &mut out);
        let expect: Vec<C64> = naive_vm(&y, &a).into_iter().map(|s| alpha * s).collect();
        assert_eq!(out, expect);
    }
}

#[test]
fn matvec_nonzero_beta_keeps_old_output() {
    let (alpha, beta) = (c(0.0, 1.0), c(-2.0, 0.5));
    for shape in [Row, Col] {
        let a = sample(4, 3, shape);
        let x = vec![c(1.0, -1.0), c(2.0, 0.0), c(0.0, 3.0)];
        let old = vec![c(1.0, 1.0), c(-1.0, 2.0), c(3.0, 0.0), c(0.0, -4.0)];
        let mut out = old.clone();
        cgemv(alpha, &a, &x, beta, &mut out);
        let expect: Vec<C64> = naive_mv(&a, &x)
            .into_iter()
            .zip(&old)
            .map(|(s, &o)| o * beta + alpha * s)
            .collect();
        assert_eq!(out, expect);
    }
}

#[test]
fn matvec_zero_beta_retries_overflowed_sums() {
    // The complex product (h - hi)(1 + i) overflows before cancelling against -h.
    let h = 1e308;
    let a = cmatrix(vec![c(-h, 0.), c(h, -h)], 1, 2, Col);
    let x = vec![c(1., 0.), c(1., 1.)];
    let mut out = vec![c(f64::NAN, 0.)];
    cgemv(c(0., 1.), &a, &x, c(0., 0.), &mut out);
    assert_eq!(out, vec![c(0., h)]);

    let b = cmatrix(vec![c(-h, 0.), c(h, -h)], 2, 1, Row);
    let mut out = vec![c(f64::NAN, 0.)];
    complex_gevm(c(0., 1.), &x, &b, c(0., 0.), &mut out);
    assert_eq!(out, vec![c(0., h)]);
}

#[test]
fn frobenius_dot_with_mixed_layouts_conjugates_left() {
    let a = sample(3, 4, Row);
    let b = sample(3, 4, Col).fmap(|z| z * c(1.0, -2.0) + c(0.5, 0.0));
    let expect = (0..3).fold(c(0., 0.), |s, i| {
        (0..4).fold(s, |s, j| s + a[(i, j)].conj() * b[(i, j)])
    });
    for (x, y) in [
        (&a, &b),
        (&a.change_shape(), &b),
        (&a, &b.change_shape()),
        (&a.change_shape(), &b.change_shape()),
    ] {
        assert_eq!(x.dot(y), expect);
    }
    assert_eq!(b.dot(&a), expect.conj());

    let empty_row = cmatrix(Vec::<C64>::new(), 0, 3, Row);
    let empty_col = cmatrix(Vec::<C64>::new(), 0, 3, Col);
    assert_eq!(empty_row.dot(&empty_col), c(0., 0.));
}

/// Square matrix with unique pivot magnitudes, so both layouts pick the same pivots
fn pivoted(shape: Shape) -> ComplexMatrix {
    let m = ml_cmatrix(
        "1.0+0.5i 2.0-1.0i 0.5+0.0i -3.0+1.0i;
         4.0+2.0i -1.0+0.0i 7.5-0.5i 2.0+2.0i;
         0.0+1.0i 3.0+3.5i -2.0+1.0i 1.0-1.0i;
         -1.0-1.0i 0.5+2.0i 1.0+0.0i 9.0+1.5i",
    );
    if m.layout() == shape {
        m
    } else {
        m.change_shape()
    }
}

#[test]
fn lu_factors_agree_across_layouts() {
    let (row, col) = (pivoted(Row).lu(), pivoted(Col).lu());
    assert_eq!(row.p, col.p);
    assert_eq!(row.q, col.q);
    assert_eq!(row.l, col.l);
    assert_eq!(row.u, col.u);
    assert_eq!(row.det(), col.det());
}

#[test]
fn solve_mat_matches_single_rhs_solves_in_every_layout() {
    for a_shape in [Row, Col] {
        let a = pivoted(a_shape);
        for b_shape in [Row, Col] {
            let b = sample(4, 3, b_shape);
            let x = a.solve_mat(&b, SolveKind::LU);
            assert_eq!((x.nrow(), x.ncol()), (4, 3));
            for j in 0..3 {
                let xj = a.solve(&b.col(j), SolveKind::LU);
                assert_eq!(x.col(j), xj);
                let lu = a.lu();
                let mut v = b.col(j);
                for (r, &s) in lu.p.iter().enumerate() {
                    v.swap(r, s);
                }
                let mut y = lu.u.back_subs(&lu.l.forward_subs(&v));
                for (r, &s) in lu.q.iter().enumerate().rev() {
                    y.swap(r, s);
                }
                assert_eq!(xj, y);
                // A x reproduces b
                for (ax, bx) in (&a * &xj).into_iter().zip(b.col(j)) {
                    assert!((ax - bx).norm() < 1e-12 * bx.norm().max(1.0));
                }
            }
        }
    }
}

#[test]
fn substitutions_match_triangular_definitions() {
    let l = ml_cmatrix(
        "2.0+0.0i 0.0+0.0i 0.0+0.0i; 1.0+1.0i 1.0-1.0i 0.0+0.0i; 0.0+2.0i 3.0+0.0i 4.0+0.0i",
    );
    let b = vec![c(4.0, 2.0), c(1.0, 0.0), c(-2.0, 5.0)];
    for m in [l.clone(), l.change_shape()] {
        let y = m.forward_subs(&b);
        let mut expect = vec![c(0., 0.); 3];
        expect[0] = b[0] / m[(0, 0)];
        for i in 1..3 {
            let s = (0..i).fold(c(0., 0.), |s, j| s + m[(i, j)] * expect[j]);
            expect[i] = 1f64 / m[(i, i)] * (b[i] - s);
        }
        assert_eq!(y, expect);

        let u = m.t();
        let y = u.back_subs(&b);
        let mut expect = vec![c(0., 0.); 3];
        expect[2] = b[2] / u[(2, 2)];
        for i in (0..2).rev() {
            let s = (i + 1..3).fold(c(0., 0.), |s, j| s + u[(i, j)] * expect[j]);
            expect[i] = 1f64 / u[(i, i)] * (b[i] - s);
        }
        assert_eq!(y, expect);
    }
}

#[test]
fn inverse_times_matrix_is_identity() {
    for shape in [Row, Col] {
        let a = pivoted(shape);
        let prod = &a.inv() * &a;
        for i in 0..4 {
            for j in 0..4 {
                let target = if i == j { c(1., 0.) } else { c(0., 0.) };
                assert!((prod[(i, j)] - target).norm() < 1e-12);
            }
        }
    }
}
