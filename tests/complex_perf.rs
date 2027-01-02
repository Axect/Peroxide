#![cfg(feature = "complex")]

use peroxide::complex::matrix::{cgemv, cmatrix, complex_gevm, ComplexMatrix};
use peroxide::fuga::*;

fn c(re: f64, im: f64) -> C64 {
    C64::new(re, im)
}

#[test]
fn equality_checks_both_dimensions() {
    let a = cmatrix(vec![1., 2.], 1, 2, Row);
    let b = cmatrix(vec![1., 2., 3.], 1, 3, Row);
    assert_ne!(a, b);
    assert_ne!(a, b.change_shape());
    assert_eq!(a, a.change_shape());
}

#[test]
fn cancellation_within_complex_product() {
    let h = 1e308;
    let a = cmatrix(vec![c(-h, 0.), c(h, -h)], 1, 2, Row);
    let x = vec![c(1., 0.), c(1., 1.)];
    for m in [&a, &a.change_shape()] {
        assert_eq!(m * &x, vec![c(h, 0.)]);
        assert_eq!(&x * &m.t(), vec![c(h, 0.)]);
    }
}

#[test]
fn cancellation_across_dot_lanes() {
    let v = [1e308, -1e308, 0., 0., 1e308, -1e308, 1., 0.];
    let x = vec![c(1., 0.); 8];
    for unit in [c(1., 0.), c(0., 1.)] {
        let data = v.iter().map(|&s| unit * s).collect::<Vec<_>>();
        let row = cmatrix(data, 1, 8, Row);
        for m in [&row, &row.change_shape()] {
            assert_eq!(m * &x, vec![unit]);
            assert_eq!(&x * &m.t(), vec![unit]);
        }
    }
}

/// r x c matrix with distinct integer-valued entries, element (i, j) = (i*c+j+1) + (j-i)i
fn sample(r: usize, cols: usize, shape: Shape) -> ComplexMatrix {
    let mut data = Vec::with_capacity(r * cols);
    match shape {
        Row => {
            for i in 0..r {
                for j in 0..cols {
                    data.push(entry(i, j, cols));
                }
            }
        }
        Col => {
            for j in 0..cols {
                for i in 0..r {
                    data.push(entry(i, j, cols));
                }
            }
        }
    }
    cmatrix(data, r, cols, shape)
}

fn entry(i: usize, j: usize, cols: usize) -> C64 {
    c((i * cols + j + 1) as f64, j as f64 - i as f64)
}

fn assert_same(a: &ComplexMatrix, b: &ComplexMatrix) {
    assert_eq!((a.nrow(), a.ncol()), (b.nrow(), b.ncol()));
    for i in 0..a.nrow() {
        for j in 0..a.ncol() {
            assert_eq!(a[(i, j)], b[(i, j)], "entry ({i}, {j})");
        }
    }
}

const SIZES: [(usize, usize); 7] = [(1, 1), (1, 5), (5, 1), (3, 4), (4, 3), (7, 13), (6, 6)];

#[test]
fn change_shape_preserves_entries_and_flips_layout() {
    for &(r, k) in SIZES.iter() {
        for shape in [Row, Col] {
            let a = sample(r, k, shape);
            let b = a.change_shape();
            assert_ne!(b.layout(), a.layout());
            assert_same(&a, &b);
            let mut m = a.clone();
            m.change_shape_mut();
            assert_eq!(m.layout(), b.layout());
            assert_eq!(m.as_slice(), b.as_slice());
            assert_eq!(b.change_shape().as_slice(), a.as_slice());
        }
    }
}

#[test]
fn change_shape_of_empty_matrices() {
    for (r, k) in [(0, 0), (0, 3), (3, 0)] {
        for shape in [Row, Col] {
            let a = cmatrix(Vec::<C64>::new(), r, k, shape);
            let b = a.change_shape();
            assert_eq!((b.nrow(), b.ncol()), (r, k));
            assert_ne!(b.layout(), shape);
            assert!(b.as_slice().is_empty());
            let mut m = a.clone();
            m.change_shape_mut();
            assert_ne!(m.layout(), shape);
            assert_eq!(a.clone() + b.clone(), a);
            assert!(a.hadamard(&b).as_slice().is_empty());
            assert_eq!(a.norm(Norm::F), 0f64);
        }
    }
}

#[test]
fn elementwise_ops_with_mixed_layouts() {
    for &(r, k) in SIZES.iter() {
        for sa in [Row, Col] {
            for sb in [Row, Col] {
                let a = sample(r, k, sa);
                let b = sample(r, k, sb).fmap(|z| z * c(0.5, -2.0) + c(1.0, 3.0));
                let expect = |f: fn(C64, C64) -> C64| {
                    let mut m = a.clone();
                    for i in 0..r {
                        for j in 0..k {
                            m[(i, j)] = f(a[(i, j)], b[(i, j)]);
                        }
                    }
                    m
                };
                let add = expect(|x, y| x + y);
                let sub = expect(|x, y| x - y);
                let mul = expect(|x, y| x * y);
                for (got, want) in [
                    (a.clone() + b.clone(), &add),
                    (&a + &b, &add),
                    (a.add_vec(&b), &add),
                    (a.clone() - b.clone(), &sub),
                    (&a - &b, &sub),
                    (a.sub_vec(&b), &sub),
                    (a.hadamard(&b), &mul),
                    (a.zip_with(|x, y| x * y, &b), &mul),
                ] {
                    assert_eq!(got.layout(), sa);
                    assert_same(&got, want);
                }
            }
        }
    }
}

#[test]
#[should_panic]
fn owned_add_checks_dimensions() {
    let _ = sample(2, 3, Row) + sample(3, 2, Col);
}

#[test]
#[should_panic]
fn hadamard_checks_dimensions() {
    let _ = sample(2, 3, Row).hadamard(&sample(3, 2, Row));
}

#[test]
fn scalar_ops_owned_match_borrowed() {
    let s = c(1.5, -0.5);
    for shape in [Row, Col] {
        let a = sample(3, 4, shape);
        assert_same(&(a.clone() + s), &(&a + s));
        assert_same(&(a.clone() - s), &(&a - s));
        assert_same(&(a.clone() * s), &(s * &a));
        assert_same(&(a.clone() / s), &(&a / s));
        assert_same(&(-a.clone()), &(-&a));
        assert_same(&(s + a.clone()), &(&a + s));
        assert_same(&(s - a.clone()), &(-(&a - s)));
        assert_same(&(2f64 - &a), &(-(&a - 2f64)));
        assert_eq!((a.clone() * s).layout(), shape);
    }
    // Signed zeros follow -(x - s)
    let a = cmatrix(vec![c(1.0, 0.0)], 1, 1, Row);
    let z = (c(1.0, 0.0) - a.clone())[(0, 0)];
    assert!(z.re == 0.0 && z.re.is_sign_negative());
    assert!(z.im == 0.0 && z.im.is_sign_negative());
    let z = (1f64 - &a)[(0, 0)];
    assert!(z.re == 0.0 && z.re.is_sign_negative());
}

#[test]
fn trace_rows_columns_and_slices() {
    for shape in [Row, Col] {
        let sq = sample(5, 5, shape);
        let diag: Vec<C64> = (0..5).map(|i| entry(i, i, 5)).collect();
        assert_eq!(sq.diag(), diag);
        assert_eq!(sq.trace(), diag.iter().sum::<C64>());

        let a = sample(4, 6, shape);
        for j in 0..6 {
            let col: Vec<C64> = (0..4).map(|i| entry(i, j, 6)).collect();
            assert_eq!(a.col(j), col);
        }
        for i in 0..4 {
            let row: Vec<C64> = (0..6).map(|j| entry(i, j, 6)).collect();
            assert_eq!(a.row(i), row);
        }

        let sub = |r0: usize, r1: usize, c0: usize, c1: usize| {
            let data = (r0..r1)
                .flat_map(|i| (c0..c1).map(move |j| entry(i, j, 6)))
                .collect();
            cmatrix(data, r1 - r0, c1 - c0, Row)
        };
        assert_same(&a.take_row(2), &sub(0, 2, 0, 6));
        assert_eq!(a.take_row(2).layout(), Row);
        assert_same(&a.take_col(4), &sub(0, 4, 0, 4));
        assert_eq!(a.take_col(4).layout(), Col);
        assert_same(&a.skip_row(1), &sub(1, 4, 0, 6));
        assert_eq!(a.skip_row(1).layout(), Row);
        assert_same(&a.skip_col(5), &sub(0, 4, 5, 6));
        assert_eq!(a.skip_col(5).layout(), Col);

        let mut m = a.clone();
        let v: Vec<C64> = (0..6).map(|j| c(-(j as f64), 9.0)).collect();
        m.subs_col(2, &v[..4]);
        m.subs_row(3, &v);
        for i in 0..4 {
            for j in 0..6 {
                let want = if i == 3 {
                    v[j]
                } else if j == 2 {
                    v[i]
                } else {
                    entry(i, j, 6)
                };
                assert_eq!(m[(i, j)], want);
            }
        }
    }
    assert_eq!(cmatrix(Vec::<C64>::new(), 0, 0, Col).trace(), c(0.0, 0.0));
    assert!(cmatrix(Vec::<C64>::new(), 0, 3, Row).col(1).is_empty());
}

#[test]
#[should_panic]
fn trace_requires_square() {
    let _ = sample(2, 3, Col).trace();
}

#[test]
#[should_panic]
fn subs_col_checks_index() {
    let mut a = sample(2, 3, Row);
    a.subs_col(3, &[c(0.0, 0.0); 2]);
}

#[test]
fn frobenius_and_l2_handle_extreme_magnitudes() {
    for scale in [1e200, 1e-160, 1e-200, 1e-300, 1.0] {
        let v = vec![c(3.0 * scale, 4.0 * scale), c(0.0, 12.0 * scale)];
        let want = 13.0 * scale;
        let m = cmatrix(v.clone(), 1, 2, Row);
        for got in [
            v.norm(Norm::L2),
            m.norm(Norm::F),
            m.change_shape().norm(Norm::F),
        ] {
            assert!(
                ((got - want) / want).abs() < 1e-14,
                "scale {}: {} vs {}",
                scale,
                got,
                want
            );
        }
    }
    let big = vec![c(f64::MAX, f64::MAX); 4];
    assert_eq!(big.norm(Norm::L2), f64::INFINITY);
    let huge = vec![c(f64::MAX / 4.0, 0.0); 4];
    assert!(((huge.norm(Norm::L2) - f64::MAX / 2.0) / f64::MAX).abs() < 1e-15);

    let inf = vec![c(1.0, 0.0), c(f64::NEG_INFINITY, 1.0)];
    assert_eq!(inf.norm(Norm::L2), f64::INFINITY);
    let nan = vec![c(f64::INFINITY, 0.0), c(1.0, f64::NAN)];
    assert!(nan.norm(Norm::L2).is_nan());
    assert!(cmatrix(nan, 2, 1, Col).norm(Norm::F).is_nan());

    assert_eq!(Vec::<C64>::new().norm(Norm::L2), 0.0);
    assert_eq!(vec![c(0.0, -0.0); 5].norm(Norm::L2), 0.0);
    let ones = vec![c(1.0, 1.0); 9];
    assert_eq!(ones.norm(Norm::L2), 18f64.sqrt());
}

#[test]
fn vector_dot_conjugates_left_operand() {
    let x = vec![c(1.0, 2.0), c(0.0, -1.0), c(3.0, 0.5)];
    let y = vec![c(2.0, -1.0), c(4.0, 4.0), c(-1.0, 2.0)];
    let want: C64 = x.iter().zip(&y).map(|(a, b)| a.conj() * b).sum();
    assert_eq!(x.dot(&y), want);
    assert_eq!(Vec::<C64>::new().dot(&Vec::new()), c(0.0, 0.0));
}

fn naive_mv(a: &ComplexMatrix, x: &[C64]) -> Vec<C64> {
    (0..a.nrow())
        .map(|i| (0..a.ncol()).map(|j| a[(i, j)] * x[j]).sum())
        .collect()
}

fn naive_vm(x: &[C64], a: &ComplexMatrix) -> Vec<C64> {
    (0..a.ncol())
        .map(|j| (0..a.nrow()).map(|i| x[i] * a[(i, j)]).sum())
        .collect()
}

#[test]
fn matvec_matches_reference_without_conjugation() {
    for &(r, k) in SIZES.iter() {
        for shape in [Row, Col] {
            let a = sample(r, k, shape);
            let x: Vec<C64> = (0..k).map(|j| c(j as f64 - 1.0, 2.0 - j as f64)).collect();
            let y: Vec<C64> = (0..r).map(|i| c(1.0 + i as f64, -(i as f64))).collect();
            assert_eq!(&a * &x, naive_mv(&a, &x));
            assert_eq!(a.clone() * x.clone(), naive_mv(&a, &x));
            assert_eq!(a.apply(&x), naive_mv(&a, &x));
            assert_eq!(&y * &a, naive_vm(&y, &a));
            assert_eq!(y.clone() * a.clone(), naive_vm(&y, &a));

            // c <- alpha * A x + beta * c
            let (alpha, beta) = (c(2.0, -1.0), c(0.5, 3.0));
            let mut out: Vec<C64> = (0..r).map(|i| c(i as f64, 1.0)).collect();
            let want: Vec<C64> = naive_mv(&a, &x)
                .iter()
                .zip(&out)
                .map(|(ax, c0)| c0 * beta + alpha * ax)
                .collect();
            cgemv(alpha, &a, &x, beta, &mut out);
            assert_eq!(out, want);

            let mut out: Vec<C64> = (0..k).map(|j| c(1.0, j as f64)).collect();
            let want: Vec<C64> = naive_vm(&y, &a)
                .iter()
                .zip(&out)
                .map(|(ya, c0)| c0 * beta + alpha * ya)
                .collect();
            complex_gevm(alpha, &y, &a, beta, &mut out);
            assert_eq!(out, want);

            // A zero beta overwrites c, even NaN
            let mut out = vec![c(f64::NAN, f64::NAN); r];
            cgemv(c(1.0, 0.0), &a, &x, c(0.0, 0.0), &mut out);
            assert_eq!(out, naive_mv(&a, &x));
            let mut out = vec![c(f64::NAN, f64::INFINITY); k];
            complex_gevm(c(1.0, 0.0), &y, &a, c(-0.0, 0.0), &mut out);
            assert_eq!(out, naive_vm(&y, &a));
        }
    }
}

#[test]
fn matvec_empty_inner_dimension_scales_by_beta() {
    for shape in [Row, Col] {
        let a = cmatrix(Vec::<C64>::new(), 3, 0, shape);
        let mut out = vec![c(f64::NAN, 1.0); 3];
        cgemv(c(f64::NAN, 0.0), &a, &[], c(0.0, 0.0), &mut out);
        assert_eq!(out, vec![c(0.0, 0.0); 3]);
        let mut out = vec![c(1.0, 2.0); 3];
        cgemv(c(1.0, 0.0), &a, &[], c(0.0, 2.0), &mut out);
        assert_eq!(out, vec![c(-4.0, 2.0); 3]);
        assert_eq!(&a * &Vec::<C64>::new(), vec![c(0.0, 0.0); 3]);

        let b = cmatrix(Vec::<C64>::new(), 0, 2, shape);
        let mut out = vec![c(f64::NAN, 1.0); 2];
        complex_gevm(c(1.0, 0.0), &[], &b, c(0.0, 0.0), &mut out);
        assert_eq!(out, vec![c(0.0, 0.0); 2]);
        assert!((&b * &vec![c(1.0, 0.0); 2]).is_empty());
    }
}

#[test]
fn matvec_propagates_nan_and_inf() {
    for shape in [Row, Col] {
        let a = cmatrix(
            vec![
                c(f64::INFINITY, 0.0),
                c(1.0, 0.0),
                c(2.0, 0.0),
                c(f64::NAN, 0.0),
            ],
            2,
            2,
            shape,
        );
        let y = &a * &vec![c(1.0, 0.0), c(1.0, 0.0)];
        assert!(y.iter().all(|z| z.re.is_nan() || z.re.is_infinite()));
        assert!(y.iter().any(|z| z.re.is_nan()));
    }
}

#[test]
fn partial_eq_with_mixed_layouts() {
    let a = sample(3, 5, Row);
    assert_eq!(a, a.change_shape());
    let mut b = a.change_shape();
    b[(2, 4)] = c(0.0, 0.0);
    assert_ne!(a, b);
}
