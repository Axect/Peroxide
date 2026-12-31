use peroxide::fuga::*;

/// Deterministic entries in [-1, 1)
fn entries(len: usize, seed: u64) -> Vec<f64> {
    let mut x = seed;
    (0..len)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (x >> 11) as f64 / (1u64 << 52) as f64 - 1f64
        })
        .collect()
}

fn assert_close(x: &[f64], e: &[f64], tol: f64) {
    for (x, e) in x.iter().zip(e) {
        assert!((x - e).abs() <= tol * e.abs().max(1f64), "{} != {}", x, e);
    }
}

fn row_major(m: &Matrix) -> Vec<f64> {
    m.iter().cloned().collect()
}

#[test]
fn expm_wave_zero_is_exact_identity() {
    for n in [1, 4, 9] {
        for shape in [Row, Col] {
            let e = matrix(vec![0f64; n * n], n, n, shape).expm();
            for i in 0..n {
                for j in 0..n {
                    let d = if i == j { 1f64 } else { 0f64 };
                    assert_eq!(e[(i, j)].to_bits(), d.to_bits());
                }
            }
        }
    }
}

#[test]
fn expm_wave_inverse_and_layouts_for_every_order() {
    let n = 7;
    let base = entries(n * n, 7);
    // Norms that select each Padé order and the squarings
    for scale in [1e-3, 0.03, 0.2, 0.5, 2f64, 20f64] {
        let a = matrix(base.iter().map(|x| scale * x).collect(), n, n, Row);
        let e = a.expm();
        let c = a.change_shape().expm();
        assert_close(&row_major(&c), &row_major(&e), 1e-12);
        let inverse = (-&a).expm();
        let product = &e * &inverse;
        let identity = eye(n);
        let largest = |m: &Matrix| m.iter().fold(0f64, |l, x| l.max(x.abs()));
        let tol = 1e-13 * n as f64 * largest(&e) * largest(&inverse);
        for i in 0..n {
            for j in 0..n {
                assert!(
                    (product[(i, j)] - identity[(i, j)]).abs() <= tol,
                    "{}: ({}, {}) = {}",
                    scale,
                    i,
                    j,
                    product[(i, j)]
                );
            }
        }
    }
}

#[test]
fn expm_wave_needs_pivoting() {
    // exp of a permutation-like rotation with large off-diagonal coupling
    let t = 3f64;
    let a = matrix(
        vec![0f64, t, 0f64, -t, 0f64, 0f64, 0f64, 0f64, 0.5],
        3,
        3,
        Row,
    );
    let (s, c) = t.sin_cos();
    let h = 0.5f64.exp();
    let expected = [c, s, 0f64, -s, c, 0f64, 0f64, 0f64, h];
    for a in [a.clone(), a.change_shape()] {
        assert_close(&row_major(&a.expm()), &expected, 1e-13);
    }
}

#[test]
fn expm_wave_triangular_diagonal_is_exact() {
    // Many squarings, while the diagonal stays exact
    let a = matrix(vec![-700f64, 1e10, 0f64, -700f64], 2, 2, Row);
    let d = (-700f64).exp();
    for a in [a.clone(), a.change_shape(), a.t()] {
        let e = a.expm();
        assert_eq!(e[(0, 0)], d);
        assert_eq!(e[(1, 1)], d);
        let (i, j) = if a[(0, 1)] == 0f64 { (1, 0) } else { (0, 1) };
        assert!(e[(j, i)].abs() <= 1e-12 * d);
        assert!((e[(i, j)] - 1e10 * d).abs() <= 1e-12 * 1e10 * d);
    }
}

#[test]
fn expm_wave_extreme_norms() {
    // The powers overflow, and the result underflows to zero
    for shape in [Row, Col] {
        let e = matrix(vec![-1e60, 0f64, 0f64, -1e60], 2, 2, shape).expm();
        assert_eq!(row_major(&e), vec![0f64; 4]);
    }
    // A huge nilpotent part: I + A
    let a = matrix(vec![0f64, 1e300, 0f64, 0f64], 2, 2, Row);
    for a in [a.clone(), a.change_shape()] {
        assert_eq!(row_major(&a.expm()), vec![1f64, 1e300, 0f64, 1f64]);
    }
}

#[cfg(feature = "complex")]
mod complex {
    use peroxide::complex::matrix::{cmatrix, ComplexMatrix};
    use peroxide::fuga::*;

    #[test]
    fn expm_wave_complex_zero_is_exact_identity() {
        for n in [1, 4, 9] {
            for shape in [Row, Col] {
                let o = cmatrix(vec![C64::new(0f64, 0f64); n * n], n, n, shape).expm();
                for i in 0..n {
                    for j in 0..n {
                        let d = if i == j { 1f64 } else { 0f64 };
                        assert_eq!(o[(i, j)].re.to_bits(), d.to_bits());
                        assert_eq!(o[(i, j)].im.to_bits(), 0f64.to_bits());
                    }
                }
            }
        }
    }

    #[test]
    fn expm_wave_complex_triangular_diagonal_is_exact() {
        let x = C64::new(-3f64, 40f64);
        let y = C64::new(0.25, -1f64);
        let o = C64::new(0f64, 0f64);
        let a = cmatrix(vec![x, C64::new(5f64, 2f64), o, y], 2, 2, Row);
        for a in [a.clone(), a.change_shape()] {
            let e = a.expm();
            assert_eq!(e[(0, 0)], x.exp());
            assert_eq!(e[(1, 1)], y.exp());
            assert_eq!(e[(1, 0)], o);
            // (exp(x) - exp(y)) / (x - y) * a01
            let off = (x.exp() - y.exp()) / (x - y) * C64::new(5f64, 2f64);
            assert!((e[(0, 1)] - off).norm() <= 1e-12 * off.norm());
        }
    }

    #[test]
    fn expm_wave_complex_rotation() {
        // exp(-i t X) = cos(t) I - i sin(t) X, for every order
        let o = C64::new(0f64, 0f64);
        for t in [1e-3, 0.1, 0.5, 1.5, 3f64, 50f64] {
            let x = C64::new(0f64, -t);
            let a: ComplexMatrix = cmatrix(vec![o, x, x, o], 2, 2, Row);
            for a in [a.clone(), a.change_shape()] {
                let u = a.expm();
                let (c, s) = (C64::new(t.cos(), 0f64), C64::new(0f64, -t.sin()));
                for (v, e) in [
                    (u[(0, 0)], c),
                    (u[(0, 1)], s),
                    (u[(1, 0)], s),
                    (u[(1, 1)], c),
                ] {
                    assert!((v - e).norm() <= 1e-13, "{}: {} != {}", t, v, e);
                }
            }
        }
    }
}
