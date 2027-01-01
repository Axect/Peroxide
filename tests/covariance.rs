use peroxide::fuga::*;

fn close(a: f64, b: f64, rtol: f64) -> bool {
    (a - b).abs() <= rtol * a.abs().max(b.abs()).max(f64::MIN_POSITIVE)
}

/// Naive two-pass reference with explicit means.
fn reference_cov(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    x.iter()
        .zip(y)
        .map(|(a, b)| (a - mx) * (b - my))
        .sum::<f64>()
        / (n - 1.0)
}

#[cfg(feature = "parallel")]
#[test]
fn gram_is_deterministic_across_thread_counts_and_layouts() {
    let (n, c) = (1024, 48);
    let m = matrix(
        (0..n * c)
            .map(|i| {
                let v = ((i * 73 % 1237) as f64) * 0.17;
                match i % c {
                    0 => v * 1e170,
                    1 => v * 1e-170,
                    _ => v + ((i % 7) as f64) * 1e-8,
                }
            })
            .collect::<Vec<_>>(),
        n,
        c,
        Row,
    );
    let run = |threads, a: &Matrix| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| (a.cov(), a.cor()))
    };
    let (cov, cor) = run(1, &m);
    for a in [&m, &m.change_shape()] {
        let (u, v) = run(3, a);
        assert_eq!(u.as_slice(), cov.as_slice());
        assert_eq!(v.as_slice(), cor.as_slice());
        assert_eq!(u.layout(), a.layout());
    }
}

#[test]
fn large_offset_does_not_cancel() {
    let x = vec![1e10 + 1.0, 1e10 + 2.0, 1e10 + 3.0];
    let y = vec![1e10 + 3.0, 1e10 + 2.0, 1e10 + 1.0];
    assert_eq!(cov(&x, &x), 1.0);
    assert_eq!(cov(&x, &y), -1.0);
    assert_eq!(cor(&x, &x), 1.0);
    assert_eq!(cor(&x, &y), -1.0);

    for shape in [Col, Row] {
        let m = if shape == Col {
            matrix(vec![x.clone(), y.clone()].concat(), 3, 2, Col)
        } else {
            matrix(vec![x[0], y[0], x[1], y[1], x[2], y[2]], 3, 2, Row)
        };
        let c = m.cov();
        let r = m.cor();
        assert_eq!(c.as_slice(), &[1.0, -1.0, -1.0, 1.0]);
        assert_eq!(r.as_slice(), &[1.0, -1.0, -1.0, 1.0]);
        assert_eq!((c.nrow(), c.ncol(), c.layout()), (2, 2, shape));
        assert_eq!((r.nrow(), r.ncol(), r.layout()), (2, 2, shape));
    }
}

#[test]
fn matrix_matches_pairwise_reference_in_both_layouts() {
    let (n, k) = (37, 5);
    let cols: Vec<Vec<f64>> = (0..k)
        .map(|j| {
            (0..n)
                .map(|i| {
                    let t = (i * (j + 3) + 7 * j) as f64;
                    1e6 * j as f64 + (t * 0.37).sin() * (j + 1) as f64 + 0.01 * t
                })
                .collect()
        })
        .collect();
    let col_major = matrix(cols.concat(), n, k, Col);
    let mut row_data = vec![0.0; n * k];
    for i in 0..n {
        for j in 0..k {
            row_data[i * k + j] = cols[j][i];
        }
    }
    let row_major = matrix(row_data, n, k, Row);

    for m in [&col_major, &row_major] {
        let c = m.cov();
        let r = m.cor();
        for i in 0..k {
            for j in 0..k {
                let want = reference_cov(&cols[i], &cols[j]);
                assert!(close(c[(i, j)], want, 1e-9), "cov[{},{}]", i, j);
                assert_eq!(c[(i, j)], c[(j, i)]);
                assert!(close(c[(i, j)], cov(&cols[i], &cols[j]), 1e-12));
                let want_r = want / (cols[i].var().sqrt() * cols[j].var().sqrt());
                assert!(close(r[(i, j)], want_r, 1e-9), "cor[{},{}]", i, j);
                assert!(r[(i, j)].abs() <= 1.0);
            }
        }
    }
    assert_eq!(col_major.cov().as_slice(), row_major.cov().as_slice());
    assert_eq!(col_major.cor().as_slice(), row_major.cor().as_slice());
}

#[test]
fn constant_columns_give_zero_cov_and_nan_cor() {
    let x = vec![0.1; 7];
    let y: Vec<f64> = (0..7).map(|i| i as f64).collect();
    assert_eq!(cov(&x, &y), 0.0);
    assert_eq!(cov(&x, &x), 0.0);
    assert!(cor(&x, &y).is_nan());
    assert!(cor(&x, &x).is_nan());

    let m = matrix(vec![x, y].concat(), 7, 2, Col);
    let c = m.cov();
    let r = m.cor();
    assert_eq!(c[(0, 0)], 0.0);
    assert_eq!(c[(0, 1)], 0.0);
    assert!(r[(0, 0)].is_nan() && r[(0, 1)].is_nan() && r[(1, 0)].is_nan());
    assert!(close(r[(1, 1)], 1.0, 1e-15));
}

#[test]
fn empty_inputs() {
    let e: Vec<f64> = vec![];
    assert!(cov(&e, &e).is_nan());
    assert!(cor(&e, &e).is_nan());

    for shape in [Col, Row] {
        let m = matrix(Vec::<f64>::new(), 0, 2, shape);
        assert!(m.cov().as_slice().iter().all(|v| v.is_nan()));
        assert!(m.cor().as_slice().iter().all(|v| v.is_nan()));
        assert_eq!(m.cov().nrow(), 2);

        let z = matrix(Vec::<f64>::new(), 3, 0, shape);
        assert_eq!((z.cov().nrow(), z.cov().ncol()), (0, 0));
        assert_eq!((z.cor().nrow(), z.cor().ncol()), (0, 0));
    }
}

#[test]
#[should_panic]
fn single_sample_vector_panics() {
    cov(&[1.0], &[2.0]);
}

#[test]
#[should_panic]
fn single_row_matrix_panics() {
    matrix(vec![1.0, 2.0], 1, 2, Row).cov();
}

#[test]
fn mismatched_lengths_use_common_prefix() {
    let x = vec![1.0, 2.0, 3.0, 10.0];
    let y = vec![3.0, 2.0, 1.0];
    assert_eq!(cov(&x, &y), -1.0);
    assert_eq!(cov(&y, &x), -1.0);
    let want = -1.0 / (x.sd() * y.sd());
    assert!(close(cor(&x, &y), want, 1e-15));
}

#[test]
fn extreme_magnitudes_and_scaling() {
    let base = vec![1.0, 2.0, 4.0, 3.0];
    let other = vec![2.0, -1.0, 0.5, 3.0];
    let c0 = cov(&base, &other);
    let r0 = cor(&base, &other);
    for s in [1e-200, 1e-150, 1e-30, 1e30, 1e150, 1e170, 1e300] {
        let x: Vec<f64> = base.iter().map(|v| v * s).collect();
        let y: Vec<f64> = other.iter().map(|v| v * 3.0).collect();
        assert!(close(cor(&x, &y), r0, 1e-14), "cor scale {}", s);
        assert!(close(cov(&x, &y), c0 * 3.0 * s, 1e-14), "cov scale {}", s);
        let m = matrix(vec![x.clone(), y.clone()].concat(), 4, 2, Col);
        assert!(close(m.cor()[(0, 1)], r0, 1e-14), "matrix cor scale {}", s);
        assert!(close(m.cov()[(0, 1)], c0 * 3.0 * s, 1e-14));
        assert!(close(m.cor()[(0, 0)], 1.0, 1e-15));
    }
    // Covariance that overflows on its own still gives a finite correlation.
    let x: Vec<f64> = base.iter().map(|v| v * 1e300).collect();
    assert_eq!(cov(&x, &x), f64::INFINITY);
    assert!(close(cor(&x, &x), 1.0, 1e-15));
}

#[test]
fn preserve_small_cross_terms() {
    let h = 2f64.powi(401);
    let x = vec![0., h, -h, 0., 0., 1., -1.];
    let y = vec![0., 0., 0., h, -h, 1., -1.];
    let rho = 2f64.powi(-802);
    assert!(close(cov(&x, &y), 1. / 3., 1e-14));
    assert!(close(cor(&x, &y), rho, 1e-14));
    let m = matrix([x, y].concat(), 7, 2, Col);
    for a in [&m, &m.change_shape()] {
        assert!(close(a.cov()[(0, 1)], 1. / 3., 1e-14));
        assert!(close(a.cor()[(0, 1)], rho, 1e-14));
    }
}

#[test]
fn disjoint_extremes_keep_representable_covariance() {
    let h = 2f64.powi(1022);
    let s = 2f64.powi(-22);
    let x = vec![0., h, -h, 0., 0., s, -s];
    let y = vec![0., 0., 0., h, -h, s, -s];
    let expected = s * s / 3.;
    for (a, b) in [(&x, &y), (&y, &x)] {
        assert!(close(cov(a, b), expected, 1e-14));
        let m = matrix([a.as_slice(), b.as_slice()].concat(), 7, 2, Col);
        for z in [&m, &m.change_shape()] {
            assert!(close(z.cov()[(0, 1)], expected, 1e-14));
        }
    }
}

#[test]
fn partially_lost_cross_terms() {
    let (h, t, s) = (2f64.powi(1022), 2f64.powi(600), 2f64.powi(-600));
    let x = vec![0., h, -h, s, -s, 1., -1.];
    let y = vec![0., 0., 0., t, -t, 1., -1.];
    for (a, b) in [(&x, &y), (&y, &x)] {
        assert!(close(cov(a, b), 2. / 3., 1e-14));
        let m = matrix([a.as_slice(), b.as_slice()].concat(), 7, 2, Col);
        for z in [&m, &m.change_shape()] {
            assert!(close(z.cov()[(0, 1)], 2. / 3., 1e-14));
        }
    }
}

#[test]
fn centering_can_overflow_even_when_raw_products_are_finite() {
    let (h, t, s) = (2f64.powi(1022), 2f64.powi(600), 2f64.powi(-600));
    let x = vec![0., h, -h, s, -s, 0., 0., 0.];
    let y = vec![0., 0., 0., t, -t, 16., 16., 0.];
    for (a, b) in [(&x, &y), (&y, &x)] {
        assert!(close(cov(a, b), 2. / 7., 1e-14));
        let m = matrix([a.as_slice(), b.as_slice()].concat(), 8, 2, Col);
        for z in [&m, &m.change_shape()] {
            assert!(close(z.cov()[(0, 1)], 2. / 7., 1e-14));
        }
    }
}

#[test]
fn opposite_scales_and_signs() {
    let a = vec![1e308, -1e308];
    let b = vec![1e-308, -1e-308];
    for (x, y) in [(&a, &b), (&b, &a)] {
        assert!(close(cov(x, y), 2., 1e-14));
        assert!(close(cor(x, y), 1., 1e-14));
        let m = matrix([x.as_slice(), y.as_slice()].concat(), 2, 2, Col);
        assert!(close(m.cov()[(0, 1)], 2., 1e-14));
        assert!(close(m.cor()[(0, 1)], 1., 1e-14));
    }
}

#[test]
fn non_finite_inputs_propagate_nan() {
    let x = vec![1.0, f64::NAN, 3.0];
    let y = vec![1.0, f64::INFINITY, 3.0];
    let z = vec![1.0, 2.0, 3.0];
    assert!(cov(&x, &z).is_nan());
    assert!(cor(&x, &z).is_nan());
    assert!(cov(&y, &z).is_nan());
    assert!(cor(&y, &z).is_nan());
    let m = matrix(vec![x, z].concat(), 3, 2, Col);
    assert!(m.cov()[(0, 1)].is_nan() && m.cor()[(0, 1)].is_nan());
    assert!(m.cov()[(1, 1)] == 1.0);
}
