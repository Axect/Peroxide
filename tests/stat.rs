extern crate peroxide;
use peroxide::fuga::*;

#[test]
fn test_mean() {
    let a: Vec<f32> = vec![1.0, 2.0, 3.0, 4.0, 5.0];
    assert_eq!(a.mean(), 3.0);
}

#[test]
fn test_mean_stable() {
    let a: Vec<f32> = vec![1.0; 10000000];
    let diff = 10000.0;
    let b = a.iter().map(|x| x + diff).collect::<Vec<f32>>();
    assert_eq!(a.mean(), b.mean() - diff);
}

#[test]
fn test_variance() {
    let a = vec![1.0, 2.0, 3.0, 4.0, 5.0];
    assert_eq!(a.var(), 2.5);
}

#[test]
fn test_variance_stable() {
    let a = vec![1.0, 2.0, 3.0, 4.0, 5.0];
    let diff = 1000000000.0;
    let b = a.iter().map(|x| x + diff).collect::<Vec<f64>>();
    assert_eq!(a.var(), b.var());
}

#[test]
fn test_lm_row_shape() {
    // y = 1 + 2x
    let y = matrix(vec![3.0, 5.0, 9.0], 3, 1, Col);
    for shape in [Col, Row] {
        let x = matrix(vec![1.0, 2.0, 4.0], 3, 1, shape);
        let coef = lm(&x, &y);
        assert!(nearly_eq(coef[(0, 0)], 1.0));
        assert!(nearly_eq(coef[(1, 0)], 2.0));
    }
}

#[test]
fn test_lm_multiple_inputs() {
    // y = 1 + 2 * x1 - 3 * x2
    let x = matrix(
        vec![1.0, 2.0, 2.0, 1.0, 3.0, 4.0, 4.0, 3.0, 5.0, 7.0],
        5,
        2,
        Row,
    );
    let y = matrix(vec![-3.0, 2.0, -5.0, 0.0, -10.0], 5, 1, Col);
    for input in [x.change_shape(), x] {
        let coef = lm(&input, &y);
        assert_eq!(coef.nrow(), 3);
        assert!(nearly_eq(coef[(0, 0)], 1.0));
        assert!(nearly_eq(coef[(1, 0)], 2.0));
        assert!(nearly_eq(coef[(2, 0)], -3.0));
    }
}

#[test]
fn test_lm_multi_target_large() {
    // Both layouts, two targets:
    // y1 = 1 + 2 x1 - 3 x2, y2 = -0.5 + 0.25 x1 + 4 x2
    let m = 1500;
    let x1: Vec<f64> = (0..m).map(|i| (i as f64 * 0.37).sin()).collect();
    let x2: Vec<f64> = (0..m).map(|i| (i as f64 * 0.11).cos() + 0.5).collect();
    let mut xd = x1.clone();
    xd.extend(&x2);
    let mut yd: Vec<f64> = (0..m).map(|i| 1.0 + 2.0 * x1[i] - 3.0 * x2[i]).collect();
    yd.extend((0..m).map(|i| -0.5 + 0.25 * x1[i] + 4.0 * x2[i]));
    let x = matrix(xd, m, 2, Col);
    let y = matrix(yd, m, 2, Col);
    let expect = [[1.0, -0.5], [2.0, 0.25], [-3.0, 4.0]];
    let layouts = [
        (x.clone(), y.clone()),
        (x.change_shape(), y.change_shape()),
        (x.change_shape(), y.clone()),
        (x.clone(), y.change_shape()),
    ];
    for (input, tgt) in layouts {
        let coef = lm(&input, &tgt);
        assert_eq!((coef.nrow(), coef.ncol()), (3, 2));
        for i in 0..3 {
            for j in 0..2 {
                assert!((coef[(i, j)] - expect[i][j]).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn test_lm_rank_deficient_min_norm() {
    // y = 1 + 2 x
    let xs = [0.5, 1.0, 2.0, 3.5, 4.0, 7.0];
    let y = matrix(
        xs.iter().map(|x| 1.0 + 2.0 * x).collect::<Vec<f64>>(),
        6,
        1,
        Col,
    );

    // Duplicated column: the slope is split evenly
    let mut dup = xs.to_vec();
    dup.extend(xs);
    let coef = lm(&matrix(dup, 6, 2, Col), &y);
    for (i, c) in [1.0, 1.0, 1.0].iter().enumerate() {
        assert!((coef[(i, 0)] - c).abs() < 1e-10, "{:?}", coef);
    }

    // Constant column 3, aliased with the intercept: a + 3 d = 1 with minimum norm
    let mut cst = xs.to_vec();
    cst.extend([3.0; 6]);
    let coef = lm(&matrix(cst, 6, 2, Col), &y);
    for (i, c) in [0.1, 2.0, 0.3].iter().enumerate() {
        assert!((coef[(i, 0)] - c).abs() < 1e-10, "{:?}", coef);
    }
}

#[test]
fn test_lm_underdetermined_min_norm() {
    // Two rows, three coefficients: X^T (X X^T)^{-1} y
    let x = matrix(vec![1.0, 2.0, -1.0, 3.0], 2, 2, Row);
    let y = matrix(vec![2.0, -1.0, 0.5, 4.0], 2, 2, Col);
    let coef = lm(&x, &y);
    assert_eq!((coef.nrow(), coef.ncol()), (3, 2));
    let d = [[1.0, 1.0, 2.0], [1.0, -1.0, 3.0]];
    let mut a = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            a[i][j] = (0..3).map(|l| d[i][l] * d[j][l]).sum();
        }
    }
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    let inv = [
        [a[1][1] / det, -a[0][1] / det],
        [-a[1][0] / det, a[0][0] / det],
    ];
    for c in 0..2 {
        let yc = [y[(0, c)], y[(1, c)]];
        let w = [
            inv[0][0] * yc[0] + inv[0][1] * yc[1],
            inv[1][0] * yc[0] + inv[1][1] * yc[1],
        ];
        for l in 0..3 {
            let expect = d[0][l] * w[0] + d[1][l] * w[1];
            assert!((coef[(l, c)] - expect).abs() < 1e-12, "{:?}", coef);
        }
    }

    // One row: 7 [1, 4, 5] / 42
    let coef = lm(
        &matrix(vec![4.0, 5.0], 1, 2, Row),
        &matrix(vec![7.0], 1, 1, Col),
    );
    for (i, c) in [1.0, 4.0, 5.0].iter().enumerate() {
        assert!((coef[(i, 0)] - 7.0 * c / 42.0).abs() < 1e-14, "{:?}", coef);
    }

    // One row with a large value: [1, 1e200] / (1 + 1e400) * 1e200 without overflow
    let coef = lm(
        &matrix(vec![1e200], 1, 1, Col),
        &matrix(vec![1e200], 1, 1, Col),
    );
    assert!((coef[(1, 0)] - 1.0).abs() < 1e-15, "{:?}", coef);
    assert!((coef[(0, 0)] / 1e-200 - 1.0).abs() < 1e-14, "{:?}", coef);

    // Mean entirely in the kept subspace with h^2 overflowing: the solution is (1, 0, 0)
    let h = 2f64.powi(520);
    let x = matrix(vec![0.0, 0.0, 2.0 * h, 0.0], 2, 2, Row);
    let coef = lm(&x, &matrix(vec![1.0, 1.0], 2, 1, Col));
    assert!((coef[(0, 0)] - 1.0).abs() < 1e-14, "{:?}", coef);
    assert!(coef[(1, 0)].abs() < 1e-150, "{:?}", coef);
    assert_eq!(coef[(2, 0)], 0.0, "{:?}", coef);

    // Constant column next to a large one: its null-space component is small relative to
    // the largest mean but must be kept. y = 2: intercept = slope_2 = 1
    let x = matrix(vec![1e16, 1e16 + 2.0, 1e16 + 4.0, 1.0, 1.0, 1.0], 3, 2, Col);
    for input in [x.clone(), x.change_shape()] {
        let coef = lm(&input, &matrix(vec![2.0; 3], 3, 1, Col));
        for (i, c) in [1.0, 0.0, 1.0].iter().enumerate() {
            assert!((coef[(i, 0)] - c).abs() < 1e-12, "{:?}", coef);
        }
    }
    // Same with 1024 rows alternating 0 and 2^40: minimum norm (0.5, 0, 0.5)
    let h = 2f64.powi(39);
    let data: Vec<f64> = (0..1024)
        .flat_map(|i| [if i % 2 == 0 { 0.0 } else { 2.0 * h }, 1.0])
        .collect();
    let x = matrix(data, 1024, 2, Row);
    for input in [x.clone(), x.change_shape()] {
        let coef = lm(&input, &matrix(vec![1.0; 1024], 1024, 1, Col));
        for (i, c) in [0.5, 0.0, 0.5].iter().enumerate() {
            assert!((coef[(i, 0)] - c).abs() < 1e-12, "{:?}", coef);
        }
    }

    // x2 = a x1 + 1 with x1 alternating 0 and 2^31: minimum norm (1 + a^2, -a, 1) / (2 + a^2),
    // and the fitted values stay 1
    let (h, a) = (2f64.powi(30), 2f64.powi(-12));
    let data: Vec<f64> = (0..1024)
        .flat_map(|i| {
            let x = if i % 2 == 0 { 0.0 } else { 2.0 * h };
            [x, a * x + 1.0]
        })
        .collect();
    let x = matrix(data, 1024, 2, Row);
    let expect = [1.0 + a * a, -a, 1.0].map(|c| c / (2.0 + a * a));
    for input in [x.clone(), x.change_shape()] {
        let coef = lm(&input, &matrix(vec![1.0; 1024], 1024, 1, Col));
        for (i, c) in expect.iter().enumerate() {
            assert!((coef[(i, 0)] - c).abs() < 1e-9, "{:?}", coef);
        }
        for i in 0..2 {
            let fit = coef[(0, 0)] + coef[(1, 0)] * input[(i, 0)] + coef[(2, 0)] * input[(i, 1)];
            assert!((fit - 1.0).abs() < 1e-6, "row {} fit {} {:?}", i, fit, coef);
        }
    }

    // x2 = x1 + 1 with x1 alternating 0 and 2 h: the null-space part of the mean is small
    // relative to the mean but real. For h = 2^20 the minimum norm (2/3, -1/3, 1/3) keeps
    // the fitted values; for h = 2^39 applying it in floating point moves them by about
    // 2^40 eps, so the correction may be dropped, but the fitted values must stay 1
    for (e, min_norm) in [(20, true), (39, false)] {
        let h = 2f64.powi(e);
        let data: Vec<f64> = (0..1024)
            .flat_map(|i| {
                let x = if i % 2 == 0 { 0.0 } else { 2.0 * h };
                [x, x + 1.0]
            })
            .collect();
        let x = matrix(data, 1024, 2, Row);
        for input in [x.clone(), x.change_shape()] {
            let coef = lm(&input, &matrix(vec![1.0; 1024], 1024, 1, Col));
            if min_norm {
                for (i, c) in [2.0 / 3.0, -1.0 / 3.0, 1.0 / 3.0].iter().enumerate() {
                    assert!((coef[(i, 0)] - c).abs() < 1e-12, "{:?}", coef);
                }
            }
            for i in 0..2 {
                let fit =
                    coef[(0, 0)] + coef[(1, 0)] * input[(i, 0)] + coef[(2, 0)] * input[(i, 1)];
                assert!((fit - 1.0).abs() < 1e-6, "row {} fit {} {:?}", i, fit, coef);
            }
        }
    }

    // Truncated singular value 2 next to sqrt(2) 2^52: the smallest row (0, 1) projects
    // onto the numerical null space while the mean (0, 0) does not. The correction must
    // keep the exact fit of the constant target at every row
    let h = 2f64.powi(52);
    let x = matrix(vec![0.0, 1.0, h, -1.0, -h, -1.0, 0.0, 1.0], 4, 2, Row);
    for input in [x.clone(), x.change_shape()] {
        let coef = lm(&input, &matrix(vec![1.0; 4], 4, 1, Col));
        for i in 0..4 {
            let fit = coef[(0, 0)] + coef[(1, 0)] * input[(i, 0)] + coef[(2, 0)] * input[(i, 1)];
            assert!(
                (fit - 1.0).abs() < 1e-12,
                "row {} fit {} {:?}",
                i,
                fit,
                coef
            );
        }
    }

    // Shifted variant: a large first column must not loosen the check of the candidate
    let x = matrix(
        vec![h, 1.0, h, -1.0, 3.0 * h, 1.0, 3.0 * h, -1.0],
        4,
        2,
        Row,
    );
    for input in [x.clone(), x.change_shape()] {
        let coef = lm(&input, &matrix(vec![1.0; 4], 4, 1, Col));
        for i in 0..4 {
            let fit = coef[(0, 0)] + coef[(1, 0)] * input[(i, 0)] + coef[(2, 0)] * input[(i, 1)];
            assert!(
                (fit - 1.0).abs() < 1e-12,
                "row {} fit {} {:?}",
                i,
                fit,
                coef
            );
        }
    }

    // Cancelling products: rows (0, 1), (0, 1), (2^50, 2^50), (2^50, 2^50 + 2). The
    // correction must not move the fitted values of the constant target
    let h = 2f64.powi(50);
    let x = matrix(vec![0.0, 1.0, 0.0, 1.0, h, h, h, h + 2.0], 4, 2, Row);
    for input in [x.clone(), x.change_shape()] {
        let coef = lm(&input, &matrix(vec![1.0; 4], 4, 1, Col));
        for i in 0..4 {
            let fit = coef[(0, 0)] + coef[(1, 0)] * input[(i, 0)] + coef[(2, 0)] * input[(i, 1)];
            assert!((fit - 1.0).abs() < 1e-6, "row {} fit {} {:?}", i, fit, coef);
        }
    }

    // Duplicated huge column: the mean lies in the row space, so no correction and no 0/0
    let xs = [1e200, 2e200, 3e200];
    let mut dup = xs.to_vec();
    dup.extend(xs);
    let coef = lm(
        &matrix(dup, 3, 2, Col),
        &matrix(vec![1.0, 2.0, 3.0], 3, 1, Col),
    );
    assert!(coef[(0, 0)].abs() < 1e-10, "{:?}", coef);
    for i in 1..3 {
        assert!((coef[(i, 0)] / 0.5e-200 - 1.0).abs() < 1e-12, "{:?}", coef);
    }

    // Aliased constant column with a large offset: 1e8 x2 + a = 1 at minimum norm
    let xs = [0.5, 1.0, 2.0, 3.5];
    let mut cst = xs.to_vec();
    cst.extend([1e8; 4]);
    let y = matrix(
        xs.iter().map(|x| 1.0 + 2.0 * x).collect::<Vec<f64>>(),
        4,
        1,
        Col,
    );
    let coef = lm(&matrix(cst, 4, 2, Col), &y);
    let denom = 1.0 + 1e16;
    assert!((coef[(1, 0)] - 2.0).abs() < 1e-12, "{:?}", coef);
    assert!((coef[(0, 0)] * denom - 1.0).abs() < 1e-10, "{:?}", coef);
    assert!(
        (coef[(2, 0)] * denom / 1e8 - 1.0).abs() < 1e-10,
        "{:?}",
        coef
    );
}

#[test]
fn lm_checks_each_target_in_returned_units() {
    let h = 2f64.powi(1023);
    let x = matrix(vec![0., 1., 8., 9.], 2, 2, Row);
    let y = matrix(vec![h, h, 1., 1.], 2, 2, Col);
    for input in [&x, &x.change_shape()] {
        let coef = lm(input, &y);
        for i in 0..2 {
            let fit = coef[(0, 0)] + input[(i, 0)] * coef[(1, 0)] + input[(i, 1)] * coef[(2, 0)];
            assert!(fit.is_finite() && (fit / h - 1.).abs() <= 1e-6);
        }
        // The small target can safely use the minimum-norm correction.
        for (i, v) in [2. / 3., -1. / 3., 1. / 3.].iter().enumerate() {
            assert!((coef[(i, 1)] - v).abs() < 1e-12);
        }
    }
}

#[test]
fn test_lm_shifted_input() {
    // y = 3 + 0.5 x with x far from the origin
    for shift in [1e6, 1e8] {
        let xs: Vec<f64> = (0..20).map(|i| shift + i as f64).collect();
        let y = matrix(
            xs.iter().map(|x| 3.0 + 0.5 * x).collect::<Vec<f64>>(),
            20,
            1,
            Col,
        );
        let coef = lm(&matrix(xs, 20, 1, Col), &y);
        assert!((coef[(1, 0)] - 0.5).abs() < 1e-12, "{:?}", coef);
        assert!((coef[(0, 0)] - 3.0).abs() < 1e-6, "{:?}", coef);
    }

    // The mean 1e16 + 1 is not representable: y = x - 1e16
    let x = matrix(vec![1e16, 1e16 + 2.0], 2, 1, Col);
    let y = matrix(vec![0.0, 2.0], 2, 1, Col);
    let coef = lm(&x, &y);
    assert!((coef[(1, 0)] - 1.0).abs() < 1e-14, "{:?}", coef);
    assert!((coef[(0, 0)] / 1e16 + 1.0).abs() < 1e-14, "{:?}", coef);

    // Finite extreme values must not overflow in the shift or the mean
    let x = matrix(vec![1.0, -1.0], 2, 1, Col);
    let y = matrix(vec![1e308, -1e308], 2, 1, Col);
    let coef = lm(&x, &y);
    assert!(coef[(0, 0)].abs() < 1e293, "{:?}", coef);
    assert!((coef[(1, 0)] / 1e308 - 1.0).abs() < 1e-14, "{:?}", coef);

    // Four rows: the projection u^T y = 2e308 must not overflow before the division
    let x = matrix(vec![1.0, -1.0, 1.0, -1.0], 4, 1, Col);
    let y = matrix(vec![1e308, -1e308, 1e308, -1e308], 4, 1, Col);
    let coef = lm(&x, &y);
    assert!(coef[(0, 0)].abs() < 1e293, "{:?}", coef);
    assert!((coef[(1, 0)] / 1e308 - 1.0).abs() < 1e-14, "{:?}", coef);

    // The centered target -1.5e308 - 0.75e308 would overflow without scaling first
    let h = 1.5e308;
    let x2 = matrix(vec![-1.0, 1.0, 1.0, 1.0], 4, 1, Col);
    let coef = lm(&x2, &matrix(vec![-h, h, h, h], 4, 1, Col));
    assert!(coef[(0, 0)].abs() < 1e294, "{:?}", coef);
    assert!((coef[(1, 0)] / h - 1.0).abs() < 1e-14, "{:?}", coef);

    // Target near f64::MAX: the scaling exponent stays representable
    let y = matrix(vec![f64::MAX, -f64::MAX, f64::MAX, -f64::MAX], 4, 1, Col);
    let coef = lm(&x, &y);
    assert!((coef[(1, 0)] / f64::MAX - 1.0).abs() < 1e-14, "{:?}", coef);
}

#[test]
fn lm_constant_column_does_not_set_qr_scale() {
    let h = 2f64.powi(1000);
    let s = 2f64.powi(-1000);
    let x = matrix(vec![s, h, -s, h], 2, 2, Row);
    let y = matrix(vec![1., -1.], 2, 1, Col);
    for input in [&x, &x.change_shape()] {
        let coef = lm(input, &y);
        assert!((coef[(1, 0)] / h - 1.).abs() < 1e-12);
        for i in 0..2 {
            let fit = coef[(0, 0)] + coef[(1, 0)] * input[(i, 0)] + coef[(2, 0)] * h;
            assert!((fit - y[(i, 0)]).abs() < 1e-12);
        }
    }
}

#[test]
fn lm_reflectors_handle_extreme_scales() {
    let h = 1.5e308;
    let x = matrix(vec![-h, h, h, h], 4, 1, Col);
    for input in [&x, &x.change_shape()] {
        let coef = lm(input, &matrix(vec![1.; 4], 4, 1, Col));
        assert_eq!(coef[(0, 0)], 1.);
        assert_eq!(coef[(1, 0)], 0.);
    }
    for (h, target) in [
        (1e308f64, 1.),
        (1e-310, 1e-310),
        (2f64.powi(470), 2f64.powi(990)),
        (2f64.powi(-470), f64::from_bits(1 << 34)),
    ] {
        let x = matrix(vec![h, -h], 2, 1, Col);
        let y = matrix(vec![target, -target], 2, 1, Col);
        for input in [&x, &x.change_shape()] {
            let coef = lm(input, &y);
            assert!(coef.as_slice().iter().all(|v| v.is_finite()));
            assert!((coef[(1, 0)] / (target / h) - 1.).abs() < 1e-12);
            for i in 0..2 {
                let fit = coef[(0, 0)] + coef[(1, 0)] * input[(i, 0)];
                assert!((fit - y[(i, 0)]).abs() <= 1e-12 * target + f64::from_bits(1));
            }
        }
    }
}

#[test]
fn test_lm_intercept_only_and_empty() {
    // No input columns: the intercept is the mean of the target
    let x = matrix(Vec::<f64>::new(), 4, 0, Col);
    let y = matrix(vec![1.0, 2.0, 3.0, 6.0], 4, 1, Col);
    assert!(nearly_eq(lm(&x, &y)[(0, 0)], 3.0));

    // No rows: zero coefficients
    let x = matrix(Vec::<f64>::new(), 0, 2, Col);
    let y = matrix(Vec::<f64>::new(), 0, 1, Col);
    let coef = lm(&x, &y);
    assert_eq!((coef.nrow(), coef.ncol()), (3, 1));
    assert!((0..3).all(|i| coef[(i, 0)] == 0.0));
}

#[test]
#[should_panic]
fn test_lm_row_mismatch() {
    let x = matrix(vec![1.0, 2.0, 3.0], 3, 1, Col);
    let y = matrix(vec![1.0, 2.0], 2, 1, Col);
    lm(&x, &y);
}
