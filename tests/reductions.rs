extern crate peroxide;
use peroxide::fuga::*;

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// Deterministic values with mixed magnitudes so summation order affects rounding.
fn values(n: usize) -> Vec<f64> {
    (0..n)
        .map(|k| {
            let k = k as f64;
            1e8 + (k * 0.37).sin() * 1e-3 + k / 7.0
        })
        .collect()
}

fn both_layouts(r: usize, c: usize) -> [Matrix; 2] {
    let a = matrix(values(r * c), r, c, Row);
    let b = a.change_shape();
    [a, b]
}

#[test]
fn moments_preserve_small_spreads_and_cancellation() {
    assert_eq!(vec![1e16, 1., -1e16].mean(), 1. / 3.);
    assert_eq!(vec![1e16, 1e16 + 2.].var(), 2.);
    assert_eq!(vec![16777216f32, 16777218.].var(), 2.);
    assert_eq!(vec![f64::MAX; 7].mean(), f64::MAX);
    assert_eq!(vec![f64::MAX; 7].var(), 0.);
    let (h, s) = (f64::MAX, f64::from_bits(4));
    let v = vec![h, h, -h, -h, s, s, s, s];
    assert_eq!(v.mean().to_bits(), 2);
    let m = matrix(v, 8, 1, Col);
    for a in [&m, &m.change_shape()] {
        assert_eq!(a.mean()[0].to_bits(), 2);
    }
    for x in [1e-200f64, 1e200, 1e308] {
        let v = vec![x, -x];
        assert_eq!(v.mean(), 0.);
        assert!((v.sd() / x - std::f64::consts::SQRT_2).abs() < 1e-15);
        let m = matrix(vec![x, 1e16, -x, 1e16 + 2.], 2, 2, Row);
        for a in [&m, &m.change_shape()] {
            assert_eq!(a.mean(), [0., 1e16]);
            assert_eq!(a.var(), [v.var(), 2.]);
            assert_eq!(a.sd(), [v.sd(), std::f64::consts::SQRT_2]);
        }
    }
}

#[test]
fn matrix_stats_match_column_vectors_bitwise() {
    for &(r, c) in &[(2, 3), (5, 1), (9, 4), (17, 3), (32, 4), (101, 17)] {
        for m in both_layouts(r, c) {
            let cols: Vec<Vec<f64>> = (0..c).map(|j| m.col(j)).collect();
            let mean: Vec<f64> = cols.iter().map(|v| v.mean()).collect();
            let var: Vec<f64> = cols.iter().map(|v| v.var()).collect();
            let sd: Vec<f64> = cols.iter().map(|v| v.sd()).collect();
            assert_eq!(bits(&m.mean()), bits(&mean));
            assert_eq!(bits(&m.var()), bits(&var));
            assert_eq!(bits(&m.sd()), bits(&sd));
        }
    }
}

#[test]
fn rowwise_extreme_columns_are_independent() {
    let mut data = Vec::new();
    for i in 0..64 {
        let sign = if i % 2 == 0 { 1. } else { -1. };
        data.extend([
            f64::MAX,
            sign * 1e-200,
            sign * 1e308,
            i as f64,
            1.,
            f64::NAN,
        ]);
    }
    let a = matrix(data, 64, 6, Row);
    let b = a.change_shape();
    assert_eq!(bits(&a.mean()), bits(&b.mean()));
    assert_eq!(bits(&a.var()), bits(&b.var()));
    assert_eq!(bits(&a.sd()), bits(&b.sd()));
}

#[test]
fn matrix_stats_empty_cases() {
    let empty: Vec<f64> = Vec::new();
    for shape in [Row, Col] {
        // No rows: every column behaves like an empty vector.
        let m = matrix(Vec::<f64>::new(), 0, 3, shape);
        assert_eq!(bits(&m.mean()), bits(&[empty.mean(); 3]));
        assert_eq!(bits(&m.var()), bits(&[empty.var(); 3]));
        assert_eq!(bits(&m.sd()), bits(&[empty.sd(); 3]));

        // No columns: no statistics.
        let m = matrix(Vec::<f64>::new(), 3, 0, shape);
        assert!(m.mean().is_empty());
        assert!(m.var().is_empty());
        assert!(m.sd().is_empty());
    }
}

#[test]
fn matrix_stats_single_row() {
    for shape in [Row, Col] {
        let m = matrix(vec![1.5, -2.0], 1, 2, shape);
        assert_eq!(m.mean(), vec![1.5, -2.0]);
        assert!(std::panic::catch_unwind(|| m.var()).is_err());
        assert!(std::panic::catch_unwind(|| m.sd()).is_err());
    }
}

#[test]
fn matrix_stats_propagate_nan() {
    for shape in [Row, Col] {
        let m = matrix(vec![1.0, f64::NAN, 3.0, 4.0], 2, 2, shape);
        let reference: Vec<Vec<f64>> = (0..2).map(|j| m.col(j)).collect();
        let mean: Vec<f64> = reference.iter().map(|v| v.mean()).collect();
        let var: Vec<f64> = reference.iter().map(|v| v.var()).collect();
        assert_eq!(bits(&m.mean()), bits(&mean));
        assert_eq!(bits(&m.var()), bits(&var));
    }
}

#[test]
fn row_col_extraction_both_layouts() {
    let (r, c) = (4, 3);
    for m in both_layouts(r, c) {
        for i in 0..r {
            let expected: Vec<f64> = (0..c).map(|j| m[(i, j)]).collect();
            assert_eq!(m.row(i), expected);
        }
        for j in 0..c {
            let expected: Vec<f64> = (0..r).map(|i| m[(i, j)]).collect();
            assert_eq!(m.col(j), expected);
        }
        let rows: Vec<Vec<f64>> = (0..r).map(|i| m.row(i)).collect();
        assert_eq!(m.to_vec(), rows);
        assert_eq!(m.take_row(2), m.submat((0, 0), (1, c - 1)));
        assert_eq!(m.take_col(2), m.submat((0, 0), (r - 1, 1)));
    }
}

#[test]
fn row_col_extraction_degenerate() {
    for shape in [Row, Col] {
        let m = matrix(Vec::<f64>::new(), 0, 3, shape);
        assert!(m.col(2).is_empty());
        assert!(m.to_vec().is_empty());
        let m = matrix(Vec::<f64>::new(), 3, 0, shape);
        assert!(m.row(2).is_empty());
        assert_eq!(m.to_vec(), vec![Vec::<f64>::new(); 3]);

        let m = matrix(vec![1.0, 2.0], 1, 2, shape);
        assert!(std::panic::catch_unwind(|| m.row(1)).is_err());
        assert!(std::panic::catch_unwind(|| m.col(2)).is_err());
    }
}

#[test]
fn trace_matches_diag_sum() {
    for m in both_layouts(5, 5) {
        let expected: f64 = m.diag().iter().sum();
        assert_eq!(m.trace().to_bits(), expected.to_bits());
    }
    let nan = matrix(vec![1.0, 0.0, 0.0, f64::NAN], 2, 2, Col);
    assert!(nan.trace().is_nan());
    let empty = matrix(Vec::<f64>::new(), 0, 0, Row);
    let empty_sum: f64 = Vec::<f64>::new().iter().sum();
    assert_eq!(empty.trace().to_bits(), empty_sum.to_bits());
    let rect = matrix(vec![1.0; 6], 2, 3, Row);
    assert!(std::panic::catch_unwind(|| rect.trace()).is_err());
}

#[test]
fn mixed_layout_dot_matches_reshaped_dot_bitwise() {
    for &(r, c) in &[(0, 0), (0, 3), (1, 7), (2, 4), (3, 3), (17, 3), (5, 13)] {
        let a = matrix(values(r * c), r, c, Row);
        let b = matrix(
            values(r * c)
                .iter()
                .map(|x| 1.0 / x - 0.5)
                .collect::<Vec<_>>(),
            r,
            c,
            Col,
        );
        let reference = a.clone().into_vec().dot(&b.change_shape().into_vec());
        assert_eq!(a.dot(&b).to_bits(), reference.to_bits());
        let reference = b.clone().into_vec().dot(&a.change_shape().into_vec());
        assert_eq!(b.dot(&a).to_bits(), reference.to_bits());
    }

    // Mismatched sizes keep the existing truncating behaviour.
    let a = matrix(values(6), 2, 3, Row);
    let b = matrix(values(12), 3, 4, Col);
    let reference = a.clone().into_vec().dot(&b.change_shape().into_vec());
    assert_eq!(a.dot(&b).to_bits(), reference.to_bits());

    let a = matrix(vec![1.0, f64::NAN, 2.0, 3.0], 2, 2, Row);
    let b = matrix(vec![1.0; 4], 2, 2, Col);
    assert!(a.dot(&b).is_nan());
}

#[test]
fn solve_mat_matches_columnwise_solve() {
    let a = ml_matrix("4 -2 1; 3 6 -4; 2 1 8");
    for a in [a.clone(), a.change_shape()] {
        for b in both_layouts(3, 4) {
            let x = a.solve_mat(&b, LU);
            assert_eq!((x.nrow(), x.ncol()), (3, 4));
            for j in 0..4 {
                let expected = a.solve(&b.col(j), LU);
                for i in 0..3 {
                    assert!((x[(i, j)] - expected[i]).abs() <= 1e-12 * (1. + expected[i].abs()));
                }
            }
        }
        let none = a.solve_mat(&matrix(Vec::<f64>::new(), 3, 0, Col), LU);
        assert_eq!((none.nrow(), none.ncol()), (3, 0));
    }
}
