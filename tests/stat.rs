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
