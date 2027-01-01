use peroxide::fuga::*;

#[test]
fn asymmetric_tridiagonal_system() {
    // [4 2 0; -1 5 3; 0 2 6] [1 -2 3]^T
    let x = tdma(
        vec![-1., 2.],
        vec![4., 5., 6.],
        vec![2., 3.],
        vec![0., -2., 14.],
    );
    assert_eq!((x.nrow(), x.ncol()), (3, 1));
    for (i, &v) in [1., -2., 3.].iter().enumerate() {
        assert!((x[(i, 0)] - v).abs() < 1e-14);
    }
    let x = tdma(vec![], vec![4.], vec![], vec![-6.]);
    assert_eq!(x[(0, 0)], -1.5);
}
