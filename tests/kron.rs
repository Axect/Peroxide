use peroxide::fuga::*;

#[test]
fn rectangular_product_preserves_block_order_and_layout() {
    let b = ml_matrix("2 -3 4;0 5 1");
    for a in [ml_matrix("2 3;4 -1;5 0"), ml_matrix("1 2"), ml_matrix("3")] {
        for x in [&a, &a.change_shape()] {
            for y in [&b, &b.change_shape()] {
                let m = x.kronecker(y);
                assert_eq!(m.shape(), (x.nrow() * 2, x.ncol() * 3));
                assert_eq!(
                    m.layout(),
                    match x.shape() {
                        (1, 1) => y.layout(),
                        (1, _) => Col,
                        _ => Row,
                    }
                );
                for i in 0..m.nrow() {
                    for j in 0..m.ncol() {
                        assert_eq!(m[(i, j)], x[(i / 2, j / 3)] * y[(i % 2, j % 3)]);
                    }
                }
            }
        }
    }
    assert_eq!(b.kronecker(&zeros(0, 3)).shape(), (0, 9));
}

#[cfg(feature = "complex")]
#[test]
fn complex_product_does_not_conjugate() {
    let i = C64::new(0., 1.);
    let a = cmatrix(vec![i, -i], 1, 2, Col);
    let b = cmatrix(vec![i, 2. * i], 2, 1, Row);
    let y = a.kronecker(&b);
    assert_eq!(y.layout(), Col);
    assert_eq!(y[(0, 0)], C64::new(-1., 0.));
    assert_eq!(y[(1, 1)], C64::new(2., 0.));
}
