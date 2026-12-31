use peroxide::fuga::*;

#[test]
fn overwrite_and_retry_a_nonfirst_lane() {
    let mut a = matrix(vec![1.; 17 * 16], 17, 16, Row);
    for j in 0..16 {
        a[(13, j)] = 0.;
    }
    for j in [0, 8] {
        a[(13, j)] = 1e308;
        a[(13, j + 1)] = -1e308;
    }
    a[(13, 10)] = 1.;
    let mut expected = [16.; 17];
    expected[13] = 1.;
    for m in [&a, &a.change_shape()] {
        let mut out = [f64::NAN; 17];
        gemv(1., m, &[1.; 16], 0., &mut out);
        assert_eq!(out, expected);
        out.fill(f64::INFINITY);
        gevm(1., &[1.; 16], &m.t(), 0., &mut out);
        assert_eq!(out, expected);
    }
}
