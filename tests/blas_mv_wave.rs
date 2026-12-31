use peroxide::fuga::*;

#[test]
fn overwrite_and_retry_a_nonfirst_lane() {
    let mut a = matrix(vec![1.; 17 * 16], 17, 16, Row);
    for j in 0..16 {
        a[(13, j)] = 0.;
    }
    // Equal-sign partial sums overflow, but every finite partial sum
    // is exact even when the BLAS backend changes the reduction order.
    let large = f64::from_bits(2046u64 << 52); // 2^1023
    for j in [0, 8] {
        a[(13, j)] = large;
        a[(13, j + 1)] = -large;
    }
    let remainder = if cfg!(feature = "O3") {
        2f64.powi(980)
    } else {
        1.
    };
    a[(13, 10)] = remainder;
    let mut expected = [16.; 17];
    expected[13] = remainder;
    for m in [&a, &a.change_shape()] {
        let mut out = [f64::NAN; 17];
        gemv(1., m, &[1.; 16], 0., &mut out);
        assert_eq!(out, expected);
        out.fill(f64::INFINITY);
        gevm(1., &[1.; 16], &m.t(), 0., &mut out);
        assert_eq!(out, expected);
    }
}
