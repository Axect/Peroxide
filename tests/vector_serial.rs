use peroxide::fuga::*;

#[test]
fn real_scale_preserves_ieee_products() {
    let input = vec![-0.0, 0.0, f64::INFINITY, f64::NAN];
    let negative = input.mul_scalar(-1.0);
    assert_eq!(negative[0].to_bits(), 0.0f64.to_bits());
    assert_eq!(negative[1].to_bits(), (-0.0f64).to_bits());
    assert_eq!(negative[2], f64::NEG_INFINITY);
    assert!(negative[3].is_nan());
    assert!(input.mul_scalar(0.0)[2].is_nan());
    assert!(Vec::<f64>::new().mul_scalar(f64::NAN).is_empty());
}

#[test]
fn real_take_returns_only_the_requested_prefix() {
    let v = vec![-0.0, f64::INFINITY, f64::NAN];
    assert!(v.take(0).is_empty());
    assert!(Vec::<f64>::new().take(0).is_empty());
    let prefix = v.take(2);
    assert_eq!(prefix.len(), 2);
    assert_eq!(prefix[0].to_bits(), (-0.0f64).to_bits());
    assert_eq!(prefix[1], f64::INFINITY);
    assert!(v.take(3)[2].is_nan());
}

#[test]
#[should_panic]
fn real_take_rejects_an_oversize_prefix() {
    let _ = vec![1.0].take(2);
}

#[test]
fn normalize_divides_by_the_norm_at_extreme_scales() {
    for scale in [1e-300, 1.0, 1e300] {
        let v = vec![3.0 * scale, -4.0 * scale, -0.0];
        let result = v.normalize(Norm::L2);
        assert!((result[0] - 0.6).abs() < 1e-15, "scale={:e}", scale);
        assert!((result[1] + 0.8).abs() < 1e-15, "scale={:e}", scale);
        assert_eq!(result[2].to_bits(), (-0.0f64).to_bits());
    }
    let smallest = f64::from_bits(1);
    assert_eq!(vec![smallest].normalize(Norm::LInf), vec![1.0]);
    assert!(vec![0.0, -0.0]
        .normalize(Norm::L2)
        .iter()
        .all(|x| x.is_nan()));
    let inf = vec![f64::INFINITY, -1.0].normalize(Norm::L2);
    assert!(inf[0].is_nan());
    assert_eq!(inf[1].to_bits(), (-0.0f64).to_bits());
    assert!(Vec::<f64>::new().normalize(Norm::L2).is_empty());
}

#[test]
#[should_panic(expected = "cannot rank a vector containing NaN")]
fn rank_rejects_a_single_nan() {
    let _ = vec![f64::NAN].rank();
}

#[test]
#[should_panic(expected = "cannot rank a vector containing NaN")]
fn rank_rejects_a_nan_among_numbers() {
    let _ = vec![0.0, f64::NAN, f64::INFINITY].rank();
}

#[test]
fn empty_permutation_has_positive_sign() {
    assert_eq!(Vec::<f64>::new().sign(), 1.0);
}

#[test]
fn real_skip_rejects_oversize_offsets() {
    for n in [2, usize::MAX] {
        assert!(std::panic::catch_unwind(|| vec![1.0].skip(n)).is_err());
    }
}
