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
fn rank_accepts_empty_and_singleton_vectors() {
    assert!(Vec::<f64>::new().rank().is_empty());
    for x in [1.0, -0.0, f64::INFINITY, f64::NAN] {
        assert_eq!(vec![x].rank(), vec![0]);
    }
}

#[test]
#[should_panic(expected = "cannot rank a vector containing NaN")]
fn rank_rejects_a_nan_among_numbers() {
    let _ = vec![0.0, f64::NAN].rank();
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

fn check_vector_cases(alphabet: &[f64], mut check: impl FnMut(&Vec<f64>)) {
    for len in 0..=5 {
        let mut input = vec![0.0; len as usize];
        for mut digits in 0..alphabet.len().pow(len) {
            for value in &mut input {
                *value = alphabet[digits % alphabet.len()];
                digits /= alphabet.len();
            }
            check(&input);
        }
    }
    check(&alphabet.iter().copied().cycle().take(257).collect());
}

#[test]
fn rank_matches_descending_ordinal_counts() {
    let alphabet = [f64::NEG_INFINITY, -0.0, 0.0, f64::INFINITY, 1.0];
    check_vector_cases(&alphabet, |v| {
        let expected: Vec<_> = v
            .iter()
            .enumerate()
            .map(|(i, x)| {
                v.iter()
                    .enumerate()
                    .filter(|&(j, y)| y > x || (y == x && j < i))
                    .count()
            })
            .collect();
        assert_eq!(v.rank(), expected, "input: {:?}", v);
    });
}

#[test]
fn sign_matches_strict_inversions_with_nan_barriers() {
    let alphabet = [f64::NEG_INFINITY, -0.0, 0.0, f64::INFINITY, 1.0, f64::NAN];
    let check = |v: &Vec<f64>| {
        let mut sorted = v.clone();
        let mut expected = 1.0;
        for end in (1..sorted.len()).rev() {
            for i in 0..end {
                if sorted[i] > sorted[i + 1] {
                    sorted.swap(i, i + 1);
                    expected = -expected;
                }
            }
        }
        assert_eq!(v.sign(), expected, "input: {:?}", v);
    };
    check_vector_cases(&alphabet, check);
    for len in [31, 32, 33, 257] {
        let mut v: Vec<_> = (0..len)
            .map(|i| alphabet[(i * 29 + i / 11) % (alphabet.len() - 1)])
            .collect();
        check(&v);
        v.swap(0, 1);
        check(&v);
        if len == 257 {
            v[64] = f64::NAN;
            v[132] = f64::NAN;
            check(&v);
        }
    }

    let nan = f64::NAN;
    let mut mixed = vec![nan, nan];
    mixed.extend((0..34).rev().map(f64::from));
    let short_start = mixed.len() + 1;
    mixed.extend([nan, 1.0, -0.0, nan, nan]);
    mixed.extend((0..40).map(f64::from));
    mixed.push(nan);
    mixed.extend((0..35).rev().map(f64::from));
    mixed.push(nan);
    check(&mixed);
    mixed.swap(short_start, short_start + 1);
    check(&mixed);
}

#[test]
fn real_skip_copies_the_requested_suffix_bitwise() {
    let v = vec![f64::from_bits(0x7ff8_0000_0000_0042), -0.0, f64::INFINITY];
    for n in 0..=v.len() {
        let expected: Vec<_> = v[n..].iter().map(|x: &f64| x.to_bits()).collect();
        let actual: Vec<_> = v.skip(n).iter().map(|x| x.to_bits()).collect();
        assert_eq!(actual, expected);
    }
    assert!(Vec::<f64>::new().skip(0).is_empty());
}
