#[macro_use]
extern crate peroxide;
extern crate float_cmp;

use peroxide::fuga::*;

use float_cmp::approx_eq;

#[test]
fn median_test() {
    let x = c!(
        -0.2916147, -0.3337195, -1.0122433, 0.2277551, -0.6411655, -0.8884030, 0.9815194,
        0.4349972, 1.3155894, -0.9229355, -1.3184645, -1.8527022, -0.1456019, 0.8760155, 0.8440163,
        0.8368303, -0.3762078, -0.2943640, 1.7240564, 0.1205960, -0.6159046, -0.1198179,
        -0.1825441, -0.7661009, -1.0707063, 1.8720706, 2.6693305, 1.5127834, -1.5052847, 0.3765511
    );

    let med = x.quantile(0.5, Type2);
    assert_eq!(med, -0.164073);
}

#[test]
fn quantile_test() {
    let x = c!(
        1.72167933,
        -0.06601524,
        0.87758267,
        1.83685825,
        -0.59429329,
        0.07168048,
        -0.78776783,
        -1.91376887,
        0.10569423,
        -0.07719739,
        3.42862409,
        -0.73265391,
        -0.44499621,
        1.16806751,
        -1.34794859,
        -0.54140654,
        -1.62862235,
        -0.55479844,
        -0.91070675,
        -0.35872557,
        0.02123678,
        -0.36700077,
        1.82274001,
        -0.94475479,
        0.33456427,
        -0.60531382,
        1.57232375,
        0.33201748,
        -0.61781348,
        0.88329755
    );

    // R: quantile(x, type = 1) and quantile(x, type = 2)
    let r_quant1 = c!(
        -1.91376887,
        -0.61781348,
        -0.35872557,
        0.87758267,
        3.42862409
    );
    let r_quant2 = c!(
        -1.91376887,
        -0.61781348,
        -0.21796148,
        0.87758267,
        3.42862409
    );

    let quant1 = quantile(&x, Type1);
    let quant2 = quantile(&x, Type2);

    for i in 0..r_quant1.len() {
        assert!(
            approx_eq!(f64, quant1[i], r_quant1[i], ulps = 7),
            "Type1 {}",
            i
        );
        assert!(
            approx_eq!(f64, quant2[i], r_quant2[i], ulps = 7),
            "Type2 {}",
            i
        );
    }
}

#[test]
fn quantile_length_test() {
    let data = vec![0f64; 7592];
    let q1 = quantile(&data, QType::Type1);
    let q2 = quantile(&data, QType::Type2);

    assert!(q1.iter().zip(q2.iter()).all(|(x, y)| *x == *y));
}

#[test]
fn median_of_all_lengths_test() {
    for n in 1..=1000 {
        let x: Vec<f64> = (0..n).map(|i| i as f64).collect();
        assert_eq!(x.median(), (n - 1) as f64 / 2f64, "length {}", n);
    }
}

#[test]
fn quantile_at_whole_position_test() {
    // q * n is a whole number k, so Type1 is the k-th value and Type2 is the
    // mean of the k-th and the next value.
    for (n, q, k) in [
        (10, 0.3, 3),
        (35, 0.2, 7),
        (55, 0.8, 44),
        (70, 0.1, 7),
        (98, 0.5, 49),
    ] {
        let x: Vec<f64> = (1..=n).map(|i| i as f64).collect();
        assert_eq!(x.quantile(q, Type1), k as f64, "n = {}, q = {}", n, q);
        assert_eq!(x.quantile(q, Type2), k as f64 + 0.5, "n = {}, q = {}", n, q);
    }
}

#[test]
fn quantile_close_to_one_test() {
    let x: Vec<f64> = (1..=10).map(|i| i as f64).collect();
    let q = 1f64 - f64::EPSILON / 2f64;
    assert_eq!(x.quantile(q, Type1), 10f64);
    assert_eq!(x.quantile(q, Type2), 10f64);
}

const ALL_TYPES: [QType; 9] = [
    Type1, Type2, Type3, Type4, Type5, Type6, Type7, Type8, Type9,
];

#[test]
fn quantile_all_types_match_r_test() {
    // R 4.6.2: x <- c(3,1,4,1,5,9,2,6,5,3,5); quantile(x, p, type = t)
    let x = vec![3f64, 1., 4., 1., 5., 9., 2., 6., 5., 3., 5.];
    #[rustfmt::skip]
    let probs = [
        0.0, 0.01, 0.05, 0.1, 1.0 / 6.0, 0.2, 0.25, 1.0 / 3.0, 0.4, 0.5, 0.6, 2.0 / 3.0, 0.75,
        0.8, 0.9, 0.95, 0.99, 1.0,
    ];
    #[rustfmt::skip]
    let r_ref: [[f64; 18]; 9] = [
        [1., 1., 1., 1., 1., 2., 2., 3., 3., 4., 5., 5., 5., 5., 6., 9., 9., 9.],
        [1., 1., 1., 1., 1., 2., 2., 3., 3., 4., 5., 5., 5., 5., 6., 9., 9., 9.],
        [1., 1., 1., 1., 1., 1., 2., 3., 3., 4., 5., 5., 5., 5., 6., 6., 9., 9.],
        [1., 1., 1., 1., 1., 1.2000000000000002, 1.75, 2.6666666666666665, 3., 3.5,
         4.5999999999999996, 5., 5., 5., 5.9000000000000004, 7.3499999999999979,
         8.6700000000000017, 9.],
        [1., 1., 1., 1., 1.333333333333333, 1.7000000000000002, 2.25, 3., 3., 4., 5., 5., 5.,
         5.3000000000000007, 7.2000000000000011, 8.8499999999999979, 9., 9.],
        [1., 1., 1., 1., 1., 1.4000000000000004, 2., 3., 3., 4., 5., 5., 5.,
         5.6000000000000014, 8.4000000000000021, 9., 9., 9.],
        [1., 1., 1., 1., 1.6666666666666665, 2., 2.5, 3., 3., 4., 5., 5., 5., 5., 6., 7.5,
         8.7000000000000011, 9.],
        [1., 1., 1., 1., 1.2222222222222219, 1.6000000000000001, 2.1666666666666665, 3., 3.,
         4., 5., 5., 5., 5.4000000000000004, 7.5999999999999996, 9., 9., 9.],
        [1., 1., 1., 1., 1.25, 1.625, 2.1875, 3., 3., 4., 5., 5., 5., 5.375, 7.5, 9., 9., 9.],
    ];
    for (t, expect) in ALL_TYPES.iter().zip(r_ref.iter()) {
        let batch = x.quantiles(probs.to_vec(), *t);
        for (i, &p) in probs.iter().enumerate() {
            let single = x.quantile(p, *t);
            assert!(
                approx_eq!(f64, single, expect[i], ulps = 4),
                "{:?}, p = {}: {} vs R {}",
                t,
                p,
                single,
                expect[i]
            );
            assert_eq!(batch[i], single, "{:?}, p = {}", t, p);
        }
    }
}

#[test]
fn quantile_edge_cases_test() {
    let one = vec![2.5f64];
    let inf = vec![f64::INFINITY; 3];
    for t in ALL_TYPES {
        for p in [0.0, 0.3, 0.5, 1.0] {
            assert_eq!(one.quantile(p, t), 2.5, "{:?}, p = {}", t, p);
            assert_eq!(inf.quantile(p, t), f64::INFINITY, "{:?}, p = {}", t, p);
        }
        assert!(Vec::<f64>::new().quantile(0.5, t).is_nan());
        assert!(vec![1f64, f64::NAN, 3.].quantile(0.5, t).is_nan());
        assert!(one.quantile(f64::NAN, t).is_nan());
        // Probabilities a rounding error outside [0, 1] are clamped, as in R.
        assert_eq!(one.quantile(1.0 + 1e-15, t), 2.5);
        assert_eq!(one.quantile(-1e-15, t), 2.5);
    }
    let q = vec![0.5f64, f64::NAN, 0.0];
    let v = vec![4f64, 2., 8.].quantiles(q, Type7);
    assert_eq!(v[0], 4.0);
    assert!(v[1].is_nan());
    assert_eq!(v[2], 2.0);
    assert!(Vec::<f64>::new()
        .quantiles(vec![0.1, 0.9], Type7)
        .iter()
        .all(|x| x.is_nan()));
}

#[test]
fn quantiles_any_order_test() {
    // Unsorted probabilities with repeats and duplicated data must agree with single calls.
    let x: Vec<f64> = (0..257).map(|i| ((i * 37) % 101) as f64).collect();
    let q = vec![0.9, 0.1, 0.5, 0.5, 1.0, 0.0, 0.33, 0.999, 0.25, 0.75];
    for t in ALL_TYPES {
        let batch = x.quantiles(q.clone(), t);
        for (i, &p) in q.iter().enumerate() {
            assert_eq!(batch[i], x.quantile(p, t), "{:?}, p = {}", t, p);
        }
    }
}

#[test]
#[should_panic(expected = "outside [0, 1]")]
fn quantile_above_one_panics_test() {
    vec![1f64, 2., 3.].quantile(1.1, Type7);
}

#[test]
#[should_panic(expected = "outside [0, 1]")]
fn quantiles_below_zero_panics_test() {
    vec![1f64, 2., 3.].quantiles(vec![0.5, -0.1], Type1);
}

#[test]
fn quantile_next_to_whole_positions_match_r_test() {
    // R 4.6.2: quantile(1:10, p, type = t) for p one ulp below, at, and one ulp above
    // probabilities whose positions are whole numbers or ties.
    let x: Vec<f64> = (1..=10).map(|i| i as f64).collect();
    #[rustfmt::skip]
    let probs = [
        0.049999999999999996, 0.050000000000000003, 0.05000000000000001, 0.14999999999999997,
        0.14999999999999999, 0.15000000000000002, 0.19999999999999998, 0.20000000000000001,
        0.20000000000000004, 0.24999999999999997, 0.25, 0.25000000000000006,
        0.29999999999999993, 0.29999999999999999, 0.30000000000000004, 0.34999999999999992,
        0.34999999999999998, 0.35000000000000003, 0.49999999999999994, 0.5,
        0.50000000000000011, 0.69999999999999984, 0.69999999999999996, 0.70000000000000007,
        0.94999999999999984, 0.94999999999999996, 0.95000000000000007, 4.9406564584124654e-324,
        0.99999999999999989,
    ];
    #[rustfmt::skip]
    let r_ref: [[f64; 29]; 9] = [
        [1., 1., 1., 2., 2., 2., 2., 2., 3., 3., 3., 3., 3., 3., 4., 4., 4., 4., 5., 5., 6., 7., 7.,
         8., 10., 10., 10., 1., 10.],
        [1., 1., 1., 2., 2., 2., 2.5, 2.5, 3., 3., 3., 3., 3.5, 3.5, 4., 4., 4., 4., 5.5, 5.5, 6.,
         7.5, 7.5, 8., 10., 10., 10., 1., 10.],
        [1., 1., 1., 2., 2., 2., 2., 2., 2., 3., 2., 3., 3., 3., 3., 4., 4., 4., 5., 5., 5., 7., 7.,
         7., 10., 10., 10., 1., 10.],
        [1., 1., 1., 1.4999999999999996, 1.5, 1.5000000000000002, 2., 2., 2.,
         2.4999999999999996, 2.5, 2.5000000000000004, 3., 3., 3., 3.4999999999999991, 3.5,
         3.5000000000000004, 5., 5., 5.0000000000000009, 7., 7., 7.0000000000000009,
         9.4999999999999982, 9.5, 9.5, 1., 10.],
        [1., 1., 1., 2., 2., 2., 2.5, 2.5, 2.5000000000000004, 3., 3., 3., 3.4999999999999991,
         3.5, 3.5000000000000004, 4., 4., 4., 5.4999999999999991, 5.5, 5.5000000000000009,
         7.4999999999999982, 7.5, 7.5000000000000009, 10., 10., 10., 1., 10.],
        [1., 1., 1., 1.6499999999999997, 1.6499999999999999, 1.6500000000000004,
         2.1999999999999997, 2.2000000000000002, 2.2000000000000006, 2.7499999999999996, 2.75,
         2.7500000000000004, 3.2999999999999994, 3.2999999999999998, 3.3000000000000007,
         3.8499999999999992, 3.8499999999999996, 3.8500000000000005, 5.4999999999999991, 5.5,
         5.5000000000000009, 7.6999999999999984, 7.6999999999999993, 7.7000000000000011, 10.,
         10., 10., 1., 10.],
        [1.45, 1.45, 1.4500000000000002, 2.3499999999999996, 2.3499999999999996,
         2.3500000000000001, 2.7999999999999998, 2.7999999999999998, 2.8000000000000003,
         3.2499999999999996, 3.25, 3.2500000000000004, 3.6999999999999993, 3.6999999999999997,
         3.7000000000000002, 4.1499999999999995, 4.1500000000000004, 4.1500000000000004,
         5.4999999999999991, 5.5, 5.5000000000000009, 7.2999999999999989, 7.2999999999999998,
         7.3000000000000007, 9.5499999999999989, 9.5499999999999989, 9.5500000000000007, 1.,
         9.9999999999999982],
        [1., 1., 1., 1.8833333333333326, 1.8833333333333331, 1.8833333333333333,
         2.3999999999999999, 2.3999999999999999, 2.4000000000000004, 2.9166666666666661,
         2.9166666666666665, 2.916666666666667, 3.4333333333333322, 3.4333333333333331,
         3.4333333333333336, 3.9499999999999988, 3.9499999999999993, 3.9500000000000002,
         5.4999999999999982, 5.4999999999999991, 5.5, 7.5666666666666638, 7.5666666666666647,
         7.5666666666666664, 10., 10., 10., 1., 10.],
        [1., 1., 1., 1.9124999999999996, 1.9124999999999999, 1.9125000000000003,
         2.4249999999999998, 2.4250000000000003, 2.4250000000000003, 2.9374999999999996,
         2.9375, 2.9375000000000004, 3.4499999999999993, 3.4499999999999997,
         3.4500000000000006, 3.962499999999999, 3.9624999999999999, 3.9625000000000004,
         5.4999999999999991, 5.5, 5.5000000000000009, 7.549999999999998, 7.5499999999999998,
         7.5500000000000007, 10., 10., 10., 1., 10.],
    ];
    for (t, expect) in ALL_TYPES.iter().zip(r_ref.iter()) {
        let batch = x.quantiles(probs.to_vec(), *t);
        for (i, &p) in probs.iter().enumerate() {
            assert_eq!(x.quantile(p, *t), expect[i], "{:?}, p = {:e}", t, p);
            assert_eq!(batch[i], expect[i], "{:?}, p = {:e}", t, p);
        }
    }
}

#[test]
fn quantile_interpolation_extremes_test() {
    // Type7 keeps a weight of one ulp: 1 + (n - 1) q = 1 + 2^-52 exactly.
    assert_eq!(vec![0., 2f64.powi(52)].quantile(f64::EPSILON, Type7), 1.);
    // Midpoints neither underflow nor overflow.
    let sub = vec![f64::from_bits(1), f64::from_bits(5)];
    assert_eq!(sub.median().to_bits(), 3);
    assert_eq!(vec![f64::MAX, f64::MAX * 0.5].median(), f64::MAX * 0.75);
    // Infinite order statistics, as in R.
    let ninf = f64::NEG_INFINITY;
    let pinf = f64::INFINITY;
    for t in [Type2, Type5, Type7] {
        assert_eq!(vec![ninf, 1.].quantile(0.5, t), ninf, "{:?}", t);
        assert_eq!(vec![1., pinf].quantile(0.5, t), pinf, "{:?}", t);
        assert!(vec![ninf, pinf].quantile(0.5, t).is_nan(), "{:?}", t);
    }
}

#[test]
fn empty_and_nan_requests() {
    let x = vec![3., 1., 2.];
    assert!(x.quantiles(vec![], Type7).is_empty());
    assert!(x.quantiles(vec![f64::NAN], Type7)[0].is_nan());
    let q = x.quantiles(vec![0.5, f64::NAN, 1.], Type7);
    assert_eq!(q[0], 2.);
    assert!(q[1].is_nan());
    assert_eq!(q[2], 3.);
}

#[test]
fn quantile_order_across_signs_test() {
    let tiny = f64::from_bits(1);
    let x = vec![
        1.,
        -tiny,
        f64::INFINITY,
        -1.,
        0.,
        f64::MAX,
        -f64::MAX,
        tiny,
        f64::NEG_INFINITY,
        0.5,
    ];
    let sorted = [
        f64::NEG_INFINITY,
        -f64::MAX,
        -1.,
        -tiny,
        0.,
        tiny,
        0.5,
        1.,
        f64::MAX,
        f64::INFINITY,
    ];
    let q: Vec<f64> = (1..=10).map(|k| k as f64 / 10.).collect();
    let batch = x.quantiles(q.clone(), Type1);
    for (k, &p) in q.iter().enumerate() {
        assert_eq!(x.quantile(p, Type1), sorted[k], "p = {}", p);
        assert_eq!(batch[k], sorted[k], "p = {}", p);
    }
    // A NaN of either sign gives NaN.
    assert!(vec![1., -f64::NAN, 2.].quantile(0.5, Type7).is_nan());
    assert!(vec![1., -f64::NAN, 2.].quantiles(vec![0.5], Type7)[0].is_nan());
}
