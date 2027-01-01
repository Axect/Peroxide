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
    let r_quant1 = c!(-1.91376887, -0.61781348, -0.35872557, 0.87758267, 3.42862409);
    let r_quant2 = c!(-1.91376887, -0.61781348, -0.21796148, 0.87758267, 3.42862409);

    let quant1 = quantile(&x, Type1);
    let quant2 = quantile(&x, Type2);

    for i in 0..r_quant1.len() {
        assert!(approx_eq!(f64, quant1[i], r_quant1[i], ulps = 7), "Type1 {}", i);
        assert!(approx_eq!(f64, quant2[i], r_quant2[i], ulps = 7), "Type2 {}", i);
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
    assert!(Vec::<f64>::new().quantiles(vec![0.1, 0.9], Type7).iter().all(|x| x.is_nan()));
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
