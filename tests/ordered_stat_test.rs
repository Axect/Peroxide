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

    let r_quant1 = c!(-1.9137689, -0.6178135, -0.3587256, 0.8775827, 3.4286241);
    let r_quant2 = c!(-1.9137689, -0.6178135, -0.2179615, 0.8775827, 3.4286241);

    let quant1 = quantile(&x, Type1);
    let quant2 = quantile(&x, Type2);

    for i in 0..r_quant1.len() {
        if approx_eq!(f64, quant1[i], r_quant1[i], ulps = 7)
            || approx_eq!(f64, quant2[i], r_quant2[i], ulps = 7)
        {
            panic!("Quantile is not matched with R");
        }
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

#[test]
fn quantile_types_3_to_9_table_test() {
    let x = c!(3.0, -1.5, 8.0, 0.25, 12.0, 7.0, -4.0, 5.5, 2.0, 9.0);
    let qs = [0.0, 0.05, 0.25, 0.5, 0.55, 0.9, 1.0];
    let cases = [
        (Type3, [-4.0, -4.0, -1.5, 3.0, 5.5, 9.0, 12.0]),
        (Type4, [-4.0, -4.0, -0.625, 3.0, 4.25, 9.0, 12.0]),
        (Type5, [-4.0, -4.0, 0.25, 4.25, 5.5, 10.5, 12.0]),
        (Type6, [-4.0, -4.0, -0.1875, 4.25, 5.575, 11.7, 12.0]),
        (Type7, [-4.0, -2.875, 0.6875, 4.25, 5.375, 9.3, 12.0]),
        (
            Type8,
            [-4.0, -4.0, 0.25 * (5.0 / 12.0), 4.25, 5.525, 10.9, 12.0],
        ),
        (Type9, [-4.0, -4.0, 0.140625, 4.25, 5.51875, 10.8, 12.0]),
    ];

    for &(qtype, expected) in &cases {
        let got_all = x.quantiles(qs.to_vec(), qtype);
        for i in 0..qs.len() {
            let got = x.quantile(qs[i], qtype);
            assert!(
                (got - expected[i]).abs() <= 1e-12,
                "{:?}, q = {}: got {}, expected {}",
                qtype,
                qs[i],
                got,
                expected[i]
            );
            assert!(
                (got_all[i] - expected[i]).abs() <= 1e-12,
                "{:?} quantiles, q = {}: got {}, expected {}",
                qtype,
                qs[i],
                got_all[i],
                expected[i]
            );
        }
    }
}

#[test]
fn quantile_single_element_test() {
    let x = c!(42.5);
    for &qtype in &[Type3, Type4, Type5, Type6, Type7, Type8, Type9] {
        for &q in &[0.0, 0.3, 1.0] {
            assert_eq!(x.quantile(q, qtype), 42.5, "{:?}, q = {}", qtype, q);
        }
    }
}

#[test]
fn quantile_infinite_largest_test() {
    let x = vec![1.0, 2.0, f64::INFINITY];
    assert_eq!(x.quantile(0.5, Type7), 2.0);
}

#[test]
fn quantile_type3_even_ties_test() {
    let x: Vec<f64> = (1..=10).map(|i| i as f64).collect();
    assert_eq!(x.quantile(0.25, Type3), 2.0);
    assert_eq!(x.quantile(0.35, Type3), 4.0);
}

#[test]
#[should_panic(expected = "probability in [0, 1]")]
fn quantile_out_of_range_test() {
    let x = c!(1.0, 2.0, 3.0);
    let _ = x.quantile(1.5, Type7);
}
