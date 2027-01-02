use peroxide::fuga::*;

/// Reference elementwise result built from `(i, j)` indexing, in the layout of `a`
fn reference(a: &Matrix, b: &Matrix, f: impl Fn(f64, f64) -> f64) -> Matrix {
    let mut c = a.clone();
    for i in 0..a.nrow() {
        for j in 0..a.ncol() {
            c[(i, j)] = f(a[(i, j)], b[(i, j)]);
        }
    }
    c
}

fn bits(m: &Matrix) -> Vec<u64> {
    m.as_slice().iter().map(|x| x.to_bits()).collect()
}

fn assert_same(x: &Matrix, y: &Matrix) {
    assert_eq!(
        (x.nrow(), x.ncol(), x.layout()),
        (y.nrow(), y.ncol(), y.layout())
    );
    assert_eq!(bits(x), bits(y));
}

fn pair(r: usize, c: usize, sa: Shape, sb: Shape) -> (Matrix, Matrix) {
    let n = r * c;
    let a = matrix((0..n).map(|k| k as f64 * 0.5 - 1.0).collect(), r, c, sa);
    let b = matrix(
        (0..n).map(|k| (k * k) as f64 / 7.0 + 0.25).collect(),
        r,
        c,
        sb,
    );
    (a, b)
}

#[test]
fn binary_ops_match_indexing_for_all_layouts() {
    for &(r, c) in &[
        (1, 1),
        (2, 3),
        (3, 2),
        (4, 4),
        (1, 5),
        (5, 1),
        (7, 11),
        (0, 0),
        (0, 3),
        (3, 0),
    ] {
        for &sa in &[Row, Col] {
            for &sb in &[Row, Col] {
                let (a, b) = pair(r, c, sa, sb);
                let add = reference(&a, &b, |x, y| x + y);
                let sub = reference(&a, &b, |x, y| x - y);
                let mul = reference(&a, &b, |x, y| x * y);
                let zip = reference(&a, &b, |x, y| x.atan2(y));

                assert_same(&(a.clone() + b.clone()), &add);
                assert_same(&(&a + &b), &add);
                assert_same(&a.add_vec(&b), &add);
                assert_same(&(a.clone() - b.clone()), &sub);
                assert_same(&(&a - &b), &sub);
                assert_same(&a.sub_vec(&b), &sub);
                assert_same(&a.hadamard(&b), &mul);
                assert_same(&a.zip_with(|x, y| x.atan2(y), &b), &zip);
            }
        }
    }
}

#[test]
fn hadamard_mixed_layout_preserves_ieee_values() {
    let values = [
        0.0,
        -0.0,
        1.5,
        -2.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::from_bits(1),
    ];
    for (r, c) in [
        (7, 11),
        (96, 128),
        (35, 37),
        (3, 513),
        (513, 3),
        (1, 513),
        (513, 1),
    ] {
        let a = matrix(
            (0..r * c).map(|i| values[i % values.len()]).collect(),
            r,
            c,
            Row,
        );
        let b = matrix(
            (0..r * c).map(|i| values[(i / 7) % values.len()]).collect(),
            r,
            c,
            Col,
        );

        for (lhs, rhs) in [(&a, &b), (&b, &a)] {
            let got = lhs.hadamard(rhs);
            assert_eq!((got.nrow(), got.ncol(), got.layout()), (r, c, lhs.layout()));
            for i in 0..r {
                for j in 0..c {
                    let expected = lhs[(i, j)] * rhs[(i, j)];
                    let actual = got[(i, j)];
                    if expected.is_nan() {
                        assert!(actual.is_nan(), "{}x{} ({}, {})", r, c, i, j);
                    } else {
                        assert_eq!(
                            actual.to_bits(),
                            expected.to_bits(),
                            "{}x{} ({}, {})",
                            r,
                            c,
                            i,
                            j
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn zip_with_same_length_other_dimensions_follows_change_shape() {
    // zip_with only requires equal lengths; the other operand is paired in its
    // re-bound storage order.
    let a = matrix((0..6).map(|k| k as f64).collect(), 2, 3, Row);
    let b = matrix((0..6).map(|k| 10.0 * k as f64).collect(), 3, 2, Row);
    let b_col = b.change_shape();
    let got = a.zip_with(|x, y| x + y, &b_col);
    let expected: Vec<f64> = a
        .as_slice()
        .iter()
        .zip(b.as_slice())
        .map(|(x, y)| x + y)
        .collect();
    assert_eq!(got.as_slice(), expected);
    assert_eq!((got.nrow(), got.ncol(), got.layout()), (2, 3, Row));

    let c = matrix((0..6).map(|k| k as f64).collect(), 3, 2, Col);
    let got = c.zip_with(|x, y| x - y, &b);
    let swapped = b.change_shape();
    let expected: Vec<f64> = c
        .as_slice()
        .iter()
        .zip(swapped.as_slice())
        .map(|(x, y)| x - y)
        .collect();
    assert_eq!(got.as_slice(), expected);
    assert_eq!((got.nrow(), got.ncol(), got.layout()), (3, 2, Col));
}

#[test]
fn ieee_special_values_are_elementwise() {
    let v = vec![0.0, -0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1.0];
    let m = matrix(v.clone(), 2, 3, Row);

    let neg = -m.clone();
    let neg_ref = -&m;
    for (k, &x) in v.iter().enumerate() {
        assert_eq!(neg.as_slice()[k].to_bits(), (-x).to_bits());
        assert_eq!(neg_ref.as_slice()[k].to_bits(), (-x).to_bits());
    }

    for &s in &[0.0, -0.0, 3.0, f64::INFINITY, f64::NAN] {
        let checks: [(Matrix, fn(f64, f64) -> f64); 9] = [
            (m.clone() * s, |x, s| x * s),
            (s * m.clone(), |x, s| x * s),
            (s * &m, |x, s| x * s),
            (m.mul_scalar(s), |x, s| x * s),
            (m.clone() / s, |x, s| x / s),
            (&m / s, |x, s| x / s),
            (m.clone() + s, |x, s| x + s),
            (&m - s, |x, s| x - s),
            (s / m.clone(), |x, s| s / x),
        ];
        for (got, f) in checks.iter() {
            assert_eq!((got.nrow(), got.ncol(), got.layout()), (2, 3, Row));
            for (k, &x) in v.iter().enumerate() {
                let actual = got.as_slice()[k];
                let expected = f(x, s);
                if expected.is_nan() {
                    assert!(actual.is_nan());
                } else {
                    assert_eq!(actual.to_bits(), expected.to_bits(), "s={s}, x={x}");
                }
            }
        }
    }

    // Matrix + Matrix keeps NaN and infinity cancellation per element.
    let inf = matrix(vec![f64::INFINITY, f64::NAN, -0.0, 0.0], 2, 2, Col);
    let other = matrix(vec![f64::NEG_INFINITY, -0.0, 1.0, -0.0], 2, 2, Row);
    let sum = inf.clone() + other.clone();
    assert!(sum[(0, 0)].is_nan());
    assert!(sum[(1, 0)].is_nan());
    assert_eq!(sum[(0, 1)], 0.0);
    assert_eq!(sum[(1, 1)].to_bits(), 0.0f64.to_bits());
    assert_eq!(sum.layout(), Col);
}

#[test]
fn division_is_not_reciprocal_multiplication() {
    let v: Vec<f64> = (1..200).map(|k| k as f64 * 0.1).collect();
    let m = matrix(v.clone(), 1, v.len(), Row);
    for d in [3.0, 7.0, 49.0, 0.1] {
        let got = m.clone() / d;
        let got_ref = &m / d;
        for (k, &x) in v.iter().enumerate() {
            assert_eq!(got.as_slice()[k].to_bits(), (x / d).to_bits());
            assert_eq!(got_ref.as_slice()[k].to_bits(), (x / d).to_bits());
        }
    }
}

#[test]
fn integer_scalars_and_scalar_minus_matrix() {
    let m = matrix(vec![1.0, 2.0, -0.0, 4.0], 2, 2, Col);
    assert_eq!(m.clone() + 2, matrix(vec![3.0, 4.0, 2.0, 6.0], 2, 2, Col));
    assert_eq!(2usize + &m, matrix(vec![3.0, 4.0, 2.0, 6.0], 2, 2, Col));
    assert_eq!(
        m.clone() * 3i64,
        matrix(vec![3.0, 6.0, 0.0, 12.0], 2, 2, Col)
    );
    assert_eq!(
        m.clone() / 2i32,
        matrix(vec![0.5, 1.0, 0.0, 2.0], 2, 2, Col)
    );

    for got in [
        1.0 - m.clone(),
        1.0 - &m,
        1i32 - m.clone(),
        1i32 - &m,
        1usize - m.clone(),
        1usize - &m,
    ] {
        assert_eq!(got, matrix(vec![0.0, -1.0, 1.0, -3.0], 2, 2, Col));
        // Historical sign: `s - m` is evaluated as `-(m - s)`.
        assert_eq!(got.as_slice()[0].to_bits(), (-0.0f64).to_bits());
    }
}

#[test]
#[should_panic]
fn owned_add_rejects_mismatched_dimensions() {
    let _ = zeros(2, 3) + zeros(3, 2);
}

#[test]
#[should_panic]
fn borrowed_sub_rejects_mismatched_dimensions() {
    let _ = &zeros(2, 3) - &zeros(2, 2);
}

#[test]
#[should_panic]
fn hadamard_rejects_mismatched_dimensions() {
    let _ = zeros(2, 3).hadamard(&zeros(3, 2));
}

#[test]
#[should_panic]
fn zip_with_rejects_mismatched_length() {
    let _ = zeros(2, 3).zip_with(|x, y| x + y, &zeros(2, 2));
}
