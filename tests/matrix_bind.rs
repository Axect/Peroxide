use peroxide::fuga::{cbind, matrix, rbind, Shape};
use peroxide::util::non_macro::ConcatenateError;

fn value(i: usize, j: usize, offset: usize) -> f64 {
    let n = 137 * i + j + offset;
    match n % 17 {
        0 => -0.,
        1 => 0.,
        2 => f64::from_bits(0x7ff8_0000_0000_0000 | n as u64),
        3 => f64::NEG_INFINITY,
        4 => f64::INFINITY,
        5 => f64::from_bits(n as u64),
        _ => n as f64,
    }
}

fn packed<T>(r: usize, c: usize, layout: Shape, mut f: impl FnMut(usize, usize) -> T) -> Vec<T> {
    let mut out = Vec::with_capacity(r * c);
    for k in 0..r * c {
        out.push(match layout {
            Shape::Row => f(k / c, k % c),
            Shape::Col => f(k % r, k / r),
        });
    }
    out
}

macro_rules! check_binds {
    ($new:expr, $col:expr, $row:expr, $value:expr, $bits:expr) => {{
        let value = $value;
        let bits = $bits;
        for (shared, l, r) in [
            (3, 5, 7),
            (67, 65, 73),
            (13, 3, 601),
            (3, 0, 5),
            (3, 5, 0),
            (3, 0, 0),
            (0, 3, 5),
            (0, 0, 0),
            (1, 3, 5),
            (3, 1, 1),
        ] {
            for ls in [Shape::Row, Shape::Col] {
                for rs in [Shape::Row, Shape::Col] {
                    let a = $new(packed(shared, l, ls, |i, j| value(i, j, 0)), shared, l, ls);
                    let b = $new(
                        packed(shared, r, rs, |i, j| value(i, j, 10_000)),
                        shared,
                        r,
                        rs,
                    );
                    let out = $col(a, b).unwrap();
                    assert_eq!(
                        (out.nrow(), out.ncol(), out.layout()),
                        (shared, l + r, Shape::Col)
                    );
                    let expected = packed(shared, l + r, Shape::Col, |i, j| {
                        if j < l {
                            value(i, j, 0)
                        } else {
                            value(i, j - l, 10_000)
                        }
                    });
                    assert!(out
                        .into_vec()
                        .into_iter()
                        .map(bits)
                        .eq(expected.into_iter().map(bits)));

                    let a = $new(packed(l, shared, ls, |i, j| value(i, j, 0)), l, shared, ls);
                    let b = $new(
                        packed(r, shared, rs, |i, j| value(i, j, 10_000)),
                        r,
                        shared,
                        rs,
                    );
                    let out = $row(a, b).unwrap();
                    assert_eq!(
                        (out.nrow(), out.ncol(), out.layout()),
                        (l + r, shared, Shape::Row)
                    );
                    let expected = packed(l + r, shared, Shape::Row, |i, j| {
                        if i < l {
                            value(i, j, 0)
                        } else {
                            value(i - l, j, 10_000)
                        }
                    });
                    assert!(out
                        .into_vec()
                        .into_iter()
                        .map(bits)
                        .eq(expected.into_iter().map(bits)));
                }
            }
        }
        for ls in [Shape::Row, Shape::Col] {
            for rs in [Shape::Row, Shape::Col] {
                for (left, right) in [(3, 4), (0, 4)] {
                    let a = $new(packed(left, 2, ls, |i, j| value(i, j, 0)), left, 2, ls);
                    let b = $new(packed(right, 5, rs, |i, j| value(i, j, 0)), right, 5, rs);
                    let error = $col(a, b).unwrap_err();
                    assert!(matches!(
                        error.downcast_ref(),
                        Some(ConcatenateError::DifferentLength)
                    ));
                    let a = $new(packed(2, left, ls, |i, j| value(i, j, 0)), 2, left, ls);
                    let b = $new(packed(5, right, rs, |i, j| value(i, j, 0)), 5, right, rs);
                    let error = $row(a, b).unwrap_err();
                    assert!(matches!(
                        error.downcast_ref(),
                        Some(ConcatenateError::DifferentLength)
                    ));
                }
            }
        }
    }};
}

#[test]
fn real_bind_preserves_packed_bits_shapes_and_errors() {
    check_binds!(matrix, cbind, rbind, value, f64::to_bits);
}

#[cfg(feature = "complex")]
#[test]
fn complex_bind_preserves_packed_bits_shapes_and_errors() {
    use peroxide::complex::matrix::{cmatrix, complex_cbind, complex_rbind};
    use peroxide::complex::C64;

    check_binds!(
        cmatrix,
        complex_cbind,
        complex_rbind,
        |i, j, offset| C64::new(value(i, j, offset), value(j, i, offset + 3)),
        |z: C64| (z.re.to_bits(), z.im.to_bits())
    );
}
