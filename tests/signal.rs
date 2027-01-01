use peroxide::fuga::*;
use ConvMode::*;

#[test]
fn cropped_convolution() {
    let a = [1., 2., 3.];
    let b = [4., 5.];
    assert_eq!(conv(&a, &b, Full), [4., 13., 22., 15.]);
    assert_eq!(conv(&a, &b, Same), [4., 13., 22.]);
    assert_eq!(conv(&b, &a, Same), [13., 22.]);
    assert_eq!(conv(&b, &a, Valid), [13., 22.]);
    assert_eq!(conv(&a, &a, Valid), [10.]);
    assert_eq!(conv(&[2.], &[1., 3., 5., 7.], Same), [6.]);
}

#[test]
fn short_kernel_preserves_cancellation_order() {
    let a = [1e16, -1e16, 1., 2., f64::INFINITY];
    let b = [1., 1., 1.];
    assert_eq!(conv(&a, &b, Full)[2], 1.);
    assert_eq!(conv(&a, &b, Same)[1], 1.);
    assert_eq!(conv(&a, &b, Valid)[0], 1.);
    assert!(conv(&a, &[0., 1.], Valid)[3].is_nan());
}

#[test]
fn packed_padding_is_reset_between_products() {
    // Shrink both channels at fixed padding, then exceed the cache limit.
    for (m, n) in [(2048, 2048), (1701, 1500), (1500, 1701), (8193, 8193)] {
        let out = conv(&vec![2.; m], &vec![-3.; n], Full);
        for (i, &v) in out.iter().enumerate() {
            let count = (i + 1).min(m).min(n).min(m + n - 1 - i);
            assert!((v + 6. * count as f64).abs() < 1e-8);
        }
    }
}

#[cfg(feature = "num-complex")]
#[test]
fn bluestein_across_cache_limit() {
    for n in [16383, 16385] {
        let mut input = vec![0.; n];
        input[n - 1] = 1.;
        let first = fft(&input);
        // A cache hit can switch to a precomputed permutation. For a
        // requested length above the cache limit the plan is rebuilt.
        assert_eq!(fft(&input), first);
        for (k, z) in first.iter().enumerate() {
            let angle = std::f64::consts::TAU * k as f64 / n as f64;
            assert!((z.re - angle.cos()).abs() < 1e-10);
            assert!((z.im - angle.sin()).abs() < 1e-10);
        }
    }
}

#[cfg(feature = "complex")]
#[test]
fn singleton_axis_matches_vector_transform() {
    let input: Vec<_> = (0..97).map(|i| (i % 7) as f64).collect();
    let expected = fft(&input);
    for (rows, cols) in [(1, 97), (97, 1)] {
        for layout in [Row, Col] {
            let m = cmatrix(input.clone(), rows, cols, layout);
            let out = fft2(&m);
            assert_eq!(out.layout(), layout);
            for (i, &z) in expected.iter().enumerate() {
                assert_eq!(out[(i / cols, i % cols)], z);
            }
        }
    }
}

#[test]
#[should_panic(expected = "nonempty")]
fn empty_input() {
    conv(&[1.], &[], Full);
}

#[test]
fn large_linear_products() {
    let a: Vec<_> = (0..4096).map(|i| (i % 7) as f64 - 2.).collect();
    let b: Vec<_> = (0..3073).map(|i| (i % 5) as f64 - 3.).collect();
    let mut expected = vec![0.; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            expected[i + j] += x * y;
        }
    }
    let check = |actual: Vec<f64>, start: usize, len: usize| {
        assert_eq!(actual.len(), len);
        for (x, y) in actual.iter().zip(&expected[start..]) {
            assert!((x - y).abs() < 1e-8, "{} vs {}", x, y);
        }
    };
    check(conv(&a, &b, Same), 1536, 4096);
    check(conv(&a, &b, Valid), 3072, 1024);
    check((poly(a) * poly(b)).coef, 0, expected.len());
}

#[test]
fn long_valid_window() {
    let a: Vec<_> = (0..8192).map(|i| (i + 1) as f64).collect();
    let result = conv(&a, &vec![1.; 4096], Valid);
    assert_eq!(result.len(), 4097);
    for (i, &v) in result.iter().enumerate() {
        assert!((v - (4097 + 2 * i) as f64 * 2048.).abs() < 1e-6);
    }
}

#[test]
fn small_products_at_dispatch_boundary() {
    for n in [1535, 1536, 2048, 2049] {
        let mut a = vec![1e6; n];
        a[..4].fill(1.);
        let p = poly(a);
        assert_eq!(&(p.clone() * p).coef[..4], &[1., 2., 3., 4.]);
    }
}

#[test]
fn tall_column_major_identity() {
    for cols in [1, 2] {
        let a = matrix(
            (0..65538 * cols).map(|i| i as f64).collect(),
            65538,
            cols,
            Col,
        );
        let y = conv2(&a, &matrix(vec![1.], 1, 1, Row), Full);
        for j in 0..cols {
            assert_eq!(y[(65536, j)], (j * 65538 + 65536) as f64);
        }
    }
}

#[cfg(feature = "complex")]
#[test]
fn extreme_inverse() {
    for big in [1e201, 1e308] {
        for small in [1e-200, f64::from_bits(1)] {
            let z = C64::new(big, small);
            assert_eq!(
                ifft(&[z, z.conj()]),
                [C64::new(big, 0.), C64::new(0., small)]
            );
            let z = C64::new(small, big);
            assert_eq!(
                ifft(&[z, -z.conj()]),
                [C64::new(0., big), C64::new(small, 0.)]
            );
        }
    }
    for x in [1e308, f64::MIN_POSITIVE, f64::from_bits(1)] {
        for z in [C64::new(x, 0.), C64::new(0., x)] {
            assert_eq!(ifft(&[z, z]), [z, C64::default()]);
            let y = ifft2(&cmatrix(vec![z; 4], 2, 2, Row));
            assert_eq!(y[(0, 0)], z);
            assert_eq!(y[(1, 1)], C64::default());
        }
    }
}

#[test]
fn packed_real_channels_with_different_scales() {
    let a: Vec<_> = (1..=2049).map(|k| k as f64 * 1e-100).collect();
    let b = vec![1e100; 2049];
    let full = conv(&a, &b, Full);
    let triangle = |k: usize| (k * (k + 1) / 2) as f64;
    for (i, &v) in full.iter().enumerate() {
        let expected = triangle((i + 1).min(a.len())) - triangle((i + 1).saturating_sub(b.len()));
        assert!((v - expected).abs() < 1e-7, "{}: {} vs {}", i, v, expected);
    }
}

#[test]
fn packed_single_column_and_alternating_frequencies() {
    let a: Vec<_> = (0..1024)
        .map(|i| if i % 2 == 0 { 1. } else { -1. })
        .collect();
    let x = matrix(a, 1024, 1, Col);
    let y = conv2(&x, &x, Full);
    for (i, &v) in y.as_slice().iter().enumerate() {
        let count = (i + 1).min(2047 - i) as f64;
        let expected = if i % 2 == 0 { count } else { -count };
        assert!((v - expected).abs() < 1e-9);
    }
}

#[test]
fn packed_matrix_windows() {
    // Separable inputs let us check every entry against short direct sums.
    let axis = |n: usize, k: usize| (0..n).map(|i| (i % k) as f64 - 2.).collect::<Vec<_>>();
    let outer = |r: &[f64], c: &[f64]| {
        matrix(
            r.iter()
                .flat_map(|x| c.iter().map(move |y| x * y))
                .collect(),
            r.len(),
            c.len(),
            Row,
        )
    };
    let (ar, ac, br, bc) = (axis(162, 7), axis(84, 9), axis(80, 8), axis(42, 6));
    let a = outer(&ar, &ac).change_shape();
    let b = outer(&br, &bc);
    for mode in [Full, Same, Valid] {
        let expected = outer(&conv(&ar, &br, mode), &conv(&ac, &bc, mode));
        let got = conv2(&a, &b, mode);
        assert_eq!((got.nrow(), got.ncol()), (expected.nrow(), expected.ncol()));
        for (x, y) in got.as_slice().iter().zip(expected.as_slice()) {
            assert!((x - y).abs() < 1e-8, "{} vs {}", x, y);
        }
    }
}

#[cfg(feature = "num-complex")]
#[test]
fn repeated_transforms_do_not_reuse_samples() {
    for n in [97, 97, 32, 97, 67, 32, 97] {
        for offset in [0, 3] {
            let mut input = vec![0.; n];
            input[offset] = 1.;
            let out = ifft(&fft(&input));
            for (x, y) in out.iter().zip(input) {
                assert!((*x - y).norm() < 1e-11);
            }
        }
    }
}

#[test]
fn exact_polynomial_support() {
    let mut a = vec![0.1; 2048];
    a[..3].fill(0.);
    a[2046..].fill(0.);
    let p = poly(a);
    let result = (p.clone() * p).coef;
    assert_eq!(&result[..6], &[0.; 6]);
    assert_eq!(result[6], 0.1 * 0.1);
    assert_eq!(result[4090], 0.1 * 0.1);
    assert_eq!(&result[4091..], &[0.; 4]);
}

#[test]
fn nonfinite_and_small_coefficients_stay_local() {
    let mut a = vec![1.; 2048];
    a[1] = 1e-200;
    let mut b = vec![1.; 2048];
    b[1] = 0.;
    assert_eq!(conv(&a, &b, Full)[1], 1e-200);
    a[1] = f64::NAN;
    let out = conv(&a, &b, Full);
    assert!(out[1].is_nan());
    assert_eq!(out[2049], 2046.);
}

#[test]
fn matrix_convolution() {
    let a = matrix(vec![1., 2., 3., 4., 5., 6.], 2, 3, Row);
    let b = matrix(vec![1., 2., 3., 4.], 2, 2, Row);
    for x in [&a, &a.change_shape()] {
        for y in [&b, &b.change_shape()] {
            let full = conv2(x, y, Full);
            assert_eq!((full.nrow(), full.ncol()), (3, 4));
            assert_eq!(
                full.as_slice(),
                &[1., 4., 7., 6., 7., 23., 33., 24., 12., 31., 38., 24.]
            );
            assert_eq!(conv2(x, y, Same).as_slice(), &[1., 4., 7., 7., 23., 33.]);
            assert_eq!(conv2(y, x, Valid).as_slice(), &[23., 33.]);
        }
    }
}

#[test]
#[should_panic(expected = "fit inside")]
fn crossed_shapes() {
    conv2(
        &matrix(vec![1.; 2], 1, 2, Row),
        &matrix(vec![1.; 2], 2, 1, Row),
        Valid,
    );
}

#[cfg(feature = "num-complex")]
#[test]
fn transforms_match_direct_dft() {
    use num_complex::Complex64 as Z;
    assert!(fft::<f64>(&[]).is_empty());
    assert!(ifft(&[]).is_empty());
    assert_eq!(fft(&[3., 1.]), [Z::from(4.), Z::from(2.)]);
    for n in [1, 2, 3, 4, 5, 6, 8, 15, 32, 97] {
        let x: Vec<_> = (0..n)
            .map(|i| Z::new((i % 5) as f64, (i % 3) as f64))
            .collect();
        let y = fft(&x);
        assert_eq!(y.len(), n);
        for (k, z) in y.iter().enumerate() {
            let expected: Z = x
                .iter()
                .enumerate()
                .map(|(j, v)| {
                    v * Z::from_polar(1., -std::f64::consts::TAU * (j * k) as f64 / n as f64)
                })
                .sum();
            assert!((*z - expected).norm() < 1e-10);
        }
        for (actual, expected) in ifft(&y).iter().zip(x) {
            assert!((*actual - expected).norm() < 1e-11);
        }
    }
}

#[cfg(feature = "complex")]
#[test]
fn rectangular_transform() {
    let mut a = cmatrix(vec![0.; 15], 3, 5, Row);
    a[(1, 2)] = C64::new(1., -2.);
    for x in [&a, &a.change_shape()] {
        let y = fft2(x);
        assert_eq!(y.layout(), x.layout());
        let back = ifft2(&y);
        for r in 0..3 {
            for c in 0..5 {
                let expected = a[(1, 2)]
                    * C64::from_polar(
                        1.,
                        -std::f64::consts::TAU * (r as f64 / 3. + 2. * c as f64 / 5.),
                    );
                assert!((y[(r, c)] - expected).norm() < 1e-11);
                assert!((back[(r, c)] - x[(r, c)]).norm() < 1e-11);
            }
        }
    }
}
