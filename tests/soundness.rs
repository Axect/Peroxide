//! Safe code must not reach out-of-bounds memory through the public API (#130).
use peroxide::fuga::*;
use peroxide::traits::matrix::PQLU;

// r * c wraps to 2 when overflow checks are off
const WRAPPING_COL: usize = (1usize << (usize::BITS - 1)) + 1;

#[test]
#[should_panic]
fn matrix_rejects_wrapping_dimensions() {
    matrix(vec![1f64, 2f64], 2, WRAPPING_COL, Row);
}

#[test]
#[should_panic(expected = "gemm")]
fn gemm_rejects_small_output() {
    let a = matrix(vec![1f64; 64], 8, 8, Row);
    let mut c = matrix(vec![0f64], 1, 1, Row);
    gemm(1f64, &a, &a, 0f64, &mut c);
}

#[test]
#[should_panic(expected = "gemm")]
fn gemm_rejects_inner_mismatch() {
    let a = matrix(vec![1f64; 64], 8, 8, Row);
    let b = matrix(vec![1f64; 8], 1, 8, Row);
    let mut c = matrix(vec![0f64; 64], 8, 8, Row);
    gemm(1f64, &a, &b, 0f64, &mut c);
}

#[test]
#[should_panic(expected = "gemv")]
fn gemv_rejects_short_input() {
    let a = matrix(vec![1f64; 64], 8, 8, Row);
    gemv(1f64, &a, &[1f64], 0f64, &mut [0f64; 8]);
}

#[test]
#[should_panic(expected = "gemv")]
fn gemv_rejects_short_output() {
    let a = matrix(vec![1f64; 64], 8, 8, Row);
    gemv(1f64, &a, &[1f64; 8], 0f64, &mut [0f64; 1]);
}

#[test]
#[should_panic(expected = "gevm")]
fn gevm_rejects_long_input() {
    let b = matrix(vec![1f64; 8], 1, 8, Row);
    gevm(1f64, &[1f64; 8], &b, 0f64, &mut [0f64; 8]);
}

#[test]
#[should_panic(expected = "gevm")]
fn gevm_rejects_short_output() {
    let b = matrix(vec![1f64; 64], 8, 8, Row);
    gevm(1f64, &[1f64; 8], &b, 0f64, &mut [0f64; 1]);
}

#[test]
#[should_panic]
fn apply_rejects_short_vector() {
    matrix(vec![1f64; 4096], 1, 4096, Row).apply(&vec![1f64]);
}

/// Length 1, with stale values behind it that an over-read would pick up.
fn truncated() -> Vec<f64> {
    let mut v = vec![7f64; 64];
    v.truncate(1);
    v
}

#[test]
fn dot_uses_shorter_length() {
    let a = vec![1f64; 64];
    assert_eq!(a.dot(&truncated()), 7f64);
    assert_eq!(truncated().dot(&a), 7f64);
}

#[cfg(feature = "parallel")]
#[test]
fn par_dot_uses_shorter_length() {
    use peroxide::traits::math::ParallelInnerProduct;
    let a = vec![1f64; 64];
    assert_eq!(a.par_dot(&truncated()), 7f64);
    assert_eq!(truncated().par_dot(&a), 7f64);
}

#[cfg(feature = "O3")]
#[test]
#[should_panic(expected = "get_Q")]
fn get_q_rejects_short_tau() {
    use peroxide::structure::matrix::{DGEQRF, LAPACK_STATUS};
    DGEQRF {
        fact_mat: matrix(vec![1f64; 16], 4, 4, Col),
        tau: vec![0.5],
        status: LAPACK_STATUS::NonSingular,
    }
    .get_Q();
}

#[cfg(feature = "O3")]
mod lapack {
    use super::*;
    use peroxide::structure::matrix::{lapack_dgetrf, lapack_dgetri, lapack_dgetrs, DGETRF};

    fn factorized() -> DGETRF {
        lapack_dgetrf(&matrix(vec![1, 2, 3, 4], 2, 2, Row)).unwrap()
    }

    #[test]
    #[should_panic(expected = "lapack_dgetrs")]
    fn dgetrs_rejects_short_rhs() {
        lapack_dgetrs(&factorized(), &matrix(vec![1f64], 1, 1, Col));
    }

    #[test]
    #[should_panic(expected = "ipiv")]
    fn dgetri_rejects_short_ipiv() {
        let mut lu = factorized();
        lu.ipiv.truncate(1);
        lapack_dgetri(&lu);
    }

    #[test]
    #[should_panic(expected = "ipiv")]
    fn dgetrs_rejects_out_of_range_ipiv() {
        let mut lu = factorized();
        lu.ipiv[0] = 1000;
        lapack_dgetrs(&lu, &matrix(vec![1, 2], 2, 1, Col));
    }

    #[test]
    fn valid_factorization_still_works() {
        let a = matrix(vec![1, 2, 3, 4], 2, 2, Row);
        let id = &a * &lapack_dgetri(&factorized()).unwrap();
        let x = lapack_dgetrs(&factorized(), &matrix(vec![5, 11], 2, 1, Row)).unwrap();
        for (got, want) in [
            (id[(0, 0)], 1f64),
            (id[(0, 1)], 0f64),
            (id[(1, 0)], 0f64),
            (id[(1, 1)], 1f64),
            (x[(0, 0)], 1f64),
            (x[(1, 0)], 2f64),
        ] {
            assert!((got - want).abs() < 1e-12);
        }
    }
}

#[cfg(feature = "serde")]
#[test]
fn serde_checks_dimensions() {
    let a = matrix(vec![1, 2, 3, 4, 5, 6], 2, 3, Row);
    let json = serde_json::to_string(&a).unwrap();
    assert_eq!(
        json,
        r#"{"data":[1.0,2.0,3.0,4.0,5.0,6.0],"row":2,"col":3,"shape":"Row"}"#
    );
    assert_eq!(serde_json::from_str::<Matrix>(&json).unwrap(), a);

    let too_wide = json.replace(r#""col":3"#, r#""col":1000"#);
    assert!(serde_json::from_str::<Matrix>(&too_wide).is_err());
    let wrapping = r#"{"data":[1.0,2.0],"row":2,"col":9223372036854775809,"shape":"Row"}"#;
    assert!(serde_json::from_str::<Matrix>(wrapping).is_err());
}

#[cfg(feature = "rkyv")]
#[test]
fn rkyv_checks_dimensions() {
    use rkyv::rancor::Error;

    let a = matrix(vec![0f64; 6], 2, 3, Row);
    let mut bytes = rkyv::to_bytes::<Error>(&a).unwrap();
    assert_eq!(rkyv::from_bytes::<Matrix, Error>(&bytes).unwrap(), a);

    // `col` is the only little-endian u32 equal to 3 in the archive
    let col: Vec<usize> = (0..bytes.len())
        .step_by(4)
        .filter(|&i| bytes[i..i + 4] == 3u32.to_le_bytes())
        .collect();
    assert_eq!(col.len(), 1);
    bytes[col[0]..col[0] + 4].copy_from_slice(&1000u32.to_le_bytes());
    assert!(rkyv::from_bytes::<Matrix, Error>(&bytes).is_err());
}

#[test]
fn row_mut_map_visits_every_row() {
    for shape in [Row, Col] {
        for (r, c) in [(3, 2), (2, 3)] {
            let mut a = matrix(vec![1f64; 6], r, c, shape);
            a.row_mut_map(|row| row.iter().map(|x| x * 2f64).collect());
            assert_eq!(a, matrix(vec![2f64; 6], r, c, shape));
        }
    }
}

#[test]
fn row_ptr_on_tall_matrix() {
    for shape in [Row, Col] {
        let a = matrix(vec![1, 2, 3, 4, 5, 6], 3, 2, Row);
        let a = if shape == Row { a } else { a.change_shape() };
        let row = unsafe { ptr_to_vec(&a.row_ptr(2)) };
        assert_eq!(row, vec![5f64, 6f64]);
    }
}

#[test]
#[should_panic(expected = "Index out of range")]
fn row_ptr_rejects_out_of_range_row() {
    let a = matrix(vec![1, 2, 3, 4, 5, 6], 2, 3, Row);
    unsafe {
        a.row_ptr(2);
    }
}

#[test]
fn pqlu_inv_swaps() {
    let pqlu = PQLU {
        p: vec![0],
        q: vec![1],
        l: matrix(vec![1, 0, 0, 1], 2, 2, Row),
        u: matrix(vec![1, 0, 0, 1], 2, 2, Row),
    };
    assert_eq!(pqlu.inv(), matrix(vec![0, 1, 1, 0], 2, 2, Row));
}

#[test]
fn lu_with_pivoting() {
    for shape in [Row, Col] {
        let a = matrix(vec![1, 2, 3, 4], 2, 2, shape);
        let id = &a * &a.lu().inv();
        for i in 0..2 {
            for j in 0..2 {
                assert!((id[(i, j)] - if i == j { 1f64 } else { 0f64 }).abs() < 1e-12);
            }
        }
    }
}

#[cfg(feature = "complex")]
mod complex {
    use super::*;
    use peroxide::complex::matrix::{cgemm, cgemv, cmatrix, complex_gevm};
    use peroxide::complex::C64;

    const ZERO: C64 = C64::new(0f64, 0f64);
    const ONE: C64 = C64::new(1f64, 0f64);

    #[test]
    #[should_panic]
    fn cmatrix_rejects_wrapping_dimensions() {
        cmatrix(vec![ZERO; 2], 2, WRAPPING_COL, Row);
    }

    #[test]
    #[should_panic(expected = "cgemm")]
    fn cgemm_rejects_small_output() {
        let a = cmatrix(vec![ONE; 64], 8, 8, Row);
        let mut c = cmatrix(vec![ZERO], 1, 1, Row);
        cgemm(ONE, &a, &a, ZERO, &mut c);
    }

    #[test]
    #[should_panic(expected = "cgemv")]
    fn cgemv_rejects_short_input() {
        let a = cmatrix(vec![ONE; 64], 8, 8, Row);
        cgemv(ONE, &a, &[ONE], ZERO, &mut [ZERO; 8]);
    }

    #[test]
    #[should_panic(expected = "complex_gevm")]
    fn complex_gevm_rejects_short_output() {
        let b = cmatrix(vec![ONE; 64], 8, 8, Row);
        complex_gevm(ONE, &[ONE; 8], &b, ZERO, &mut [ZERO; 1]);
    }

    #[test]
    fn row_mut_map_visits_every_row() {
        for (r, c) in [(3, 2), (2, 3)] {
            let mut a = cmatrix(vec![ONE; 6], r, c, Row);
            a.row_mut_map(|row| row.iter().map(|x| x + ONE).collect());
            assert_eq!(a, cmatrix(vec![ONE + ONE; 6], r, c, Row));
        }
    }

    #[test]
    fn lu_with_pivoting() {
        let a = cmatrix(vec![ONE, ONE + ONE, ZERO, ONE], 2, 2, Row);
        let id = &a * &a.lu().inv();
        assert_eq!(id, cmatrix(vec![ONE, ZERO, ZERO, ONE], 2, 2, Row));
    }
}
