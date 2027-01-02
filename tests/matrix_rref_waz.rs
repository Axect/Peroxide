use peroxide::fuga::*;
use peroxide::traits::matrix::{Form, SolveKind};

fn assert_matrix_close(out: &Matrix, expected: &[f64]) {
    assert_eq!(out.nrow() * out.ncol(), expected.len());
    for (i, &want) in expected.iter().enumerate() {
        let got = out[(i / out.ncol(), i % out.ncol())];
        assert!(
            (got - want).abs() <= 1e-12,
            "entry {}: {} != {}",
            i,
            got,
            want
        );
    }
}

#[test]
fn rref_swaps_rows_skips_empty_leads_and_preserves_rectangular_layout() {
    for (input, expected) in [
        (
            matrix(vec![0., 0., 2., 4., 0., 1., 1., 5.], 2, 4, Row),
            matrix(vec![0., 1., 0., 3., 0., 0., 1., 2.], 2, 4, Row),
        ),
        (
            matrix(vec![0., 0., 2., 4., 1., 2., 0., 0.], 4, 2, Row),
            matrix(vec![1., 2., 0., 0., 0., 0., 0., 0.], 4, 2, Row),
        ),
    ] {
        let expected_col = expected.change_shape();
        for (input, expected) in [
            (input.clone(), expected),
            (input.change_shape(), expected_col),
        ] {
            let out = input.rref();
            assert_eq!(out.shape(), expected.shape());
            assert_eq!(out.as_slice(), expected.as_slice());
        }
    }
}

#[test]
fn rref_preserves_empty_shapes_signed_zeros_and_pivot_at_epsilon() {
    for shape in [Row, Col] {
        for (rows, cols) in [(0, 0), (0, 3), (3, 0)] {
            let out = matrix(Vec::<f64>::new(), rows, cols, shape).rref();
            assert_eq!(out.shape(), (rows, cols));
            assert!(out.as_slice().is_empty());
        }
        let zeros = matrix(vec![-0., 0., 0., -0., 0., -0.], 2, 3, shape);
        let out = zeros.rref();
        for (&got, &want) in out.as_slice().iter().zip(zeros.as_slice()) {
            assert_eq!(got.to_bits(), want.to_bits());
        }
        let at_epsilon = matrix(vec![1e-12, 0., 0., 1.], 2, 2, shape);
        assert_eq!(at_epsilon.rref().as_slice(), at_epsilon.as_slice());
    }
}

#[test]
fn rref_zero_multipliers_keep_ieee_behavior() {
    for input in [
        matrix(vec![f64::INFINITY, 2., 0., 3.], 2, 2, Row),
        matrix(vec![f64::NAN, 2., 0., 3.], 2, 2, Row),
    ] {
        for a in [input.clone(), input.change_shape()] {
            // A nonfinite lead makes the other row's lead NaN even though
            // its multiplier is zero; its finite trailing entry is untouched.
            let out = a.rref();
            assert!(out[(1, 0)].is_nan());
            if a[(0, 0)].is_infinite() {
                // The infinity-based epsilon prevents the second pivot.
                assert_eq!(out[(1, 1)], 3.);
            } else {
                // With finite epsilon, the second lead is normalized.
                assert_eq!(out[(1, 1)], 1.);
            }
        }
    }
    let input = matrix(vec![1., -0., 0., -0., 0., -0.], 2, 3, Row);
    for a in [input.clone(), input.change_shape()] {
        let out = a.rref();
        assert_eq!(out[(0, 1)].to_bits(), (-0.0f64).to_bits());
        for c in 0..3 {
            assert_eq!(out[(1, c)].to_bits(), 0.0f64.to_bits());
        }
    }
}

#[test]
fn rref_rounds_the_product_before_subtraction() {
    // The exact product is 1 - 2^-54, halfway to the predecessor of 1.
    let step = 1.0f64 / 134_217_728.0;
    let (a, b) = (1.0 + step, 1.0 - step);
    assert!((-a).mul_add(b, 1.0) > 0.0);
    let input = matrix(vec![1., a, b, 1.], 2, 2, Row);
    for a in [input.clone(), input.change_shape()] {
        assert_eq!(a.rref()[(1, 1)].to_bits(), 0.0f64.to_bits());
    }
}

#[test]
fn waz_factors_and_solve_callers_work_in_both_layouts() {
    let input = matrix(vec![4., 1., 2., 3.], 2, 2, Row);
    let rhs = matrix(vec![7., -1., 1., 7.], 2, 2, Row);
    for a in [input.clone(), input.change_shape()] {
        for form in [Form::Diagonal, Form::Identity] {
            let factor = a.waz(form).expect("nonzero pivots");
            let reconstructed = &(&factor.w.t() * &a) * &factor.z;
            let expected = match form {
                Form::Diagonal => [4., 0., 0., 2.5],
                Form::Identity => [1., 0., 0., 1.],
            };
            assert_matrix_close(&factor.d, &expected);
            assert_matrix_close(&reconstructed, &expected);
        }
        let solved = a.solve(&[7., 1.], SolveKind::WAZ);
        assert!((solved[0] - 2.).abs() <= 1e-12);
        assert!((solved[1] + 1.).abs() <= 1e-12);
        for b in [rhs.clone(), rhs.change_shape()] {
            assert_matrix_close(&a.solve_mat(&b, SolveKind::WAZ), &[2., -1., -1., 3.]);
        }
    }
}

#[test]
fn waz_preserves_rectangular_truncation_and_singular_results() {
    let prefix = matrix(vec![4., 1., 2., 3.], 2, 2, Row);
    let wide = matrix(vec![4., 1., f64::NAN, 2., 3., f64::INFINITY], 2, 3, Row);
    let tall = matrix(vec![4., 1., 2., 3., 0., 0.], 3, 2, Row);
    let dependent = matrix(vec![1., 2., 2., 4.], 2, 2, Row);
    let no_first_pivot = matrix(vec![-0., 1., 1., 0.], 2, 2, Row);
    for form in [Form::Diagonal, Form::Identity] {
        for a in [wide.clone(), wide.change_shape()] {
            let factor = a
                .waz(form)
                .expect("wide input uses the leading square block");
            let verified = &(&factor.w.t() * &prefix) * &factor.z;
            let expected = match form {
                Form::Diagonal => [4., 0., 0., 2.5],
                Form::Identity => [1., 0., 0., 1.],
            };
            assert_matrix_close(&verified, &expected);
        }
        for a in [tall.clone(), tall.change_shape()] {
            let err = std::panic::catch_unwind(|| a.waz(form)).unwrap_err();
            assert_eq!(
                err.downcast_ref::<&str>().copied(),
                Some("assertion failed: index < self.col")
            );
        }
        for a in [
            dependent.clone(),
            dependent.change_shape(),
            no_first_pivot.clone(),
            no_first_pivot.change_shape(),
        ] {
            assert!(a.waz(form).is_none());
        }
    }
}

#[test]
fn waz_nonfinite_pivots_and_empty_input_keep_existing_results() {
    for shape in [Row, Col] {
        for form in [Form::Diagonal, Form::Identity] {
            let empty = matrix(Vec::<f64>::new(), 0, 0, shape).waz(form).unwrap();
            assert_eq!(empty.w.shape(), (0, 0));
            assert_eq!(empty.z.shape(), (0, 0));
            assert_eq!(empty.d.shape(), (0, 0));
        }
        for pivot in [f64::NAN, f64::INFINITY] {
            let a = matrix(vec![pivot], 1, 1, shape);
            let diagonal = a.waz(Form::Diagonal).unwrap();
            let identity = a.waz(Form::Identity).unwrap();
            assert_eq!(identity.d[(0, 0)], 1.);
            if pivot.is_nan() {
                assert!(diagonal.d[(0, 0)].is_nan());
                assert!(identity.z[(0, 0)].is_nan());
            } else {
                assert_eq!(diagonal.d[(0, 0)], f64::INFINITY);
                assert_eq!(identity.z[(0, 0)].to_bits(), 0.0f64.to_bits());
            }
        }
    }
}
