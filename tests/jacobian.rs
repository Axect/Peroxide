#[macro_use]
extern crate peroxide;
use peroxide::fuga::*;

#[test]
fn test_jacobian() {
    let x = c!(1, 0);
    let j = jacobian(f, &x);
    assert_eq!(j, ml_matrix("0 1; 5 1"));
}

#[test]
fn rectangular_output_and_call_count() {
    let calls = std::cell::Cell::new(0);
    let j = jacobian(
        |v| {
            calls.set(calls.get() + 1);
            vec![v[0] * v[1], v[0] - v[1], v[1] * v[1]]
        },
        &[2., 3.],
    );
    assert_eq!(calls.get(), 2);
    assert_eq!(j.layout(), Row);
    assert_eq!(j.as_slice(), &[3., 2., 1., -1., 0., 6.]);
    let empty = jacobian(|_| vec![AD0(3.); 3], &[]);
    assert_eq!((empty.nrow(), empty.ncol()), (3, 0));
    let empty = jacobian(|_| vec![], &[1., 2.]);
    assert_eq!((empty.nrow(), empty.ncol()), (0, 2));
}

#[test]
#[should_panic(expected = "Jacobian output length changed")]
fn inconsistent_output_is_rejected() {
    jacobian(
        |v| if v[0].dx() == 1. { vec![v[0]] } else { vec![] },
        &[0., 0.],
    );
}

/// Test function
///
/// # Function
/// $$\begin{pmatrix} x^2 y \\\ 5x+ \sin y \end{pmatrix}$$
///
/// # Jacobian
/// $$\begin{pmatrix} 2xy & x^2 \\\ 5 & \cos y \end{pmatrix}$$
// Signature must stay `&Vec<AD>` to satisfy `jacobian`'s
// `Fn(&Vec<AD>) -> Vec<AD>` trait bound.
#[allow(clippy::ptr_arg)]
fn f(xs: &Vec<AD>) -> Vec<AD> {
    let x = xs[0];
    let y = xs[1];
    vec![x.powi(2) * y, 5f64 * x + y.sin()]
}
