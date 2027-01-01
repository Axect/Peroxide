use crate::structure::ad::*;
use crate::structure::matrix::*;
use crate::traits::matrix::MatrixTrait;
use crate::util::non_macro::zeros;

/// Jacobian Matrix
///
/// # Description
/// : Exact jacobian matrix using Automatic Differenitation
///
/// # Type
/// `(F, &Vec<f64>) -> Matrix where F: Fn(&Vec<AD>) -> Vec<AD>`
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let x = c!(1, 1);
///     let j = jacobian(f, &x);
///     j.print();
///
///     //      c[0] c[1]
///     // r[0]    1   -1
///     // r[1]    1    2
/// }
///
/// fn f(xs: &Vec<AD>) -> Vec<AD> {
///     let x = xs[0];
///     let y = xs[1];
///
///     vec![
///        x - y,
///        x + 2.*y,
///    ]
/// }
/// ```
#[allow(non_snake_case)]
pub fn jacobian<F: Fn(&Vec<AD>) -> Vec<AD>>(f: F, x: &[f64]) -> Matrix {
    let l = x.len();
    let mut x_ad: Vec<AD> = x.iter().map(|&x| AD1(x, 0f64)).collect();
    let l2 = f(&x_ad).len();

    let mut J = zeros(l2, l);

    for i in 0..l {
        x_ad[i][1] = 1f64;
        let slopes: Vec<f64> = f(&x_ad).iter().map(|ad| ad.dx()).collect();
        J.subs_col(i, &slopes);
        x_ad[i][1] = 0f64;
    }
    J
}

/// Hessian Matrix
///
/// # Description
/// : Hessian matrix of a scalar function using Automatic Differentiation
///
/// There is no truncation error, unlike finite differences. It calls `f` `$n(n+1)/2$` times for
/// `$n$` variables. Use `powi` for integer powers of a base that can be zero or negative, since
/// `powf` of `AD` is computed through `ln`.
///
/// The off-diagonal elements come from second derivatives along `$e_i + e_j$`:
///
/// `$$H_{ij} = \frac{1}{2}\left(D^2_{e_i + e_j} f - H_{ii} - H_{jj}\right)$$`
///
/// So the rounding error of `$H_{ij}$` is relative to the largest of these terms, and an
/// off-diagonal element much smaller than `$H_{ii}$` or `$H_{jj}$` can be lost completely.
/// Rescaling the variables may help when `$H_{ii}$` and `$H_{jj}$` differ greatly in magnitude,
/// but it cannot generally recover such an element.
///
/// # Type
/// `(F, &[f64]) -> Matrix where F: Fn(&Vec<AD>) -> AD`
///
/// # Examples
/// ```
/// use peroxide::fuga::*;
///
/// fn main() {
///     let x = vec![1f64, 2f64];
///     let h = hessian(f, &x);
///     h.print();
///
///     //      c[0] c[1]
///     // r[0]    4    2
///     // r[1]    2    6
///     assert_eq!(h, ml_matrix("4 2;2 6"));
/// }
///
/// // f(x, y) = x^2 y + y^3 / 2
/// fn f(xs: &Vec<AD>) -> AD {
///     let x = xs[0];
///     let y = xs[1];
///
///     x.powi(2) * y + y.powi(3) / 2f64
/// }
/// ```
#[allow(non_snake_case)]
pub fn hessian<F: Fn(&Vec<AD>) -> AD>(f: F, x: &[f64]) -> Matrix {
    let l = x.len();
    let mut x_ad: Vec<AD> = x.iter().map(|&x| AD0(x)).collect();

    let mut H = zeros(l, l);

    for i in 0..l {
        x_ad[i][1] = 1f64;
        // Keep the Taylor coefficients until all mixed entries have
        // been formed. Doubling a finite diagonal can overflow.
        H[(i, i)] = f(&x_ad)[2];
        for j in 0..i {
            x_ad[j][1] = 1f64;
            let mixed = f(&x_ad)[2];
            let (a, b) = (H[(i, i)], H[(j, j)]);
            let mut h = mixed - a - b;
            if !h.is_finite() && mixed.is_finite() && a.is_finite() && b.is_finite() {
                // Three finite terms can overflow before they cancel.
                h = (mixed * 0.25 - a * 0.25 - b * 0.25) * 4.;
            }
            H[(i, j)] = h;
            H[(j, i)] = h;
            x_ad[j][1] = 0f64;
        }
        x_ad[i][1] = 0f64;
    }
    for i in 0..l {
        H[(i, i)] *= 2.;
    }
    H
}

//#[allow(non_snake_case)]
//pub fn jacobian_ad<F: Fn(&Vec<AD>) -> Vec<AD>>(f: F, x: &Vec<AD>) -> Vec<Vec<AD>> {
//    let l = x.len();
//    let mut x_ad: Vec<AD> = x.clone().into_iter().map(|mut t| {
//        t.iter_mut().skip(1).for_each(|k| *k = 0f64);
//        t
//    }).collect();
//    let l2 = f(&x_ad).len();
//
//    let mut JT: Vec<Vec<AD>> = vec![vec![AD0(0f64); l2]; l];
//
//    for i in 0 .. l {
//        x_ad[i][1] = 1f64;
//        let ads = f(&x_ad);
//        JT[i] = ads;
//        x_ad[i][1] = 0f64;
//    }
//    JT
//}

/// TriDiagonal Matrix Algorithm (TDMA)
///
/// # Description
///
/// Solve tri-diagonal matrix system efficiently (O(n))
/// ```bash
/// |b0 c0         | |x0|   |y0|
/// |a1 b1 c1      | |x1|   |y1|
/// |   a2 b2 c2   | |x2| = |y2|
/// |      ...     | |..|   |..|
/// |         am bm| |xm|   |ym|
/// ```
///
/// # Caution
///
/// You should apply boundary condition yourself
pub fn tdma(lower: Vec<f64>, mut diagonal: Vec<f64>, upper: Vec<f64>, mut rhs: Vec<f64>) -> Matrix {
    solve_tridiagonal(&lower, &mut diagonal, &upper, &mut rhs);
    rhs.into()
}

/// Thomas elimination without pivoting. The diagonal is scratch and the
/// right-hand side becomes the solution. Both off-diagonals may alias.
pub(crate) fn solve_tridiagonal(
    lower: &[f64],
    diagonal: &mut [f64],
    upper: &[f64],
    rhs: &mut [f64],
) {
    let n = diagonal.len();
    assert!(n > 0, "tdma requires a nonempty diagonal");
    assert_eq!(lower.len(), n - 1);
    assert_eq!(upper.len(), n - 1);
    assert_eq!(rhs.len(), n);

    for i in 1..n {
        let w = lower[i - 1] / diagonal[i - 1];
        diagonal[i] -= w * upper[i - 1];
        rhs[i] -= w * rhs[i - 1];
    }
    rhs[n - 1] /= diagonal[n - 1];
    for i in (0..n - 1).rev() {
        rhs[i] = (rhs[i] - upper[i] * rhs[i + 1]) / diagonal[i];
    }
}
