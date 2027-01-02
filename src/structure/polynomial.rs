#[allow(unused_imports)]
use crate::structure::matrix::*;
#[allow(unused_imports)]
use crate::structure::vector::*;
use crate::util::useful::*;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use peroxide_num::PowOps;
use std::cmp::{max, min};
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

// =============================================================================
// Polynomial Structure
// =============================================================================
/// Polynomial Structure
#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Deserialize, rkyv::Serialize)
)]
pub struct Polynomial {
    pub coef: Vec<f64>,
}

/// Polynomial Print
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = poly(c!(1,3,2));
///     a.print(); //x^2 + 3x + 2
/// }
/// ```
impl fmt::Display for Polynomial {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let mut result = String::new();
        let l = self.coef.len() - 1;

        if l == 0 {
            let value = self.coef[0];
            let temp = choose_shorter_string(format!("{}", value), format!("{:.4}", value));
            return write!(f, "{}", temp);
        }

        if l == 1 {
            let coef_1 = self.coef[0];
            let coef_0 = self.coef[1];

            if coef_1 == 1. {
                result.push('x');
            } else if coef_1 == -1. {
                result.push_str("-x");
            } else {
                let temp = choose_shorter_string(format!("{}x", coef_1), format!("{:.4}x", coef_1));
                result.push_str(&temp);
            }

            if coef_0 > 0. {
                let temp =
                    choose_shorter_string(format!(" + {}", coef_0), format!(" + {:.4}", coef_0));
                result.push_str(&temp);
            } else if coef_0 < 0. {
                let temp = choose_shorter_string(
                    format!(" - {}", coef_0.abs()),
                    format!(" - {:.4}", coef_0.abs()),
                );
                result.push_str(&temp);
            }
            return write!(f, "{}", result);
        }

        for i in 0..l + 1 {
            match i {
                0 => {
                    let value = self.coef[i];
                    if value == 1. {
                        result.push_str(&format!("x^{}", l));
                    } else if value == -1. {
                        result.push_str(&format!("-x^{}", l));
                    } else {
                        let temp = choose_shorter_string(
                            format!("{}x^{}", value, l),
                            format!("{:.4}x^{}", value, l),
                        );
                        result.push_str(&temp);
                    }
                }
                i if i == l => {
                    let value = self.coef[i];
                    if value > 0. {
                        let temp = choose_shorter_string(
                            format!(" + {}", value),
                            format!(" + {:.4}", value),
                        );
                        result.push_str(&temp);
                    } else if value < 0. {
                        let temp = choose_shorter_string(
                            format!(" - {}", value.abs()),
                            format!(" - {:.4}", value.abs()),
                        );
                        result.push_str(&temp);
                    }
                }
                i if i == l - 1 => {
                    let value = self.coef[i];
                    if value == 1. {
                        result.push_str(" + x");
                    } else if value > 0. {
                        let temp = choose_shorter_string(
                            format!(" + {}x", value),
                            format!(" + {:.4}x", value),
                        );
                        result.push_str(&temp);
                    } else if value == -1. {
                        result.push_str(" - x");
                    } else if value < 0. {
                        let temp = choose_shorter_string(
                            format!(" - {}x", value.abs()),
                            format!(" - {:.4}x", value.abs()),
                        );
                        result.push_str(&temp);
                    }
                }
                _ => {
                    let value = self.coef[i];
                    if value == 1. {
                        result.push_str(&format!(" + x^{}", l - i));
                    } else if value > 0. {
                        let temp = choose_shorter_string(
                            format!(" + {}x^{}", value, l - i),
                            format!(" + {:.4}x^{}", value, l - i),
                        );
                        result.push_str(&temp);
                    } else if value == -1. {
                        result.push_str(&format!(" - x^{}", l - i));
                    } else if value < 0. {
                        let temp = choose_shorter_string(
                            format!(" - {}x^{}", value.abs(), l - i),
                            format!(" - {:.4}x^{}", value.abs(), l - i),
                        );
                        result.push_str(&temp);
                    }
                }
            }
        }
        write!(f, "{}", result)
    }
}

impl Polynomial {
    /// Create Polynomial
    pub fn new(coef: Vec<f64>) -> Self {
        Self { coef }
    }

    /// Evaluate polynomial with value according to Horner's method
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = poly(c!(1,3,2));
    ///     assert_eq!(a.eval(1), 6_f64);
    ///
    ///     let b = poly(c!(1, 1, -2, -2));
    ///     let x = 2_f64.sqrt();
    ///     let horner_evaluation = b.eval(x);
    ///     let naive_evaluation = x.powf(3.0) + x.powf(2.0) - 2.0*x - 2.0;
    ///     assert_eq!(horner_evaluation, 0_f64);
    ///     assert_ne!(naive_evaluation, horner_evaluation);
    /// }
    /// ```
    pub fn eval<T>(&self, x: T) -> f64
    where
        T: Into<f64> + Copy,
    {
        let x = x.into();
        let l = self.coef.len() - 1;
        let mut s = self.coef[0];
        for i in 0..l {
            s = self.coef[i + 1] + x * s;
        }
        s
    }

    /// Evaluate the polynomial at every element of `v`, reusing its buffer.
    ///
    /// Several points advance together in the same Horner arithmetic
    /// order as [`Polynomial::eval`].
    pub fn eval_vec(&self, mut v: Vec<f64>) -> Vec<f64> {
        fn evaluate_chunk<const N: usize>(xs: &mut [f64; N], lead: f64, rest: &[f64]) {
            let mut s = [lead; N];
            for &c in rest {
                for (s, &x) in s.iter_mut().zip(xs.iter()) {
                    *s = c + x * *s;
                }
            }
            *xs = s;
        }
        if v.is_empty() {
            return v;
        }
        let (&lead, rest) = self
            .coef
            .split_first()
            .expect("cannot evaluate a polynomial without coefficients");
        let (chunks, tail) = v.as_chunks_mut::<8>();
        for xs in chunks {
            evaluate_chunk(xs, lead, rest);
        }
        let (chunks, tail) = tail.as_chunks_mut::<4>();
        for xs in chunks {
            evaluate_chunk(xs, lead, rest);
        }
        for x in tail {
            *x = self.eval(*x);
        }
        v
    }

    /// Linear transformation of a polynomial by a given x according to Horner's method
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = poly(c!(1,3,2));
    ///     let translated = a.translate_x(2);
    ///
    ///     assert_eq!(translated.eval(3), 6_f64);
    /// }
    /// ```
    pub fn translate_x<X>(&self, x: X) -> Self
    where
        X: Into<f64> + Copy,
    {
        // Repeated synthetic division by (x + d), done in place: each pass
        // leaves its remainder in the last active slot and the quotient before
        // it, with the same arithmetic as `horner_division`. Two consecutive
        // passes run fused, the second one slot behind, so their dependency
        // chains overlap.
        assert!(
            !self.coef.is_empty(),
            "cannot translate a polynomial without coefficients"
        );
        let d = x.into();
        let mut coef = self.coef.clone();
        let mut len = coef.len();
        while len >= 3 {
            let mut b_prev = coef[0];
            let mut a_prev = coef[1] - d * b_prev;
            for i in 2..len {
                let a = coef[i] - d * a_prev;
                b_prev = a_prev - d * b_prev;
                coef[i - 1] = b_prev;
                a_prev = a;
            }
            coef[len - 1] = a_prev;
            len -= 2;
        }
        if len == 2 {
            coef[1] -= d * coef[0];
        }
        Self::new(coef)
    }

    pub fn horner_division(&self, other: &Self) -> (Self, f64) {
        assert_eq!(other.coef.len(), 2usize);
        assert_eq!(other.coef[0], 1.0f64);

        // The quotient of a constant is the zero polynomial
        if self.coef.len() == 1 {
            return (Self::new(vec![0f64]), self.coef[0]);
        }

        let mut coef = vec![0f64; self.coef.len() - 1];
        coef[0] = self.coef[0];

        let d = other.coef[1];
        for i in 1..coef.len() {
            coef[i] = self.coef[i] - d * coef[i - 1];
        }

        let remainder = self.coef[self.coef.len() - 1] - d * coef[coef.len() - 1];
        (Self::new(coef), remainder)
    }
}

/// Convenient to declare polynomial
pub fn poly(coef: Vec<f64>) -> Polynomial {
    Polynomial::new(coef)
}

// =============================================================================
// std::ops for Polynomial
// =============================================================================

impl Neg for Polynomial {
    type Output = Self;

    fn neg(mut self) -> Self::Output {
        self.coef.iter_mut().for_each(|x| *x = -*x);
        self
    }
}

impl Add<Polynomial> for Polynomial {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let (l1, l2) = (self.coef.len(), other.coef.len());
        let l_max = max(l1, l2);
        let l_min = min(l1, l2);
        let v_max = choose_longer_vec(&self.coef, &other.coef);
        let v_min = choose_shorter_vec(&self.coef, &other.coef);
        let mut coef = vec![0f64; l_max];

        for i in 0..l_max {
            if i < l_max - l_min {
                coef[i] = v_max[i];
            } else {
                let j = i - (l_max - l_min);
                coef[i] = v_max[i] + v_min[j];
            }
        }
        Self::new(coef)
    }
}

impl<T> Add<T> for Polynomial
where
    T: Into<f64> + Copy,
{
    type Output = Self;
    fn add(mut self, other: T) -> Self {
        let last = self.coef.len() - 1;
        self.coef[last] += other.into();
        self
    }
}

impl Sub<Polynomial> for Polynomial {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self.add(other.neg())
    }
}

impl<T> Sub<T> for Polynomial
where
    T: Into<f64> + Copy,
{
    type Output = Self;
    fn sub(mut self, other: T) -> Self {
        let last = self.coef.len() - 1;
        self.coef[last] -= other.into();
        self
    }
}

impl<T> Mul<T> for Polynomial
where
    T: Into<f64> + Copy,
{
    type Output = Self;
    fn mul(mut self, other: T) -> Self {
        let other = other.into();
        self.coef.iter_mut().for_each(|x| *x *= other);
        self
    }
}

/// Large dense products use FFT convolution and are subject to roundoff.
impl Mul<Polynomial> for Polynomial {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        use crate::numerical::signal::{conv, ConvMode};
        Self::new(conv(&self.coef, &other.coef, ConvMode::Full))
    }
}

impl<T> Div<T> for Polynomial
where
    T: Into<f64> + Copy,
{
    type Output = Self;
    fn div(mut self, other: T) -> Self {
        let val = other.into();
        assert_ne!(val, 0f64);

        self.coef.iter_mut().for_each(|x| *x /= val);
        self
    }
}

impl Div<Polynomial> for Polynomial {
    type Output = (Self, Self);
    fn div(self, other: Self) -> Self::Output {
        let l1 = self.coef.len();
        let l2 = other.coef.len();

        // The divisor has a higher degree, so nothing is divided
        if l1 < l2 {
            return (poly(vec![0f64]), self);
        }

        let mut work = self.coef;
        let mut divisor = other.coef;
        let denom = divisor[0];
        let q_len = l1 - l2 + 1;
        // Each eliminated leading slot becomes a quotient coefficient.
        // Leave the untouched suffix in place until its turn.
        for i in 0..q_len {
            let q = work[i] / denom;
            work[i] = q;
            for (a, &b) in work[i + 1..i + l2].iter_mut().zip(&divisor[1..]) {
                *a -= q * b;
            }
        }

        // Reuse the divisor buffer for the remainder, including constant zero.
        if l2 == 1 {
            divisor[0] = 0.0;
        } else {
            divisor.truncate(l2 - 1);
            divisor.copy_from_slice(&work[q_len..]);
        }
        work.truncate(q_len);
        (poly(work), poly(divisor))
    }
}

impl Mul<Polynomial> for usize {
    type Output = Polynomial;

    fn mul(self, rhs: Polynomial) -> Self::Output {
        rhs.mul(self as f64)
    }
}

impl Mul<Polynomial> for i32 {
    type Output = Polynomial;

    fn mul(self, rhs: Polynomial) -> Self::Output {
        rhs.mul(self as f64)
    }
}

impl Mul<Polynomial> for i64 {
    type Output = Polynomial;

    fn mul(self, rhs: Polynomial) -> Self::Output {
        rhs.mul(self as f64)
    }
}

impl Mul<Polynomial> for f32 {
    type Output = Polynomial;

    fn mul(self, rhs: Polynomial) -> Self::Output {
        rhs.mul(self as f64)
    }
}

impl Mul<Polynomial> for f64 {
    type Output = Polynomial;

    fn mul(self, rhs: Polynomial) -> Self::Output {
        rhs.mul(self)
    }
}

// =============================================================================
// Extra operations for Polynomial
// =============================================================================
impl PowOps for Polynomial {
    type Float = f64;
    fn powi(&self, n: i32) -> Self {
        assert!(n >= 0, "A polynomial has no negative powers");
        let m = self.coef.len();
        // `conv` sums directly whenever an operand is shorter than its FFT
        // cutoff, so short bases can reuse two buffers with the same
        // summation order. Longer or empty bases go through `conv`.
        if m == 0 || m >= 128 {
            let mut result = Self::new(vec![1f64]);
            for _i in 0..n {
                result = result * self.clone();
            }
            return result;
        }
        let total = (n as usize)
            .checked_mul(m - 1)
            .and_then(|d| d.checked_add(1))
            .expect("polynomial degree overflow");
        let mut cur = Vec::with_capacity(total);
        cur.push(1f64);
        let mut next = Vec::with_capacity(total);
        for _i in 0..n {
            next.clear();
            next.resize(cur.len() + m - 1, 0f64);
            for (i, &x) in cur.iter().enumerate() {
                for (out, &y) in next[i..].iter_mut().zip(&self.coef) {
                    *out += x * y;
                }
            }
            std::mem::swap(&mut cur, &mut next);
        }
        Self::new(cur)
    }

    fn powf(&self, _f: f64) -> Self {
        unimplemented!()
    }

    fn pow(&self, _f: Self) -> Self {
        unimplemented!()
    }

    fn sqrt(&self) -> Self {
        unimplemented!()
    }
}

// =============================================================================
// Calculus for Polynomial
// =============================================================================
pub trait Calculus {
    fn derivative(&self) -> Self;
    fn integral(&self) -> Self;
    fn integrate<T: Into<f64> + Copy>(&self, interval: (T, T)) -> f64;
}

impl Calculus for Polynomial {
    fn derivative(&self) -> Self {
        let l = self.coef.len() - 1;
        // The derivative of a constant is the zero polynomial
        if l == 0 {
            return Self::new(vec![0f64]);
        }
        let mut result = vec![0f64; l];

        for (i, slot) in result.iter_mut().enumerate() {
            *slot = self.coef[i] * (l - i) as f64;
        }
        Self::new(result)
    }

    fn integral(&self) -> Self {
        let l = self.coef.len();
        let mut result = vec![0f64; l + 1];

        for (i, slot) in result.iter_mut().take(l).enumerate() {
            *slot = self.coef[i] / (l - i) as f64;
        }
        Self::new(result)
    }

    fn integrate<T: Into<f64> + Copy>(&self, interval: (T, T)) -> f64 {
        let (a, b) = (interval.0.into(), interval.1.into());
        // Evaluate both endpoints together without constructing the
        // antiderivative. Its constant coefficient is zero.
        let Some((&leading, rest)) = self.coef.split_first() else {
            return 0.;
        };
        let mut left = leading / self.coef.len() as f64;
        let mut right = left;
        for (i, &c) in rest.iter().enumerate() {
            let term = c / (rest.len() - i) as f64;
            left = term + a * left;
            right = term + b * right;
        }
        (0. + b * right) - (0. + a * left)
    }
}

// =============================================================================
// Useful Polynomial
// =============================================================================
/// Lagrange Polynomial
///
/// Returns the interpolating polynomial through `(node_x[i], node_y[i])` in
/// the monomial basis, which becomes ill-conditioned as the node count grows.
///
/// # Panics
/// Panics if the lengths differ or fewer than 2 nodes are given. With 4 or
/// more nodes, repeated `node_x` values panic; with 2 or 3 nodes they give
/// non-finite coefficients instead.
pub fn lagrange_polynomial(node_x: Vec<f64>, node_y: Vec<f64>) -> Polynomial {
    assert_eq!(node_x.len(), node_y.len());
    let l = node_x.len();

    if l <= 1 {
        panic!("Lagrange Polynomial needs at least 2 nodes");
    } else if l == 2 {
        let p0 = poly(vec![1f64, -node_x[0]]);
        let p1 = poly(vec![1f64, -node_x[1]]);

        let a = node_y[1] / (node_x[1] - node_x[0]);
        let b = -node_y[0] / (node_x[1] - node_x[0]);

        p0 * a + p1 * b
    } else if l == 3 {
        let p0 = poly(vec![1f64, -(node_x[0] + node_x[1]), node_x[0] * node_x[1]]);
        let p1 = poly(vec![1f64, -(node_x[0] + node_x[2]), node_x[0] * node_x[2]]);
        let p2 = poly(vec![1f64, -(node_x[1] + node_x[2]), node_x[1] * node_x[2]]);

        let a = node_y[2] / ((node_x[2] - node_x[0]) * (node_x[2] - node_x[1]));
        let b = node_y[1] / ((node_x[1] - node_x[0]) * (node_x[1] - node_x[2]));
        let c = node_y[0] / ((node_x[0] - node_x[1]) * (node_x[0] - node_x[2]));

        p0 * a + p1 * b + p2 * c
    } else {
        let mut result = vec![0f64; l];
        let mut id = Vec::with_capacity(l);

        for i in 0..l {
            let fixed_val = node_x[i];
            let prod = node_y[i];
            id.clear();
            id.push(1f64);

            for (j, &target_val) in node_x.iter().enumerate() {
                if j == i {
                    continue;
                }
                let denom = fixed_val - target_val;
                assert_ne!(denom, 0f64, "Lagrange nodes must be distinct");
                let (b0, b1) = (1f64 / denom, -target_val / denom);
                // id *= (b0 x + b1), in place and in the summation order of
                // the direct convolution.
                let top = id.len() - 1;
                id.push(0f64 + id[top] * b1);
                for k in (1..=top).rev() {
                    id[k] = (0f64 + id[k - 1] * b1) + id[k] * b0;
                }
                id[0] = 0f64 + id[0] * b0;
            }
            for (r, &c) in result.iter_mut().zip(&id) {
                *r += c * prod;
            }
        }
        poly(result)
    }
}

/// Run a three-term recurrence `P_{k+1} = F(c_k x P_k, P_{k-1})` from
/// `P_start = curr` up to `P_n`.
///
/// `scale(k)` gives `c_k`, and `combine(k, a, b)` forms each coefficient from
/// `a = [c_k x P_k]_i` and `b = [P_{k-1}]_{i-2}` (`None` in the two leading
/// slots). `c_k x P_k` is formed with the same operations as the direct
/// convolution by `[c_k, 0]`, so the result matches building the recurrence
/// from `Polynomial` products.
fn three_term_recurrence(
    mut prev: Vec<f64>,
    mut curr: Vec<f64>,
    start: usize,
    n: usize,
    scale: impl Fn(usize) -> f64,
    combine: impl Fn(usize, f64, Option<f64>) -> f64,
) -> Polynomial {
    let mut next = Vec::with_capacity(curr.len() + n - start);
    for k in start..n {
        let c = scale(k);
        next.clear();
        next.extend((0..=curr.len()).map(|i| {
            let mut a = 0f64;
            if let Some(&p) = curr.get(i) {
                a += c * p;
            }
            if i > 0 {
                a += 0f64 * curr[i - 1];
            }
            combine(k, a, i.checked_sub(2).map(|j| prev[j]))
        }));
        std::mem::swap(&mut prev, &mut curr);
        std::mem::swap(&mut curr, &mut next);
    }
    Polynomial::new(curr)
}

/// Legendre Polynomial
///
/// # Description
/// : Generate `n`-th order of Legendre polynomial
pub fn legendre_polynomial(n: usize) -> Polynomial {
    match n {
        0 => poly(vec![1f64]),       // 1
        1 => poly(vec![1f64, 0f64]), // x
        2 => poly(vec![1.5, 0f64, -0.5]),
        3 => poly(vec![2.5, 0f64, -1.5, 0f64]),
        // (k + 1) P_{k+1} = (2k + 1) x P_k - k P_{k-1}
        _ => three_term_recurrence(
            vec![1.5, 0f64, -0.5],
            vec![2.5, 0f64, -1.5, 0f64],
            3,
            n,
            |k| 2f64 * k as f64 + 1f64,
            |k, a, b| {
                let k = k as f64;
                let a = match b {
                    Some(b) => a + -(b * k),
                    None => a,
                };
                a / (k + 1f64)
            },
        ),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpecialKind {
    First,
    Second,
}

/// Chebyshev Polynomial
pub fn chebyshev_polynomial(n: usize, kind: SpecialKind) -> Polynomial {
    let prev = vec![1f64];
    let curr = match kind {
        SpecialKind::First => vec![1f64, 0f64],
        SpecialKind::Second => vec![2f64, 0f64],
    };

    match n {
        0 => poly(prev),
        1 => poly(curr),
        // P_{k+1} = 2x P_k - P_{k-1}
        _ => three_term_recurrence(
            prev,
            curr,
            1,
            n,
            |_| 2f64,
            |_, a, b| b.map_or(a, |b| a + -b),
        ),
    }
}

/// Hermite Polynomial
///
/// # Description
/// Generate `n`-th order Hermite polynomial. The physics convention
/// H_n(x) = (-1)^n e^{x^2}\frac{d^n}{dx^n}e^{-x^2} is used.
pub fn hermite_polynomial(n: usize) -> Polynomial {
    let prev = vec![1f64]; // 1
    let curr = vec![2f64, 0f64]; // 2x

    match n {
        0 => poly(prev),
        1 => poly(curr),
        // H_{k+1} = 2x H_k - 2k H_{k-1}
        _ => three_term_recurrence(
            prev,
            curr,
            1,
            n,
            |_| 2f64,
            |k, a, b| b.map_or(a, |b| a + -(b * (2.0 * k as f64))),
        ),
    }
}

/// Bessel Polynomial
///
/// # Description
/// Generate `n`-th order Bessel polynomial. Definition according to
/// Krall and Fink (1949).
pub fn bessel_polynomial(n: usize) -> Polynomial {
    let prev = vec![1f64]; // 1
    let curr = vec![1f64, 1f64]; // x + 1

    match n {
        0 => poly(prev),
        1 => poly(curr),
        // y_{k+1} = (2k + 1) x y_k + y_{k-1}
        _ => three_term_recurrence(
            prev,
            curr,
            1,
            n,
            |k| 2.0 * k as f64 + 1.0,
            |_, a, b| b.map_or(a, |b| a + b),
        ),
    }
}
