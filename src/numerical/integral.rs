use crate::numerical::qags::qags;
use crate::structure::polynomial::{lagrange_polynomial, Calculus, Polynomial};
use crate::traits::fp::FPVector;
use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Debug, Copy, Clone, PartialEq)]
pub enum Integral {
    GaussLegendre(usize),
    NewtonCotes(usize),
    G7K15(f64, u32),
    G10K21(f64, u32),
    G15K31(f64, u32),
    G20K41(f64, u32),
    G25K51(f64, u32),
    G30K61(f64, u32),
    G7K15R(f64, u32),
    G10K21R(f64, u32),
    G15K31R(f64, u32),
    G20K41R(f64, u32),
    G25K51R(f64, u32),
    G30K61R(f64, u32),
    /// Adaptive quadrature with extrapolation: absolute tolerance, maximum number of subintervals
    QAGS(f64, u32),
    /// Same as `QAGS`, but with a relative tolerance
    QAGSR(f64, u32),
}

impl Integral {
    pub fn get_num_node(&self) -> usize {
        match self {
            Integral::GaussLegendre(n) => *n,
            Integral::NewtonCotes(n) => *n,
            _ => panic!("This method does not have a fixed number of nodes."),
        }
    }

    pub fn get_tol(&self) -> f64 {
        match self {
            Integral::G7K15(tol, _) => *tol,
            Integral::G10K21(tol, _) => *tol,
            Integral::G15K31(tol, _) => *tol,
            Integral::G20K41(tol, _) => *tol,
            Integral::G25K51(tol, _) => *tol,
            Integral::G30K61(tol, _) => *tol,
            Integral::G7K15R(tol, _) => *tol,
            Integral::G10K21R(tol, _) => *tol,
            Integral::G15K31R(tol, _) => *tol,
            Integral::G20K41R(tol, _) => *tol,
            Integral::G25K51R(tol, _) => *tol,
            Integral::G30K61R(tol, _) => *tol,
            Integral::QAGS(tol, _) => *tol,
            Integral::QAGSR(tol, _) => *tol,
            _ => panic!("This method does not have a tolerance."),
        }
    }

    pub fn get_max_iter(&self) -> u32 {
        match self {
            Integral::G7K15(_, max_iter) => *max_iter,
            Integral::G10K21(_, max_iter) => *max_iter,
            Integral::G15K31(_, max_iter) => *max_iter,
            Integral::G20K41(_, max_iter) => *max_iter,
            Integral::G25K51(_, max_iter) => *max_iter,
            Integral::G30K61(_, max_iter) => *max_iter,
            Integral::G7K15R(_, max_iter) => *max_iter,
            Integral::G10K21R(_, max_iter) => *max_iter,
            Integral::G15K31R(_, max_iter) => *max_iter,
            Integral::G20K41R(_, max_iter) => *max_iter,
            Integral::G25K51R(_, max_iter) => *max_iter,
            Integral::G30K61R(_, max_iter) => *max_iter,
            Integral::QAGS(_, max_iter) => *max_iter,
            Integral::QAGSR(_, max_iter) => *max_iter,
            _ => panic!("This method does not have a maximum number of iterations."),
        }
    }

    pub fn get_gauss_kronrod_order(&self) -> (u8, u8) {
        match self {
            Integral::G7K15(_, _) => (7, 15),
            Integral::G10K21(_, _) => (10, 21),
            Integral::G15K31(_, _) => (15, 31),
            Integral::G20K41(_, _) => (20, 41),
            Integral::G25K51(_, _) => (25, 51),
            Integral::G30K61(_, _) => (30, 61),
            Integral::G7K15R(_, _) => (7, 15),
            Integral::G10K21R(_, _) => (10, 21),
            Integral::G15K31R(_, _) => (15, 31),
            Integral::G20K41R(_, _) => (20, 41),
            Integral::G25K51R(_, _) => (25, 51),
            Integral::G30K61R(_, _) => (30, 61),
            Integral::QAGS(_, _) => (10, 21),
            Integral::QAGSR(_, _) => (10, 21),
            _ => panic!("This method does not have a Gauss-Kronrod order."),
        }
    }

    pub fn is_relative(&self) -> bool {
        matches!(
            self,
            Integral::G7K15R(_, _)
                | Integral::G10K21R(_, _)
                | Integral::G15K31R(_, _)
                | Integral::G20K41R(_, _)
                | Integral::G25K51R(_, _)
                | Integral::G30K61R(_, _)
                | Integral::QAGSR(_, _)
        )
    }

    pub fn change_tol(&self, tol: f64) -> Self {
        match self {
            Integral::G7K15(_, max_iter) => Integral::G7K15(tol, *max_iter),
            Integral::G10K21(_, max_iter) => Integral::G10K21(tol, *max_iter),
            Integral::G15K31(_, max_iter) => Integral::G15K31(tol, *max_iter),
            Integral::G20K41(_, max_iter) => Integral::G20K41(tol, *max_iter),
            Integral::G25K51(_, max_iter) => Integral::G25K51(tol, *max_iter),
            Integral::G30K61(_, max_iter) => Integral::G30K61(tol, *max_iter),
            Integral::G7K15R(_, max_iter) => Integral::G7K15R(tol, *max_iter),
            Integral::G10K21R(_, max_iter) => Integral::G10K21R(tol, *max_iter),
            Integral::G15K31R(_, max_iter) => Integral::G15K31R(tol, *max_iter),
            Integral::G20K41R(_, max_iter) => Integral::G20K41R(tol, *max_iter),
            Integral::G25K51R(_, max_iter) => Integral::G25K51R(tol, *max_iter),
            Integral::G30K61R(_, max_iter) => Integral::G30K61R(tol, *max_iter),
            Integral::QAGS(_, max_iter) => Integral::QAGS(tol, *max_iter),
            Integral::QAGSR(_, max_iter) => Integral::QAGSR(tol, *max_iter),
            _ => panic!("This method does not have a tolerance."),
        }
    }

    pub fn change_max_iter(&self, max_iter: u32) -> Self {
        match self {
            Integral::G7K15(tol, _) => Integral::G7K15(*tol, max_iter),
            Integral::G10K21(tol, _) => Integral::G10K21(*tol, max_iter),
            Integral::G15K31(tol, _) => Integral::G15K31(*tol, max_iter),
            Integral::G20K41(tol, _) => Integral::G20K41(*tol, max_iter),
            Integral::G25K51(tol, _) => Integral::G25K51(*tol, max_iter),
            Integral::G30K61(tol, _) => Integral::G30K61(*tol, max_iter),
            Integral::G7K15R(tol, _) => Integral::G7K15R(*tol, max_iter),
            Integral::G10K21R(tol, _) => Integral::G10K21R(*tol, max_iter),
            Integral::G15K31R(tol, _) => Integral::G15K31R(*tol, max_iter),
            Integral::G20K41R(tol, _) => Integral::G20K41R(*tol, max_iter),
            Integral::G25K51R(tol, _) => Integral::G25K51R(*tol, max_iter),
            Integral::G30K61R(tol, _) => Integral::G30K61R(*tol, max_iter),
            Integral::QAGS(tol, _) => Integral::QAGS(*tol, max_iter),
            Integral::QAGSR(tol, _) => Integral::QAGSR(*tol, max_iter),
            _ => panic!("This method does not have a maximum number of iterations."),
        }
    }
}

/// Type that can be integrated using Newton Cotes Quadrature
pub trait NCIntegrable: std::ops::Sub<Self, Output = Self> + Sized {
    type NodeY;
    type NCPolynomial;

    /// Returns the image of `node_x` under function `f`, in a representation
    /// (`Self::NodeY`) suitable for separately computing one Lagrange polynomial
    /// for each of the degrees of freedom of `Self` (e.g. a `Vec` with as many
    /// entries as the number of degrees of freedom).
    fn compute_node_y<F>(f: F, node_x: &[f64]) -> Self::NodeY
    where
        F: Fn(f64) -> Self;

    /// Computes one [`Lagrange polynomial`](lagrange_polynomial) for each one
    /// of the degrees of freedom of `Self`, returning them in a representation
    /// (`Self::NCPolynomial`) suitable to separately performing operation on
    /// them (e.g. [`Vec<Polynomial>`](Polynomial)).
    fn compute_polynomial(node_x: &[f64], node_y: &Self::NodeY) -> Self::NCPolynomial;

    /// Separately integrates each of the polynomials obtained using
    /// [`compute_polynomial`](NCIntegrable::compute_polynomial).
    fn integrate_polynomial(p: &Self::NCPolynomial) -> Self::NCPolynomial;

    /// Separately evaluates each of the polynomial integrated using
    /// [`integrate_polynomial`](NCIntegrable::integrate_polynomial) at `x`,
    /// then recombines the result into a `Self`.
    fn evaluate_polynomial(p: &Self::NCPolynomial, x: f64) -> Self;

    /// Optional direct closed rule on a nonempty interval. Return `None`
    /// without evaluating `f` to use the interpolating polynomial instead.
    fn closed_rule<F: Fn(f64) -> Self>(_f: &F, _n: usize, _interval: (f64, f64)) -> Option<Self> {
        None
    }
}

impl NCIntegrable for f64 {
    type NodeY = Vec<f64>;
    type NCPolynomial = Polynomial;

    fn compute_node_y<F>(f: F, node_x: &[f64]) -> Vec<f64>
    where
        F: Fn(f64) -> Self,
    {
        node_x.to_vec().fmap(f)
    }

    fn compute_polynomial(node_x: &[f64], node_y: &Vec<f64>) -> Polynomial {
        lagrange_polynomial(node_x.to_vec(), node_y.to_vec())
    }

    fn integrate_polynomial(p: &Polynomial) -> Polynomial {
        p.integral()
    }

    fn evaluate_polynomial(p: &Polynomial, x: f64) -> Self {
        p.eval(x)
    }

    fn closed_rule<F: Fn(f64) -> Self>(f: &F, n: usize, interval: (f64, f64)) -> Option<Self> {
        closed_nc(|x| [f(x)], n, interval).map(|[value]| value)
    }
}

/// Type that can be integrated using Gauss Legendre or Kronrod Quadrature
pub trait GLKIntegrable:
    std::ops::Add<Self, Output = Self> + std::ops::Mul<f64, Output = Self> + Sized
{
    /// The neutral element of addition.
    const ZERO: Self;
}

impl GLKIntegrable for f64 {
    const ZERO: Self = 0f64;
}

/// Type that can be integrated using Gauss Kronrod Quadrature
pub trait GKIntegrable: GLKIntegrable + std::ops::Sub<Self, Output = Self> + Sized + Clone {
    /// Returns `true` if this object is neither infinite nor NaN.
    fn is_finite(&self) -> bool;

    /// Returns the value of the norm used by Gauss Kronrod Quadrature to
    /// compute relative tolerances.
    fn gk_norm(&self) -> f64;

    /// Returns true if this object is less than the tolerance passed as
    /// the `tol` argument. By default, returns true if its [`gk_norm`](GKIntegrable::gk_norm)
    /// is less than `tol`.
    fn is_within_tol(&self, tol: f64) -> bool {
        self.gk_norm() < tol
    }
}

impl GKIntegrable for f64 {
    fn is_finite(&self) -> bool {
        f64::is_finite(*self)
    }

    fn gk_norm(&self) -> f64 {
        self.abs()
    }
}

/// Numerical Integration
///
/// # Description
/// `fn integrate(f, (a,b), method) -> Y`
///
/// `Y` must implement [`GKIntegrable`] and [`NCIntegrable`], like `f64` or
/// `C64` (`complex` feature only).
///
/// * `f`: Target function (`Fn(f64) -> Y`)
/// * `(a,b)` : Target interval
/// * `method` : Numerical integration method
///
/// # Method
///
/// * Gauss-Legendre Quadrature (up to order 30) : `GaussLegendre(usize)`
/// * Newton-Cotes Quadrature: `NewtonCotes(usize)`
/// * Gauss-Kronrod Quadrature
///     * `G7K15(tol, max_iter)`
///     * `G10K21`
///     * `G15K31`
///     * `G20K41`
///     * `G25K51`
///     * `G30K61`
/// * Gauss-Kronrod Quarature with Relative Error
///     * `G7K15R(rtol, max_iter)`
///     * `G10K21R`
///     * `G15K31R`
///     * `G20K41R`
///     * `G25K51R`
///     * `G30K61R`
/// * Gauss-Kronrod Quadrature with extrapolation (QAGS of QUADPACK)
///     * `QAGS(tol, max_subintervals)`
///     * `QAGSR(rtol, max_subintervals)`
///
/// `tol` is the tolerance for the error estimate of the entire integral, and `rtol` is the same
/// relative to the integral. The estimate isn't a strict bound. `max_iter` limits how often a part of
/// the interval is bisected. The best estimate is returned without a warning if this limit or the
/// rounding errors prevent a smaller error.
///
/// # Singularities
///
/// `QAGS` and `QAGSR` use extrapolation, which speeds up the convergence for many integrands that
/// diverge at an end of the interval, or that decay slowly towards infinity. 50 to 200 is a good
/// start for `max_subintervals`. If the tolerance isn't reached, the estimate that seems best is
/// returned without a warning.
///
/// Split the interval at singularities inside of it. If `f` returns NaN or infinity at an evaluation
/// point, so does `integrate`. These points are inside of the interval, but rounding can place them
/// at an end if the interval is tiny compared to its distance from 0.
///
/// ```
/// use peroxide::fuga::*;
///
/// fn main() {
///     let s: f64 = integrate(|x: f64| x.ln() / x.sqrt(), (0f64, 1f64), QAGSR(1e-10, 100));
///     assert!((s + 4f64).abs() < 1e-9);
/// }
/// ```
///
/// # Infinite intervals
///
/// `a` and `b` can be `f64::INFINITY` or `f64::NEG_INFINITY` for the Gauss-Kronrod methods. The
/// interval is then mapped to (0, 1] by `x = (1 - t) / t`, measured from the finite end or from 0.
///
/// A peak that is narrow or far from there can be missed, since the first evaluation points are
/// spread over the entire interval. If you know where it is, split the interval at the peak.
///
/// * If `f` returns NaN or infinity at an evaluation point, so does `integrate`. Note that factors
///   can overflow far from the origin: use `(x - x * x).exp()` instead of `x.exp() * (-x * x).exp()`.
/// * For a huge finite end, like 1e30, `f` can't be resolved close to it, since `a + x` is rounded.
///   Shift the variable in that case.
/// * From -infinity to infinity, `f(x) + f(-x)` is integrated. The result can be finite even if the
///   integral diverges, for example 0 for `f(x) = x`.
///
/// ```
/// use peroxide::fuga::*;
/// use std::f64::consts::PI;
///
/// fn main() {
///     let inf = f64::INFINITY;
///     let s: f64 = integrate(|x: f64| (-x * x).exp(), (-inf, inf), G7K15R(1e-10, 20));
///     assert!((s - PI.sqrt()).abs() < 1e-9);
/// }
/// ```
pub fn integrate<F, Y>(f: F, (a, b): (f64, f64), method: Integral) -> Y
where
    F: Fn(f64) -> Y + Copy,
    Y: GKIntegrable + NCIntegrable,
{
    if a == b {
        return Y::ZERO;
    }
    match method {
        Integral::GaussLegendre(n) => gauss_legendre_quadrature(f, n, (a, b)),
        Integral::NewtonCotes(n) => newton_cotes_quadrature(f, n, (a, b)),
        method => gauss_kronrod_quadrature_optimized(f, (a, b), method),
    }
}

/// Maps an integral over an infinite interval to `quad` over (0, 1)
fn integrate_infinite<F, Y, Q>(f: F, (a, b): (f64, f64), quad: Q) -> Y
where
    F: Fn(f64) -> Y,
    Y: GKIntegrable,
    Q: Fn(&dyn Fn(f64) -> Y) -> Y,
{
    assert!(
        !a.is_nan() && !b.is_nan(),
        "integrate: bounds must not be NaN"
    );
    if a == b {
        return Y::ZERO;
    }
    if a > b {
        return integrate_infinite(f, (b, a), quad) * -1f64;
    }
    // `quad` can skip values that aren't finite, so keep the first one, and stop the subdivision
    let not_finite = RefCell::new(None);
    // x = (1 - t) / t, dx = dt / t^2
    let on_half_line = |g: &dyn Fn(f64) -> Y| {
        let result = quad(&|t: f64| {
            if not_finite.borrow().is_some() {
                return Y::ZERO;
            }
            let y = g((1f64 - t) / t) * (1f64 / (t * t));
            if !y.is_finite() {
                *not_finite.borrow_mut() = Some(y.clone());
            }
            y
        });
        not_finite.borrow_mut().take().unwrap_or(result)
    };
    if b.is_finite() {
        on_half_line(&|x| f(b - x))
    } else if a.is_finite() {
        on_half_line(&|x| f(a + x))
    } else {
        on_half_line(&|x| f(x) + f(-x))
    }
}

// Closed Newton-Cotes weights on [0,1]. Each entry is the integral of
// the corresponding Lagrange basis at nodes i/n, with a common denominator.
fn nc_weights(n: usize) -> Option<(&'static [f64], f64)> {
    Some(match n {
        1 => (&[1., 1.], 2.),
        2 => (&[1., 4., 1.], 6.),
        3 => (&[1., 3., 3., 1.], 8.),
        4 => (&[7., 32., 12., 32., 7.], 90.),
        5 => (&[19., 75., 50., 50., 75., 19.], 288.),
        6 => (&[41., 216., 27., 272., 27., 216., 41.], 840.),
        7 => (
            &[751., 3577., 1323., 2989., 2989., 1323., 3577., 751.],
            17280.,
        ),
        8 => (
            &[
                989., 5888., -928., 10496., -4540., 10496., -928., 5888., 989.,
            ],
            28350.,
        ),
        9 => (
            &[
                2857., 15741., 1080., 19344., 5778., 5778., 19344., 1080., 15741., 2857.,
            ],
            89600.,
        ),
        10 => (
            &[
                16067., 106300., -48525., 272400., -260550., 427368., -260550., 272400., -48525.,
                106300., 16067.,
            ],
            598752.,
        ),
        _ => return None,
    })
}

pub(crate) fn closed_nc<const D: usize>(
    f: impl Fn(f64) -> [f64; D],
    n: usize,
    (a, b): (f64, f64),
) -> Option<[f64; D]> {
    let (weights, denom) = nc_weights(n)?;
    if !a.is_finite() || !b.is_finite() {
        return None;
    }
    let (center, half) = center_and_half_width(a, b);
    let mut samples = [[0.; D]; 11];
    let mut peak = [0f64; D];
    for (i, sample) in samples[..=n].iter_mut().enumerate() {
        let x = if i == 0 {
            a
        } else if i == n {
            b
        } else {
            (center + half * ((2. * i as f64 - n as f64) / n as f64)).clamp(a.min(b), a.max(b))
        };
        *sample = f(x);
        for j in 0..D {
            peak[j] = peak[j].max(sample[j].abs());
        }
    }
    Some(std::array::from_fn(|j| {
        // Scale each channel independently before the integer products.
        // The largest sum of absolute weights is less than 2^21.
        let mut scale = if peak[j] > 1e300 { 2f64.powi(-32) } else { 1. };
        let mut sum = 0f64;
        let mut err = 0f64;
        for (sample, &w) in samples.iter().zip(weights) {
            let term = (sample[j] * scale) * w;
            let next = sum + term;
            err += if sum.abs() >= term.abs() {
                (sum - next) + term
            } else {
                (term - next) + sum
            };
            sum = next;
        }
        let mut total = sum + err;
        if total.abs() < 1e-270 {
            // Cancellation can leave a subnormal numerator. Recover bits
            // lost by scaling down the observations, then divide in units
            // large enough to retain them even on a very wide interval.
            let up = 2f64.powi(128);
            total *= up / scale;
            if scale < 1. {
                for (sample, &w) in samples.iter().zip(weights) {
                    let lost = sample[j] - (sample[j] * scale) / scale;
                    total += (lost * up) * w;
                }
            }
            scale = up;
        }
        let mean = total / denom;
        let width = b - a;
        if !width.is_finite() {
            mean * half / scale * 2.
        } else if scale < 1. && width.abs() < 1. {
            // Restore the power of two on the narrow interval before
            // multiplying: the scaled product alone might underflow.
            mean * (width / scale)
        } else {
            mean * width / scale
        }
    }))
}

/// Newton Cotes Quadrature
///
/// Integrates the polynomial through `n + 1` equally spaced nodes.
/// On finite, nonempty intervals, `f64` and `C64` use precomputed weights
/// for orders 1 through 10 and evaluate `f` once per node in interval order.
///
/// More nodes don't always help: the interpolation is unstable for large `n`. Prefer `n <= 10`, or
/// one of the Gauss methods.
///
/// For `a == b`, `f(a)` is still evaluated, since `Y` has no zero: the result is 0, or NaN if `f(a)`
/// isn't finite. [`integrate`] returns 0 there without evaluating `f`.
pub fn newton_cotes_quadrature<F, Y>(f: F, n: usize, (a, b): (f64, f64)) -> Y
where
    F: Fn(f64) -> Y,
    Y: NCIntegrable,
{
    if a == b {
        // Lagrange interpolation needs distinct nodes
        let node_x = [-1f64, 1f64];
        let node_y = Y::compute_node_y(|_| f(a), &node_x);
        let q = Y::integrate_polynomial(&Y::compute_polynomial(&node_x, &node_y));
        return Y::evaluate_polynomial(&q, 0f64) - Y::evaluate_polynomial(&q, 0f64);
    }
    if let Some(value) = Y::closed_rule(&f, n, (a, b)) {
        return value;
    }
    // The coefficients of the polynomial cancel badly far from 0, so center the interval there
    let half = (b - a) / 2f64;
    let center = a + half;
    let node_x: Vec<f64> = (0..=n)
        .map(|i| half * (2f64 * i as f64 / n as f64 - 1f64))
        .collect();
    let node_y = Y::compute_node_y(
        |x| {
            // `f` may be undefined outside of the interval, so don't round its ends
            if x == -half {
                f(a)
            } else if x == half {
                f(b)
            } else {
                f(center + x)
            }
        },
        &node_x,
    );
    let p = Y::compute_polynomial(&node_x, &node_y);
    let q = Y::integrate_polynomial(&p);

    Y::evaluate_polynomial(&q, half) - Y::evaluate_polynomial(&q, -half)
}

/// Gauss Legendre Quadrature
///
/// # Type
/// * `f, n, (a,b) -> Y`
///     * `Y` implements [`GLKIntegrable`], like `f64` or `C64` (`complex` feature
///       only)
///     * `f`: Numerical function (`Fn(f64) -> Y`)
///     * `n`: Order of Legendre polynomial (2 to 30)
///     * `(a,b)`: Interval of integration
///
/// # Reference
/// * A. N. Lowan et al. (1942)
pub fn gauss_legendre_quadrature<F, Y>(f: F, n: usize, (a, b): (f64, f64)) -> Y
where
    F: Fn(f64) -> Y,
    Y: GLKIntegrable,
{
    if a == b {
        return Y::ZERO;
    }
    let (center, half) = center_and_half_width(a, b);
    unit_gauss_legendre_quadrature(|x| f(center + half * x), n) * half
}

/// Gauss Kronrod Quadrature
///
/// The Gauss estimate reuses values at the shared Kronrod nodes.
/// The integrand should return the same value at a given point.
/// # Type
/// * `f, (a,b), method -> Y`
///     * `Y` implements [`GKIntegrable`], like `f64` or `C64` (`complex` feature
///       only)
///     * `f`: Numerical function (`Fn(f64) -> Y + Copy`)
///     * `(a,b)`: Interval of integration
///     * `method`: Integration method
///         * `G7K15(tol)`
///
/// # Reference
/// * arXiv: [1003.4629](https://arxiv.org/abs/1003.4629)
#[allow(non_snake_case)]
pub fn gauss_kronrod_quadrature<F, T, S, Y>(f: F, (a, b): (T, S), method: Integral) -> Y
where
    F: Fn(f64) -> Y + Copy,
    T: Into<f64>,
    S: Into<f64>,
    Y: GKIntegrable,
{
    let (a, b) = (a.into(), b.into());
    if a == b {
        return Y::ZERO;
    }
    if a.is_infinite() || b.is_infinite() {
        return integrate_infinite(f, (a, b), |g| {
            gauss_kronrod_quadrature(g, (0f64, 1f64), method)
        });
    }
    if let Integral::QAGS(tol, limit) | Integral::QAGSR(tol, limit) = method {
        return qags(f, (a, b), tol, method.is_relative(), limit);
    }

    let (g, k) = method.get_gauss_kronrod_order();
    let rule = GaussKronrodRule::new(g as usize, k as usize);
    let tol = method.get_tol();
    let max_iter = method.get_max_iter();
    let mut I = Y::ZERO;
    let mut S: Vec<(f64, f64, f64, u32)> = vec![];
    S.push((a, b, tol, max_iter));

    while let Some((a, b, tol, max_iter)) = S.pop() {
        // The Gauss nodes are Kronrod nodes, so both sums share the evaluations
        let (G, K, _) = rule.sums::<false, _, _>(&f, (a, b));
        // The same midpoint as for the nodes, since a + b can overflow
        let (c, half) = center_and_half_width(a, b);
        let (G, K): (Y, Y) = (G * half, K * half);
        let tol_curr = if method.is_relative() {
            tol * G.gk_norm()
        } else {
            tol
        };
        let error = G.clone() - K;
        // The error and a relative tolerance are both 0 where f is 0
        // Splitting at a rounded endpoint produces an empty child and
        // another copy of this panel, so further subdivision cannot help.
        if error.is_within_tol(tol_curr)
            || error.gk_norm() == 0f64
            || c == a
            || c == b
            || max_iter == 0
        {
            if !G.is_finite() {
                return G;
            }
            I = I + G;
        } else {
            S.push((a, c, tol / 2f64, max_iter - 1));
            S.push((c, b, tol / 2f64, max_iter - 1));
        }
    }
    I
}

pub fn kronrod_quadrature<F, Y>(f: F, n: usize, (a, b): (f64, f64)) -> Y
where
    F: Fn(f64) -> Y,
    Y: GLKIntegrable,
{
    if a == b {
        return Y::ZERO;
    }
    let (center, half) = center_and_half_width(a, b);
    unit_kronrod_quadrature(|x| f(center + half * x), n) * half
}

/// Globally adaptive Gauss Kronrod Quadrature
///
/// Bisects the subinterval with the largest error estimate until the sum of the estimates is within
/// the tolerance. A subinterval isn't bisected further after `max_iter` bisections, or if its error
/// estimate is as small as the rounding errors, or if about a million others can be bisected as well.
/// The sum doesn't include such subintervals, so the
/// result can miss the tolerance without a warning.
pub fn gauss_kronrod_quadrature_optimized<F, T, S, Y>(f: F, (a, b): (T, S), method: Integral) -> Y
where
    F: Fn(f64) -> Y,
    T: Into<f64>,
    S: Into<f64>,
    Y: GKIntegrable, // Requires Clone, Add, Sub, Mul<f64>, ZERO, gk_norm, is_finite
{
    let (a, b) = (a.into(), b.into());
    if a == b {
        return Y::ZERO;
    }
    if a.is_infinite() || b.is_infinite() {
        return integrate_infinite(f, (a, b), |g| {
            gauss_kronrod_quadrature_optimized(g, (0f64, 1f64), method)
        });
    }
    if let Integral::QAGS(tol, limit) | Integral::QAGSR(tol, limit) = method {
        return qags(f, (a, b), tol, method.is_relative(), limit);
    }

    let (g, k) = method.get_gauss_kronrod_order();
    let rule = GaussKronrodRule::new(g as usize, k as usize);
    let tol = method.get_tol();
    let threshold = |integral: &Y| {
        if method.is_relative() {
            tol * integral.gk_norm()
        } else {
            tol
        }
    };

    // Sum over the subintervals that can't be improved
    let mut finished = Y::ZERO;
    // Subintervals that can be improved, the largest error first
    let mut heap: BinaryHeap<Panel<Y>> = BinaryHeap::new();
    // Subintervals with an estimate that isn't finite. They have to be bisected in any case.
    let mut not_finite: Vec<Panel<Y>> = Vec::new();

    // Running estimates over all subintervals, without the errors of the finished ones
    let mut integral = Y::ZERO;
    let mut error = 0f64;
    // `error` when it was last summed up from scratch
    let mut error_ref = 0f64;

    let mut next = [Some(rule.panel(&f, (a, b), method.get_max_iter())), None];
    loop {
        for panel in next.iter_mut().filter_map(Option::take) {
            let is_finite = panel.is_finite();
            if panel.is_finished() {
                if let Some(value) = panel.best_estimate() {
                    integral = integral + value.clone();
                    finished = finished + value;
                }
            } else if is_finite {
                integral = integral + panel.kronrod.clone();
                if heap.len() < MAX_PANELS {
                    error += panel.error;
                    heap.push(panel);
                } else {
                    finished = finished + panel.kronrod;
                }
            } else {
                not_finite.push(panel);
            }
        }

        let worst = if let Some(panel) = not_finite.pop() {
            panel
        } else {
            // The running sums lose digits if a much larger term was removed from them
            if !(error > threshold(&integral) && error >= 1e-8 * error_ref) {
                integral = heap
                    .iter()
                    .fold(finished.clone(), |s, p| s + p.kronrod.clone());
                error = heap.iter().map(|p| p.error).sum();
                error_ref = error;
                if error <= threshold(&integral) {
                    return integral;
                }
            }
            if heap.len() >= MAX_PANELS {
                return integral;
            }
            match heap.pop() {
                Some(panel) => {
                    integral = integral - panel.kronrod.clone();
                    error -= panel.error;
                    panel
                }
                None => return integral,
            }
        };

        let c = worst.midpoint();
        let mut left = rule.panel(&f, (worst.a, c), worst.iter_left - 1);
        let mut right = rule.panel(&f, (c, worst.b), worst.iter_left - 1);
        if worst.is_finite() && left.is_finite() && right.is_finite() {
            // Gauss and Kronrod sums can agree by chance, for example around a kink. So the error of
            // the worse half is at least the change by the bisection.
            let change = worst.kronrod - left.kronrod.clone() - right.kronrod.clone();
            let panel = if left.error > right.error {
                &mut left
            } else {
                &mut right
            };
            if panel.error > panel.round_off {
                panel.error = panel.error.max(change.gk_norm());
            }
        }
        next = [Some(left), Some(right)];
    }
}

fn center_and_half_width(a: f64, b: f64) -> (f64, f64) {
    let (sum, width) = (a + b, b - a);
    // Halve first only if necessary, since that can round tiny values
    let center = if sum.is_finite() {
        sum * 0.5
    } else {
        a * 0.5 + b * 0.5
    };
    let half_width = if width.is_finite() {
        width * 0.5
    } else {
        b * 0.5 - a * 0.5
    };
    (center, half_width)
}

/// Limits the memory for functions that can't be integrated to the tolerance, like noise
const MAX_PANELS: usize = 1 << 20;

/// Subinterval of the adaptive Gauss-Kronrod quadrature
struct Panel<Y> {
    a: f64,
    b: f64,
    gauss: Y,
    kronrod: Y,
    /// Error estimate, at least the norm of `gauss - kronrod`
    error: f64,
    /// Estimate of the rounding errors in `kronrod`
    round_off: f64,
    iter_left: u32,
}

impl<Y: GKIntegrable> Panel<Y> {
    fn midpoint(&self) -> f64 {
        center_and_half_width(self.a, self.b).0
    }

    fn is_finite(&self) -> bool {
        self.gauss.is_finite()
            && self.kronrod.is_finite()
            && self.error.is_finite()
            && self.round_off.is_finite()
    }

    /// Whether a bisection is impossible or useless
    fn is_finished(&self) -> bool {
        let c = self.midpoint();
        let can_bisect = self.a.min(self.b) < c && c < self.a.max(self.b);
        self.iter_left == 0 || !can_bisect || (self.is_finite() && self.error <= self.round_off)
    }

    /// The Kronrod sum, or the Gauss sum if only that is finite
    fn best_estimate(self) -> Option<Y> {
        if self.kronrod.is_finite() {
            Some(self.kronrod)
        } else if self.gauss.is_finite() {
            Some(self.gauss)
        } else {
            None
        }
    }
}

impl<Y> PartialEq for Panel<Y> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl<Y> Eq for Panel<Y> {}

impl<Y> PartialOrd for Panel<Y> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<Y> Ord for Panel<Y> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.error.total_cmp(&other.error)
    }
}

/// Nodes and weights of a Gauss-Kronrod pair
struct GaussKronrodRule {
    nodes: &'static [f64],
    kronrod_weights: &'static [f64],
    gauss_weights: &'static [f64],
}

impl GaussKronrodRule {
    fn new(g: usize, k: usize) -> Self {
        let (kronrod_weights, nodes) = kronrod_table(k);
        let (gauss_weights, _) = gauss_legendre_table(g);
        Self {
            nodes,
            kronrod_weights,
            gauss_weights,
        }
    }

    fn panel<F, Y>(&self, f: &F, (a, b): (f64, f64), iter_left: u32) -> Panel<Y>
    where
        F: Fn(f64) -> Y,
        Y: GKIntegrable,
    {
        let (_, half) = center_and_half_width(a, b);
        let (gauss, kronrod, norm) = self.sums::<true, _, _>(f, (a, b));
        let (mut gauss, mut kronrod) = (gauss * half, kronrod * half);
        let mut norm = norm * half.abs();
        let is_finite = gauss.is_finite() && kronrod.is_finite() && norm.is_finite();
        // A NaN stays a NaN
        if !is_finite && !norm.is_nan() {
            // The weights add up to 2, so the sums can overflow even if the integral doesn't
            let sums = self.sums::<true, _, _>(&|x| f(x) * 0.0625, (a, b));
            gauss = sums.0 * half * 16f64;
            kronrod = sums.1 * half * 16f64;
            norm = sums.2 * half.abs() * 16f64;
        }
        let round_off = 50f64 * f64::EPSILON * norm;
        let mut error = (gauss.clone() - kronrod.clone()).gk_norm();
        if error > round_off {
            // Raise estimates that aren't tiny compared to the integral of |f|, similar to QUADPACK.
            // The sums converge slowly there, and can be close to each other by chance.
            let ratio = (200f64 * error / norm).min(1f64);
            error = error.max(norm * ratio * ratio.sqrt());
        }

        Panel {
            a,
            b,
            gauss,
            kronrod,
            error,
            round_off,
            iter_left,
        }
    }

    /// Gauss sum, Kronrod sum, and Kronrod sum of the norms, for an interval of length 2
    #[inline]
    fn sums<const NEED_NORM: bool, F, Y>(&self, f: &F, (a, b): (f64, f64)) -> (Y, Y, f64)
    where
        F: Fn(f64) -> Y,
        Y: GKIntegrable,
    {
        let (center, half) = center_and_half_width(a, b);
        let mut gauss = Y::ZERO;
        let mut kronrod = Y::ZERO;
        let mut norm = 0f64;
        for (i, (node, weight)) in self.nodes.iter().zip(self.kronrod_weights).enumerate() {
            let y = f(center + half * node);
            if NEED_NORM {
                norm += y.gk_norm() * weight;
            }
            // The Gauss nodes are every second Kronrod node
            if i % 2 == 1 {
                gauss = gauss + y.clone() * self.gauss_weights[i / 2];
            }
            kronrod = kronrod + y * *weight;
        }
        (gauss, kronrod, norm)
    }
}

// =============================================================================
// Gauss Legendre Backends
// =============================================================================
fn unit_gauss_legendre_quadrature<F, Y>(f: F, n: usize) -> Y
where
    F: Fn(f64) -> Y,
    Y: GLKIntegrable,
{
    let (a, x) = gauss_legendre_table(n);
    x.iter().zip(a).fold(Y::ZERO, |s, (&x, &a)| s + f(x) * a)
}

pub(crate) fn gauss_legendre_table(n: usize) -> (&'static [f64], &'static [f64]) {
    let root: &'static [f64] = match n {
        2 => &LEGENDRE_ROOT_2[..],
        3 => &LEGENDRE_ROOT_3[..],
        4 => &LEGENDRE_ROOT_4[..],
        5 => &LEGENDRE_ROOT_5[..],
        6 => &LEGENDRE_ROOT_6[..],
        7 => &LEGENDRE_ROOT_7[..],
        8 => &LEGENDRE_ROOT_8[..],
        9 => &LEGENDRE_ROOT_9[..],
        10 => &LEGENDRE_ROOT_10[..],
        11 => &LEGENDRE_ROOT_11[..],
        12 => &LEGENDRE_ROOT_12[..],
        13 => &LEGENDRE_ROOT_13[..],
        14 => &LEGENDRE_ROOT_14[..],
        15 => &LEGENDRE_ROOT_15[..],
        16 => &LEGENDRE_ROOT_16[..],
        17 => &LEGENDRE_ROOT_17[..],
        18 => &LEGENDRE_ROOT_18[..],
        19 => &LEGENDRE_ROOT_19[..],
        20 => &LEGENDRE_ROOT_20[..],
        21 => &LEGENDRE_ROOT_21[..],
        22 => &LEGENDRE_ROOT_22[..],
        23 => &LEGENDRE_ROOT_23[..],
        24 => &LEGENDRE_ROOT_24[..],
        25 => &LEGENDRE_ROOT_25[..],
        26 => &LEGENDRE_ROOT_26[..],
        27 => &LEGENDRE_ROOT_27[..],
        28 => &LEGENDRE_ROOT_28[..],
        29 => &LEGENDRE_ROOT_29[..],
        30 => &LEGENDRE_ROOT_30[..],
        _ => panic!("Legendre quadrature is limited to 2 <= n <= 30"),
    };

    let weight: &'static [f64] = match n {
        2 => &LEGENDRE_WEIGHT_2[..],
        3 => &LEGENDRE_WEIGHT_3[..],
        4 => &LEGENDRE_WEIGHT_4[..],
        5 => &LEGENDRE_WEIGHT_5[..],
        6 => &LEGENDRE_WEIGHT_6[..],
        7 => &LEGENDRE_WEIGHT_7[..],
        8 => &LEGENDRE_WEIGHT_8[..],
        9 => &LEGENDRE_WEIGHT_9[..],
        10 => &LEGENDRE_WEIGHT_10[..],
        11 => &LEGENDRE_WEIGHT_11[..],
        12 => &LEGENDRE_WEIGHT_12[..],
        13 => &LEGENDRE_WEIGHT_13[..],
        14 => &LEGENDRE_WEIGHT_14[..],
        15 => &LEGENDRE_WEIGHT_15[..],
        16 => &LEGENDRE_WEIGHT_16[..],
        17 => &LEGENDRE_WEIGHT_17[..],
        18 => &LEGENDRE_WEIGHT_18[..],
        19 => &LEGENDRE_WEIGHT_19[..],
        20 => &LEGENDRE_WEIGHT_20[..],
        21 => &LEGENDRE_WEIGHT_21[..],
        22 => &LEGENDRE_WEIGHT_22[..],
        23 => &LEGENDRE_WEIGHT_23[..],
        24 => &LEGENDRE_WEIGHT_24[..],
        25 => &LEGENDRE_WEIGHT_25[..],
        26 => &LEGENDRE_WEIGHT_26[..],
        27 => &LEGENDRE_WEIGHT_27[..],
        28 => &LEGENDRE_WEIGHT_28[..],
        29 => &LEGENDRE_WEIGHT_29[..],
        30 => &LEGENDRE_WEIGHT_30[..],
        _ => panic!("Legendre quadrature is limited to 2 <= n <= 30"),
    };

    (weight, root)
}

// =============================================================================
// Gauss Kronrod Backends
// =============================================================================

fn unit_kronrod_quadrature<F, Y>(f: F, n: usize) -> Y
where
    F: Fn(f64) -> Y,
    Y: GLKIntegrable,
{
    let (a, x) = kronrod_table(n);
    x.iter().zip(a).fold(Y::ZERO, |s, (&x, &a)| s + f(x) * a)
}

pub(crate) fn kronrod_table(n: usize) -> (&'static [f64], &'static [f64]) {
    let node: &'static [f64] = match n {
        15 => &KRONROD_NODES_15[..],
        21 => &KRONROD_NODES_21[..],
        31 => &KRONROD_NODES_31[..],
        41 => &KRONROD_NODES_41[..],
        51 => &KRONROD_NODES_51[..],
        61 => &KRONROD_NODES_61[..],
        _ => panic!("Not yet implemented"),
    };
    let weight: &'static [f64] = match n {
        15 => &KRONROD_WEIGHTS_15[..],
        21 => &KRONROD_WEIGHTS_21[..],
        31 => &KRONROD_WEIGHTS_31[..],
        41 => &KRONROD_WEIGHTS_41[..],
        51 => &KRONROD_WEIGHTS_51[..],
        61 => &KRONROD_WEIGHTS_61[..],
        _ => panic!("Not yet implemented"),
    };

    (weight, node)
}

// =============================================================================
// Table for Gauss-Legendre Quadrature (ref. A. N. Lowan et al. (1942))
// =============================================================================
const LEGENDRE_ROOT_2: [f64; 2] = [-0.5773502691896257, 0.5773502691896257];
const LEGENDRE_ROOT_3: [f64; 3] = [-0.7745966692414834, 0.0, 0.7745966692414834];
const LEGENDRE_ROOT_4: [f64; 4] = [
    -0.8611363115940526,
    -0.33998104358485626,
    0.33998104358485626,
    0.8611363115940526,
];
const LEGENDRE_ROOT_5: [f64; 5] = [
    -0.906179845938664,
    -0.5384693101056831,
    0.0,
    0.5384693101056831,
    0.906179845938664,
];
const LEGENDRE_ROOT_6: [f64; 6] = [
    -0.932469514203152,
    -0.6612093864662645,
    -0.2386191860831969,
    0.2386191860831969,
    0.6612093864662645,
    0.932469514203152,
];
const LEGENDRE_ROOT_7: [f64; 7] = [
    -0.9491079123427585,
    -0.7415311855993945,
    -0.4058451513773972,
    0.0,
    0.4058451513773972,
    0.7415311855993945,
    0.9491079123427585,
];

const LEGENDRE_ROOT_8: [f64; 8] = [
    -0.9602898564975363,
    -0.7966664774136267,
    -0.525532409916329,
    -0.1834346424956498,
    0.1834346424956498,
    0.525532409916329,
    0.7966664774136267,
    0.9602898564975363,
];
const LEGENDRE_ROOT_9: [f64; 9] = [
    -0.9681602395076261,
    -0.8360311073266358,
    -0.6133714327005904,
    -0.3242534234038089,
    0.0,
    0.3242534234038089,
    0.6133714327005904,
    0.8360311073266358,
    0.9681602395076261,
];
const LEGENDRE_ROOT_10: [f64; 10] = [
    -0.9739065285171717,
    -0.8650633666889845,
    -0.6794095682990244,
    -0.4333953941292472,
    -0.14887433898163122,
    0.14887433898163122,
    0.4333953941292472,
    0.6794095682990244,
    0.8650633666889845,
    0.9739065285171717,
];
const LEGENDRE_ROOT_11: [f64; 11] = [
    -0.978228658146057,
    -0.8870625997680953,
    -0.7301520055740494,
    -0.5190961292068118,
    -0.26954315595234496,
    0.0,
    0.26954315595234496,
    0.5190961292068118,
    0.7301520055740494,
    0.8870625997680953,
    0.978228658146057,
];
const LEGENDRE_ROOT_12: [f64; 12] = [
    -0.9815606342467192,
    -0.9041172563704749,
    -0.7699026741943047,
    -0.5873179542866175,
    -0.3678314989981802,
    -0.1252334085114689,
    0.1252334085114689,
    0.3678314989981802,
    0.5873179542866175,
    0.7699026741943047,
    0.9041172563704749,
    0.9815606342467192,
];
const LEGENDRE_ROOT_13: [f64; 13] = [
    -0.9841830547185881,
    -0.9175983992229779,
    -0.8015780907333099,
    -0.6423493394403402,
    -0.44849275103644687,
    -0.2304583159551348,
    0.0,
    0.2304583159551348,
    0.44849275103644687,
    0.6423493394403402,
    0.8015780907333099,
    0.9175983992229779,
    0.9841830547185881,
];
const LEGENDRE_ROOT_14: [f64; 14] = [
    -0.9862838086968123,
    -0.9284348836635735,
    -0.827201315069765,
    -0.6872929048116855,
    -0.5152486363581541,
    -0.31911236892788974,
    -0.10805494870734367,
    0.10805494870734367,
    0.31911236892788974,
    0.5152486363581541,
    0.6872929048116855,
    0.827201315069765,
    0.9284348836635735,
    0.9862838086968123,
];
const LEGENDRE_ROOT_15: [f64; 15] = [
    -0.9879925180204854,
    -0.937273392400706,
    -0.8482065834104272,
    -0.7244177313601701,
    -0.5709721726085388,
    -0.3941513470775634,
    -0.20119409399743451,
    0.0,
    0.20119409399743451,
    0.3941513470775634,
    0.5709721726085388,
    0.7244177313601701,
    0.8482065834104272,
    0.937273392400706,
    0.9879925180204854,
];
const LEGENDRE_ROOT_16: [f64; 16] = [
    -0.9894009349916499,
    -0.9445750230732326,
    -0.8656312023878318,
    -0.755404408355003,
    -0.6178762444026438,
    -0.45801677765722737,
    -0.2816035507792589,
    -0.09501250983763744,
    0.09501250983763744,
    0.2816035507792589,
    0.45801677765722737,
    0.6178762444026438,
    0.755404408355003,
    0.8656312023878318,
    0.9445750230732326,
    0.9894009349916499,
];
const LEGENDRE_ROOT_17: [f64; 17] = [
    -0.9905754753144174,
    -0.9506755217687678,
    -0.8802391537269859,
    -0.7815140038968014,
    -0.6576711592166907,
    -0.5126905370864769,
    -0.3512317634538763,
    -0.17848418149584785,
    0.0,
    0.17848418149584785,
    0.3512317634538763,
    0.5126905370864769,
    0.6576711592166907,
    0.7815140038968014,
    0.8802391537269859,
    0.9506755217687678,
    0.9905754753144174,
];
const LEGENDRE_ROOT_18: [f64; 18] = [
    -0.9915651684209309,
    -0.9558239495713977,
    -0.8926024664975557,
    -0.8037049589725231,
    -0.6916870430603532,
    -0.5597708310739475,
    -0.41175116146284263,
    -0.2518862256915055,
    -0.0847750130417353,
    0.0847750130417353,
    0.2518862256915055,
    0.41175116146284263,
    0.5597708310739475,
    0.6916870430603532,
    0.8037049589725231,
    0.8926024664975557,
    0.9558239495713977,
    0.9915651684209309,
];
const LEGENDRE_ROOT_19: [f64; 19] = [
    -0.9924068438435844,
    -0.96020815213483,
    -0.9031559036148179,
    -0.8227146565371428,
    -0.7209661773352294,
    -0.600545304661681,
    -0.46457074137596094,
    -0.31656409996362983,
    -0.16035864564022537,
    0.0,
    0.16035864564022537,
    0.31656409996362983,
    0.46457074137596094,
    0.600545304661681,
    0.7209661773352294,
    0.8227146565371428,
    0.9031559036148179,
    0.96020815213483,
    0.9924068438435844,
];
const LEGENDRE_ROOT_20: [f64; 20] = [
    -0.9931285991850949,
    -0.9639719272779138,
    -0.912234428251326,
    -0.8391169718222188,
    -0.7463319064601508,
    -0.636053680726515,
    -0.5108670019508271,
    -0.37370608871541955,
    -0.22778585114164507,
    -0.07652652113349734,
    0.07652652113349734,
    0.22778585114164507,
    0.37370608871541955,
    0.5108670019508271,
    0.636053680726515,
    0.7463319064601508,
    0.8391169718222188,
    0.912234428251326,
    0.9639719272779138,
    0.9931285991850949,
];
const LEGENDRE_ROOT_21: [f64; 21] = [
    -0.9937521706203895,
    -0.9672268385663063,
    -0.9200993341504008,
    -0.8533633645833173,
    -0.7684399634756779,
    -0.6671388041974123,
    -0.5516188358872198,
    -0.4243421202074388,
    -0.2880213168024011,
    -0.1455618541608951,
    0.0,
    0.1455618541608951,
    0.2880213168024011,
    0.4243421202074388,
    0.5516188358872198,
    0.6671388041974123,
    0.7684399634756779,
    0.8533633645833173,
    0.9200993341504008,
    0.9672268385663063,
    0.9937521706203895,
];
const LEGENDRE_ROOT_22: [f64; 22] = [
    -0.9942945854823992,
    -0.9700604978354287,
    -0.926956772187174,
    -0.8658125777203002,
    -0.7878168059792081,
    -0.6944872631866827,
    -0.5876404035069116,
    -0.469355837986757,
    -0.34193582089208424,
    -0.20786042668822127,
    -0.06973927331972223,
    0.06973927331972223,
    0.20786042668822127,
    0.34193582089208424,
    0.469355837986757,
    0.5876404035069116,
    0.6944872631866827,
    0.7878168059792081,
    0.8658125777203002,
    0.926956772187174,
    0.9700604978354287,
    0.9942945854823992,
];
const LEGENDRE_ROOT_23: [f64; 23] = [
    -0.9947693349975522,
    -0.9725424712181152,
    -0.9329710868260161,
    -0.8767523582704416,
    -0.8048884016188399,
    -0.7186613631319502,
    -0.6196098757636461,
    -0.5095014778460075,
    -0.3903010380302908,
    -0.26413568097034495,
    -0.1332568242984661,
    0.0,
    0.1332568242984661,
    0.26413568097034495,
    0.3903010380302908,
    0.5095014778460075,
    0.6196098757636461,
    0.7186613631319502,
    0.8048884016188399,
    0.8767523582704416,
    0.9329710868260161,
    0.9725424712181152,
    0.9947693349975522,
];
const LEGENDRE_ROOT_24: [f64; 24] = [
    -0.9951872199970213,
    -0.9747285559713095,
    -0.9382745520027328,
    -0.8864155270044011,
    -0.820001985973903,
    -0.7401241915785544,
    -0.6480936519369755,
    -0.5454214713888396,
    -0.4337935076260451,
    -0.3150426796961634,
    -0.1911188674736163,
    -0.06405689286260563,
    0.06405689286260563,
    0.1911188674736163,
    0.3150426796961634,
    0.4337935076260451,
    0.5454214713888396,
    0.6480936519369755,
    0.7401241915785544,
    0.820001985973903,
    0.8864155270044011,
    0.9382745520027328,
    0.9747285559713095,
    0.9951872199970213,
];
const LEGENDRE_ROOT_25: [f64; 25] = [
    -0.9955569697904981,
    -0.9766639214595175,
    -0.9429745712289743,
    -0.8949919978782753,
    -0.833442628760834,
    -0.7592592630373576,
    -0.6735663684734684,
    -0.577662930241223,
    -0.473002731445715,
    -0.36117230580938786,
    -0.24386688372098844,
    -0.1228646926107104,
    0.0,
    0.1228646926107104,
    0.24386688372098844,
    0.36117230580938786,
    0.473002731445715,
    0.577662930241223,
    0.6735663684734684,
    0.7592592630373576,
    0.833442628760834,
    0.8949919978782753,
    0.9429745712289743,
    0.9766639214595175,
    0.9955569697904981,
];
const LEGENDRE_ROOT_26: [f64; 26] = [
    -0.9958857011456169,
    -0.978385445956471,
    -0.9471590666617142,
    -0.9026378619843071,
    -0.845445942788498,
    -0.7763859488206789,
    -0.6964272604199573,
    -0.6066922930176181,
    -0.5084407148245057,
    -0.4030517551234863,
    -0.2920048394859569,
    -0.17685882035689018,
    -0.05923009342931321,
    0.05923009342931321,
    0.17685882035689018,
    0.2920048394859569,
    0.4030517551234863,
    0.5084407148245057,
    0.6066922930176181,
    0.6964272604199573,
    0.7763859488206789,
    0.845445942788498,
    0.9026378619843071,
    0.9471590666617142,
    0.978385445956471,
    0.9958857011456169,
];
const LEGENDRE_ROOT_27: [f64; 27] = [
    -0.9961792628889886,
    -0.9799234759615012,
    -0.9509005578147051,
    -0.9094823206774911,
    -0.8562079080182945,
    -0.7917716390705082,
    -0.7170134737394237,
    -0.6329079719464952,
    -0.5405515645794569,
    -0.44114825175002687,
    -0.3359939036385089,
    -0.22645936543953685,
    -0.11397258560952997,
    0.0,
    0.11397258560952997,
    0.22645936543953685,
    0.3359939036385089,
    0.44114825175002687,
    0.5405515645794569,
    0.6329079719464952,
    0.7170134737394237,
    0.7917716390705082,
    0.8562079080182945,
    0.9094823206774911,
    0.9509005578147051,
    0.9799234759615012,
    0.9961792628889886,
];
const LEGENDRE_ROOT_28: [f64; 28] = [
    -0.9964424975739544,
    -0.9813031653708727,
    -0.9542592806289382,
    -0.9156330263921321,
    -0.8658925225743951,
    -0.8056413709171791,
    -0.7356108780136318,
    -0.656651094038865,
    -0.5697204718114017,
    -0.4758742249551183,
    -0.3762515160890787,
    -0.2720616276351781,
    -0.16456928213338076,
    -0.05507928988403427,
    0.05507928988403427,
    0.16456928213338076,
    0.2720616276351781,
    0.3762515160890787,
    0.4758742249551183,
    0.5697204718114017,
    0.656651094038865,
    0.7356108780136318,
    0.8056413709171791,
    0.8658925225743951,
    0.9156330263921321,
    0.9542592806289382,
    0.9813031653708727,
    0.9964424975739544,
];
const LEGENDRE_ROOT_29: [f64; 29] = [
    -0.9966794422605966,
    -0.9825455052614132,
    -0.9572855957780877,
    -0.9211802329530587,
    -0.8746378049201028,
    -0.8181854876152524,
    -0.7524628517344771,
    -0.6782145376026865,
    -0.5962817971382278,
    -0.5075929551242276,
    -0.41315288817400864,
    -0.31403163786763993,
    -0.21135228616600107,
    -0.10627823013267923,
    0.0,
    0.10627823013267923,
    0.21135228616600107,
    0.31403163786763993,
    0.41315288817400864,
    0.5075929551242276,
    0.5962817971382278,
    0.6782145376026865,
    0.7524628517344771,
    0.8181854876152524,
    0.8746378049201028,
    0.9211802329530587,
    0.9572855957780877,
    0.9825455052614132,
    0.9966794422605966,
];
const LEGENDRE_ROOT_30: [f64; 30] = [
    -0.9968934840746495,
    -0.9836681232797472,
    -0.9600218649683075,
    -0.9262000474292743,
    -0.8825605357920527,
    -0.8295657623827684,
    -0.7677774321048262,
    -0.6978504947933158,
    -0.6205261829892429,
    -0.5366241481420199,
    -0.44703376953808915,
    -0.3527047255308781,
    -0.25463692616788985,
    -0.15386991360858354,
    -0.0514718425553177,
    0.0514718425553177,
    0.15386991360858354,
    0.25463692616788985,
    0.3527047255308781,
    0.44703376953808915,
    0.5366241481420199,
    0.6205261829892429,
    0.6978504947933158,
    0.7677774321048262,
    0.8295657623827684,
    0.8825605357920527,
    0.9262000474292743,
    0.9600218649683075,
    0.9836681232797472,
    0.9968934840746495,
];

const LEGENDRE_WEIGHT_2: [f64; 2] = [1.0, 1.0];
const LEGENDRE_WEIGHT_3: [f64; 3] = [0.5555555555555556, 0.8888888888888888, 0.5555555555555556];
const LEGENDRE_WEIGHT_4: [f64; 4] = [
    0.34785484513745385,
    0.6521451548625461,
    0.6521451548625461,
    0.34785484513745385,
];
const LEGENDRE_WEIGHT_5: [f64; 5] = [
    0.23692688505618908,
    0.47862867049936647,
    0.5688888888888889,
    0.47862867049936647,
    0.23692688505618908,
];
const LEGENDRE_WEIGHT_6: [f64; 6] = [
    0.17132449237917036,
    0.3607615730481386,
    0.46791393457269104,
    0.46791393457269104,
    0.3607615730481386,
    0.17132449237917036,
];
const LEGENDRE_WEIGHT_7: [f64; 7] = [
    0.1294849661688697,
    0.27970539148927664,
    0.3818300505051189,
    0.4179591836734694,
    0.3818300505051189,
    0.27970539148927664,
    0.1294849661688697,
];
const LEGENDRE_WEIGHT_8: [f64; 8] = [
    0.10122853629037626,
    0.22238103445337448,
    0.31370664587788727,
    0.362683783378362,
    0.362683783378362,
    0.31370664587788727,
    0.22238103445337448,
    0.10122853629037626,
];
const LEGENDRE_WEIGHT_9: [f64; 9] = [
    0.08127438836157441,
    0.1806481606948574,
    0.26061069640293544,
    0.31234707704000286,
    0.3302393550012598,
    0.31234707704000286,
    0.26061069640293544,
    0.1806481606948574,
    0.08127438836157441,
];
const LEGENDRE_WEIGHT_10: [f64; 10] = [
    0.06667134430868814,
    0.1494513491505806,
    0.21908636251598204,
    0.26926671930999635,
    0.29552422471475287,
    0.29552422471475287,
    0.26926671930999635,
    0.21908636251598204,
    0.1494513491505806,
    0.06667134430868814,
];
const LEGENDRE_WEIGHT_11: [f64; 11] = [
    0.05566856711617366,
    0.1255803694649046,
    0.18629021092773426,
    0.23319376459199048,
    0.26280454451024665,
    0.2729250867779006,
    0.26280454451024665,
    0.23319376459199048,
    0.18629021092773426,
    0.1255803694649046,
    0.05566856711617366,
];
const LEGENDRE_WEIGHT_12: [f64; 12] = [
    0.04717533638651183,
    0.10693932599531843,
    0.16007832854334622,
    0.20316742672306592,
    0.2334925365383548,
    0.24914704581340277,
    0.24914704581340277,
    0.2334925365383548,
    0.20316742672306592,
    0.16007832854334622,
    0.10693932599531843,
    0.04717533638651183,
];
const LEGENDRE_WEIGHT_13: [f64; 13] = [
    0.04048400476531588,
    0.09212149983772845,
    0.13887351021978725,
    0.17814598076194574,
    0.2078160475368885,
    0.22628318026289723,
    0.2325515532308739,
    0.22628318026289723,
    0.2078160475368885,
    0.17814598076194574,
    0.13887351021978725,
    0.09212149983772845,
    0.04048400476531588,
];
const LEGENDRE_WEIGHT_14: [f64; 14] = [
    0.03511946033175186,
    0.08015808715976021,
    0.12151857068790319,
    0.15720316715819355,
    0.18553839747793782,
    0.2051984637212956,
    0.2152638534631578,
    0.2152638534631578,
    0.2051984637212956,
    0.18553839747793782,
    0.15720316715819355,
    0.12151857068790319,
    0.08015808715976021,
    0.03511946033175186,
];
const LEGENDRE_WEIGHT_15: [f64; 15] = [
    0.03075324199611727,
    0.07036604748810812,
    0.10715922046717194,
    0.13957067792615432,
    0.16626920581699392,
    0.1861610000155622,
    0.19843148532711158,
    0.2025782419255613,
    0.19843148532711158,
    0.1861610000155622,
    0.16626920581699392,
    0.13957067792615432,
    0.10715922046717194,
    0.07036604748810812,
    0.03075324199611727,
];
const LEGENDRE_WEIGHT_16: [f64; 16] = [
    0.027152459411754096,
    0.062253523938647894,
    0.09515851168249279,
    0.12462897125553388,
    0.14959598881657674,
    0.16915651939500254,
    0.18260341504492358,
    0.1894506104550685,
    0.1894506104550685,
    0.18260341504492358,
    0.16915651939500254,
    0.14959598881657674,
    0.12462897125553388,
    0.09515851168249279,
    0.062253523938647894,
    0.027152459411754096,
];
const LEGENDRE_WEIGHT_17: [f64; 17] = [
    0.02414830286854793,
    0.0554595293739872,
    0.08503614831717918,
    0.11188384719340397,
    0.13513636846852548,
    0.15404576107681028,
    0.16800410215645004,
    0.17656270536699264,
    0.17944647035620653,
    0.17656270536699264,
    0.16800410215645004,
    0.15404576107681028,
    0.13513636846852548,
    0.11188384719340397,
    0.08503614831717918,
    0.0554595293739872,
    0.02414830286854793,
];
const LEGENDRE_WEIGHT_18: [f64; 18] = [
    0.02161601352648331,
    0.0497145488949698,
    0.07642573025488907,
    0.10094204410628717,
    0.12255520671147846,
    0.14064291467065065,
    0.15468467512626524,
    0.16427648374583273,
    0.1691423829631436,
    0.1691423829631436,
    0.16427648374583273,
    0.15468467512626524,
    0.14064291467065065,
    0.12255520671147846,
    0.10094204410628717,
    0.07642573025488907,
    0.0497145488949698,
    0.02161601352648331,
];
const LEGENDRE_WEIGHT_19: [f64; 19] = [
    0.019461788229726478,
    0.0448142267656996,
    0.06904454273764123,
    0.09149002162245,
    0.11156664554733399,
    0.12875396253933621,
    0.1426067021736066,
    0.15276604206585967,
    0.15896884339395434,
    0.1610544498487837,
    0.15896884339395434,
    0.15276604206585967,
    0.1426067021736066,
    0.12875396253933621,
    0.11156664554733399,
    0.09149002162245,
    0.06904454273764123,
    0.0448142267656996,
    0.019461788229726478,
];
const LEGENDRE_WEIGHT_20: [f64; 20] = [
    0.017614007139152118,
    0.04060142980038694,
    0.06267204833410907,
    0.08327674157670475,
    0.10193011981724044,
    0.11819453196151841,
    0.13168863844917664,
    0.14209610931838204,
    0.14917298647260374,
    0.15275338713072584,
    0.15275338713072584,
    0.14917298647260374,
    0.14209610931838204,
    0.13168863844917664,
    0.11819453196151841,
    0.10193011981724044,
    0.08327674157670475,
    0.06267204833410907,
    0.04060142980038694,
    0.017614007139152118,
];
const LEGENDRE_WEIGHT_21: [f64; 21] = [
    0.016017228257774335,
    0.036953789770852494,
    0.05713442542685721,
    0.0761001136283793,
    0.09344442345603386,
    0.10879729916714838,
    0.12183141605372853,
    0.13226893863333747,
    0.13988739479107315,
    0.14452440398997005,
    0.14608113364969041,
    0.14452440398997005,
    0.13988739479107315,
    0.13226893863333747,
    0.12183141605372853,
    0.10879729916714838,
    0.09344442345603386,
    0.0761001136283793,
    0.05713442542685721,
    0.036953789770852494,
    0.016017228257774335,
];
const LEGENDRE_WEIGHT_22: [f64; 22] = [
    0.014627995298272202,
    0.03377490158481416,
    0.052293335152683286,
    0.06979646842452049,
    0.08594160621706773,
    0.10041414444288096,
    0.11293229608053922,
    0.12325237681051242,
    0.13117350478706238,
    0.13654149834601517,
    0.13925187285563198,
    0.13925187285563198,
    0.13654149834601517,
    0.13117350478706238,
    0.12325237681051242,
    0.11293229608053922,
    0.10041414444288096,
    0.08594160621706773,
    0.06979646842452049,
    0.052293335152683286,
    0.03377490158481416,
    0.014627995298272202,
];
const LEGENDRE_WEIGHT_23: [f64; 23] = [
    0.013411859487141771,
    0.030988005856979445,
    0.04803767173108467,
    0.06423242140852585,
    0.07928141177671895,
    0.09291576606003515,
    0.10489209146454141,
    0.11499664022241136,
    0.12304908430672953,
    0.12890572218808216,
    0.1324620394046966,
    0.13365457218610619,
    0.1324620394046966,
    0.12890572218808216,
    0.12304908430672953,
    0.11499664022241136,
    0.10489209146454141,
    0.09291576606003515,
    0.07928141177671895,
    0.06423242140852585,
    0.04803767173108467,
    0.030988005856979445,
    0.013411859487141771,
];
const LEGENDRE_WEIGHT_24: [f64; 24] = [
    0.0123412297999872,
    0.028531388628933663,
    0.04427743881741981,
    0.05929858491543678,
    0.07334648141108031,
    0.08619016153195327,
    0.09761865210411388,
    0.10744427011596563,
    0.1155056680537256,
    0.12167047292780339,
    0.1258374563468283,
    0.12793819534675216,
    0.12793819534675216,
    0.1258374563468283,
    0.12167047292780339,
    0.1155056680537256,
    0.10744427011596563,
    0.09761865210411388,
    0.08619016153195327,
    0.07334648141108031,
    0.05929858491543678,
    0.04427743881741981,
    0.028531388628933663,
    0.0123412297999872,
];
const LEGENDRE_WEIGHT_25: [f64; 25] = [
    0.011393798501026288,
    0.026354986615032137,
    0.040939156701306316,
    0.054904695975835194,
    0.06803833381235691,
    0.08014070033500102,
    0.09102826198296365,
    0.10053594906705064,
    0.10851962447426365,
    0.11485825914571164,
    0.11945576353578477,
    0.12224244299031004,
    0.12317605372671545,
    0.12224244299031004,
    0.11945576353578477,
    0.11485825914571164,
    0.10851962447426365,
    0.10053594906705064,
    0.09102826198296365,
    0.08014070033500102,
    0.06803833381235691,
    0.054904695975835194,
    0.040939156701306316,
    0.026354986615032137,
    0.011393798501026288,
];
const LEGENDRE_WEIGHT_26: [f64; 26] = [
    0.01055137261734301,
    0.02441785109263191,
    0.03796238329436276,
    0.05097582529714781,
    0.06327404632957484,
    0.07468414976565975,
    0.08504589431348523,
    0.09421380035591415,
    0.10205916109442542,
    0.10847184052857659,
    0.11336181654631967,
    0.11666044348529658,
    0.11832141527926228,
    0.11832141527926228,
    0.11666044348529658,
    0.11336181654631967,
    0.10847184052857659,
    0.10205916109442542,
    0.09421380035591415,
    0.08504589431348523,
    0.07468414976565975,
    0.06327404632957484,
    0.05097582529714781,
    0.03796238329436276,
    0.02441785109263191,
    0.01055137261734301,
];
const LEGENDRE_WEIGHT_27: [f64; 27] = [
    0.00979899605129436,
    0.02268623159618062,
    0.03529705375741971,
    0.04744941252061506,
    0.0589835368598336,
    0.0697488237662456,
    0.07960486777305777,
    0.08842315854375694,
    0.0960887273700285,
    0.1025016378177458,
    0.10757828578853319,
    0.11125248835684519,
    0.11347634610896515,
    0.114220867378957,
    0.11347634610896515,
    0.11125248835684519,
    0.10757828578853319,
    0.1025016378177458,
    0.0960887273700285,
    0.08842315854375694,
    0.07960486777305777,
    0.0697488237662456,
    0.0589835368598336,
    0.04744941252061506,
    0.03529705375741971,
    0.02268623159618062,
    0.00979899605129436,
];
const LEGENDRE_WEIGHT_28: [f64; 28] = [
    0.00912428259309452,
    0.02113211259277126,
    0.03290142778230438,
    0.04427293475900423,
    0.05510734567571675,
    0.0652729239669996,
    0.07464621423456878,
    0.08311341722890121,
    0.09057174439303284,
    0.09693065799792992,
    0.10211296757806076,
    0.10605576592284642,
    0.10871119225829413,
    0.1100470130164752,
    0.1100470130164752,
    0.10871119225829413,
    0.10605576592284642,
    0.10211296757806076,
    0.09693065799792992,
    0.09057174439303284,
    0.08311341722890121,
    0.07464621423456878,
    0.0652729239669996,
    0.05510734567571675,
    0.04427293475900423,
    0.03290142778230438,
    0.02113211259277126,
    0.00912428259309452,
];
const LEGENDRE_WEIGHT_29: [f64; 29] = [
    0.00851690387874641,
    0.019732085056122707,
    0.030740492202093624,
    0.041402062518682836,
    0.05159482690249792,
    0.061203090657079136,
    0.07011793325505128,
    0.07823832713576379,
    0.08547225736617253,
    0.09173775713925876,
    0.0969638340944086,
    0.10109127375991497,
    0.10407331007772938,
    0.10587615509732094,
    0.10647938171831424,
    0.10587615509732094,
    0.10407331007772938,
    0.10109127375991497,
    0.0969638340944086,
    0.09173775713925876,
    0.08547225736617253,
    0.07823832713576379,
    0.07011793325505128,
    0.061203090657079136,
    0.05159482690249792,
    0.041402062518682836,
    0.030740492202093624,
    0.019732085056122707,
    0.00851690387874641,
];
const LEGENDRE_WEIGHT_30: [f64; 30] = [
    0.007968192496166607,
    0.01846646831109096,
    0.02878470788332337,
    0.03879919256962705,
    0.04840267283059405,
    0.057493156217619065,
    0.0659742298821805,
    0.0737559747377052,
    0.08075589522942021,
    0.08689978720108298,
    0.09212252223778614,
    0.09636873717464425,
    0.09959342058679527,
    0.1017623897484055,
    0.10285265289355884,
    0.10285265289355884,
    0.1017623897484055,
    0.09959342058679527,
    0.09636873717464425,
    0.09212252223778614,
    0.08689978720108298,
    0.08075589522942021,
    0.0737559747377052,
    0.0659742298821805,
    0.057493156217619065,
    0.04840267283059405,
    0.03879919256962705,
    0.02878470788332337,
    0.01846646831109096,
    0.007968192496166607,
];

// =============================================================================
// Table for Kronrod Quadrature
// =============================================================================
const KRONROD_NODES_15: [f64; 15] = [
    -0.9914553711208126,
    -0.9491079123427585,
    -0.8648644233597691,
    -0.7415311855993945,
    -0.5860872354676911,
    -0.4058451513773972,
    -0.20778495500789848,
    0.0,
    0.20778495500789848,
    0.4058451513773972,
    0.5860872354676911,
    0.7415311855993945,
    0.8648644233597691,
    0.9491079123427585,
    0.9914553711208126,
];

const KRONROD_WEIGHTS_15: [f64; 15] = [
    0.022935322010529224,
    0.06309209262997854,
    0.10479001032225017,
    0.14065325971552592,
    0.1690047266392679,
    0.19035057806478542,
    0.20443294007529889,
    0.20948214108472782,
    0.20443294007529889,
    0.19035057806478542,
    0.1690047266392679,
    0.14065325971552592,
    0.10479001032225017,
    0.06309209262997854,
    0.022935322010529224,
];

const KRONROD_NODES_21: [f64; 21] = [
    -0.9956571630258081,
    -0.9739065285171717,
    -0.9301574913557082,
    -0.8650633666889845,
    -0.7808177265864169,
    -0.6794095682990244,
    -0.5627571346686047,
    -0.4333953941292472,
    -0.2943928627014602,
    -0.14887433898163122,
    0.0,
    0.14887433898163122,
    0.2943928627014602,
    0.4333953941292472,
    0.5627571346686047,
    0.6794095682990244,
    0.7808177265864169,
    0.8650633666889845,
    0.9301574913557082,
    0.9739065285171717,
    0.9956571630258081,
];

const KRONROD_WEIGHTS_21: [f64; 21] = [
    0.011694638867371874,
    0.032558162307964725,
    0.054755896574351995,
    0.07503967481091996,
    0.09312545458369761,
    0.10938715880229764,
    0.12349197626206584,
    0.13470921731147334,
    0.14277593857706009,
    0.14773910490133849,
    0.1494455540029169,
    0.14773910490133849,
    0.14277593857706009,
    0.13470921731147334,
    0.12349197626206584,
    0.10938715880229764,
    0.09312545458369761,
    0.07503967481091996,
    0.054755896574351995,
    0.032558162307964725,
    0.011694638867371874,
];

const KRONROD_NODES_31: [f64; 31] = [
    -0.9980022986933971,
    -0.9879925180204854,
    -0.9677390756791391,
    -0.937273392400706,
    -0.8972645323440819,
    -0.8482065834104272,
    -0.790418501442466,
    -0.7244177313601701,
    -0.650996741297417,
    -0.5709721726085388,
    -0.4850818636402397,
    -0.3941513470775634,
    -0.29918000715316884,
    -0.20119409399743451,
    -0.1011420669187175,
    0.0,
    0.1011420669187175,
    0.20119409399743451,
    0.29918000715316884,
    0.3941513470775634,
    0.4850818636402397,
    0.5709721726085388,
    0.650996741297417,
    0.7244177313601701,
    0.790418501442466,
    0.8482065834104272,
    0.8972645323440819,
    0.937273392400706,
    0.9677390756791391,
    0.9879925180204854,
    0.9980022986933971,
];

const KRONROD_WEIGHTS_31: [f64; 31] = [
    0.005377479872923349,
    0.015007947329316124,
    0.02546084732671532,
    0.03534636079137585,
    0.04458975132476488,
    0.05348152469092809,
    0.06200956780067064,
    0.06985412131872826,
    0.07684968075772038,
    0.08308050282313302,
    0.08856444305621176,
    0.09312659817082532,
    0.09664272698362368,
    0.09917359872179196,
    0.10076984552387559,
    0.10133000701479154,
    0.10076984552387559,
    0.09917359872179196,
    0.09664272698362368,
    0.09312659817082532,
    0.08856444305621176,
    0.08308050282313302,
    0.07684968075772038,
    0.06985412131872826,
    0.06200956780067064,
    0.05348152469092809,
    0.04458975132476488,
    0.03534636079137585,
    0.02546084732671532,
    0.015007947329316124,
    0.005377479872923349,
];

const KRONROD_NODES_41: [f64; 41] = [
    -0.9988590315882777,
    -0.9931285991850949,
    -0.9815078774502503,
    -0.9639719272779138,
    -0.9408226338317548,
    -0.912234428251326,
    -0.878276811252282,
    -0.8391169718222188,
    -0.7950414288375512,
    -0.7463319064601508,
    -0.6932376563347514,
    -0.636053680726515,
    -0.5751404468197103,
    -0.5108670019508271,
    -0.4435931752387251,
    -0.37370608871541955,
    -0.301627868114913,
    -0.22778585114164507,
    -0.15260546524092267,
    -0.07652652113349734,
    0.0,
    0.07652652113349734,
    0.15260546524092267,
    0.22778585114164507,
    0.301627868114913,
    0.37370608871541955,
    0.4435931752387251,
    0.5108670019508271,
    0.5751404468197103,
    0.636053680726515,
    0.6932376563347514,
    0.7463319064601508,
    0.7950414288375512,
    0.8391169718222188,
    0.878276811252282,
    0.912234428251326,
    0.9408226338317548,
    0.9639719272779138,
    0.9815078774502503,
    0.9931285991850949,
    0.9988590315882777,
];

const KRONROD_WEIGHTS_41: [f64; 41] = [
    0.00307358371852053,
    0.008600269855642943,
    0.014626169256971253,
    0.020388373461266523,
    0.02588213360495116,
    0.0312873067770328,
    0.036600169758200796,
    0.04166887332797369,
    0.04643482186749767,
    0.05094457392372869,
    0.05519510534828599,
    0.05911140088063957,
    0.06265323755478117,
    0.06583459713361842,
    0.06864867292852161,
    0.07105442355344407,
    0.07303069033278667,
    0.07458287540049918,
    0.07570449768455667,
    0.07637786767208074,
    0.07660071191799966,
    0.07637786767208074,
    0.07570449768455667,
    0.07458287540049918,
    0.07303069033278667,
    0.07105442355344407,
    0.06864867292852161,
    0.06583459713361842,
    0.06265323755478117,
    0.05911140088063957,
    0.05519510534828599,
    0.05094457392372869,
    0.04643482186749767,
    0.04166887332797369,
    0.036600169758200796,
    0.0312873067770328,
    0.02588213360495116,
    0.020388373461266523,
    0.014626169256971253,
    0.008600269855642943,
    0.00307358371852053,
];

const KRONROD_NODES_51: [f64; 51] = [
    -0.9992621049926098,
    -0.9955569697904981,
    -0.9880357945340772,
    -0.9766639214595175,
    -0.9616149864258425,
    -0.9429745712289743,
    -0.9207471152817016,
    -0.8949919978782753,
    -0.8658470652932756,
    -0.833442628760834,
    -0.7978737979985001,
    -0.7592592630373576,
    -0.7177664068130843,
    -0.6735663684734684,
    -0.6268100990103174,
    -0.577662930241223,
    -0.5263252843347191,
    -0.473002731445715,
    -0.4178853821930377,
    -0.36117230580938786,
    -0.30308953893110785,
    -0.24386688372098844,
    -0.1837189394210489,
    -0.1228646926107104,
    -0.06154448300568508,
    0.0,
    0.06154448300568508,
    0.1228646926107104,
    0.1837189394210489,
    0.24386688372098844,
    0.30308953893110785,
    0.36117230580938786,
    0.4178853821930377,
    0.473002731445715,
    0.5263252843347191,
    0.577662930241223,
    0.6268100990103174,
    0.6735663684734684,
    0.7177664068130843,
    0.7592592630373576,
    0.7978737979985001,
    0.833442628760834,
    0.8658470652932756,
    0.8949919978782753,
    0.9207471152817016,
    0.9429745712289743,
    0.9616149864258425,
    0.9766639214595175,
    0.9880357945340772,
    0.9955569697904981,
    0.9992621049926098,
];

const KRONROD_WEIGHTS_51: [f64; 51] = [
    0.001987383892330316,
    0.005561932135356714,
    0.009473973386174152,
    0.013236229195571676,
    0.0168478177091283,
    0.02043537114588284,
    0.02400994560695322,
    0.02747531758785174,
    0.030792300167387487,
    0.03400213027432934,
    0.03711627148341554,
    0.04008382550403238,
    0.04287284502017005,
    0.04550291304992179,
    0.04798253713883671,
    0.05027767908071567,
    0.05236288580640747,
    0.05425112988854549,
    0.055950811220412316,
    0.057437116361567835,
    0.058689680022394206,
    0.05972034032417406,
    0.06053945537604586,
    0.06112850971705305,
    0.061471189871425316,
    0.061580818067832936,
    0.061471189871425316,
    0.06112850971705305,
    0.06053945537604586,
    0.05972034032417406,
    0.058689680022394206,
    0.057437116361567835,
    0.055950811220412316,
    0.05425112988854549,
    0.05236288580640747,
    0.05027767908071567,
    0.04798253713883671,
    0.04550291304992179,
    0.04287284502017005,
    0.04008382550403238,
    0.03711627148341554,
    0.03400213027432934,
    0.030792300167387487,
    0.02747531758785174,
    0.02400994560695322,
    0.02043537114588284,
    0.0168478177091283,
    0.013236229195571676,
    0.009473973386174152,
    0.005561932135356714,
    0.001987383892330316,
];

const KRONROD_NODES_61: [f64; 61] = [
    -0.9994844100504906,
    -0.9968934840746495,
    -0.9916309968704046,
    -0.9836681232797472,
    -0.9731163225011262,
    -0.9600218649683075,
    -0.94437444474856,
    -0.9262000474292743,
    -0.9055733076999078,
    -0.8825605357920527,
    -0.8572052335460612,
    -0.8295657623827684,
    -0.799727835821839,
    -0.7677774321048262,
    -0.7337900624532268,
    -0.6978504947933158,
    -0.6600610641266269,
    -0.6205261829892429,
    -0.5793452358263617,
    -0.5366241481420199,
    -0.49248046786177857,
    -0.44703376953808915,
    -0.4004012548303944,
    -0.3527047255308781,
    -0.30407320227362505,
    -0.25463692616788985,
    -0.20452511668230988,
    -0.15386991360858354,
    -0.10280693796673702,
    -0.0514718425553177,
    0.0,
    0.0514718425553177,
    0.10280693796673702,
    0.15386991360858354,
    0.20452511668230988,
    0.25463692616788985,
    0.30407320227362505,
    0.3527047255308781,
    0.4004012548303944,
    0.44703376953808915,
    0.49248046786177857,
    0.5366241481420199,
    0.5793452358263617,
    0.6205261829892429,
    0.6600610641266269,
    0.6978504947933158,
    0.7337900624532268,
    0.7677774321048262,
    0.799727835821839,
    0.8295657623827684,
    0.8572052335460612,
    0.8825605357920527,
    0.9055733076999078,
    0.9262000474292743,
    0.94437444474856,
    0.9600218649683075,
    0.9731163225011262,
    0.9836681232797472,
    0.9916309968704046,
    0.9968934840746495,
    0.9994844100504906,
];

const KRONROD_WEIGHTS_61: [f64; 61] = [
    0.001389013698677008,
    0.003890461127099884,
    0.006630703915931292,
    0.009273279659517762,
    0.011823015253496341,
    0.0143697295070458,
    0.016920889189053274,
    0.019414141193942382,
    0.02182803582160919,
    0.0241911620780806,
    0.0265099548823331,
    0.02875404876504129,
    0.030907257562387762,
    0.03298144705748373,
    0.034979338028060025,
    0.03688236465182123,
    0.038678945624727595,
    0.04037453895153596,
    0.041969810215164244,
    0.04345253970135607,
    0.04481480013316266,
    0.04605923827100699,
    0.04718554656929915,
    0.048185861757087126,
    0.04905543455502978,
    0.0497956834270742,
    0.05040592140278235,
    0.0508817958987496,
    0.051221547849258774,
    0.05142612853745902,
    0.05149472942945157,
    0.05142612853745902,
    0.051221547849258774,
    0.0508817958987496,
    0.05040592140278235,
    0.0497956834270742,
    0.04905543455502978,
    0.048185861757087126,
    0.04718554656929915,
    0.04605923827100699,
    0.04481480013316266,
    0.04345253970135607,
    0.041969810215164244,
    0.04037453895153596,
    0.038678945624727595,
    0.03688236465182123,
    0.034979338028060025,
    0.03298144705748373,
    0.030907257562387762,
    0.02875404876504129,
    0.0265099548823331,
    0.0241911620780806,
    0.02182803582160919,
    0.019414141193942382,
    0.016920889189053274,
    0.0143697295070458,
    0.011823015253496341,
    0.009273279659517762,
    0.006630703915931292,
    0.003890461127099884,
    0.001389013698677008,
];

#[cfg(test)]
mod tests {
    use super::*;

    const GK_ORDERS: [(usize, usize); 6] =
        [(7, 15), (10, 21), (15, 31), (20, 41), (25, 51), (30, 61)];

    #[test]
    fn gauss_sum_reconstruction_is_exact_for_low_degree_polynomials() {
        // Both G and K integrate a cubic exactly, so the reconstructed Gauss
        // sum must match the Kronrod sum to round-off. Regression test for #93:
        // the even-order reconstruction added a spurious center term and used
        // wrong node offsets, so |G - K| stayed O(1) instead of vanishing.
        let f = |x: f64| 1.0 + x + x * x + x * x * x;
        let exact = 1.0 + 0.5 + 1.0 / 3.0 + 0.25;
        for (g, k) in GK_ORDERS {
            let panel = GaussKronrodRule::new(g, k).panel(&f, (0.0, 1.0), 0);
            let (g_sum, k_sum, err): (f64, f64, f64) = (panel.gauss, panel.kronrod, panel.error);
            assert!(
                (g_sum - k_sum).abs() < 1e-13,
                "G{}K{}: G = {:.17e}, K = {:.17e}",
                g,
                k,
                g_sum,
                k_sum
            );
            assert!((k_sum - exact).abs() < 1e-13);
            assert!(err.abs() < 1e-13);
        }
    }

    #[test]
    fn gauss_sum_reconstruction_matches_direct_gauss_legendre() {
        // For an arbitrary smooth integrand the Gauss sum reconstructed from
        // the stored Kronrod evaluations must equal the directly computed
        // Gauss-Legendre quadrature of the same order.
        let f = |x: f64| (1.5 * x).sin() + (-x).exp();
        for (g, k) in GK_ORDERS {
            let g_sum: f64 = GaussKronrodRule::new(g, k).panel(&f, (0.3, 2.1), 0).gauss;
            let direct: f64 = gauss_legendre_quadrature(f, g, (0.3, 2.1));
            assert!(
                (g_sum - direct).abs() < 1e-13,
                "G{}K{}: reconstructed = {:.17e}, direct = {:.17e}",
                g,
                k,
                g_sum,
                direct
            );
        }
    }
}
