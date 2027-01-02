//! # Root Finding Methods
//!
//! This module provides a collection of root finding algorithms for solving nonlinear equations.
//! It defines traits for representing root finding problems and root finding methods, and provides implementations of several common algorithms.
//!
//! ## Traits
//!
//! - `RootFindingProblem<const I: usize, const O: usize, T>`: Defines the interface for a root finding problem.
//!   It requires implementing the `function` method to evaluate the function at a given point, and the `initial_guess` method to provide an initial guess for the root.
//!   Optionally, the `derivative` and `hessian` methods can be implemented to provide the derivative and Hessian of the function, respectively.
//!
//!   - `I`: Input dimension
//!   - `O`: Output dimension
//!   - `T`: State type (e.g. `f64`, `(f64, f64)`, or etc.)
//!
//! - `RootFinder<const I: usize, const O: usize, T>`: Defines the interface for a root finding method.
//!   It requires implementing the `find` method, which takes a `RootFindingProblem` and returns the root of the function.
//!   The `max_iter` and `tol` methods provide the maximum number of iterations and the tolerance for the root finding algorithm.
//!
//! ## Root Finding Methods
//!
//! - `BisectionMethod`: Implements the bisection method for finding roots of continuous functions.
//!   It requires an initial interval that brackets the root.
//!
//!  - Type Parameters: `I=1, O=1, T=(f64, f64)`
//!
//! - `NewtonMethod`: Implements Newton's method for finding roots of differentiable functions.
//!   It requires an initial guess for the root and the derivative of the function.
//!
//!   - Type Parameters: `I=1, O=1, T=f64`
//!
//! - `SecantMethod`: Implements the secant method for finding roots of differentiable functions.
//!   It requires two initial guesses for the root.
//!
//!   - Type Parameters: `I=1, O=1, T=f64`
//!
//! - `FalsePositionMethod`: Implements the false position method for finding roots of continuous functions.
//!   It requires an initial interval that brackets the root.
//!
//!   - Type Parameters: `I=1, O=1, T=(f64, f64)`
//!
//! - `BroydenMethod`: Implements Broyden's method for finding roots of systems of nonlinear equations.
//!   It requires an two initial guesses for the first step. (not an interval, just two points)
//!
//!   - Type Parameters: `I>=1, O>=1, T=([f64; I], [f64; I])`
//!
//! ## Convenient type aliases
//!
//! - `Pt<const N: usize>`: Represents a point in N-dimensional space. (`[f64; N]`)
//! - `Intv<const N: usize>`: Represents an interval in I-dimensional space. (`([f64; N], [f64; N])`)
//! - `Jaco<const R: usize, const C: usize>`: Represents the Jacobian matrix of a function. (`[[f64; C]; R]`)
//! - `Hess<const R: usize, const C: usize>`: Represents the Hessian matrix of a function. (`[[[f64; C]; C]; R]`)
//!
//! ## High-level macros
//!
//! Peroxide also provides high-level macros for root finding.
//! Assume `f: fn(f64) -> f64`.
//!
//! - `bisection!(f, (a,b), max_iter, tol)`
//! - `newton!(f, x0, max_iter, tol)`: (**Caution**: newton macro requires `#[ad_function]` attribute)
//! - `secant!(f, (x0, x1), max_iter, tol)`
//! - `false_position!(f, (a,b), max_iter, tol)`
//!
//! ```rust
//! #[macro_use]
//! extern crate peroxide;
//! use peroxide::fuga::*;
//! use anyhow::Result;
//!
//! fn main() -> Result<()> {
//!     let root_bisect = bisection!(f, (0.0, 2.0), 100, 1e-6)?;
//!     let root_newton = newton!(f, 0.0, 100, 1e-6)?;
//!     let root_false_pos = false_position!(f, (0.0, 2.0), 100, 1e-6)?;
//!     let root_secant = secant!(f, (0.0, 2.0), 100, 1e-6)?;
//!
//!     println!("root_bisect: {}", root_bisect);
//!     println!("root_newton: {}", root_newton);
//!     println!("root_false_pos: {}", root_false_pos);
//!     println!("root_secant: {}", root_secant);
//!
//!     assert!(f(root_bisect).abs() < 1e-6);
//!     assert!(f(root_newton).abs() < 1e-6);
//!     assert!(f(root_false_pos).abs() < 1e-6);
//!     assert!(f(root_secant).abs() < 1e-6);
//!
//!     Ok(())
//! }
//!
//! #[ad_function]
//! fn f(x: f64) -> f64 {
//!     (x - 1f64).powi(3)
//! }
//! ```
//!
//! ## Examples
//!
//! ### Finding the root of a cubic function
//!
//! ```rust
//! use peroxide::fuga::*;
//! use anyhow::Result;
//!
//! fn main() -> Result<()> {
//!     let problem = Cubic;
//!
//!     let bisect = BisectionMethod { max_iter: 100, tol: 1e-6 };
//!     let newton = NewtonMethod { max_iter: 100, tol: 1e-6 };
//!     let false_pos = FalsePositionMethod { max_iter: 100, tol: 1e-6 };
//!
//!     let root_bisect = bisect.find(&problem)?;
//!     let root_newton = newton.find(&problem)?;
//!     let root_false_pos = false_pos.find(&problem)?;
//!
//!     let result_bisect = problem.eval(root_bisect)?[0];
//!     let result_newton = problem.eval(root_newton)?[0];
//!     let result_false_pos = problem.eval(root_false_pos)?[0];
//!
//!     assert!(result_bisect.abs() < 1e-6);
//!     assert!(result_newton.abs() < 1e-6);
//!     assert!(result_false_pos.abs() < 1e-6);
//!
//!     Ok(())
//! }
//!
//! struct Cubic;
//!
//! impl Cubic {
//!     fn eval(&self, x: [f64; 1]) -> Result<[f64; 1]> {
//!         Ok([(x[0] - 1f64).powi(3)])
//!     }
//! }
//!
//! impl RootFindingProblem<1, 1, (f64, f64)> for Cubic {
//!     fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
//!         self.eval(x)
//!     }
//!
//!     fn initial_guess(&self) -> (f64, f64) {
//!         (0.0, 2.0)
//!     }
//! }
//!
//! impl RootFindingProblem<1, 1, f64> for Cubic {
//!     fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
//!         self.eval(x)
//!     }
//!
//!     fn initial_guess(&self) -> f64 {
//!         0.0
//!     }
//!
//!     fn derivative(&self, x: [f64; 1]) -> Result<Jaco<1, 1>> {
//!         Ok([[3.0 * (x[0] - 1f64).powi(2)]])
//!     }
//! }
//! ```
//!
//! This example demonstrates how to find the root of a cubic function `(x - 1)^3` using various root finding methods.
//! The `Cubic` struct implements the `RootFindingProblem` trait for both `(f64, f64)` and `f64` initial guess types, allowing the use of different root finding methods.
//!
//! ### Finding the root of the cosine function (error handling example)
//!
//! ```rust
//! use peroxide::fuga::*;
//! use anyhow::Result;
//!
//! fn main() -> Result<()> {
//!     let problem = Cosine;
//!     let newton = NewtonMethod { max_iter: 100, tol: 1e-6 };
//!
//!     let root_newton = match newton.find(&problem) {
//!         Ok(x) => x,
//!         Err(e) => {
//!             println!("{:?}", e);
//!             match e.downcast::<RootError<1>>() {
//!                 Ok(RootError::ZeroDerivative(x)) => x,
//!                 Ok(e) => panic!("ok but {:?}", e),
//!                 Err(e) => panic!("err {:?}", e),
//!             }
//!         }
//!     };
//!
//!     assert_eq!(root_newton[0], 0.0);
//!
//!     Ok(())
//! }
//!
//! struct Cosine;
//!
//! impl Cosine {
//!     fn eval(&self, x: [f64; 1]) -> Result<[f64; 1]> {
//!         Ok([x[0].cos()])
//!     }
//! }
//!
//! impl RootFindingProblem<1, 1, f64> for Cosine {
//!     fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
//!         self.eval(x)
//!     }
//!
//!     fn initial_guess(&self) -> f64 {
//!         0.0 // should fail in newton (derivative is 0)
//!     }
//!
//!     fn derivative(&self, x: [f64; 1]) -> Result<Jaco<1, 1>> {
//!         Ok([[-x[0].sin()]])
//!     }
//! }
//! ```
//!
//! This example shows how to find the root of the cosine function using Newton's method.
//! The `Cosine` struct implements the `RootFindingProblem` trait for the `f64` initial guess type.
//! The initial guess is set to `0.0`, which is a point where the derivative of the cosine function is 0.
//! This leads to the `NewtonMethod` returning a `RootError::ZeroDerivative` error, which is handled in the example.
use anyhow::{bail, Result};

use crate::structure::matrix::{gemv, gevm};
use crate::structure::vector::euclidean_norm;
use crate::util::non_macro::zeros;

// ┌─────────────────────────────────────────────────────────┐
//  High level macro
// └─────────────────────────────────────────────────────────┘
/// High level macro for bisection
///
/// # Arguments
///
/// - `f`: `Fn(f64) -> f64` (allow closure)
/// - `(a, b)`: `(f64, f64)`
/// - `max_iter`: `usize`
/// - `tol`: `f64`
#[macro_export]
macro_rules! bisection {
    ($f:expr, ($a:expr, $b:expr), $max_iter:expr, $tol:expr) => {{
        struct BisectionProblem<F: Fn(f64) -> f64> {
            f: F,
        };

        impl<F: Fn(f64) -> f64> RootFindingProblem<1, 1, (f64, f64)> for BisectionProblem<F> {
            fn initial_guess(&self) -> (f64, f64) {
                ($a, $b)
            }

            fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
                Ok([(self.f)(x[0])])
            }
        }

        let problem = BisectionProblem { f: $f };
        let bisection = BisectionMethod {
            max_iter: $max_iter,
            tol: $tol,
        };
        match bisection.find(&problem) {
            Ok(root) => Ok(root[0]),
            Err(e) => Err(e),
        }
    }};
}

/// High level macro for newton (using Automatic differentiation)
///
/// # Requirements
///
/// - This macro requires the function with `ad_function`
///
///   ```rust
///   use peroxide::fuga::*;
///
///   #[ad_function]
///   fn f(x: f64) -> f64 {
///       (x - 1f64).powi(3)
///   }
///   ```
///
/// # Arguments
///
/// - `f`: `fn(f64) -> f64` (not allow closure)
/// - `x`: `f64`
/// - `max_iter`: `usize`
/// - `tol`: `f64`
#[macro_export]
macro_rules! newton {
    ($f:ident, $x:expr, $max_iter:expr, $tol:expr) => {{
        use paste::paste;
        struct NewtonProblem;

        impl RootFindingProblem<1, 1, f64> for NewtonProblem {
            fn initial_guess(&self) -> f64 {
                $x
            }

            fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
                Ok([$f(x[0])])
            }

            fn derivative(&self, x: [f64; 1]) -> Result<Jaco<1, 1>> {
                paste! {
                    let x_ad = AD1(x[0], 1f64);
                    Ok([[[<$f _ad>](x_ad).dx()]])
                }
            }
        }

        let problem = NewtonProblem;
        let newton = NewtonMethod {
            max_iter: $max_iter,
            tol: $tol,
        };
        match newton.find(&problem) {
            Ok(root) => Ok(root[0]),
            Err(e) => Err(e),
        }
    }};
}

/// High level macro for false position
///
/// # Arguments
///
/// - `f`: `Fn(f64) -> f64` (allow closure)
/// - `(a, b)`: `(f64, f64)`
/// - `max_iter`: `usize`
/// - `tol`: `f64`
#[macro_export]
macro_rules! false_position {
    ($f:expr, ($a:expr, $b:expr), $max_iter:expr, $tol:expr) => {{
        struct FalsePositionProblem<F: Fn(f64) -> f64> {
            f: F,
        };

        impl<F: Fn(f64) -> f64> RootFindingProblem<1, 1, (f64, f64)> for FalsePositionProblem<F> {
            fn initial_guess(&self) -> (f64, f64) {
                ($a, $b)
            }

            fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
                Ok([(self.f)(x[0])])
            }
        }

        let problem = FalsePositionProblem { f: $f };
        let false_position = FalsePositionMethod {
            max_iter: $max_iter,
            tol: $tol,
        };
        match false_position.find(&problem) {
            Ok(root) => Ok(root[0]),
            Err(e) => Err(e),
        }
    }};
}

/// High level macro for secant
///
/// # Arguments
///
/// - `f`: `Fn(f64) -> f64` (allow closure)
/// - `(a, b)`: `(f64, f64)`
/// - `max_iter`: `usize`
/// - `tol`: `f64`
#[macro_export]
macro_rules! secant {
    ($f:expr, ($a:expr, $b:expr), $max_iter:expr, $tol:expr) => {{
        struct SecantProblem<F: Fn(f64) -> f64> {
            f: F,
        };

        impl<F: Fn(f64) -> f64> RootFindingProblem<1, 1, (f64, f64)> for SecantProblem<F> {
            fn initial_guess(&self) -> (f64, f64) {
                ($a, $b)
            }

            fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
                Ok([(self.f)(x[0])])
            }
        }

        let problem = SecantProblem { f: $f };
        let secant = SecantMethod {
            max_iter: $max_iter,
            tol: $tol,
        };
        match secant.find(&problem) {
            Ok(root) => Ok(root[0]),
            Err(e) => Err(e),
        }
    }};
}

// ┌─────────────────────────────────────────────────────────┐
//  Type aliases
// └─────────────────────────────────────────────────────────┘
/// Point alias (`[f64; N]`)
pub type Pt<const N: usize> = [f64; N];
/// Interval alias (`([f64; N], [f64; N])`)
pub type Intv<const N: usize> = (Pt<N>, Pt<N>);
/// Jacobian alias (`[[f64; C]; R]`)
pub type Jaco<const R: usize, const C: usize> = [[f64; C]; R];
/// Hessian alias (`[[[f64; C]; C]; R]`)
pub type Hess<const R: usize, const C: usize> = [[[f64; C]; C]; R];

// ┌─────────────────────────────────────────────────────────┐
//  Traits
// └─────────────────────────────────────────────────────────┘
/// Trait to define a root finding problem
///
/// # Type Parameters
///
/// - `I`: Input type (e.g. `f64`, `[f64; N]`, or etc.)
/// - `O`: Output type (e.g. `f64`, `[f64; N]`, or etc.)
/// - `T`: State type (e.g. `f64`, `(f64, f64)`, or etc.)
///
/// # Methods
///
/// - `function`: Function
/// - `initial_guess`: Initial guess
/// - `derivative`: Derivative (optional)
/// - `hessian`: Hessian (optional)
pub trait RootFindingProblem<const I: usize, const O: usize, T> {
    fn function(&self, x: Pt<I>) -> Result<Pt<O>>;
    fn initial_guess(&self) -> T;
    #[allow(unused_variables)]
    fn derivative(&self, x: Pt<I>) -> Result<Jaco<O, I>> {
        unimplemented!()
    }
    #[allow(unused_variables)]
    fn hessian(&self, x: Pt<I>) -> Result<Hess<O, I>> {
        unimplemented!()
    }
}

/// Trait to define a root finder
///
/// # Type Parameters
///
/// - `I`: Input type (e.g. `f64`, `[f64; N]`, or etc.)
/// - `O`: Output type (e.g. `f64`, `[f64; N]`, or etc.)
/// - `T`: State type (e.g. `f64`, `(f64, f64)`, or etc.)
///
/// # Methods
///
/// - `max_iter`: Maximum number of iterations
/// - `tol`: Absolute tolerance
/// - `find`: Find root
///
/// # Available root finders
///
/// - `BisectionMethod`: `I=1, O=1, T=(f64, f64)`
/// - `FalsePositionMethod`: `I=1, O=1, T=(f64, f64)`
/// - `NewtonMethod`: `I=1, O=1, T=f64`
/// - `SecantMethod`: `I=1, O=1, T=(f64, f64)`
pub trait RootFinder<const I: usize, const O: usize, T> {
    fn max_iter(&self) -> usize;
    fn tol(&self) -> f64;
    fn find<P: RootFindingProblem<I, O, T>>(&self, problem: &P) -> Result<Pt<I>>;
}

#[derive(Debug, Copy, Clone)]
pub enum RootError<const I: usize> {
    NotConverge(Pt<I>),
    NoRoot,
    ZeroDerivative(Pt<I>),
    ZeroSecant(Pt<I>, Pt<I>),
}

impl<const I: usize> std::fmt::Display for RootError<I> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RootError::NoRoot => write!(f, "There is no root in the interval"),
            RootError::NotConverge(a) => write!(f, "Not yet converge. Our guess is {:?}", a),
            RootError::ZeroDerivative(a) => write!(f, "Zero derivative in {:?}", a),
            RootError::ZeroSecant(a, b) => write!(f, "Zero secant in ({:?}, {:?})", a, b),
        }
    }
}

/// Macro for single function
///
/// # Description
///
/// For I=1, O=1, it is bother to write below code.
///
/// ```ignore
/// let fx = problem.function([x])?[0];
/// ```
///
/// This macro solve this problem as follows.
///
/// ```ignore
/// let fx = single_function!(problem, x);
/// ```
#[macro_export]
macro_rules! single_function {
    ($problem:expr, $x:expr) => {{
        $problem.function([$x])?[0]
    }};
}

/// Macro for single derivative
///
/// # Description
///
/// For I=1, O=1, it is bother to write below code.
///
/// ```ignore
/// let fx = problem.derivative([x])?[0][0];
/// ```
///
/// This macro solve this problem as follows.
///
/// ```ignore
/// let fx = single_derivative!(problem, x);
/// ```
#[macro_export]
macro_rules! single_derivative {
    ($problem:expr, $x:expr) => {{
        $problem.derivative([$x])?[0][0]
    }};
}

/// A finite `x` with `|fx| < tol`, or an exact root (so `tol = 0` still accepts `f(x) = 0`)
#[inline]
fn is_scalar_root(x: f64, fx: f64, tol: f64) -> bool {
    x.is_finite() && (fx.abs() < tol || fx == 0.0)
}

/// Sign test equivalent to `x * y < 0.0` without underflow of the product
#[inline]
fn opposite_signs(x: f64, y: f64) -> bool {
    // Evaluate both sign comparisons without short-circuiting.
    ((x < 0.0) & (y > 0.0)) | ((x > 0.0) & (y < 0.0))
}

/// Sign test equivalent to `x * y > 0.0` without underflow of the product
#[inline]
fn same_signs(x: f64, y: f64) -> bool {
    ((x > 0.0) & (y > 0.0)) | ((x < 0.0) & (y < 0.0))
}

/// Midpoint of `[a, b]` that does not overflow for huge finite endpoints
#[inline]
fn bisection_midpoint(a: f64, b: f64) -> f64 {
    let s = a + b;
    // The ordered comparison avoids a measured AVX-512VL slowdown.
    #[cfg(target_feature = "avx512vl")]
    let finite = s.abs() <= f64::MAX;
    #[cfg(not(target_feature = "avx512vl"))]
    let finite = s.is_finite();
    if finite {
        s / 2.0
    } else {
        a / 2.0 + b / 2.0
    }
}

/// Secant point `x0 + (x1 - x0) f0 / (f0 - f1)` through `(x0, f0)` and `(x1, f1)`, `f0 != 0`
///
/// Computes the displacement `(x1 - x0) f0` first while that product is a finite
/// normal number, so a weight `f0 / (f0 - f1)` that would underflow is never formed.
/// Only when the product, `f0 - f1` or `x1 - x0` leave the finite range is the
/// bounded weight used instead.
#[inline]
fn secant_step(x0: f64, x1: f64, f0: f64, f1: f64) -> f64 {
    let d = x1 - x0;
    let den = f0 - f1;
    if d.is_finite() && den.is_finite() {
        let p = d * f0;
        if p.is_finite() && p.abs() >= f64::MIN_POSITIVE {
            return x0 + p / den;
        }
    }
    let w = if den.is_finite() {
        f0 / den
    } else {
        1.0 / (1.0 - f1 / f0)
    };
    if d.is_finite() {
        x0 + d * w
    } else {
        x0 + (x1 * w - x0 * w)
    }
}

/// Regula falsi point `(a fb - b fa) / (fb - fa)` written as a secant step from the
/// endpoint with the smaller residual, so the displacement is small and computed
/// directly instead of as the complement of a weight that rounds to one
#[inline]
fn false_position_point(a: f64, b: f64, fa: f64, fb: f64) -> f64 {
    if fa.abs() <= fb.abs() {
        secant_step(a, b, fa, fb)
    } else {
        secant_step(b, a, fb, fa)
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  Bisection method
// └─────────────────────────────────────────────────────────┘
// Cache only the ordered sign of each endpoint. Multiplying a trial
// residual by ±1 is exact, even for subnormals; zero and NaN must never
// be treated as having an opposite sign.
#[inline]
fn bisection_sign(value: f64) -> f64 {
    if value.abs() > 0.0 {
        1.0f64.copysign(value)
    } else {
        0.0
    }
}

/// Bisection method
///
/// # Type for `RootFinder`
///
/// - `I`: 1
/// - `O`: 1
/// - `T`: `(f64, f64)`
///
/// # Arguments
///
/// - `max_iter`: Maximum number of iterations
/// - `tol`: tol
///
/// # Caution
///
/// - The function should be continuous
/// - The function should have a root in the initial interval
pub struct BisectionMethod {
    pub max_iter: usize,
    pub tol: f64,
}

impl RootFinder<1, 1, (f64, f64)> for BisectionMethod {
    fn max_iter(&self) -> usize {
        self.max_iter
    }

    fn tol(&self) -> f64 {
        self.tol
    }

    fn find<P: RootFindingProblem<1, 1, (f64, f64)>>(&self, problem: &P) -> Result<[f64; 1]> {
        let (mut a, mut b) = problem.initial_guess();
        let fa = single_function!(problem, a);
        let fb = single_function!(problem, b);

        if is_scalar_root(a, fa, self.tol) {
            return Ok([a]);
        } else if is_scalar_root(b, fb, self.tol) {
            return Ok([b]);
        }

        let mut sa = bisection_sign(fa);
        let mut sb = bisection_sign(fb);
        if sa == sb && sa != 0.0 {
            bail!(RootError::<1>::NoRoot);
        }

        for _ in 0..self.max_iter {
            let c = bisection_midpoint(a, b);
            if c.to_bits() == a.to_bits() || c.to_bits() == b.to_bits() {
                // The callback may distinguish negative and positive zero.
                break;
            }
            let fc = single_function!(problem, c);
            if is_scalar_root(c, fc, self.tol) {
                return Ok([c]);
            }

            if sa * fc < 0.0 {
                b = c;
                sb = -sa;
            } else if sb * fc < 0.0 {
                a = c;
                sa = -sb;
            } else {
                bail!(RootError::<1>::NoRoot);
            }
        }
        let c = bisection_midpoint(a, b);
        bail!(RootError::NotConverge([c]));
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  Newton method
// └─────────────────────────────────────────────────────────┘
/// Newton method
///
/// # Type for `RootFinder`
///
/// - `I`: 1
/// - `O`: 1
/// - `T`: `f64`
///
/// # Arguments
///
/// - `max_iter`: Maximum number of iterations
/// - `tol`: Absolute tolerance
///
/// # Caution
///
/// - The function should be differentiable
/// - This method highly depends on the initial guess
/// - This method is not guaranteed to converge
pub struct NewtonMethod {
    pub max_iter: usize,
    pub tol: f64,
}

impl RootFinder<1, 1, f64> for NewtonMethod {
    fn max_iter(&self) -> usize {
        self.max_iter
    }
    fn tol(&self) -> f64 {
        self.tol
    }
    fn find<P: RootFindingProblem<1, 1, f64>>(&self, problem: &P) -> Result<[f64; 1]> {
        let mut x = problem.initial_guess();
        let mut f = single_function!(problem, x);

        for _ in 0..self.max_iter {
            if is_scalar_root(x, f, self.tol) {
                return Ok([x]);
            }
            // The derivative is only needed when an update is taken
            let df = single_derivative!(problem, x);
            if df == 0.0 {
                bail!(RootError::ZeroDerivative([x]));
            }
            x -= f / df;
            if !x.is_finite() {
                // A non-finite iterate is never a root and cannot recover
                bail!(RootError::NotConverge([x]));
            }
            f = single_function!(problem, x);
        }
        // `f` belongs to the iterate produced by the last update
        if is_scalar_root(x, f, self.tol) {
            return Ok([x]);
        }
        bail!(RootError::NotConverge([x]));
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  Secant method
// └─────────────────────────────────────────────────────────┘
/// Secant method
///
/// # Type for `RootFinder`
///
/// - `I`: 1
/// - `O`: 1
/// - `T`: `(f64, f64)`
///
/// # Arguments
///
/// - `max_iter`: Maximum number of iterations
/// - `tol`: Absolute tolerance
///
/// # Caution
///
/// - The function should be differentiable
/// - This method is not guaranteed to converge
pub struct SecantMethod {
    pub max_iter: usize,
    pub tol: f64,
}

impl RootFinder<1, 1, (f64, f64)> for SecantMethod {
    fn max_iter(&self) -> usize {
        self.max_iter
    }
    fn tol(&self) -> f64 {
        self.tol
    }
    fn find<P: RootFindingProblem<1, 1, (f64, f64)>>(&self, problem: &P) -> Result<[f64; 1]> {
        let state = problem.initial_guess();
        let (mut x0, mut x1) = state;
        let mut f0 = single_function!(problem, x0);

        if is_scalar_root(x0, f0, self.tol) {
            return Ok([x0]);
        }

        for _ in 0..self.max_iter {
            let f1 = single_function!(problem, x1);

            if is_scalar_root(x1, f1, self.tol) {
                return Ok([x1]);
            }

            if f0 == f1 {
                bail!(RootError::ZeroSecant([x0], [x1]));
            }

            let f0_old = f0;
            f0 = f1;
            (x0, x1) = (x1, secant_step(x1, x0, f1, f0_old));
            if !x1.is_finite() {
                // A non-finite iterate is never a root and cannot recover
                bail!(RootError::NotConverge([x1]));
            }
        }
        // Test the iterate produced by the last update
        if is_scalar_root(x1, single_function!(problem, x1), self.tol) {
            return Ok([x1]);
        }
        bail!(RootError::NotConverge([x1]));
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  False position method
// └─────────────────────────────────────────────────────────┘
/// False position method
///
/// # Type for `RootFinder`
///
/// - `I`: 1
/// - `O`: 1
/// - `T`: `(f64, f64)`
///
/// # Arguments
///
/// - `max_iter`: Maximum number of iterations
/// - `tol`: Absolute tolerance
///
/// # Caution
///
/// - The function should be continuous
pub struct FalsePositionMethod {
    pub max_iter: usize,
    pub tol: f64,
}

impl RootFinder<1, 1, (f64, f64)> for FalsePositionMethod {
    fn max_iter(&self) -> usize {
        self.max_iter
    }
    fn tol(&self) -> f64 {
        self.tol
    }
    fn find<P: RootFindingProblem<1, 1, (f64, f64)>>(&self, problem: &P) -> Result<[f64; 1]> {
        let state = problem.initial_guess();
        let (mut a, mut b) = state;
        let mut fa = single_function!(problem, a);
        let mut fb = single_function!(problem, b);

        if is_scalar_root(a, fa, self.tol) {
            return Ok([a]);
        } else if is_scalar_root(b, fb, self.tol) {
            return Ok([b]);
        } else if same_signs(fa, fb) {
            bail!(RootError::<1>::NoRoot);
        }

        for _ in 0..self.max_iter {
            let c = false_position_point(a, b, fa, fb);
            if c.to_bits() == a.to_bits() || c.to_bits() == b.to_bits() {
                // An unchanged bracket would repeat the same evaluation.
                break;
            }
            let fc = single_function!(problem, c);

            if is_scalar_root(c, fc, self.tol) {
                return Ok([c]);
            } else if opposite_signs(fa, fc) {
                b = c;
                fb = fc;
            } else if opposite_signs(fb, fc) {
                a = c;
                fa = fc;
            } else {
                bail!(RootError::<1>::NoRoot);
            }
        }
        let c = false_position_point(a, b, fa, fb);
        bail!(RootError::NotConverge([c]));
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  Broyden method
// └─────────────────────────────────────────────────────────┘
/// Broyden method
///
/// # Type for `RootFinder`
///
/// - `I`: free
/// - `O`: free
/// - `T`: `Intv<I>` (=`([f64; I], [f64; I])`)
///
/// # Arguments
///
/// - `max_iter`: Maximum number of updates. Both starting points and the
///   last update are checked for convergence.
/// - `tol`: Absolute tolerance on the Euclidean residual norm. Only a
///   residual below this threshold or an exact zero is success.
/// - `rtol`: Absolute step threshold for detecting stagnation. A step
///   below this threshold without convergence returns `NotConverge`.
///
/// # Caution
///
/// - The function should be differentiable
///
/// # Example
///
/// ```rust
/// use peroxide::fuga::*;
/// use peroxide::numerical::root::{Pt, Intv};
///
/// fn main() -> Result<(), Box<dyn std::error::Error>> {
///     let problem = CircleTangentLine;
///     let broyden = BroydenMethod { max_iter: 100, tol: 1e-6, rtol: 1e-6 };
///
///     let root = broyden.find(&problem)?;
///     let result = problem.function(root)?;
///
///     let norm = result.to_vec().norm(Norm::L2);
///     assert!(norm < 1e-6);
///
///     Ok(())
/// }
///
/// struct CircleTangentLine;
///
/// impl RootFindingProblem<2, 2, Intv<2>> for CircleTangentLine {
///     fn function(&self, x: Pt<2>) -> anyhow::Result<Pt<2>> {
///         Ok([
///             x[0] * x[0] + x[1] * x[1] - 1.0,
///             x[0] + x[1] - 2f64.sqrt()
///         ])
///     }
///
///     fn initial_guess(&self) -> Intv<2> {
///         ([0.0, 0.1], [-0.1, 0.2])
///     }
/// }
/// ```
pub struct BroydenMethod {
    pub max_iter: usize,
    pub tol: f64,
    pub rtol: f64,
}

impl<const I: usize, const O: usize> RootFinder<I, O, Intv<I>> for BroydenMethod {
    fn max_iter(&self) -> usize {
        self.max_iter
    }
    fn tol(&self) -> f64 {
        self.tol
    }
    fn find<P: RootFindingProblem<I, O, Intv<I>>>(&self, problem: &P) -> Result<Pt<I>> {
        let (mut x0, mut x1) = problem.initial_guess();
        let check = |x: &Pt<I>, fx: &[f64]| -> Result<bool> {
            if !x.iter().chain(fx).all(|v| v.is_finite()) {
                bail!(RootError::NotConverge(*x));
            }
            let residual = euclidean_norm(fx);
            Ok(residual == 0. || residual < self.tol)
        };
        let mut fx0 = problem.function(x0)?;
        if check(&x0, &fx0)? {
            return Ok(x0);
        }
        let mut fx1 = problem.function(x1)?;
        if check(&x1, &fx1)? {
            return Ok(x1);
        }

        // Initialize negative inverse jacobian as identity
        // H = -J^{-1}
        let mut h = zeros(I, O);
        for i in 0..O.min(I) {
            h[(i, i)] = 1.0;
        }
        let mut dx = [0.; I];
        let mut product = [0.; I];
        let mut right = [0.; O];
        let peak = |v: &[f64]| v.iter().fold(0f64, |m, x| m.max(x.abs()));
        let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
        for _ in 0..self.max_iter {
            for i in 0..I {
                dx[i] = x1[i] - x0[i];
            }
            let step = euclidean_norm(&dx);
            if step == 0. || step < self.rtol || dx.iter().any(|d| !d.is_finite()) {
                bail!(RootError::NotConverge(x1));
            }
            // Reuse the old residual for the secant difference.
            let df = &mut fx0;
            for j in 0..O {
                df[j] = fx1[j] - df[j];
            }
            // Start in original units: normalizing each direction by
            // its largest element can erase their only overlapping terms.
            gevm(1., &dx, &h, 0., &mut right);
            gemv(1., &h, df, 0., &mut product);
            let mut denom = dot(&right, df);
            let mut scale = 1.;
            // A nonzero subnormal denominator may still give a finite
            // update, particularly for systems with disparate output units.
            if denom == 0. || !denom.is_finite() || !product.iter().all(|v| v.is_finite()) {
                // Both scale factors cancel algebraically from the
                // rank-one correction, except for dx / scale below.
                let sx = peak(&dx);
                scale = peak(df);
                if scale == 0. || !scale.is_finite() {
                    bail!(RootError::ZeroSecant(x0, x1));
                }
                for v in &mut dx {
                    *v /= sx;
                }
                for v in df.iter_mut() {
                    *v /= scale;
                }
                gevm(1., &dx, &h, 0., &mut right);
                gemv(1., &h, df, 0., &mut product);
                denom = dot(&right, df);
            }
            if denom == 0. || !denom.is_finite() {
                bail!(RootError::ZeroSecant(x0, x1));
            }
            // Combine the secant terms before multiplying by the row.
            // Keep the addition error as a second correction: even a
            // tiny displacement can determine the entire inverse in 1D.
            for (i, row) in h.data.chunks_exact_mut(O).enumerate() {
                let s = (x1[i] - x0[i]) / scale;
                correct_row(row, &right, product[i], s, denom);
            }
            x0 = x1;
            fx0 = fx1;
            gemv(1., &h, &fx0, 0., &mut dx);
            for i in 0..I {
                x1[i] += dx[i];
            }
            if !x1.iter().all(|v| v.is_finite()) {
                bail!(RootError::NotConverge(x0));
            }
            fx1 = problem.function(x1)?;
            if check(&x1, &fx1)? {
                return Ok(x1);
            }
        }
        bail!(RootError::NotConverge(x1));
    }
}

fn correct_row(row: &mut [f64], right: &[f64], p: f64, s: f64, denom: f64) {
    let sum = s + p;
    let (hi, lo) = if !sum.is_finite() {
        (p, s)
    } else if p.abs() >= s.abs() {
        (sum, (p - sum) + s)
    } else {
        (sum, (s - sum) + p)
    };
    let factor = hi / denom;
    let low = lo / denom;
    // Keep the common case free of per-entry divisions and branches.
    if (factor.is_normal() || hi == 0.) && (low.is_normal() || lo == 0.) {
        for (v, &r) in row.iter_mut().zip(right) {
            *v = (*v - factor * r) - low * r;
        }
    } else {
        for (v, &r) in row.iter_mut().zip(right) {
            if r == 0. {
                continue;
            }
            let correction = |a: f64, q: f64| {
                if q.is_normal() || a == 0. {
                    q * r
                } else {
                    a * (r / denom)
                }
            };
            *v = (*v - correction(hi, factor)) - correction(lo, low);
        }
    }
}
