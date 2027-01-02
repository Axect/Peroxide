//! # Ordinary Differential Equation (ODE) Solvers
//!
//! This module provides traits and structs for solving ordinary differential equations (ODEs).
//!
//! ## Overview
//!
//! - `ODEProblem`: Trait for defining an ODE problem.
//! - `ODEIntegrator`: Trait for ODE integrators.
//! - `ODESolver`: Trait for ODE solvers.
//! - `ODEError`: Enum for ODE errors.
//!   - `ReachedMaxStepIter`: Reached maximum number of steps per step. (internal error)
//!   - `ConstraintViolation(f64, Vec<f64>, Vec<f64>)`: Constraint violation. (user-defined error)
//!   - ODE uses `anyhow` for error handling. So, you can customize your errors.
//!
//! ## Available integrators
//!
//! - **Explicit**
//!   - Ralston's 3rd order (RALS3)
//!   - Runge-Kutta 4th order (RK4)
//!   - Ralston's 4th order (RALS4)
//!   - Runge-Kutta 5th order (RK5)
//! - **Embedded**
//!   - Bogacki-Shampine 2/3rd order (BS23)
//!   - Runge-Kutta-Fehlberg 4/5th order (RKF45)
//!   - Dormand-Prince 4/5th order (DP45)
//!   - Tsitouras 4/5th order (TSIT45)
//!   - Runge-Kutta-Fehlberg 7/8th order (RKF78)
//! - **Implicit**
//!   - Gauss-Legendre 4th order (GL4)
//!
//! ## Available solvers
//!
//! - `BasicODESolver`: A basic ODE solver using a specified integrator.
//!
//! You can implement your own ODE solver by implementing the `ODESolver` trait.
//!
//! ## Example
//!
//! ```no_run
//! use peroxide::fuga::*;
//!
//! fn main() -> Result<(), Box<dyn Error>> {
//!     // Same as : let rkf = RKF45::new(1e-4, 0.9, 1e-6, 1e-1, 100);
//!     let rkf = RKF45 {
//!         tol: 1e-6,
//!         safety_factor: 0.9,
//!         min_step_size: 1e-6,
//!         max_step_size: 1e-1,
//!         max_step_iter: 100,
//!     };
//!     let basic_ode_solver = BasicODESolver::new(rkf);
//!     let initial_conditions = vec![1f64];
//!     let (t_vec, y_vec) = basic_ode_solver.solve(
//!         &Test,
//!         (0f64, 10f64),
//!         0.01,
//!         &initial_conditions,
//!     )?;
//!     let y_vec: Vec<f64> = y_vec.into_iter().flatten().collect();
//!     println!("{}", y_vec.len());
//!
//! #   #[cfg(feature = "plot")]
//! #   {
//!     let mut plt = Plot2D::new();
//!     plt
//!         .set_domain(t_vec)
//!         .insert_image(y_vec)
//!         .set_xlabel(r"$t$")
//!         .set_ylabel(r"$y$")
//!         .set_style(PlotStyle::Nature)
//!         .tight_layout()
//!         .set_dpi(600)
//!         .set_path("example_data/rkf45_test.png")
//!         .savefig()?;
//! #   }
//!     Ok(())
//! }
//!
//! // Extremely customizable struct
//! struct Test;
//!
//! impl ODEProblem for Test {
//!     fn rhs(&self, t: f64, y: &[f64], dy: &mut [f64]) -> anyhow::Result<()> {
//!         Ok(dy[0] = (5f64 * t.powi(2) - y[0]) / (t + y[0]).exp())
//!     }
//! }
//! ```

use crate::structure::matrix::{gemv, gevm, Matrix};
use crate::util::non_macro::eye;
use anyhow::{bail, Result};

/// Trait for defining an ODE problem.
///
/// Implement this trait to define your own ODE problem.
///
/// # Example
///
/// ```
/// use peroxide::fuga::*;
///
/// struct MyODEProblem;
///
/// impl ODEProblem for MyODEProblem {
///     fn rhs(&self, t: f64, y: &[f64], dy: &mut [f64]) -> anyhow::Result<()> {
///         dy[0] = -0.5 * y[0];
///         dy[1] = y[0] - y[1];
///         Ok(())
///     }
/// }
/// ```
pub trait ODEProblem {
    fn rhs(&self, t: f64, y: &[f64], dy: &mut [f64]) -> Result<()>;
}

/// Trait for ODE integrators.
///
/// Implement this trait to define your own ODE integrator.
pub trait ODEIntegrator {
    /// Advance `y` by one step and return the step size for the next step.
    ///
    /// An adaptive integrator can advance `y` by less than `dt`. Use `step_with_size` to get the
    /// step size that was used.
    fn step<P: ODEProblem>(&self, problem: &P, t: f64, y: &mut [f64], dt: f64) -> Result<f64>;

    /// Same as `step`, but return the step size that was used and the step size for the next step.
    ///
    /// The default implementation assumes that `step` advances `y` by `dt`. Override it if your
    /// integrator can use a different step size.
    fn step_with_size<P: ODEProblem>(
        &self,
        problem: &P,
        t: f64,
        y: &mut [f64],
        dt: f64,
    ) -> Result<(f64, f64)> {
        let dt_next = self.step(problem, t, y, dt)?;
        Ok((dt, dt_next))
    }

    /// Create a reusable step function with the same contract as `step_with_size`.
    /// The default implementation supports existing custom integrators. Built-in
    /// Runge-Kutta methods keep scratch storage local to this function.
    fn stepper<'a, P: ODEProblem + 'a>(
        &'a self,
        problem: &'a P,
    ) -> impl FnMut(f64, &mut [f64], f64) -> Result<(f64, f64)> + 'a {
        move |t, y, dt| self.step_with_size(problem, t, y, dt)
    }
}

/// Enum for ODE errors.
///
/// # Variants
///
/// - `ReachedMaxStepIter`: Reached maximum number of steps per step. (internal error for integrator)
/// - `ConstraintViolation`: Constraint violation. (user-defined error)
///
/// If you define constraints in your problem, you can use this error to report constraint violations.
///
/// # Example
///
/// ```no_run
/// use peroxide::fuga::*;
///
/// struct ConstrainedProblem {
///     y_constraint: f64
/// }
///
/// impl ODEProblem for ConstrainedProblem {
///     fn rhs(&self, t: f64, y: &[f64], dy: &mut [f64]) -> anyhow::Result<()> {
///         if y[0] < self.y_constraint {
///             anyhow::bail!(ODEError::ConstraintViolation(t, y.to_vec(), dy.to_vec()));
///         } else {
///             // some function
///             Ok(())
///         }
///     }
/// }
/// ```
#[derive(Debug, Clone)]
pub enum ODEError {
    ConstraintViolation(f64, Vec<f64>, Vec<f64>), // t, y, dy
    ReachedMaxStepIter,
}

impl std::fmt::Display for ODEError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ODEError::ConstraintViolation(t, y, dy) => write!(
                f,
                "Constraint violation at t = {}, y = {:?}, dy = {:?}",
                t, y, dy
            ),
            ODEError::ReachedMaxStepIter => write!(f, "Reached maximum number of steps per step"),
        }
    }
}

/// Trait for ODE solvers.
///
/// Implement this trait to define your own ODE solver.
pub trait ODESolver {
    fn solve<P: ODEProblem>(
        &self,
        problem: &P,
        t_span: (f64, f64),
        dt: f64,
        initial_conditions: &[f64],
    ) -> Result<(Vec<f64>, Vec<Vec<f64>>)>;
}

/// A basic ODE solver using a specified integrator.
///
/// Integrates forward over a finite, nondecreasing interval. For a nonempty
/// interval the initial step must be positive and finite. The last trial is
/// shortened if needed so the final sample is at the requested endpoint.
/// A step that cannot advance the clock, or whose clock increment differs
/// from the integration step by more than `sqrt(f64::EPSILON)` in relative
/// terms, returns an error. Shift the time origin for very large timestamps.
///
/// # Example
///
/// ```
/// use peroxide::fuga::*;
///
/// fn main() -> Result<(), Box<dyn Error>> {
///     let initial_conditions = vec![1f64];
///     let rkf = RKF45::new(1e-4, 0.9, 1e-6, 1e-1, 100);
///     let basic_ode_solver = BasicODESolver::new(rkf);
///     let (t_vec, y_vec) = basic_ode_solver.solve(
///         &Test,
///         (0f64, 10f64),
///         0.01,
///         &initial_conditions,
///     )?;
///     let y_vec: Vec<f64> = y_vec.into_iter().flatten().collect();
///
///     Ok(())
/// }
///
/// struct Test;
///
/// impl ODEProblem for Test {
///     fn rhs(&self, t: f64, y: &[f64], dy: &mut [f64]) -> anyhow::Result<()> {
///         dy[0] = (5f64 * t.powi(2) - y[0]) / (t + y[0]).exp();
///         Ok(())
///     }
/// }
/// ```
pub struct BasicODESolver<I: ODEIntegrator> {
    integrator: I,
}

impl<I: ODEIntegrator> BasicODESolver<I> {
    pub fn new(integrator: I) -> Self {
        Self { integrator }
    }
}

fn check_clock(t: f64, h: f64) -> Result<()> {
    let elapsed = (t + h) - t;
    if !elapsed.is_finite() || elapsed <= 0. || (elapsed - h).abs() > h * f64::EPSILON.sqrt() {
        bail!("ODE clock cannot resolve step {} at t = {}", h, t);
    }
    Ok(())
}

impl<I: ODEIntegrator> ODESolver for BasicODESolver<I> {
    fn solve<P: ODEProblem>(
        &self,
        problem: &P,
        t_span: (f64, f64),
        dt: f64,
        initial_conditions: &[f64],
    ) -> Result<(Vec<f64>, Vec<Vec<f64>>)> {
        solve_steps(
            self.integrator.stepper(problem),
            t_span,
            dt,
            initial_conditions,
        )
    }
}

fn solve_steps(
    mut step: impl FnMut(f64, &mut [f64], f64) -> Result<(f64, f64)>,
    t_span: (f64, f64),
    dt: f64,
    initial_conditions: &[f64],
) -> Result<(Vec<f64>, Vec<Vec<f64>>)> {
    let (mut t, end) = t_span;
    if !t.is_finite() || !end.is_finite() || end < t {
        bail!("BasicODESolver requires a finite forward interval");
    }
    let mut dt = dt;
    let mut y = initial_conditions.to_vec();
    let mut t_vec = vec![t];
    let mut y_vec = vec![y.clone()];

    while t < end {
        if !dt.is_finite() || dt <= 0. {
            bail!("ODE step size must be positive and finite");
        }
        let mut trial = dt.min(end - t);
        // Subtraction across zero can round the remaining distance up.
        // Reduce the positive trial by one ULP before evaluating the RHS.
        if t + trial > end {
            trial = f64::from_bits(trial.to_bits() - 1);
        }
        check_clock(t, trial)?;
        let (dt_used, dt_next) = step(t, &mut y, trial)?;
        if !(dt_used > 0. && dt_used <= trial) {
            bail!("invalid accepted step {} at t = {}", dt_used, t);
        }
        if dt_used != trial {
            check_clock(t, dt_used)?;
        }
        t += dt_used;
        t_vec.push(t);
        y_vec.push(y.clone());
        dt = dt_next;
    }

    Ok((t_vec, y_vec))
}

impl<B: ButcherTableau> BasicODESolver<B> {
    /// Solve with first-same-as-last (FSAL) derivative reuse. Only use this
    /// for a deterministic RHS without side effects: retries reuse the first
    /// derivative and each accepted step seeds the next one. Regular `solve`
    /// preserves the original number and order of calls.
    ///
    /// Returns an error for a non-FSAL tableau. Built-in RK5, BS23, DP45 and
    /// TSIT45 support FSAL.
    pub fn solve_with_fsal<P: ODEProblem>(
        &self,
        problem: &P,
        t_span: (f64, f64),
        dt: f64,
        initial_conditions: &[f64],
    ) -> Result<(Vec<f64>, Vec<Vec<f64>>)> {
        let n = B::C.len();
        if n < 2
            || B::C[0] != 0.
            || B::C[n - 1] != 1.
            || B::BU.len() != n
            || B::BU[n - 1] != 0.
            || B::A.len() != n
            || B::A[n - 1] != &B::BU[..n - 1]
        {
            bail!("this Runge-Kutta tableau does not support FSAL");
        }
        let mut work = RkBuffer::default();
        solve_steps(
            |t, y, h| work.advance(&self.integrator, problem, t, y, h, true),
            t_span,
            dt,
            initial_conditions,
        )
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  Butcher Tableau
// └─────────────────────────────────────────────────────────┘
/// Trait for Butcher tableau
///
/// ```text
/// C | A
/// - - -
///   | BU (Coefficient for update)
///   | BE (Coefficient for estimate error)
/// ```
///
/// # References
///
/// - J. R. Dormand and P. J. Prince, _A family of embedded Runge-Kutta formulae_, J. Comp. Appl. Math., 6(1), 19-26, 1980.
/// - Wikipedia: [List of Runge-Kutta methods](https://en.wikipedia.org/wiki/List_of_Runge%E2%80%93Kutta_methods)
pub trait ButcherTableau {
    const C: &'static [f64];
    const A: &'static [&'static [f64]];
    const BU: &'static [f64];
    const BE: &'static [f64];

    fn tol(&self) -> f64 {
        unimplemented!()
    }

    fn safety_factor(&self) -> f64 {
        unimplemented!()
    }

    fn max_step_size(&self) -> f64 {
        unimplemented!()
    }

    fn min_step_size(&self) -> f64 {
        unimplemented!()
    }

    fn max_step_iter(&self) -> usize {
        unimplemented!()
    }

    /// Order of the lower-order solution for adaptive step size control.
    /// The exponent `1/(order+1)` is used in the step size formula.
    fn order(&self) -> usize {
        4
    }
}

impl<BU: ButcherTableau> ODEIntegrator for BU {
    fn step<P: ODEProblem>(&self, problem: &P, t: f64, y: &mut [f64], dt: f64) -> Result<f64> {
        let (_, dt_next) = self.step_with_size(problem, t, y, dt)?;
        Ok(dt_next)
    }

    fn step_with_size<P: ODEProblem>(
        &self,
        problem: &P,
        t: f64,
        y: &mut [f64],
        dt: f64,
    ) -> Result<(f64, f64)> {
        RkBuffer::default().advance(self, problem, t, y, dt, false)
    }

    fn stepper<'a, P: ODEProblem + 'a>(
        &'a self,
        problem: &'a P,
    ) -> impl FnMut(f64, &mut [f64], f64) -> Result<(f64, f64)> + 'a {
        let mut work = RkBuffer::default();
        move |t, y, dt| work.advance(self, problem, t, y, dt, false)
    }
}

#[derive(Default)]
struct RkBuffer {
    data: Vec<f64>,
    first_ready: bool,
}

// Accumulate contiguous stages in tableau order for each component.
fn weighted_sum(out: &mut [f64], stages: &[f64], weights: &[f64]) {
    // Tiny systems fit in registers. Avoid repeated passes over short slices.
    if out.len() <= 4 {
        let n = out.len();
        for (i, sum) in out.iter_mut().enumerate() {
            *sum = 0.;
            for j in 0..stages.len() / n {
                *sum += weights[j] * stages[j * n + i];
            }
        }
        return;
    }
    out.fill(0.);
    for (j, stage) in stages.chunks_exact(out.len().max(1)).enumerate() {
        let w = weights[j];
        for (sum, &k) in out.iter_mut().zip(stage) {
            *sum += w * k;
        }
    }
}

impl RkBuffer {
    fn advance<B: ButcherTableau, P: ODEProblem>(
        &mut self,
        method: &B,
        problem: &P,
        t: f64,
        y: &mut [f64],
        mut dt: f64,
        fsal: bool,
    ) -> Result<(f64, f64)> {
        let n = y.len();
        let count = B::C.len();
        let adaptive = !B::BE.is_empty();
        if adaptive {
            if !(method.tol().is_finite()
                && method.tol() > 0.
                && method.safety_factor().is_finite()
                && method.safety_factor() > 0.
                && method.min_step_size() >= 0.
                && method.max_step_size() > 0.
                && method.min_step_size() <= method.max_step_size()
                && method.max_step_size().is_finite()
                && dt.is_finite()
                && dt > 0.)
            {
                bail!("invalid adaptive step size or controller settings");
            }
            dt = dt.min(method.max_step_size());
        }

        self.data.resize(
            (count + 1).checked_mul(n).expect("RK workspace too large"),
            0.,
        );
        let (temp, stages) = self.data.split_at_mut(n);
        let mut retries = 0;
        loop {
            let first = usize::from(fsal && self.first_ready);
            for stage in first..count {
                let (previous, rest) = stages.split_at_mut(stage * n);
                // Single-stage tableaus can omit the empty first row of A.
                let weights = if previous.is_empty() {
                    &[][..]
                } else {
                    B::A[stage]
                };
                let dest = &mut rest[..n];
                if n == 1 {
                    let mut sum = 0.;
                    for (j, &k) in previous.iter().enumerate() {
                        sum += weights[j] * k;
                    }
                    temp[0] = y[0] + dt * sum;
                    dest[0] = 0.;
                } else {
                    weighted_sum(temp, previous, weights);
                    for (v, &yi) in temp.iter_mut().zip(y.iter()) {
                        *v = yi + dt * *v;
                    }
                    dest.fill(0.);
                }
                problem.rhs(t + dt * B::C[stage], temp, dest)?;
            }
            let mut next = dt;
            if adaptive {
                let mut error = 0f64;
                for i in 0..n {
                    let mut s = 0.;
                    for j in 0..count {
                        s += (B::BU[j] - B::BE[j]) * stages[j * n + i];
                    }
                    let estimate = dt * s.abs();
                    if !estimate.is_finite() {
                        bail!("non-finite Runge-Kutta error estimate at t = {}", t);
                    }
                    error = error.max(estimate);
                }
                next = if error == 0. {
                    method.max_step_size()
                } else {
                    let factor = (method.tol() / error).powf(1. / (method.order() as f64 + 1.));
                    (method.safety_factor() * dt * factor)
                        .clamp(method.min_step_size(), method.max_step_size())
                };
                if !next.is_finite() || next <= 0. {
                    bail!("adaptive controller produced an invalid next step");
                }
                if error >= method.tol() {
                    retries += 1;
                    if retries >= method.max_step_iter() {
                        bail!(ODEError::ReachedMaxStepIter);
                    }
                    if next >= dt {
                        bail!("rejected ODE step cannot be reduced further");
                    }
                    dt = next;
                    self.first_ready = fsal;
                    continue;
                }
            }
            if fsal {
                // The last stage already evaluated the accepted state. Store
                // that exact point, not a second sum with an extra zero term.
                y.copy_from_slice(temp);
                stages.copy_within((count - 1) * n.., 0);
                self.first_ready = true;
            } else {
                weighted_sum(temp, stages, B::BU);
                for (yi, &s) in y.iter_mut().zip(temp.iter()) {
                    *yi += dt * s;
                }
            }
            return Ok((dt, next));
        }
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  Runge-Kutta
// └─────────────────────────────────────────────────────────┘
/// Ralston's 3rd order integrator
///
/// This integrator uses the Ralston's 3rd order method to numerically integrate the ODE system.
/// In MATLAB, it is called `ode3`.
#[derive(Debug, Clone, Copy, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct RALS3;

impl ButcherTableau for RALS3 {
    const C: &'static [f64] = &[0.0, 0.5, 0.75];
    const A: &'static [&'static [f64]] = &[&[], &[0.5], &[0.0, 0.75]];
    const BU: &'static [f64] = &[2.0 / 9.0, 1.0 / 3.0, 4.0 / 9.0];
    const BE: &'static [f64] = &[];
}

/// Runge-Kutta 4th order integrator.
///
/// This integrator uses the classical 4th order Runge-Kutta method to numerically integrate the ODE system.
/// It calculates four intermediate values (k1, k2, k3, k4) to estimate the next step solution.
#[derive(Debug, Clone, Copy, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct RK4;

impl ButcherTableau for RK4 {
    const C: &'static [f64] = &[0.0, 0.5, 0.5, 1.0];
    const A: &'static [&'static [f64]] = &[&[], &[0.5], &[0.0, 0.5], &[0.0, 0.0, 1.0]];
    const BU: &'static [f64] = &[1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0];
    const BE: &'static [f64] = &[];
}

/// Ralston's 4th order integrator.
///
/// This fourth order method is known as minimum truncation error RK4.
#[derive(Debug, Clone, Copy, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct RALS4;

impl ButcherTableau for RALS4 {
    const C: &'static [f64] = &[0.0, 0.4, 0.45573725, 1.0];
    const A: &'static [&'static [f64]] = &[
        &[],
        &[0.4],
        &[0.29697761, 0.15875964],
        &[0.21810040, -3.05096516, 3.83286476],
    ];
    const BU: &'static [f64] = &[0.17476028, -0.55148066, 1.20553560, 0.17118478];
    const BE: &'static [f64] = &[];
}

/// Runge-Kutta 5th order integrator
///
/// This integrator uses the 5th order Runge-Kutta method to numerically integrate the ODE system.
#[derive(Debug, Clone, Copy, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct RK5;

impl ButcherTableau for RK5 {
    const C: &'static [f64] = &[0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0];
    const A: &'static [&'static [f64]] = &[
        &[],
        &[0.2],
        &[0.075, 0.225],
        &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
        &[
            19372.0 / 6561.0,
            -25360.0 / 2187.0,
            64448.0 / 6561.0,
            -212.0 / 729.0,
        ],
        &[
            9017.0 / 3168.0,
            -355.0 / 33.0,
            46732.0 / 5247.0,
            49.0 / 176.0,
            -5103.0 / 18656.0,
        ],
        &[
            35.0 / 384.0,
            0.0,
            500.0 / 1113.0,
            125.0 / 192.0,
            -2187.0 / 6784.0,
            11.0 / 84.0,
        ],
    ];
    const BU: &'static [f64] = &[
        35.0 / 384.0,
        0.0,
        500.0 / 1113.0,
        125.0 / 192.0,
        -2187.0 / 6784.0,
        11.0 / 84.0,
        0.0,
    ];
    const BE: &'static [f64] = &[];
}

// ┌─────────────────────────────────────────────────────────┐
//  Embedded Runge-Kutta
// └─────────────────────────────────────────────────────────┘
/// Bogacki-Shampine 3(2) method
///
/// This method is known as `ode23` in MATLAB.
///
/// # Member variables
///
/// - `tol`: The tolerance for the estimated error.
/// - `safety_factor`: The safety factor for the step size adjustment.
/// - `min_step_size`: The minimum step size.
/// - `max_step_size`: The maximum step size.
/// - `max_step_iter`: The maximum number of iterations per step.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct BS23 {
    pub tol: f64,
    pub safety_factor: f64,
    pub min_step_size: f64,
    pub max_step_size: f64,
    pub max_step_iter: usize,
}

impl Default for BS23 {
    fn default() -> Self {
        Self {
            tol: 1e-3,
            safety_factor: 0.9,
            min_step_size: 1e-6,
            max_step_size: 1e-1,
            max_step_iter: 100,
        }
    }
}

impl BS23 {
    pub fn new(
        tol: f64,
        safety_factor: f64,
        min_step_size: f64,
        max_step_size: f64,
        max_step_iter: usize,
    ) -> Self {
        Self {
            tol,
            safety_factor,
            min_step_size,
            max_step_size,
            max_step_iter,
        }
    }
}

impl ButcherTableau for BS23 {
    const C: &'static [f64] = &[0.0, 0.5, 0.75, 1.0];
    const A: &'static [&'static [f64]] = &[
        &[],
        &[0.5],
        &[0.0, 0.75],
        &[2.0 / 9.0, 1.0 / 3.0, 4.0 / 9.0],
    ];
    const BU: &'static [f64] = &[2.0 / 9.0, 1.0 / 3.0, 4.0 / 9.0, 0.0];
    const BE: &'static [f64] = &[7.0 / 24.0, 0.25, 1.0 / 3.0, 0.125];

    fn tol(&self) -> f64 {
        self.tol
    }
    fn safety_factor(&self) -> f64 {
        self.safety_factor
    }
    fn min_step_size(&self) -> f64 {
        self.min_step_size
    }
    fn max_step_size(&self) -> f64 {
        self.max_step_size
    }
    fn max_step_iter(&self) -> usize {
        self.max_step_iter
    }
    fn order(&self) -> usize {
        2
    }
}

/// Runge-Kutta-Fehlberg 4/5th order integrator.
///
/// This integrator uses the Runge-Kutta-Fehlberg method, which is an adaptive step size integrator.
/// It calculates six intermediate values (k1, k2, k3, k4, k5, k6) to estimate the next step solution and the error.
/// The step size is automatically adjusted based on the estimated error to maintain the desired tolerance.
///
/// # Member variables
///
/// - `tol`: The tolerance for the estimated error.
/// - `safety_factor`: The safety factor for the step size adjustment.
/// - `min_step_size`: The minimum step size.
/// - `max_step_size`: The maximum step size.
/// - `max_step_iter`: The maximum number of iterations per step.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct RKF45 {
    pub tol: f64,
    pub safety_factor: f64,
    pub min_step_size: f64,
    pub max_step_size: f64,
    pub max_step_iter: usize,
}

impl Default for RKF45 {
    fn default() -> Self {
        Self {
            tol: 1e-6,
            safety_factor: 0.9,
            min_step_size: 1e-6,
            max_step_size: 1e-1,
            max_step_iter: 100,
        }
    }
}

impl RKF45 {
    pub fn new(
        tol: f64,
        safety_factor: f64,
        min_step_size: f64,
        max_step_size: f64,
        max_step_iter: usize,
    ) -> Self {
        Self {
            tol,
            safety_factor,
            min_step_size,
            max_step_size,
            max_step_iter,
        }
    }
}

impl ButcherTableau for RKF45 {
    const C: &'static [f64] = &[0.0, 1.0 / 4.0, 3.0 / 8.0, 12.0 / 13.0, 1.0, 1.0 / 2.0];
    const A: &'static [&'static [f64]] = &[
        &[],
        &[0.25],
        &[3.0 / 32.0, 9.0 / 32.0],
        &[1932.0 / 2197.0, -7200.0 / 2197.0, 7296.0 / 2197.0],
        &[439.0 / 216.0, -8.0, 3680.0 / 513.0, -845.0 / 4104.0],
        &[
            -8.0 / 27.0,
            2.0,
            -3544.0 / 2565.0,
            1859.0 / 4104.0,
            -11.0 / 40.0,
        ],
    ];
    const BU: &'static [f64] = &[
        16.0 / 135.0,
        0.0,
        6656.0 / 12825.0,
        28561.0 / 56430.0,
        -9.0 / 50.0,
        2.0 / 55.0,
    ];
    const BE: &'static [f64] = &[
        25.0 / 216.0,
        0.0,
        1408.0 / 2565.0,
        2197.0 / 4104.0,
        -1.0 / 5.0,
        0.0,
    ];

    fn tol(&self) -> f64 {
        self.tol
    }
    fn safety_factor(&self) -> f64 {
        self.safety_factor
    }
    fn min_step_size(&self) -> f64 {
        self.min_step_size
    }
    fn max_step_size(&self) -> f64 {
        self.max_step_size
    }
    fn max_step_iter(&self) -> usize {
        self.max_step_iter
    }
}

/// Dormand-Prince 5(4) method
///
/// This is an adaptive step size integrator based on a 5th order Runge-Kutta method with
/// 4th order embedded error estimation.
///
/// # Member variables
///
/// - `tol`: The tolerance for the estimated error.
/// - `safety_factor`: The safety factor for the step size adjustment.
/// - `min_step_size`: The minimum step size.
/// - `max_step_size`: The maximum step size.
/// - `max_step_iter`: The maximum number of iterations per step.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct DP45 {
    pub tol: f64,
    pub safety_factor: f64,
    pub min_step_size: f64,
    pub max_step_size: f64,
    pub max_step_iter: usize,
}

impl Default for DP45 {
    fn default() -> Self {
        Self {
            tol: 1e-6,
            safety_factor: 0.9,
            min_step_size: 1e-6,
            max_step_size: 1e-1,
            max_step_iter: 100,
        }
    }
}

impl DP45 {
    pub fn new(
        tol: f64,
        safety_factor: f64,
        min_step_size: f64,
        max_step_size: f64,
        max_step_iter: usize,
    ) -> Self {
        Self {
            tol,
            safety_factor,
            min_step_size,
            max_step_size,
            max_step_iter,
        }
    }
}

impl ButcherTableau for DP45 {
    const C: &'static [f64] = &[0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0];
    const A: &'static [&'static [f64]] = &[
        &[],
        &[0.2],
        &[0.075, 0.225],
        &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
        &[
            19372.0 / 6561.0,
            -25360.0 / 2187.0,
            64448.0 / 6561.0,
            -212.0 / 729.0,
        ],
        &[
            9017.0 / 3168.0,
            -355.0 / 33.0,
            46732.0 / 5247.0,
            49.0 / 176.0,
            -5103.0 / 18656.0,
        ],
        &[
            35.0 / 384.0,
            0.0,
            500.0 / 1113.0,
            125.0 / 192.0,
            -2187.0 / 6784.0,
            11.0 / 84.0,
        ],
    ];
    const BU: &'static [f64] = &[
        35.0 / 384.0,
        0.0,
        500.0 / 1113.0,
        125.0 / 192.0,
        -2187.0 / 6784.0,
        11.0 / 84.0,
        0.0,
    ];
    const BE: &'static [f64] = &[
        5179.0 / 57600.0,
        0.0,
        7571.0 / 16695.0,
        393.0 / 640.0,
        -92097.0 / 339200.0,
        187.0 / 2100.0,
        1.0 / 40.0,
    ];

    fn tol(&self) -> f64 {
        self.tol
    }
    fn safety_factor(&self) -> f64 {
        self.safety_factor
    }
    fn min_step_size(&self) -> f64 {
        self.min_step_size
    }
    fn max_step_size(&self) -> f64 {
        self.max_step_size
    }
    fn max_step_iter(&self) -> usize {
        self.max_step_iter
    }
}

/// Tsitouras 5(4) method
///
/// This is an adaptive step size integrator based on a 5th order Runge-Kutta method with
/// 4th order embedded error estimation, using the coefficients from Tsitouras (2011).
///
/// # Member variables
///
/// - `tol`: The tolerance for the estimated error.
/// - `safety_factor`: The safety factor for the step size adjustment.
/// - `min_step_size`: The minimum step size.
/// - `max_step_size`: The maximum step size.
/// - `max_step_iter`: The maximum number of iterations per step.
///
/// # References
///
/// - Ch. Tsitouras, Comput. Math. Appl. 62 (2011) 770-780.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct TSIT45 {
    pub tol: f64,
    pub safety_factor: f64,
    pub min_step_size: f64,
    pub max_step_size: f64,
    pub max_step_iter: usize,
}

impl Default for TSIT45 {
    fn default() -> Self {
        Self {
            tol: 1e-6,
            safety_factor: 0.9,
            min_step_size: 1e-6,
            max_step_size: 1e-1,
            max_step_iter: 100,
        }
    }
}

impl TSIT45 {
    pub fn new(
        tol: f64,
        safety_factor: f64,
        min_step_size: f64,
        max_step_size: f64,
        max_step_iter: usize,
    ) -> Self {
        Self {
            tol,
            safety_factor,
            min_step_size,
            max_step_size,
            max_step_iter,
        }
    }
}

impl ButcherTableau for TSIT45 {
    const C: &'static [f64] = &[0.0, 0.161, 0.327, 0.9, 0.9800255409045097, 1.0, 1.0];
    const A: &'static [&'static [f64]] = &[
        &[],
        &[Self::C[1]],
        &[Self::C[2] - 0.335480655492357, 0.335480655492357],
        &[
            Self::C[3] - (-6.359448489975075 + 4.362295432869581),
            -6.359448489975075,
            4.362295432869581,
        ],
        &[
            Self::C[4] - (-11.74888356406283 + 7.495539342889836 - 0.09249506636175525),
            -11.74888356406283,
            7.495539342889836,
            -0.09249506636175525,
        ],
        &[
            Self::C[5]
                - (-12.92096931784711 + 8.159367898576159
                    - 0.0715849732814010
                    - 0.02826905039406838),
            -12.92096931784711,
            8.159367898576159,
            -0.0715849732814010,
            -0.02826905039406838,
        ],
        &[
            Self::BU[0],
            Self::BU[1],
            Self::BU[2],
            Self::BU[3],
            Self::BU[4],
            Self::BU[5],
        ],
    ];
    const BU: &'static [f64] = &[
        0.09646076681806523,
        0.01,
        0.4798896504144996,
        1.379008574103742,
        -3.290069515436081,
        2.324710524099774,
        0.0,
    ];
    // Tsitouras gives the coefficients of the error estimate, BU - BE
    const BE: &'static [f64] = &[
        Self::BU[0] - 0.001780011052226,
        Self::BU[1] - 0.000816434459657,
        Self::BU[2] + 0.007880878010262,
        Self::BU[3] - 0.144711007173263,
        Self::BU[4] + 0.582357165452555,
        Self::BU[5] - 0.458082105929187,
        Self::BU[6] + 1.0 / 66.0,
    ];

    fn tol(&self) -> f64 {
        self.tol
    }
    fn safety_factor(&self) -> f64 {
        self.safety_factor
    }
    fn min_step_size(&self) -> f64 {
        self.min_step_size
    }
    fn max_step_size(&self) -> f64 {
        self.max_step_size
    }
    fn max_step_iter(&self) -> usize {
        self.max_step_iter
    }
}

/// Runge-Kutta-Fehlberg 7/8th order integrator.
///
/// This integrator uses the Runge-Kutta-Fehlberg 7(8) method, an adaptive step size integrator.
/// It evaluates f(x,y) thirteen times per step, using embedded 7th and 8th order
/// Runge-Kutta estimates to estimate the solution and the error.
/// The 7th order solution is propagated, and the difference between the 8th and 7th
/// order solutions is used for error estimation and step size control.
///
/// # Member variables
///
/// - `tol`: The tolerance for the estimated error.
/// - `safety_factor`: The safety factor for the step size adjustment.
/// - `min_step_size`: The minimum step size.
/// - `max_step_size`: The maximum step size.
/// - `max_step_iter`: The maximum number of iterations per step.
///
/// # References
/// - Meysam Mahooti (2025). [Runge-Kutta-Fehlberg (RKF78)](https://www.mathworks.com/matlabcentral/fileexchange/61130-runge-kutta-fehlberg-rkf78), MATLAB Central File Exchange.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct RKF78 {
    pub tol: f64,
    pub safety_factor: f64,
    pub min_step_size: f64,
    pub max_step_size: f64,
    pub max_step_iter: usize,
}

impl Default for RKF78 {
    fn default() -> Self {
        Self {
            tol: 1e-7, // Higher precision default for a higher-order method
            safety_factor: 0.9,
            min_step_size: 1e-10, // Smaller min step for higher order
            max_step_size: 1e-1,
            max_step_iter: 100,
        }
    }
}

impl RKF78 {
    pub fn new(
        tol: f64,
        safety_factor: f64,
        min_step_size: f64,
        max_step_size: f64,
        max_step_iter: usize,
    ) -> Self {
        Self {
            tol,
            safety_factor,
            min_step_size,
            max_step_size,
            max_step_iter,
        }
    }
}

impl ButcherTableau for RKF78 {
    const C: &'static [f64] = &[
        0.0,
        2.0 / 27.0,
        1.0 / 9.0,
        1.0 / 6.0,
        5.0 / 12.0,
        1.0 / 2.0,
        5.0 / 6.0,
        1.0 / 6.0,
        2.0 / 3.0,
        1.0 / 3.0,
        1.0,
        0.0, // k12 is evaluated at x[i]
        1.0, // k13 is evaluated at x[i]+h
    ];

    const A: &'static [&'static [f64]] = &[
        // k1
        &[],
        // k2
        &[2.0 / 27.0],
        // k3
        &[1.0 / 36.0, 3.0 / 36.0],
        // k4
        &[1.0 / 24.0, 0.0, 3.0 / 24.0],
        // k5
        &[20.0 / 48.0, 0.0, -75.0 / 48.0, 75.0 / 48.0],
        // k6
        &[1.0 / 20.0, 0.0, 0.0, 5.0 / 20.0, 4.0 / 20.0],
        // k7
        &[
            -25.0 / 108.0,
            0.0,
            0.0,
            125.0 / 108.0,
            -260.0 / 108.0,
            250.0 / 108.0,
        ],
        // k8
        &[
            31.0 / 300.0,
            0.0,
            0.0,
            0.0,
            61.0 / 225.0,
            -2.0 / 9.0,
            13.0 / 900.0,
        ],
        // k9
        &[
            2.0,
            0.0,
            0.0,
            -53.0 / 6.0,
            704.0 / 45.0,
            -107.0 / 9.0,
            67.0 / 90.0,
            3.0,
        ],
        // k10
        &[
            -91.0 / 108.0,
            0.0,
            0.0,
            23.0 / 108.0,
            -976.0 / 135.0,
            311.0 / 54.0,
            -19.0 / 60.0,
            17.0 / 6.0,
            -1.0 / 12.0,
        ],
        // k11
        &[
            2383.0 / 4100.0,
            0.0,
            0.0,
            -341.0 / 164.0,
            4496.0 / 1025.0,
            -301.0 / 82.0,
            2133.0 / 4100.0,
            45.0 / 82.0,
            45.0 / 164.0,
            18.0 / 41.0,
        ],
        // k12
        &[
            3.0 / 205.0,
            0.0,
            0.0,
            0.0,
            0.0,
            -6.0 / 41.0,
            -3.0 / 205.0,
            -3.0 / 41.0,
            3.0 / 41.0,
            6.0 / 41.0,
            0.0,
        ],
        // k13
        &[
            -1777.0 / 4100.0,
            0.0,
            0.0,
            -341.0 / 164.0,
            4496.0 / 1025.0,
            -289.0 / 82.0,
            2193.0 / 4100.0,
            51.0 / 82.0,
            33.0 / 164.0,
            12.0 / 41.0,
            0.0,
            1.0,
        ],
    ];

    // Coefficients for the 8th order solution (propagated via local extrapolation)
    const BU: &'static [f64] = &[
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        34.0 / 105.0,
        9.0 / 35.0,
        9.0 / 35.0,
        9.0 / 280.0,
        9.0 / 280.0,
        0.0,
        41.0 / 840.0,
        41.0 / 840.0,
    ];

    // Synthetic coefficients for error estimation
    // BU - BE yields the Fehlberg error formula: 41/840 * (k1 + k11 - k12 - k13)
    const BE: &'static [f64] = &[
        41.0 / 840.0,
        0.0,
        0.0,
        0.0,
        0.0,
        34.0 / 105.0,
        9.0 / 35.0,
        9.0 / 35.0,
        9.0 / 280.0,
        9.0 / 280.0,
        41.0 / 840.0,
        0.0,
        0.0,
    ];

    fn tol(&self) -> f64 {
        self.tol
    }
    fn safety_factor(&self) -> f64 {
        self.safety_factor
    }
    fn min_step_size(&self) -> f64 {
        self.min_step_size
    }
    fn max_step_size(&self) -> f64 {
        self.max_step_size
    }
    fn max_step_iter(&self) -> usize {
        self.max_step_iter
    }
    fn order(&self) -> usize {
        7
    }
}

// ┌─────────────────────────────────────────────────────────┐
//  Gauss-Legendre 4th order
// └─────────────────────────────────────────────────────────┘

// Correct coefficients for 4th-order Gauss-Legendre method
const SQRT3: f64 = 1.7320508075688772;
const C1: f64 = 0.5 - SQRT3 / 6.0;
const C2: f64 = 0.5 + SQRT3 / 6.0;
const A11: f64 = 0.25;
const A12: f64 = 0.25 - SQRT3 / 6.0;
const A21: f64 = 0.25 + SQRT3 / 6.0;
const A22: f64 = 0.25;
const B1: f64 = 0.5;
const B2: f64 = 0.5;

/// Enum for implicit solvers.
///
/// This enum defines the available implicit solvers for the Gauss-Legendre 4th order integrator.
/// Currently, there are two options: fixed-point iteration and Broyden's method.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub enum ImplicitSolver {
    FixedPoint,
    Broyden,
    //TrustRegion(f64, f64),
}

/// Gauss-Legendre 4th order integrator.
///
/// This integrator uses the 4th order Gauss-Legendre Runge-Kutta method, which is an implicit integrator.
/// It requires solving a system of nonlinear equations at each step, which is done using the specified implicit solver (e.g., fixed-point iteration).
/// The Gauss-Legendre method has better stability properties compared to explicit methods, especially for stiff ODEs.
///
/// # Member variables
///
/// - `solver`: The implicit solver to use.
/// - `tol`: Positive absolute tolerance for the maximum stage residual.
/// - `max_step_iter`: Maximum number of nonlinear iterations per step. Failure
///   to converge returns an error without advancing the state.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub struct GL4 {
    pub solver: ImplicitSolver,
    pub tol: f64,
    pub max_step_iter: usize,
}

impl Default for GL4 {
    fn default() -> Self {
        GL4 {
            solver: ImplicitSolver::FixedPoint,
            tol: 1e-8,
            max_step_iter: 100,
        }
    }
}

impl GL4 {
    pub fn new(solver: ImplicitSolver, tol: f64, max_step_iter: usize) -> Self {
        GL4 {
            solver,
            tol,
            max_step_iter,
        }
    }
}

impl ODEIntegrator for GL4 {
    fn step<P: ODEProblem>(&self, problem: &P, t: f64, y: &mut [f64], dt: f64) -> Result<f64> {
        GlBuffer::default().advance(self, problem, t, y, dt)
    }

    fn stepper<'a, P: ODEProblem + 'a>(
        &'a self,
        problem: &'a P,
    ) -> impl FnMut(f64, &mut [f64], f64) -> Result<(f64, f64)> + 'a {
        let mut work = GlBuffer::default();
        move |t, y, dt| {
            work.advance(self, problem, t, y, dt)?;
            Ok((dt, dt))
        }
    }
}

#[derive(Default)]
struct GlBuffer {
    data: Vec<f64>,
    inverse: Option<Matrix>,
}

impl GlBuffer {
    fn advance<P: ODEProblem>(
        &mut self,
        method: &GL4,
        problem: &P,
        t: f64,
        y: &mut [f64],
        dt: f64,
    ) -> Result<f64> {
        if !(method.tol.is_finite() && method.tol > 0.) || method.max_step_iter == 0 {
            bail!("GL4 requires a positive finite tolerance and iteration budget");
        }
        let n = y.len();
        let m = 2 * n;
        let blocks = match method.solver {
            ImplicitSolver::FixedPoint => 3,
            ImplicitSolver::Broyden => 7,
        };
        self.data
            .resize(m.checked_mul(blocks).expect("GL4 workspace too large"), 0.);
        let (stages, work) = self.data.split_at_mut(m);
        let (points, work) = work.split_at_mut(m);
        let (k1, k2) = stages.split_at_mut(n);
        k1.fill(0.);
        problem.rhs(t, y, k1)?;
        k2.copy_from_slice(k1);

        // Both solvers evaluate the same two stage points. Fixed point
        // iterates from the previous slopes; Broyden requests fresh output.
        let mut evaluate = |u: &[f64], out: &mut [f64]| -> Result<()> {
            let (k1, k2) = u.split_at(n);
            let (y1, y2) = points.split_at_mut(n);
            stage_points(y, dt, k1, k2, y1, y2);
            let (f1, f2) = out.split_at_mut(n);
            problem.rhs(t + C1 * dt, y1, f1)?;
            problem.rhs(t + C2 * dt, y2, f2)
        };
        match method.solver {
            ImplicitSolver::FixedPoint => {
                // Keep both RHS output slices in place. The copy preserves
                // the candidate whose residual we are about to check.
                for iteration in 0..=method.max_step_iter {
                    work.copy_from_slice(stages);
                    evaluate(work, stages)?;
                    if iteration > 0 && residual_converged(work, stages, method.tol) {
                        return Ok(finish_gl4(y, work, dt));
                    }
                }
                bail!(ODEError::ReachedMaxStepIter)
            }
            ImplicitSolver::Broyden => {
                let mut residual = |u: &[f64], f: &mut [f64]| -> Result<()> {
                    f.fill(0.);
                    evaluate(u, f)?;
                    for (v, &k) in f.iter_mut().zip(u) {
                        *v = k - *v;
                    }
                    Ok(())
                };
                let (mut f, work) = work.split_at_mut(m);
                let (mut next, work) = work.split_at_mut(m);
                let (delta, work) = work.split_at_mut(m);
                let (product, row) = work.split_at_mut(m);
                residual(stages, f)?;
                // Reuse storage, never the numerical Jacobian across steps.
                let inv = match &mut self.inverse {
                    Some(inv) if inv.row == m => {
                        inv.data.fill(0.);
                        for i in 0..m {
                            inv[(i, i)] = 1.;
                        }
                        inv
                    }
                    slot => slot.insert(eye(m)),
                };
                for iteration in 0..method.max_step_iter {
                    if m != 0 {
                        gemv(-1., inv, f, 0., delta);
                    }
                    for (k, &d) in stages.iter_mut().zip(delta.iter()) {
                        *k += d;
                    }
                    residual(stages, next)?;
                    if next.iter().all(|v| v.abs() < method.tol) {
                        return Ok(finish_gl4(y, stages, dt));
                    }
                    if iteration + 1 == method.max_step_iter {
                        break;
                    }

                    // Reuse the old residual for the secant difference.
                    for (old, &new) in f.iter_mut().zip(next.iter()) {
                        *old = new - *old;
                    }
                    gemv(1., inv, f, 0., product);
                    let max_abs = |v: &[f64]| v.iter().fold(0f64, |a, x| a.max(x.abs()));
                    let sx = max_abs(delta);
                    let sy = max_abs(product);
                    if sx == 0. || sy == 0. || !sx.is_finite() || !sy.is_finite() {
                        bail!("GL4 Broyden update broke down before convergence");
                    }
                    // Scale both sides before taking the inner product.
                    let mut denom = 0.;
                    for i in 0..m {
                        let correction = (delta[i] - product[i]) / sy;
                        delta[i] /= sx;
                        denom += delta[i] * (product[i] / sy);
                        product[i] = correction;
                    }
                    if !denom.is_finite() || denom.abs() <= f64::EPSILON * m as f64 {
                        bail!("GL4 Broyden update broke down before convergence");
                    }
                    gevm(1., delta, inv, 0., row);
                    // eye creates row-major storage. Apply the rank-one
                    // correction directly, without a second dense matrix.
                    for (dst, &v) in inv.data.chunks_exact_mut(m).zip(product.iter()) {
                        for (a, &b) in dst.iter_mut().zip(row.iter()) {
                            *a += v * b / denom;
                        }
                    }
                    std::mem::swap(&mut f, &mut next);
                }
                bail!(ODEError::ReachedMaxStepIter)
            }
        }
    }
}

// Separate slice arguments expose the disjoint output ranges to the vectorizer.
#[inline(never)]
fn stage_points(y: &[f64], dt: f64, k1: &[f64], k2: &[f64], y1: &mut [f64], y2: &mut [f64]) {
    let n = y.len();
    let (a, b) = (&k1[..n], &k2[..n]);
    let (p, q) = (&mut y1[..n], &mut y2[..n]);
    for i in 0..n {
        p[i] = y[i] + dt * (A11 * a[i] + A12 * b[i]);
        q[i] = y[i] + dt * (A21 * a[i] + A22 * b[i]);
    }
}

fn residual_converged(current: &[f64], next: &[f64], tol: f64) -> bool {
    // Reject early, but allow a branch-free reduction over the remaining
    // components when the first slope is already within tolerance.
    let mut pairs = current.iter().zip(next);
    let first = pairs.next().map_or(true, |(a, b)| (a - b).abs() < tol);
    first && pairs.fold(true, |ok, (a, b)| ok & ((a - b).abs() < tol))
}

fn finish_gl4(y: &mut [f64], stages: &[f64], dt: f64) -> f64 {
    let (k1, k2) = stages.split_at(y.len());
    let k2 = &k2[..y.len()];
    for i in 0..y.len() {
        y[i] += dt * (B1 * k1[i] + B2 * k2[i]);
    }
    dt
}
