//! To optimize parametric model (non-linear regression)
//!
//! ## `Optimizer` structure
//!
//! ### Declaration
//!
//! ```rust
//! extern crate peroxide;
//! use peroxide::fuga::*;
//! use std::collections::HashMap;
//!
//! pub struct Optimizer<F>
//! where F: Fn(&Vec<f64>, Vec<AD>) -> Option<Vec<AD>> {
//!     domain: Vec<f64>,
//!     observed: Vec<f64>,
//!     func: Box<F>,
//!     param: Vec<AD>,
//!     max_iter: usize,
//!     error: f64,
//!     method: OptMethod,
//!     option: HashMap<OptOption, bool>,
//!     hyperparams: HashMap<String, f64>,
//! }
//! ```
//!
//! ### Method (Should fill)
//!
//! * `new` : Declare new Optimizer. **Should be mutable**
//! * `set_init_param` : Input initial parameter
//! * `set_max_iter` : Set maximum number of iterations
//! * `set_method` : Set method to optimization
//!
//! ### Method (Optional)
//!
//! * `get_domain` : Get domain
//! * `get_error` : Root mean square error
//! * `get_hyperparam` : Get hyperparameter
//! * `set_lr` : Set learning rate (For `GradientDescent`)
//! * `set_lambda_init` : Set initial value of lambda (For `LevenbergMarquardt`)
//! * `set_lambda_max` : Set maximum value of lambda (For `LevenbergMarquardt`)
//!
//! ### Method (Generate result)
//!
//! * `optimize` : Optimize
//!
//! ## Example
//!
//! * Optimize $y = x^n$ model with $y = x^2$ with gaussian noise.
//!
//! ```rust
//! #[macro_use]
//! extern crate peroxide;
//! use peroxide::fuga::*;
//!
//! fn main() {
//!     # #[cfg(feature = "rand")] {
//!     // To prepare noise
//!     let normal = Normal(0f64, 0.1f64);
//!     let normal2 = Normal(0f64, 100f64);
//!
//!     // Noise to domain
//!     let mut x = seq(0., 99., 1f64);
//!     x = zip_with(|a, b| (a + b).abs(), &x, &normal.sample(x.len()));
//!
//!     // Noise to image
//!     let mut y = x.fmap(|t| t.powi(2));
//!     y = zip_with(|a, b| a + b, &y, &normal2.sample(y.len()));
//!
//!     // Initial parameter
//!     let n_init = vec![1f64];
//!     let data = hstack!(x.clone(), y.clone());
//!
//!     // Optimizer setting
//!     let mut opt = Optimizer::new(data, quad);
//!     let p = opt.set_init_param(n_init)
//!         .set_max_iter(50)
//!         .set_method(LevenbergMarquardt)
//!         .set_lambda_init(1e-3)      // Optional: Set initial value of lambda (Only for `LevenbergMarquardt`)
//!         .set_lambda_max(1e+3)       // Optional: Set maximum bound of lambda (Only for `LevenbergMarquardt`)
//!         .optimize();
//!     p.print();                      // Optimized parameter
//!     opt.get_error().print();        // Optimized RMSE
//!
//!     // Plot
//!     //#[cfg(feature = "plot")]
//!     //{
//!     //    let z = quad(&x, p.to_ad_vec()).unwrap().to_f64_vec();
//!     //    let mut plt = Plot2D::new();
//!     //    plt.set_domain(x)
//!     //        .insert_image(y)    // plot data
//!     //        .insert_image(z)    // plot fit
//!     //        .set_legend(vec!["Data", "Fit"])
//!     //        .set_title("Test ($y=x^2$ with noise)")
//!     //        .set_path("example_data/lm_test.png")
//!     //        .set_marker(vec![Point, Line])
//!     //        .savefig().expect("Can't draw a plot");
//!     //}
//!     # }
//! }
//!
//! fn quad(x: &Vec<f64>, n: Vec<AD>) -> Option<Vec<AD>> {
//!     Some(
//!         x.clone().into_iter()
//!             .map(|t| AD1(t, 0f64))
//!             .map(|t| t.pow(n[0]))
//!             .collect()
//!     )
//! }
//! ```
//!
//! ![LM test](https://raw.githubusercontent.com/Axect/Peroxide/master/example_data/lm_test.png)

pub use self::OptMethod::{GaussNewton, GradientDescent, LevenbergMarquardt};
use self::OptOption::{InitParam, MaxIter};
use crate::structure::ad::{ADVec, JetVec, AD};
use crate::structure::matrix::{solve_normal_step, Matrix};
use crate::structure::vector::dot_f64_unrolled;
use crate::traits::matrix::MatrixTrait;
use crate::util::non_macro::zeros;
use std::collections::HashMap;

#[derive(Debug, Clone, Copy)]
pub enum OptMethod {
    GradientDescent,
    GaussNewton,
    LevenbergMarquardt,
}

#[derive(Debug, Clone, Copy, PartialOrd, PartialEq, Eq, Hash)]
pub enum OptOption {
    InitParam,
    MaxIter,
}

fn squared_norm(r: &[f64]) -> f64 {
    r.iter().map(|x| x * x).sum()
}

fn peak_residual(r: &[f64]) -> f64 {
    r.iter().fold(0., |m, x| m.max(x.abs()))
}

fn scaled_cost(r: &[f64], scale: f64) -> f64 {
    r.iter().map(|v| (v / scale).powi(2)).sum()
}

fn rmse(r: &[f64], cost: f64) -> f64 {
    let n = r.len() as f64;
    let mean = cost / n;
    if mean.is_normal() || mean.is_nan() {
        return mean.sqrt();
    }
    let scale = peak_residual(r);
    if scale == 0. || !scale.is_finite() {
        return scale;
    }
    scale * (scaled_cost(r, scale) / n).sqrt()
}

/// Optimizer for optimization (non-linear regression)
///
/// # Methods
/// * Gradient Descent
/// * Gauss Newton
/// * Levenberg Marquardt
///
/// # Caution
/// * `func` should be boxed. (This allows more generic function)
pub struct Optimizer<F>
where
    F: Fn(&Vec<f64>, Vec<AD>) -> Option<Vec<AD>>,
{
    domain: Vec<f64>,
    observed: Vec<f64>,
    func: Box<F>,
    param: Vec<AD>,
    max_iter: usize,
    error: f64,
    method: OptMethod,
    option: HashMap<OptOption, bool>,
    hyperparams: HashMap<String, f64>,
}

impl<F> Optimizer<F>
where
    F: Fn(&Vec<f64>, Vec<AD>) -> Option<Vec<AD>>,
{
    pub fn new(data: Matrix, func: F) -> Self {
        let mut default_option: HashMap<OptOption, bool> = HashMap::new();
        default_option.insert(InitParam, false);
        default_option.insert(MaxIter, false);

        Optimizer {
            domain: data.col(0),
            observed: data.col(1),
            func: Box::new(func),
            param: vec![],
            max_iter: 0,
            error: 0f64,
            method: LevenbergMarquardt,
            option: default_option,
            hyperparams: HashMap::new(),
        }
    }

    /// Get domain
    pub fn get_domain(&self) -> Vec<f64> {
        self.domain.clone()
    }

    /// Get error
    pub fn get_error(&self) -> f64 {
        self.error
    }

    /// Get hyperparameter (learning rate or lambda or etc.)
    pub fn get_hyperparam(&self, key: &str) -> Option<&f64> {
        self.hyperparams.get(key)
    }

    /// Set initial parameter
    pub fn set_init_param(&mut self, p: Vec<f64>) -> &mut Self {
        if let Some(x) = self.option.get_mut(&InitParam) {
            *x = true
        }

        self.param = p.to_ad_vec();
        self
    }

    /// Set maximum iteration
    pub fn set_max_iter(&mut self, n: usize) -> &mut Self {
        if let Some(x) = self.option.get_mut(&MaxIter) {
            *x = true
        }

        self.max_iter = n;
        self
    }

    /// Set optimization method
    pub fn set_method(&mut self, method: OptMethod) -> &mut Self {
        self.method = method;
        self
    }

    /// Set learning rate for `GradientDescent`
    pub fn set_lr(&mut self, lr: f64) -> &mut Self {
        self.hyperparams.insert("lr".to_string(), lr);
        self
    }

    /// Set initial lambda for `LevenbergMarquardt`
    pub fn set_lambda_init(&mut self, lambda_init: f64) -> &mut Self {
        self.hyperparams
            .insert("lambda_init".to_string(), lambda_init);
        self
    }

    /// Set maximum lambda for `LevenbergMarquardt`
    pub fn set_lambda_max(&mut self, lambda_max: f64) -> &mut Self {
        self.hyperparams
            .insert("lambda_max".to_string(), lambda_max);
        self
    }

    /// Main function for optimization
    ///
    /// If a trial has nonfinite parameters or residuals, or the model
    /// returns `None` for a trial, gradient descent stops at
    /// the last valid parameters. Levenberg-Marquardt increases damping
    /// and retries from the same accepted parameters. After a rejected
    /// undamped trial it starts with unit damping, capped by `lambda_max`.
    pub fn optimize(&mut self) -> Vec<f64> {
        let evaluate = |p: Vec<AD>| (self.func)(&self.domain, p);
        let derivative = |p: &Vec<f64>, i: usize| {
            let mut vars = p.to_ad_vec();
            vars[i][1] = 1.;
            let values = evaluate(vars).unwrap();
            assert_eq!(
                values.len(),
                self.observed.len(),
                "Jacobian output length changed"
            );
            values
        };
        let residual = |values: Vec<AD>, out: &mut [f64]| {
            assert_eq!(
                values.len(),
                self.observed.len(),
                "model output length changed"
            );
            for ((v, y), dst) in values.iter().zip(&self.observed).zip(out) {
                *dst = y - v.x();
            }
        };
        let mut p = self.param.to_f64_vec();
        let mut r = vec![0.; self.observed.len()];
        residual(evaluate(self.param.clone()).unwrap(), &mut r);
        let mut chi2 = squared_norm(&r);
        if self.max_iter == 0 || p.is_empty() || r.iter().all(|&x| x == 0.) {
            self.error = rmse(&r, chi2);
            return p;
        }
        let n = p.len();
        let mut trial = vec![0.; n];
        let mut candidate = vec![0.; r.len()];
        match self.method {
            GradientDescent => {
                let alpha = *self.hyperparams.get("lr").unwrap_or(&1e-3);
                for _ in 0..self.max_iter {
                    // Consume each derivative column immediately. Scale before
                    // the dot product so the unscaled sum cannot overflow.
                    for i in 0..n {
                        let step: f64 = derivative(&p, i)
                            .iter()
                            .zip(&r)
                            .map(|(v, y)| (alpha * v.dx()) * y)
                            .sum();
                        trial[i] = p[i] + step;
                    }
                    if !trial.iter().all(|v| v.is_finite()) {
                        break;
                    }
                    let Some(value) = evaluate(trial.to_ad_vec()) else {
                        break;
                    };
                    residual(value, &mut candidate);
                    if !candidate.iter().all(|v| v.is_finite()) {
                        break;
                    }
                    std::mem::swap(&mut p, &mut trial);
                    std::mem::swap(&mut r, &mut candidate);
                }
                chi2 = squared_norm(&r);
            }

            GaussNewton => unimplemented!(),

            LevenbergMarquardt => {
                let mut gradient = vec![0.; n];
                let mut jtj = zeros(n, n);
                let mut jt = zeros(n, r.len());
                let mut linearize =
                    |p: &Vec<f64>, r: &[f64], jtj: &mut Matrix, gradient: &mut [f64]| {
                        for i in 0..n {
                            let values = derivative(p, i);
                            let (previous, current) = jt.data.split_at_mut(i * r.len());
                            let col = &mut current[..r.len()];
                            for (dst, v) in col.iter_mut().zip(values) {
                                *dst = v.dx();
                            }
                            gradient[i] = col.iter().zip(r).map(|(x, y)| x * y).sum();
                            for (k, other) in previous.chunks_exact(r.len()).enumerate() {
                                let dot = dot_f64_unrolled(col, other);
                                jtj[(i, k)] = dot;
                                jtj[(k, i)] = dot;
                            }
                            jtj[(i, i)] = dot_f64_unrolled(col, col);
                        }
                    };
                linearize(&p, &r, &mut jtj, &mut gradient);
                let mut nu = 2f64;
                let lambda_0 = *self.hyperparams.get("lambda_init").unwrap_or(&1e-3);
                let lambda_max = *self
                    .hyperparams
                    .get("lambda_max")
                    .unwrap_or(&f64::MAX.sqrt());

                let mut lambda = lambda_0 * (0..n).map(|i| jtj[(i, i)]).fold(0., f64::max);
                let mut system = zeros(n, n);
                let mut h = vec![0.; n];
                let mut rows = vec![0; n - 1];
                let mut cols = vec![0; n - 1];
                for i in 0..self.max_iter {
                    if lambda > lambda_max {
                        println!(
                            "Caution: At {}-th iter, lambda exceeds max value: {}",
                            i + 1,
                            lambda
                        );
                        break;
                    }

                    system.data.copy_from_slice(&jtj.data);
                    for j in 0..p.len() {
                        system[(j, j)] += lambda * jtj[(j, j)];
                    }
                    h.copy_from_slice(&gradient);
                    if !solve_normal_step(&mut system, &mut rows, &mut cols, &mut h) {
                        break;
                    }
                    for j in 0..p.len() {
                        trial[j] = p[j] + h[j];
                    }
                    let value = trial
                        .iter()
                        .all(|v| v.is_finite())
                        .then(|| evaluate(trial.to_ad_vec()))
                        .flatten();
                    if let Some(value) = value {
                        residual(value, &mut candidate);
                        let cost = squared_norm(&candidate);
                        let damped = |j: usize| lambda * jtj[(j, j)] * h[j];
                        let pred: f64 =
                            (0..p.len()).map(|j| h[j] * (damped(j) + gradient[j])).sum();
                        let (decrease, predicted) = if chi2.is_normal() && pred.is_normal() {
                            (chi2 - cost, pred)
                        } else {
                            // Either sum can lose range independently. Normalize
                            // both reductions before combining the gradient terms.
                            let scale = peak_residual(&r);
                            let pred: f64 = (0..p.len())
                                .map(|j| (h[j] / scale) * (damped(j) / scale + gradient[j] / scale))
                                .sum();
                            (
                                scaled_cost(&r, scale) - scaled_cost(&candidate, scale),
                                pred,
                            )
                        };
                        let rho = decrease / predicted;
                        if predicted > 0. && rho > 0. && decrease > 0. {
                            std::mem::swap(&mut p, &mut trial);
                            chi2 = cost;
                            std::mem::swap(&mut r, &mut candidate);
                            if i + 1 == self.max_iter || (cost == 0. && r.iter().all(|&v| v == 0.))
                            {
                                break;
                            }
                            linearize(&p, &r, &mut jtj, &mut gradient);
                            lambda *= (1. / 3f64).max(1. - (2. * rho - 1.).powi(3));
                            nu = 2.;
                            continue;
                        }
                    }
                    if lambda == 0. {
                        if lambda_max <= 0. {
                            break;
                        }
                        lambda = lambda_max.min(1.);
                    } else {
                        lambda *= nu;
                        nu *= 2.;
                    }
                }
            }
        }
        self.error = rmse(&r, chi2);
        p
    }
}
