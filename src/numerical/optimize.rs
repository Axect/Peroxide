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
use crate::numerical::utils::jacobian;
use crate::structure::ad::{ADVec, JetVec, AD};
use crate::structure::matrix::{gevm, Matrix};
use crate::traits::matrix::{LinearAlgebra, MatrixTrait};
use crate::util::useful::max;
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
    /// If the model returns `None` for a trial, gradient descent stops at
    /// the last valid parameters. Levenberg-Marquardt increases damping
    /// and retries from the same accepted parameters. After a rejected
    /// undamped trial it starts with unit damping, capped by `lambda_max`.
    pub fn optimize(&mut self) -> Vec<f64> {
        let evaluate = |p: Vec<AD>| (self.func)(&self.domain, p);
        let differentiate = |p: &[f64]| jacobian(|v| evaluate(v.clone()).unwrap(), p);
        let residual = |values: Vec<AD>| {
            assert_eq!(
                values.len(),
                self.observed.len(),
                "model output length changed"
            );
            values
                .into_iter()
                .zip(&self.observed)
                .map(|(v, y)| y - v.x())
                .collect::<Vec<_>>()
        };
        let norm2 = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();
        let mut p = self.param.to_f64_vec();
        let mut r = residual(evaluate(self.param.clone()).unwrap());
        let mut chi2 = norm2(&r);
        let mut gradient = vec![0.; p.len()];
        match self.method {
            GradientDescent => {
                let alpha = *self.hyperparams.get("lr").unwrap_or(&1e-3);
                let mut trial = vec![0.; p.len()];
                for _ in 0..self.max_iter {
                    let mut j = differentiate(&p);
                    // Scale before contracting, as in (alpha J^T) r. An
                    // unscaled inner product can overflow even for a finite step.
                    for v in &mut j.data {
                        *v *= alpha;
                    }
                    gevm(1., &r, &j, 0., &mut gradient);
                    for i in 0..p.len() {
                        trial[i] = p[i] + gradient[i];
                    }
                    let Some(value) = evaluate(trial.to_ad_vec()) else {
                        break;
                    };
                    std::mem::swap(&mut p, &mut trial);
                    r = residual(value);
                }
                chi2 = norm2(&r);
            }

            GaussNewton => unimplemented!(),

            LevenbergMarquardt => {
                let j = differentiate(&p);
                let mut jtj = &j.t() * &j;
                gevm(1., &r, &j, 0., &mut gradient);
                let mut nu = 2f64;
                let lambda_0 = *self.hyperparams.get("lambda_init").unwrap_or(&1e-3);
                let lambda_max = *self
                    .hyperparams
                    .get("lambda_max")
                    .unwrap_or(&f64::MAX.sqrt());

                let mut lambda = lambda_0 * max(jtj.diag());

                let mut trial = vec![0.; p.len()];
                for i in 0..self.max_iter {
                    if lambda > lambda_max {
                        println!(
                            "Caution: At {}-th iter, lambda exceeds max value: {}",
                            i + 1,
                            lambda
                        );
                        break;
                    }

                    let mut system = jtj.clone();
                    for j in 0..p.len() {
                        system[(j, j)] += lambda * jtj[(j, j)];
                    }
                    // Solve with the same complete-pivoting LU, without an
                    // inverse or a parameter-by-observation intermediate.
                    let lu = system.lu();
                    if (0..p.len()).any(|j| lu.u[(j, j)] == 0.) {
                        break;
                    }
                    trial.copy_from_slice(&gradient);
                    for (j, &pivot) in lu.p.iter().enumerate() {
                        trial.swap(j, pivot);
                    }
                    let mut h = lu.u.back_subs(&lu.l.forward_subs(&trial));
                    for (j, &pivot) in lu.q.iter().enumerate().rev() {
                        h.swap(j, pivot);
                    }
                    for j in 0..p.len() {
                        trial[j] = p[j] + h[j];
                    }
                    if let Some(value) = evaluate(trial.to_ad_vec()) {
                        let candidate = residual(value);
                        let cost = norm2(&candidate);
                        let predicted: f64 = (0..p.len())
                            .map(|j| h[j] * (lambda * jtj[(j, j)] * h[j] + gradient[j]))
                            .sum();
                        let rho = (chi2 - cost) / predicted;
                        if rho > 0. && cost < chi2 {
                            std::mem::swap(&mut p, &mut trial);
                            chi2 = cost;
                            if i + 1 == self.max_iter || cost == 0. {
                                break;
                            }
                            let j = differentiate(&p);
                            jtj = &j.t() * &j;
                            gevm(1., &candidate, &j, 0., &mut gradient);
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
        self.error = (chi2 / self.observed.len() as f64).sqrt();
        p
    }
}
