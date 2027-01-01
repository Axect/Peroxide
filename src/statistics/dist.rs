//! Probabilistic distributions
//!
//! ## Probability Distribution
//!
//! * There are some famous pdf in Peroxide (not checked pdfs will be implemented soon)
//!     * Bernoulli
//!     * Binomial
//!     * Beta
//!     * Dirichlet
//!     * Gamma
//!     * Normal
//!     * Student's t
//!     * Uniform
//!     * Weighted Uniform
//!     * Log Normal
//! * There are three enums to represent probability distribution
//!     * `OPDist<T>` : One parameter distribution (Bernoulli)
//!     * `TPDist<T>` : Two parameter distribution (Uniform, Normal, Beta, Gamma)
//!     * `MVDist<T>` : Multivariate distribution (Dirichlet)
//!         * `T: PartialOrd + SampleUniform + Copy + Into<f64>`
//! * There are some traits for pdf
//!     * `RNG` trait - extract sample & calculate pdf for 1D distributions
//!     * `MVRNG` trait - extract sample & calculate pdf for multivariate distributions
//!     * `Statistics` trait - already shown above
//!
//! ### `RNG` trait
//!
//! * `RNG` trait is composed of two fields
//!     * `sample`: Extract samples
//!     * `sample_with_rng`: Extract samples with specific rng
//!     * `pdf` : Calculate pdf value at specific point
//!     * `cdf` : Calculate cdf value at specific point
//!     * `pdf_vec`, `cdf_vec` : Calculate pdf or cdf at every point of a slice.
//!       For `OPDist` and `TPDist`, `pdf_vec` computes parameter-only normalization factors once per call.
//!     ```no_run
//!     use rand::Rng;
//!     use rand_distr::uniform::SampleUniform;
//!     pub trait RNG {
//!         /// Extract samples of distributions
//!         fn sample(&self, n: usize) -> Vec<f64>;
//!
//!         /// Extract samples of distributions with rng
//!         fn sample_with_rng<R: Rng>(&self, rng: &mut R, n: usize) -> Vec<f64>;
//!
//!         /// Probability Distribution Function
//!         ///
//!         /// # Type
//!         /// `f64 -> f64`
//!         fn pdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64;
//!
//!         /// Cumulative Distribution Function
//!         fn cdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64;
//!
//!         /// pdf at every point of `x` (provided method)
//!         fn pdf_vec(&self, x: &[f64]) -> Vec<f64>;
//!
//!         /// cdf at every point of `x` (provided method)
//!         fn cdf_vec(&self, x: &[f64]) -> Vec<f64>;
//!     }
//!     ```
//!
//! ### Bernoulli Distribution
//!
//! * Definition
//!   $$ \text{Bern}(x | \mu) = \mu^x (1-\mu)^{1-x} $$
//! * Representative value
//!     * Mean: $\mu$
//!     * Var : $\mu(1 - \mu)$
//! * In peroxide, to generate $\text{Bern}(x | \mu)$, use simple traits
//!     1. Generate $U \sim \text{Unif}(0, 1)$
//!     2. If $U \leq \mu$, then $X = 1$ else $X = 0$
//! * Usage is very simple
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let mut rng = smallrng_from_seed(42);
//!         let b = Bernoulli(0.1);                   // Bern(x | 0.1)
//!         b.sample(100).print();                    // Generate 100 samples
//!         b.sample_with_rng(&mut rng, 100).print(); // Generate 100 samples with specific rng
//!         b.pdf(0).print();                         // 0.9
//!         b.mean().print();                         // 0.1
//!         b.var().print();                          // 0.09 (approximately)
//!         b.sd().print();                           // 0.3  (approximately)
//!     }
//!     ```
//!
//! ### Uniform Distribution
//!
//! * Definition
//!   $$\text{Unif}(x | a, b) = \begin{cases} \frac{1}{b - a} & x \in \[a,b\]\\\ 0 & \text{otherwise} \end{cases}$$
//! * Representative value
//!     * Mean: $\frac{a + b}{2}$
//!     * Var : $\frac{1}{12}(b-a)^2$
//! * To generate uniform random number, Peroxide uses `rand` crate
//! * **Caution**: `Uniform(T, T)` generates `T` type samples (only for `Uniform`)
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         // Uniform(start, end)
//!         let a = Uniform(0f64, 1f64); // It will generate `f64` samples.
//!         a.sample(100).print();
//!         a.pdf(0.2).print();
//!         a.mean().print();
//!         a.var().print();
//!         a.sd().print();
//!     }
//!     ```
//!
//! ### Normal Distribution
//!
//! * Definition
//!   $$\mathcal{N}(x | \mu, \sigma^2) = \frac{1}{\sqrt{2\pi \sigma^2}} \exp{\left( - \frac{(x - \mu)^2}{2\sigma^2}\right)}$$
//! * Representative value
//!     * Mean: $\mu$
//!     * Var: $\sigma^2$
//! * To generate normal random number, there are two famous algorithms
//!     * Marsaglia-Polar method
//!     * Ziggurat traits
//! * In peroxide (after ver 0.19.1), use `rand_distr` to generate random normal samples.
//! * <del>In peroxide, main traits is Ziggurat - most efficient traits to generate random normal samples.</del>
//!     * <del>Code is based on a [C implementation](https://www.seehuhn.de/pages/ziggurat.html) by Jochen Voss.</del>
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         // Normal(mean, std)
//!         let a = Normal(0, 1); // Standard normal
//!         a.sample(100).print();
//!         a.pdf(0).print(); // Maximum probability
//!         a.mean().print();
//!         a.var().print();
//!         a.sd().print();
//!     }
//!     ```

//! ### Beta Distribution
//!
//! * Definition
//!   $$\text{Beta}(x | \alpha, \beta) = \frac{1}{\text{B}(\alpha, \beta)} x^{\alpha-1} (1-x)^{\beta-1}$$
//!   where $\text{B}(\alpha, \beta) = \frac{\Gamma(\alpha)\Gamma(\beta)}{\Gamma(\alpha+\beta)}$ is the Beta function.
//! * Representative value
//!     * Mean: $\frac{\alpha}{\alpha+\beta}$
//!     * Var: $\frac{\alpha\beta}{(\alpha+\beta)^2(\alpha+\beta+1)}$
//! * To generate beta random samples, Peroxide uses the `rand_distr::Beta` distribution from the `rand_distr` crate.
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         // Beta(alpha, beta)
//!         let a = Beta(2.0, 5.0);
//!         a.sample(100).print();
//!         a.pdf(0.3).print();
//!         a.mean().print();
//!         a.var().print();
//!     }
//!     ```
//!
//! ### Gamma Distribution
//!
//! * Definition
//!   $$\text{Gamma}(x | \alpha, \beta) = \frac{\beta^\alpha}{\Gamma(\alpha)} x^{\alpha-1} e^{-\beta x}$$
//!   where $\Gamma(\alpha) = \int_0^\infty x^{\alpha-1} e^{-x} dx$ is the Gamma function.
//! * Representative value
//!     * Mean: $\frac{\alpha}{\beta}$
//!     * Var: $\frac{\alpha}{\beta^2}$
//! * To generate gamma random samples, Peroxide uses the `rand_distr::Gamma` distribution from the `rand_distr` crate.
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         // Gamma(shape, scale)
//!         let a = Gamma(2.0, 1.0);
//!         a.sample(100).print();
//!         a.pdf(1.5).print();
//!         a.mean().print();
//!         a.var().print();
//!     }
//!     ```
//!
//! ### Binomial Distribution
//!
//! * Definition
//!   $$\text{Binom}(k | n, p) = \binom{n}{k} p^k (1-p)^{n-k}$$
//!   where $\binom{n}{k} = \frac{n!}{k!(n-k)!}$ is the binomial coefficient.
//! * Representative value
//!     * Mean: $np$
//!     * Var: $np(1-p)$
//! * To generate binomial random samples, Peroxide uses the `rand_distr::Binomial` distribution from the `rand_distr` crate.
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         // Binomial(n, p)
//!         let a = Binomial(10, 0.3);
//!         a.sample(100).print();
//!         a.pdf(3).print();
//!         a.mean().print();
//!         a.var().print();
//!     }
//!     ```
//!
//! ### Student's t Distribution
//!
//! * Definition
//!   $$\text{StudentT}(x | \nu) = \frac{\Gamma(\frac{\nu+1}{2})}{\sqrt{\nu\pi}\,\Gamma(\frac{\nu}{2})} \left(1+\frac{x^2}{\nu} \right)^{-\frac{\nu+1}{2}}$$
//!   where $\nu$ is the degrees of freedom and $\Gamma$ is the Gamma function.
//! * Representative value
//!     * Mean: 0 (for $\nu > 1$)
//!     * Var: $\frac{\nu}{\nu-2}$ (for $\nu > 2$)
//! * To generate Student's t random samples, Peroxide uses the `rand_distr::StudentT` distribution from the `rand_distr` crate.
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         // StudentT(nu)
//!         let a = StudentT(5.0);
//!         a.sample(100).print();
//!         a.pdf(1.0).print();
//!         a.mean().print(); // Undefined for nu <= 1
//!         a.var().print();  // Undefined for nu <= 2
//!     }
//!     ```
//!
//! ### Weighted Uniform Distribution
//!
//! * Definition
//!   $$\text{WUnif}(x | \mathbf{W}, \mathcal{I}) = \frac{1}{\sum_{j=1}^n w_j \mu(I_j)} \sum_{i=1}^n w_i
//!   \mathbb{1}_{I_i}(x)$$
//!    * $\mathbf{W} = (w_i)$: Weights
//!    * $\mathcal{I} = \\{I_i\\}$: Intervals
//!    * $\mu(I_i)$: Measure of $I_i$
//!    * $\mathbb{1}_{I_i}(x)$: Indicator function
//!
//! * Reference
//!     * [Piecewise Rejection Sampling](https://axect.github.io/posts/006_prs/#22-weighted-uniform-distribution)
//!
//! ### Log Normal Distribution
//!
//! * Definition
//!   $$\text{LogNormal}(x | \mu, \sigma) = \frac{1}{x\sigma\sqrt{2\pi}} e^{-\frac{(\ln x -
//!   \mu)^2}{2\sigma^2}}$$
//!   where $\mu$ is the mean of the natural logarithm of the variable and $\sigma$ is the
//!   standard deviation of the natural logarithm of the variable.
//! * Representative value
//!     * Mean: $e^{\mu + \frac{\sigma^2}{2}}$
//!     * Var: $(e^{\sigma^2} - 1)e^{2\mu + \sigma^2}$
//! * To generate log-normal random samples, Peroxide uses the `rand_distr::LogNormal` distribution from the `rand_distr` crate.
//!
//! ### `MVRNG` trait
//!
//! * `MVRNG` trait is composed of four fields
//!     * `sample`: Extract samples
//!     * `sample_with_rng`: Extract samples with specific rng
//!     * `pdf` : Calculate pdf value at specific point
//!     * `ln_pdf` : Calculate log-pdf value at specific point
//!     ```no_run
//!     use rand::Rng;
//!     use peroxide::fuga::*;
//!
//!     pub trait MVRNG {
//!         /// Extract samples of multivariate distributions
//!         fn sample(&self, n: usize) -> Matrix;
//!
//!         /// Extract samples of distributions with specific rng
//!         fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Matrix;
//!
//!         /// Probability Density Function
//!         fn pdf(&self, x: &[f64]) -> f64;
//!
//!         /// Log Probability Density Function
//!         fn ln_pdf(&self, x: &[f64]) -> f64;
//!     }
//!     ```
//!
//! ### Dirichlet Distribution
//!
//! * Definition
//!   $$ \text{Dir}(\mathbf{x} | \boldsymbol{\alpha}) = \frac{1}{\text{B}(\boldsymbol{\alpha})} \prod_{i=1}^K x_i^{\alpha_i - 1} $$
//!   where $\text{B}(\boldsymbol{\alpha}) = \frac{\prod_{i=1}^K \Gamma(\alpha_i)}{\Gamma(\sum_{i=1}^K \alpha_i)}$
//! * Representative value
//!     * Mean: $\frac{\alpha_i}{\alpha_0}$
//!     * Var : $\frac{\alpha_i(\alpha_0 - \alpha_i)}{\alpha_0^2(\alpha_0 + 1)}$
//! * To generate Dirichlet random samples, Peroxide generates $K$ independent Gamma samples and normalizes them.
//! * **Caution**: `MVDist` utilizes the existing `Statistics` trait but outputs vectors and matrices.
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let mut rng = smallrng_from_seed(42);
//!         let a = Dirichlet(vec![1.0, 2.0, 3.0]);     // Dir(x | 1.0, 2.0, 3.0)
//!         a.sample(100).print();                      // Generate 100 samples
//!         a.sample_with_rng(&mut rng, 100).print();   // Generate 100 samples with specific rng
//!         a.pdf(&[0.16, 0.33, 0.51]).print();         // Probability density
//!         a.mean().print();                           // Mean vector
//!         a.var().print();                            // Variance vector
//!         a.cov().print();                            // Covariance matrix
//!     }
//!     ```
//!
//! ### `MatRNG` trait
//!
//! * `MatRNG` trait is composed of four fields for Matrix-Variate distributions
//!     * `sample`: Extract samples
//!     * `sample_with_rng`: Extract samples with specific rng
//!     * `pdf` : Calculate pdf value at specific point
//!     * `ln_pdf` : Calculate log-pdf value at specific point
//!     ```no_run
//!     use rand::Rng;
//!     use peroxide::fuga::*;
//!
//!     pub trait MatRNG {
//!         /// Extract samples of matrix-variate distributions
//!         fn sample(&self, n: usize) -> Vec<Matrix>;
//!
//!         /// Extract samples of distributions with specific rng
//!         fn sample_with_rng<R: Clone + Rng>(&self, rng: &mut R, n: usize) -> Vec<Matrix>;
//!
//!         /// Probability Density Function
//!         fn pdf(&self, x: &Matrix) -> f64;
//!
//!         /// Log Probability Density Function
//!         fn ln_pdf(&self, x: &Matrix) -> f64;
//!     }
//!     ```
//!
//! ### Wishart Distribution
//!
//! * Definition
//!   $$ \mathcal{W}_p(\nu, \mathbf{V}) = \frac{|\mathbf{X}|^{(\nu - p - 1)/2} \exp\left(-\frac{1}{2}\text{tr}(\mathbf{V}^{-1}\mathbf{X})\right)}{2^{\nu p / 2} |\mathbf{V}|^{\nu/2} \Gamma_p\left(\frac{\nu}{2}\right)} $$
//!   where $\nu$ is the degrees of freedom (`df`), $\mathbf{V}$ is the $p \times p$ scale matrix, and $\Gamma_p$ is the multivariate Gamma function.
//! * Representative value
//!     * Mean: $\nu \mathbf{V}$
//!     * Variance: $\nu(V_{ij}^2 + V_{ii}V_{jj})$ (Element-wise)
//!     * Covariance: $\text{Cov}(X_{ij}, X_{kl}) = \nu(V_{ik}V_{jl} + V_{il}V_{jk})$ (Vectorized to $p^2 \times p^2$)
//! * To generate Wishart random samples, Peroxide uses the Bartlett Decomposition: $\mathbf{X} = \mathbf{L} \mathbf{A} \mathbf{A}^T \mathbf{L}^T$.
//! * **Caution**: `MatDist` utilizes the existing `Statistics` trait. Covariance and correlation are returned as flattened $p^2 \times p^2$ matrices.
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         // Ensure O3 feature is enabled for LAPACK operations
//!         #[cfg(feature = "O3")]
//!         {
//!             let mut rng = smallrng_from_seed(42);
//!             let scale = matrix(vec![1.0, 0.5, 0.5, 1.0], 2, 2, Row);
//!             let w = MatDist::Wishart(5.0, scale);       // Wishart(df, V)
//!             
//!             w.sample(10)[0].print();                    // Print first sample
//!             w.sample_with_rng(&mut rng, 10)[0].print(); // Generate with specific rng
//!             
//!             let test_x = matrix(vec![2.0, 0.0, 0.0, 2.0], 2, 2, Row);
//!             w.pdf(&test_x).print();                     // Probability density
//!             
//!             w.mean().print();                           // Mean matrix
//!             w.var().print();                            // Element-wise variance matrix
//!             w.cov().print();                            // Vectorized p^2 x p^2 covariance
//!         }
//!     }
//!     ```

extern crate rand;
extern crate rand_distr;
use rand_distr::weighted::WeightedAliasIndex;

use self::rand::prelude::*;
use self::rand_distr::uniform::SampleUniform;
pub use self::MVDist::*;
pub use self::OPDist::*;
pub use self::TPDist::*;
use crate::special::function::*;
use crate::traits::{
    fp::{FPMatrix, FPVector},
    matrix::{LinearAlgebra, MatrixTrait},
};
//use statistics::rand::ziggurat;
use self::WeightedUniformError::*;
use crate::statistics::stat::Statistics;
use crate::structure::matrix::{matrix, Matrix, Row};
use crate::util::non_macro::{linspace, seq, zeros};
use crate::util::useful::{auto_zip, find_interval};
use anyhow::{bail, Result};
use std::f64::consts::E;

#[cfg(feature = "O3")]
use crate::traits::matrix::UPLO;

/// One parameter distribution
///
/// # Distributions
/// * `Bernoulli(prob)`: Bernoulli distribution
#[derive(Debug, Clone)]
pub enum OPDist<T: PartialOrd + SampleUniform + Copy + Into<f64>> {
    Bernoulli(T),
    StudentT(T),
}

/// Two parameter distribution
///
/// # Distributions
/// * `Uniform(start, end)`: Uniform distribution
/// * `Normal(mean, std)`: Normal distribution
#[derive(Debug, Clone)]
pub enum TPDist<T: PartialOrd + SampleUniform + Copy + Into<f64>> {
    Uniform(T, T),
    Binomial(usize, T),
    Normal(T, T),
    Beta(T, T),
    Gamma(T, T),
    LogNormal(T, T),
}

/// Multivariate Distribution
///
/// # Distributions
/// * `Dirichlet(alpha)`: Dirichlet distribution
#[derive(Debug, Clone)]
pub enum MVDist<T: PartialOrd + SampleUniform + Copy + Into<f64>> {
    Dirichlet(Vec<T>),
}

/// Matrix-Variate Distribution
///
/// # Distributions
/// * `Wishart(df, scale)`: Wishart distribution
#[derive(Debug, Clone)]
pub enum MatDist {
    Wishart(f64, Matrix),
}

pub struct WeightedUniform<T: PartialOrd + SampleUniform + Copy + Into<f64>> {
    weights: Vec<T>,
    sum: T,
    intervals: Vec<(T, T)>,
    // Unnormalized mass up to each right endpoint, for binary-search CDFs.
    cumulative: Vec<f64>,
}

#[derive(Debug, Clone, Copy)]
pub enum WeightedUniformError {
    AllZeroWeightError,
    LengthMismatchError,
    NoNonZeroIntervalError,
    EmptyWeightError,
}

impl std::fmt::Display for WeightedUniformError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WeightedUniformError::AllZeroWeightError => write!(f, "all weights are zero"),
            WeightedUniformError::LengthMismatchError => {
                write!(f, "weights and intervals have different length")
            }
            WeightedUniformError::NoNonZeroIntervalError => write!(f, "no non-zero interval found"),
            WeightedUniformError::EmptyWeightError => write!(f, "weights are empty"),
        }
    }
}

impl WeightedUniform<f64> {
    /// Create a new weighted uniform distribution
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// fn main() -> Result<(), Box<dyn Error>> {
    ///     let weights = vec![1f64, 3f64, 0f64, 2f64];
    ///     let intervals = vec![0f64, 1f64, 2f64, 4f64, 5f64];
    ///     let w = WeightedUniform::new(weights, intervals)?;
    ///     assert_eq!(w.weights(), &vec![1f64, 3f64, 2f64]);
    ///     assert_eq!(w.intervals(), &vec![(0f64, 1f64), (1f64, 2f64), (4f64, 5f64)]);
    ///
    ///     Ok(())
    /// }
    /// ```
    pub fn new(weights: Vec<f64>, intervals: Vec<f64>) -> Result<Self> {
        let mut weights = weights;
        if weights.is_empty() {
            bail!(EmptyWeightError);
        }
        if weights.iter().all(|&x| x == 0f64) {
            bail!(AllZeroWeightError);
        }
        let mut intervals = auto_zip(&intervals);
        if weights.len() != intervals.len() {
            bail!(LengthMismatchError);
        }

        // Compact both arrays together, preserving gaps and interval order.
        let mut kept = 0;
        for i in 0..weights.len() {
            if weights[i] != 0. {
                weights[kept] = weights[i];
                intervals[kept] = intervals[i];
                kept += 1;
            }
        }
        weights.truncate(kept);
        intervals.truncate(kept);

        let mut dist = Self {
            weights,
            intervals,
            sum: 0.,
            cumulative: Vec::new(),
        };
        dist.refresh_mass();
        Ok(dist)
    }

    fn refresh_mass(&mut self) {
        self.cumulative.clear();
        self.cumulative.reserve(self.weights.len());
        self.sum = 0.;
        let mut end = f64::NEG_INFINITY;
        let mut ordered = true;
        for (&w, &(a, b)) in self.weights.iter().zip(&self.intervals) {
            ordered &= end <= a && a <= b && a.is_finite() && b.is_finite() && w.is_finite();
            self.sum += w * (b - a);
            self.cumulative.push(self.sum);
            end = b;
        }
        // Constructors historically accept unordered endpoints. Only use
        // binary search when the intervals satisfy its partition invariant.
        if !ordered {
            self.cumulative.clear();
        }
    }

    /// Create WeightedUniform from max pooling
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// fn main() -> Result<(), Box<dyn Error>> {
    ///     let w = WeightedUniform::from_max_pool_1d(f, (-2f64, 3f64), 10, 1e-3)?;
    ///     w.weights().print();
    ///
    ///     Ok(())
    /// }
    ///
    /// fn f(x: f64) -> f64 {
    ///     if x.abs() < 1f64 {
    ///         1f64 - x.abs()
    ///     } else {
    ///        0f64
    ///     }
    /// }
    /// ```
    pub fn from_max_pool_1d<F>(f: F, (a, b): (f64, f64), n: usize, eps: f64) -> Result<Self>
    where
        F: Fn(f64) -> f64 + Copy,
    {
        // Find non-zero intervals
        let mut a = a;
        let mut b = b;
        let trial = seq(a, b, eps);
        for i in 0..trial.len() {
            let x = trial[i];
            if f(x) > 0f64 {
                a = if i > 0 { trial[i - 1] } else { x };
                break;
            }
        }
        for i in (0..trial.len()).rev() {
            let x = trial[i];
            if f(x) > 0f64 {
                b = if i < trial.len() - 1 { trial[i + 1] } else { x };
                break;
            }
        }
        if a >= b {
            bail!(NoNonZeroIntervalError);
        }
        let domain = linspace(a, b, n + 1);

        // Find intervals
        let intervals = auto_zip(&domain);

        // Find weights
        let weights: Vec<f64> = intervals
            .iter()
            .map(|(a, b)| seq(*a, *b + eps, eps).reduce(0f64, |acc, x| acc.max(f(x))))
            .collect();

        Self::new(weights, domain)
    }

    pub fn weights(&self) -> &Vec<f64> {
        &self.weights
    }

    pub fn intervals(&self) -> &Vec<(f64, f64)> {
        &self.intervals
    }

    pub fn domain_linspace(&self, n: usize) -> Vec<f64> {
        linspace(
            self.intervals[0].0,
            self.intervals[self.intervals.len() - 1].1,
            n,
        )
    }

    pub fn domain_seq(&self, step: f64) -> Vec<f64> {
        seq(
            self.intervals[0].0,
            self.intervals[self.intervals.len() - 1].1,
            step,
        )
    }

    pub fn sum(&self) -> f64 {
        self.sum
    }

    pub fn update_weights(&mut self, weights: Vec<f64>) {
        assert_eq!(self.intervals.len(), weights.len());
        self.weights = weights;
        self.refresh_mass();
    }

    pub fn update_intervals(&mut self, intervals: Vec<f64>) {
        assert_eq!(self.weights.len() + 1, intervals.len());
        self.intervals = auto_zip(&intervals);
        self.refresh_mass();
    }

    pub fn weight_at(&self, x: f64) -> f64 {
        let i = find_interval(self.intervals(), x);
        self.weights[i]
    }

    pub fn interval_at(&self, x: f64) -> (f64, f64) {
        let i = find_interval(self.intervals(), x);
        self.intervals[i]
    }
}

/// Extract parameter
pub trait ParametricDist {
    type Parameter;
    fn params(&self) -> Self::Parameter;
}

impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> ParametricDist for OPDist<T> {
    type Parameter = f64;

    fn params(&self) -> Self::Parameter {
        match self {
            Bernoulli(mu) => (*mu).into(),
            StudentT(nu) => (*nu).into(),
        }
    }
}

impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> ParametricDist for TPDist<T> {
    type Parameter = (f64, f64);

    fn params(&self) -> Self::Parameter {
        match self {
            Uniform(a, b) => ((*a).into(), (*b).into()),
            Binomial(a, b) => (*a as f64, (*b).into()),
            Normal(mu, sigma) => ((*mu).into(), (*sigma).into()),
            Beta(a, b) => ((*a).into(), (*b).into()),
            Gamma(a, b) => ((*a).into(), (*b).into()),
            LogNormal(mu, sigma) => ((*mu).into(), (*sigma).into()),
        }
    }
}

impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> ParametricDist for WeightedUniform<T> {
    type Parameter = (Vec<f64>, Vec<(f64, f64)>);

    fn params(&self) -> Self::Parameter {
        let weights = self.weights.iter().map(|x| (*x).into()).collect();
        let intervals = self
            .intervals
            .iter()
            .map(|(x, y)| ((*x).into(), (*y).into()))
            .collect();
        (weights, intervals)
    }
}

/// Random Number Generator trait
///
/// # Methods
/// * `sample`: extract samples
pub trait RNG {
    /// Extract samples of distributions
    fn sample(&self, n: usize) -> Vec<f64> {
        let mut rng = rand::rng();
        self.sample_with_rng(&mut rng, n)
    }

    /// Extract samples of distributions with rng
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Vec<f64>;

    /// Probability Distribution Function
    ///
    /// # Type
    /// `f64 -> f64`
    fn pdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64;

    /// Cumulative Distribution Function
    ///
    /// # Type
    /// `f64` -> `f64`
    fn cdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64;

    /// Probability density or mass at every point of `x`
    ///
    /// Gives the same values as calling `pdf` on each point. `OPDist` and `TPDist`
    /// compute the parameter-only factors (normalizing constants) once per call
    /// instead of once per point.
    ///
    /// # Type
    /// `&[f64] -> Vec<f64>`
    fn pdf_vec(&self, x: &[f64]) -> Vec<f64> {
        x.iter().map(|&t| self.pdf(t)).collect()
    }

    /// Cumulative Distribution Function at every point of `x`
    ///
    /// Gives the same values as calling `cdf` on each point.
    ///
    /// # Type
    /// `&[f64] -> Vec<f64>`
    fn cdf_vec(&self, x: &[f64]) -> Vec<f64> {
        x.iter().map(|&t| self.cdf(t)).collect()
    }
}

/// Parameter-only factors of a 1D pdf, shared by `pdf` and `pdf_vec`
enum PdfKernel {
    /// Parameters outside the domain
    Nan,
    Bernoulli {
        p: f64,
    },
    StudentT {
        sqrt_nu: f64,
        half_nu1: f64,
        ln_norm: f64,
    },
    Uniform {
        a: f64,
        b: f64,
        density: f64,
    },
    Binomial {
        n: usize,
        ln_n_fact: f64,
        ln_mu: f64,
        ln_1m_mu: f64,
    },
    Normal {
        mu: f64,
        sigma: f64,
        norm: f64,
    },
    Beta {
        am1: f64,
        bm1: f64,
        ln_beta: f64,
    },
    ConcentratedBeta {
        a: f64,
        b: f64,
        log_scale: f64,
    },
    Gamma {
        am1: f64,
        b: f64,
        ln_norm: f64,
    },
    LogNormal {
        mu: f64,
        sigma: f64,
        ln_norm: f64,
    },
}

impl PdfKernel {
    #[inline(always)]
    fn from_op<T: PartialOrd + SampleUniform + Copy + Into<f64>>(dist: &OPDist<T>) -> Self {
        match dist {
            Bernoulli(prob) => PdfKernel::Bernoulli { p: (*prob).into() },
            StudentT(nu) => {
                let nu: f64 = (*nu).into();
                // Same domain and nu = inf limit as cdf
                if !(nu > 0f64) {
                    return PdfKernel::Nan;
                }
                if nu == f64::INFINITY {
                    return PdfKernel::from_tp(&Normal(0f64, 1f64));
                }
                PdfKernel::StudentT {
                    sqrt_nu: nu.sqrt(),
                    half_nu1: (nu + 1f64) / 2f64,
                    // log-space: beta(1/2, nu / 2) overflows for tiny nu
                    ln_norm: -0.5 * nu.ln() - ln_beta_half(nu / 2f64),
                }
            }
        }
    }

    #[inline(always)]
    fn from_tp<T: PartialOrd + SampleUniform + Copy + Into<f64>>(dist: &TPDist<T>) -> Self {
        match dist {
            Uniform(a, b) => {
                let a: f64 = (*a).into();
                let b: f64 = (*b).into();
                PdfKernel::Uniform {
                    a,
                    b,
                    density: 1f64 / (b - a),
                }
            }
            Binomial(n, mu) => {
                let mu: f64 = (*mu).into();
                PdfKernel::Binomial {
                    n: *n,
                    ln_n_fact: ln_gamma(*n as f64 + 1f64),
                    ln_mu: mu.ln(),
                    ln_1m_mu: (1f64 - mu).ln(),
                }
            }
            Normal(m, s) => {
                let sigma: f64 = (*s).into();
                PdfKernel::Normal {
                    mu: (*m).into(),
                    sigma,
                    norm: gaussian_norm(sigma),
                }
            }
            Beta(a, b) => {
                let a: f64 = (*a).into();
                let b: f64 = (*b).into();
                if a >= 8. && b >= 8. && a.max(b) >= 1e5 {
                    let small = a.min(b);
                    let ratio = small / a.max(b);
                    // log sqrt(ab / (2 pi (a+b))) minus Stirling corrections.
                    let log_scale = 0.5
                        * (small.ln() - ratio.ln_1p() - (2. * std::f64::consts::PI).ln())
                        - stirling_tail(a)
                        - stirling_tail(b)
                        + stirling_tail(a + b);
                    return PdfKernel::ConcentratedBeta { a, b, log_scale };
                }
                PdfKernel::Beta {
                    am1: a - 1f64,
                    bm1: b - 1f64,
                    // log-space: 1 / B(a, b) overflows for large a and b
                    ln_beta: log_beta(a, b),
                }
            }
            Gamma(a, b) => {
                let a: f64 = (*a).into();
                let b: f64 = (*b).into();
                PdfKernel::Gamma {
                    am1: a - 1f64,
                    b,
                    // log-space: gamma(a) and x^(a - 1) overflow for large a
                    ln_norm: a * b.ln() - ln_gamma(a),
                }
            }
            LogNormal(mu, sigma) => {
                let sigma: f64 = (*sigma).into();
                PdfKernel::LogNormal {
                    mu: (*mu).into(),
                    sigma,
                    ln_norm: sigma.ln() + 0.5 * (2f64 * std::f64::consts::PI).ln(),
                }
            }
        }
    }

    #[inline(always)]
    fn eval(&self, x: f64) -> f64 {
        match *self {
            PdfKernel::Nan => f64::NAN,
            PdfKernel::Bernoulli { p } => {
                if x == 1f64 {
                    p
                } else if x == 0f64 {
                    1f64 - p
                } else if x.is_nan() {
                    x
                } else {
                    0f64
                }
            }
            PdfKernel::StudentT {
                sqrt_nu,
                half_nu1,
                ln_norm,
            } => (ln_norm - half_nu1 * ln_1p_sq(x.abs() / sqrt_nu)).exp(),
            PdfKernel::Uniform { a, b, density } => {
                if x >= a && x <= b {
                    density
                } else if x.is_nan() {
                    x
                } else {
                    0f64
                }
            }
            PdfKernel::Binomial {
                n,
                ln_n_fact,
                ln_mu,
                ln_1m_mu,
            } => {
                if x.is_nan() {
                    return x;
                }
                if x < 0f64 || x > n as f64 || x.fract() != 0f64 {
                    return 0f64;
                }
                let m = x as usize;
                // log-space: C(n, m) as an integer overflows from n = 63
                let ln_c = ln_n_fact - ln_gamma(m as f64 + 1f64) - ln_gamma((n - m) as f64 + 1f64);
                let succ = if m == 0 { 0f64 } else { m as f64 * ln_mu };
                let fail = if m == n {
                    0f64
                } else {
                    (n - m) as f64 * ln_1m_mu
                };
                (ln_c + succ + fail).exp()
            }
            PdfKernel::Normal { mu, sigma, norm } => gaussian_density(x, mu, sigma, norm),
            PdfKernel::ConcentratedBeta { a, b, log_scale } => {
                if x <= 0. || x >= 1. {
                    return 0.;
                }
                // Work on the smaller side so that 1-x is exact when
                // swapping. Form delta=(a+b)x-a without rounding a+b.
                let (x, a, b) = if x > 0.5 { (1. - x, b, a) } else { (x, a, b) };
                let bx = b * x;
                // Compensate both the product and the subtraction: close
                // to the mean even one lost bit can dominate the density.
                let diff = bx - a;
                let remainder = if a >= bx {
                    bx - (diff + a)
                } else {
                    (bx - diff) - a
                };
                let delta = x.mul_add(a, diff) + (x.mul_add(b, -bx) + remainder);
                let log_x = x.ln();
                let log_y = (-x).ln_1p();
                let deviation = if delta.abs() <= 0.5 * a.min(b) {
                    // Relative displacements about the mean have cancelling
                    // linear terms. Remove those before multiplying by shape.
                    a * log1pmx(delta / a) + b * log1pmx(-delta / b)
                } else {
                    a * (log_x + (b / a).ln_1p()) + b * (log_y + (a / b).ln_1p())
                };
                (log_scale - log_x - log_y + deviation).exp()
            }
            PdfKernel::Beta { am1, bm1, ln_beta } => {
                // x_ln_y ignores x when a = 1 or b = 1
                if x.is_nan() {
                    return x;
                }
                if x < 0f64 || x > 1f64 {
                    return 0f64;
                }
                let right = if bm1 == 0. { 0. } else { bm1 * (-x).ln_1p() };
                (x_ln_y(am1, x) + right - ln_beta).exp()
            }
            PdfKernel::Gamma { am1, b, ln_norm } => {
                // x = inf would give inf - inf below
                if x < 0f64 || x == f64::INFINITY {
                    return 0f64;
                }
                (ln_norm + x_ln_y(am1, x) - b * x).exp()
            }
            PdfKernel::LogNormal { mu, sigma, ln_norm } => {
                if x <= 0f64 {
                    return 0f64;
                }
                // 1 / (x sigma) is folded into the exponent: 1 / x overflows for
                // subnormal x, and exp(-ln x) alone overflows before the 1 / sigma
                let ln_x = x.ln();
                let z = (ln_x - mu) / sigma;
                (-0.5 * z * z - ln_x - ln_norm).exp()
            }
        }
    }

    fn eval_vec(&self, x: &[f64]) -> Vec<f64> {
        // Keep the kernel dispatch out of the common Normal loop.
        if let PdfKernel::Normal { mu, sigma, norm } = *self {
            return x
                .iter()
                .map(|&t| gaussian_density(t, mu, sigma, norm))
                .collect();
        }
        x.iter().map(|&t| self.eval(t)).collect()
    }
}

// log(1+x)-x, with the linear term removed before rounding near zero.
fn log1pmx(x: f64) -> f64 {
    if x.abs() >= 0.01 {
        return x.ln_1p() - x;
    }
    let mut p = 1. / 9.;
    for k in (2..=8).rev() {
        p = x * p + if k % 2 == 0 { -1. } else { 1. } / k as f64;
    }
    x * (x * p)
}

/// RNG for OPDist
impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> RNG for OPDist<T> {
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Vec<f64> {
        match self {
            Bernoulli(prob) => {
                let p: f64 = (*prob).into();
                assert!(p <= 1f64, "Probability should be smaller than 1");

                let mut v = vec![0f64; n];

                // `u < p` keeps Bernoulli(0) at 0 even when the draw is exactly 0;
                // p = 1 is explicit so a closed-range draw of 1 cannot fail it.
                for slot in v.iter_mut() {
                    let uniform = rng.random_range(0f64..=1f64);
                    if p >= 1f64 || uniform < p {
                        *slot = 1f64;
                    }
                }
                v
            }
            StudentT(nu) => {
                let stud = rand_distr::StudentT::<f64>::new((*nu).into()).unwrap();
                stud.sample_iter(rng).take(n).collect()
            }
        }
    }

    fn pdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64 {
        PdfKernel::from_op(self).eval(x.into())
    }

    fn pdf_vec(&self, x: &[f64]) -> Vec<f64> {
        PdfKernel::from_op(self).eval_vec(x)
    }

    fn cdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64 {
        match self {
            Bernoulli(prob) => {
                let k: f64 = x.into();
                // NaN fails every comparison, so it is tested last
                if k >= 1f64 {
                    1f64
                } else if k >= 0f64 {
                    1f64 - (*prob).into()
                } else if k < 0f64 {
                    0f64
                } else {
                    k
                }
            }
            // Out of line: inlined here it made the generic cdf too large to inline
            // at call sites, which slowed the cheap Bernoulli branch about fourfold
            StudentT(nu) => student_t_cdf((*nu).into(), x.into()),
        }
    }
}

/// Student's t cdf with `nu` degrees of freedom
fn student_t_cdf(nu: f64, x: f64) -> f64 {
    let even_nu = nu / 2f64;

    // nu <= 0 or NaN is outside the domain; it would also feed NaN
    // into the branches below
    if x.is_nan() || !(nu > 0f64) {
        return f64::NAN;
    }
    if nu == f64::INFINITY {
        return phi(x);
    }
    if x == 0f64 {
        return 0.5;
    }
    // For large nu, inc_beta loses about 1e-15 nu: its ln_gamma
    // differences cancel and 1 - z is lost (cdf(1) was 0.5 at nu = 2^56).
    // Wallace's normal limit Phi(sign(x) sqrt((nu - 1/2) ln(1 + x^2 / nu)))
    // is off by about 0.02 x^4 / nu^2 instead, so switch where that is
    // smaller: nu^3 >= 2e13 max(|x|, 1)^4. On the tested grid, the observed
    // relative cdf error against mpmath was below 2e-9 near the switch and
    // below 2e-10 for |x| <= 1. These are empirical observations, not
    // uniform error bounds.
    // Compared without logarithms, which cost more than the rest of the
    // test; it differs from comparing logarithms only where nu^3 or x^4
    // overflows
    let t2 = x.abs().max(1f64).powi(2);
    if nu * nu * nu >= 2e13 * t2 * t2 {
        let w2 = (nu - 0.5) * ln_1p_sq(x.abs() / nu.sqrt());
        return phi(w2.sqrt().copysign(x));
    }
    if x.abs() < 1f64 && x.abs() <= nu.sqrt() {
        let r = x.abs() / nu.sqrt();
        let r2 = r * r;
        // Near the centre nu / (x^2 + nu) rounds to 1, so use the
        // complementary argument x^2 / (x^2 + nu) instead. |x| < 1 keeps
        // cdf(x) away from 0, so 0.5 - half does not cancel, and
        // x^2 <= nu keeps the argument at most 1/2: for small nu it
        // would round to 1 even when |x| < 1.
        let half = 0.5 * inc_beta(0.5, even_nu, 1f64 / (1f64 + r2.recip()));
        if x > 0f64 {
            0.5 + half
        } else {
            0.5 - half
        }
    } else {
        // ln(nu / x^2)
        let ln_s2 = nu.ln() - 2f64 * x.abs().ln();
        let tail = if ln_s2 < f64::EPSILON.ln() {
            // z = nu / (x^2 + nu) may underflow; ln z = ln(nu / x^2) - O(z)
            0.5 * inc_beta_half_series(even_nu, ln_s2.exp(), ln_s2)
        } else if even_nu < 1e-3 {
            // inc_beta loses accuracy for tiny a and returns 0 below about 1e-17.
            // Here x^2 >= nu, so z <= 1/2
            let s = nu.sqrt() / x.abs();
            let s2 = s * s;
            let z = s2 / (1f64 + s2);
            0.5 * inc_beta_half_series(even_nu, z, z.ln())
        } else {
            // nu / x^2, formed without squaring x so that it cannot overflow
            let s = nu.sqrt() / x.abs();
            let s2 = s * s;
            0.5 * inc_beta(even_nu, 0.5, s2 / (1f64 + s2))
        };
        // `1 - cdf(-x)` would round a small lower tail to zero
        if x > 0f64 {
            1f64 - tail
        } else {
            tail
        }
    }
}

/// `ln B(a, 1/2)`, exact `ln Γ(1/2)`; `beta` itself overflows for tiny `a`
fn ln_beta_half(a: f64) -> f64 {
    // ln Γ(1/2) = ln √π
    const LN_SQRT_PI: f64 = 0.572_364_942_924_700_1;
    if a >= 20f64 {
        // ln Γ(a) - ln Γ(a + 1/2) cancels, and a + 1/2 rounds to a from 2^53.
        // Its expansion in 1/a, truncated after a^-9, has truncation error < 2e-17 here.
        let w = a.recip();
        let w2 = w * w;
        let series = w
            * (1f64 / 8f64
                + w2 * (-1f64 / 192f64
                    + w2 * (1f64 / 640f64 + w2 * (-17f64 / 14336f64 + w2 * (31f64 / 18432f64)))));
        LN_SQRT_PI - 0.5 * a.ln() + series
    } else {
        ln_gamma(a) + LN_SQRT_PI - ln_gamma(a + 0.5)
    }
}

/// Regularized `I_z(a, 1/2)` for `0 <= z <= 1/2` from the series
/// `B_z(a, b) = z^a Σ_n (1 - b)_n z^n / (n! (a + n))`, with `ln z` given separately
/// so that an underflowing `z` keeps the leading term
fn inc_beta_half_series(a: f64, z: f64, ln_z: f64) -> f64 {
    // a Σ_n ... = 1 + a Σ_{n >= 1} t_n / (a + n), t_n = (1/2)_n z^n / n!
    let mut t = 1f64;
    let mut sum = 0f64;
    // z <= 1/2 shrinks t by at least half per term, so 200 terms reach 1e-60
    for n in 1..=200 {
        let n = n as f64;
        t *= (n - 0.5) / n * z;
        let d = t / (a + n);
        sum += d;
        if !(d > f64::EPSILON * 1e-2 * sum) {
            break;
        }
    }
    (a * ln_z - a.ln() - ln_beta_half(a)).exp() * (1f64 + a * sum)
}

/// `ln(1 + r^2)` for `r >= 0` without overflow of `r^2` and without cancellation near `r = 0`
#[inline]
fn ln_1p_sq(r: f64) -> f64 {
    if r <= 1f64 {
        (r * r).ln_1p()
    } else {
        2f64 * r.ln() + (r * r).recip().ln_1p()
    }
}

/// `x * ln(y)`, and 0 for `x = 0` even if `y = 0`
#[inline]
fn x_ln_y(x: f64, y: f64) -> f64 {
    if x == 0f64 {
        0f64
    } else {
        x * y.ln()
    }
}

/// RNG for TPDist
impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> RNG for TPDist<T> {
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Vec<f64> {
        match self {
            Uniform(start, end) => {
                let mut v = vec![0f64; n];

                for slot in v.iter_mut() {
                    *slot = rng.random_range(*start..=*end).into();
                }
                v
            }

            Binomial(num, mu) => {
                let binom = rand_distr::Binomial::new(*num as u64, (*mu).into()).unwrap();
                binom.sample_iter(rng).take(n).map(|t| t as f64).collect()
            }

            Normal(m, s) => {
                let normal = rand_distr::Normal::<f64>::new((*m).into(), (*s).into()).unwrap();
                normal.sample_iter(rng).take(n).collect()
            }
            //            Normal(m, s) => {
            //                let mut rng = rand::rng();
            //                let mut v = vec![0f64; n];
            //
            //                for i in 0..n {
            //                    v[i] = ziggurat(&mut rng, (*s).into()) + (*m).into();
            //                }
            //                v
            //            }
            Beta(a, b) => {
                let beta = rand_distr::Beta::<f64>::new((*a).into(), (*b).into()).unwrap();
                beta.sample_iter(rng).take(n).collect()
            }
            //            Beta(a, b) => {
            //                let mut rng1 = rand::rng();
            //                let mut rng2 = rand::rng();
            //                let mut v = vec![0f64; n];
            //
            //                let a_f64 = (*a).into();
            //                let b_f64 = (*b).into();
            //
            //                // For acceptance-rejection method
            //                let c_x = (a_f64 - 1f64) / (a_f64 + b_f64 - 2f64);
            //                let c = self.pdf(c_x); // Beta(mode(x) | a, b)
            //
            //                let mut iter_num = 0usize;
            //
            //                while iter_num < n {
            //                    let u1 = rng1.random_range(0f64, 1f64);
            //                    let u2 = rng2.random_range(0f64, 1f64);
            //
            //                    if u2 <= 1f64 / c * self.pdf(u1) {
            //                        v[iter_num] = u1;
            //                        iter_num += 1;
            //                    }
            //                }
            //                v
            //            }
            Gamma(shape, scale) => {
                let gamma =
                    rand_distr::Gamma::<f64>::new((*shape).into(), 1f64 / (*scale).into()).unwrap();
                gamma.sample_iter(rng).take(n).collect()
            } //            Gamma(a, b) => {
            //                let a_f64 = (*a).into();
            //                let b_f64 = (*b).into();
            //
            //                // for Marsaglia & Tsang's Method
            //                let d = a_f64 - 1f64 / 3f64;
            //                let c = 1f64 / (9f64 * d).sqrt();
            //
            //                let mut rng1 = rand::rng();
            //                let mut rng2 = rand::rng();
            //
            //                let mut v = vec![0f64; n];
            //                let mut iter_num = 0usize;
            //
            //                while iter_num < n {
            //                    let u = rng1.random_range(0f64, 1f64);
            //                    let z = ziggurat(&mut rng2, 1f64);
            //                    let w = (1f64 + c * z).powi(3);
            //
            //                    if z >= -1f64 / c && u.ln() < 0.5 * z.powi(2) + d - d * w + d * w.ln() {
            //                        v[iter_num] = d * w / b_f64;
            //                        iter_num += 1;
            //                    }
            //                }
            //                v
            //            }
            LogNormal(mu, sigma) => {
                let log_normal =
                    rand_distr::LogNormal::<f64>::new((*mu).into(), (*sigma).into()).unwrap();
                log_normal.sample_iter(rng).take(n).collect()
            }
        }
    }

    fn pdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64 {
        PdfKernel::from_tp(self).eval(x.into())
    }

    fn pdf_vec(&self, x: &[f64]) -> Vec<f64> {
        PdfKernel::from_tp(self).eval_vec(x)
    }

    fn cdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64 {
        let x: f64 = x.into();
        // inc_beta and inc_gamma panic on NaN
        if x.is_nan() {
            return x;
        }
        match self {
            Uniform(a, b) => {
                let a: f64 = (*a).into();
                let b: f64 = (*b).into();

                if x < a {
                    0f64
                } else if x <= b {
                    (x - a) / (b - a)
                } else {
                    1f64
                }
            }
            Binomial(n, mu) => {
                let n = *n;
                let p = (*mu).into();
                let q = 1f64 - p;
                let k = x.floor();
                if k < 0f64 {
                    0f64
                } else if k >= n as f64 {
                    1f64
                } else {
                    inc_beta(n as f64 - k, k + 1f64, q)
                }
            }
            Normal(m, s) => phi(standardize(x, (*m).into(), (*s).into())),
            Beta(a, b) => {
                let a: f64 = (*a).into();
                let b: f64 = (*b).into();

                if x <= 0f64 {
                    0f64
                } else if x >= 1f64 {
                    1f64
                } else {
                    inc_beta(a, b, x)
                }
            }
            Gamma(a, b) => {
                let a: f64 = (*a).into();
                let b: f64 = (*b).into();

                if x <= 0f64 {
                    0f64
                } else {
                    inc_gamma(a, b * x)
                }
            }
            LogNormal(mu, sigma) => {
                if x <= 0f64 {
                    0f64
                } else {
                    phi(standardize(x.ln(), (*mu).into(), (*sigma).into()))
                }
            }
        }
    }
}

impl WeightedUniform<f64> {
    /// Alias table over the intervals. The weights are densities, so an
    /// interval has probability weight * width.
    pub(crate) fn interval_alias(&self) -> WeightedAliasIndex<f64> {
        let probs: Vec<f64> = self
            .weights
            .iter()
            .zip(self.intervals.iter())
            .map(|(w, (a, b))| w * (b - a))
            .collect();
        WeightedAliasIndex::new(probs).unwrap()
    }

    /// Replaces `idx` with `n` interval indices, then `x` with one point per
    /// index. All indices are drawn before any point, which is the stream
    /// order of `sample_with_rng`.
    pub(crate) fn sample_indexed<R: Rng>(
        &self,
        alias: &WeightedAliasIndex<f64>,
        rng: &mut R,
        n: usize,
        idx: &mut Vec<usize>,
        x: &mut Vec<f64>,
    ) {
        idx.clear();
        idx.extend((0..n).map(|_| alias.sample(rng)));
        x.clear();
        x.extend(idx.iter().map(|&i| {
            let (l, r) = self.intervals[i];
            rng.random_range(l..=r)
        }));
    }
}

impl RNG for WeightedUniform<f64> {
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Vec<f64> {
        // Same stream as `sample_indexed`: all indices, then all points. The
        // second collect reuses the index allocation in place.
        let alias = self.interval_alias();
        let idx: Vec<usize> = (0..n).map(|_| alias.sample(rng)).collect();
        idx.into_iter()
            .map(|i| {
                let (l, r) = self.intervals[i];
                rng.random_range(l..=r)
            })
            .collect()
    }

    fn pdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64 {
        let x: f64 = x.into();
        if x < self.intervals[0].0 || x > self.intervals[self.intervals.len() - 1].1 {
            return 0f64;
        }
        let idx = find_interval(self.intervals(), x);
        if x < self.intervals[idx].0 {
            // x is in a gap left by an interval of zero weight
            return 0f64;
        }
        self.weights[idx] / self.sum
    }

    fn cdf<S: PartialOrd + SampleUniform + Copy + Into<f64>>(&self, x: S) -> f64 {
        let x: f64 = x.into();
        if self.cumulative.is_empty() {
            return self
                .weights
                .iter()
                .zip(&self.intervals)
                .fold(0., |acc, (w, (a, b))| acc + w * (x.max(*a).min(*b) - a))
                / self.sum;
        }
        let i = self.intervals.partition_point(|&(_, end)| end <= x);
        let mut mass = if i == 0 { 0. } else { self.cumulative[i - 1] };
        if let Some(&(start, _)) = self.intervals.get(i) {
            mass += self.weights[i] * (x.max(start) - start);
        }
        mass / self.sum
    }
}

impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> Statistics for OPDist<T> {
    type Array = Vec<f64>;
    type Value = f64;

    fn mean(&self) -> Self::Value {
        match self {
            Bernoulli(mu) => (*mu).into(),
            StudentT(nu) => {
                // The mean is undefined for nu <= 1
                if (*nu).into() > 1f64 {
                    0f64
                } else {
                    f64::NAN
                }
            }
        }
    }

    fn var(&self) -> Self::Value {
        match self {
            Bernoulli(mu) => {
                let mu_f64 = (*mu).into();
                mu_f64 * (1f64 - mu_f64)
            }
            StudentT(nu) => {
                let nu_f64 = (*nu).into();
                if nu_f64 > 2f64 {
                    nu_f64 / (nu_f64 - 2f64)
                } else if nu_f64 > 1f64 {
                    f64::INFINITY
                } else {
                    f64::NAN
                }
            }
        }
    }

    fn sd(&self) -> Self::Value {
        match self {
            Bernoulli(_mu) => self.var().sqrt(),
            StudentT(_nu) => self.var().sqrt(),
        }
    }

    fn cov(&self) -> Self::Array {
        unimplemented!()
    }

    fn cor(&self) -> Self::Array {
        unimplemented!()
    }
}

impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> Statistics for TPDist<T> {
    type Array = Vec<f64>;
    type Value = f64;

    fn mean(&self) -> Self::Value {
        match self {
            Uniform(a, b) => ((*a).into() + (*b).into()) / 2f64,
            Binomial(n, mu) => (*n as f64) * (*mu).into(),
            Normal(m, _s) => (*m).into(),
            Beta(a, b) => (*a).into() / ((*a).into() + (*b).into()),
            Gamma(a, b) => (*a).into() / (*b).into(),
            LogNormal(mu, sigma) => {
                let mu_f64 = (*mu).into();
                let sigma_f64 = (*sigma).into();
                E.powf(mu_f64 + 0.5 * sigma_f64.powi(2))
            }
        }
    }

    fn var(&self) -> Self::Value {
        match self {
            Uniform(a, b) => ((*b).into() - (*a).into()).powi(2) / 12f64,
            Binomial(n, mu) => (*n as f64) * (*mu).into() * (1f64 - (*mu).into()),
            Normal(_m, s) => (*s).into().powi(2),
            Beta(a, b) => {
                let a_f64 = (*a).into();
                let b_f64 = (*b).into();
                a_f64 * b_f64 / ((a_f64 + b_f64).powi(2) * (a_f64 + b_f64 + 1f64))
            }
            Gamma(a, b) => (*a).into() / (*b).into().powi(2),
            LogNormal(mu, sigma) => {
                let mu_f64 = (*mu).into();
                let sigma_f64 = (*sigma).into();
                (E.powf(sigma_f64.powi(2)) - 1f64) * E.powf(2f64 * mu_f64 + sigma_f64.powi(2))
            }
        }
    }

    fn sd(&self) -> Self::Value {
        match self {
            Uniform(_a, _b) => self.var().sqrt(),
            Binomial(_n, _mu) => self.var().sqrt(),
            Normal(_m, s) => (*s).into(),
            Beta(_a, _b) => self.var().sqrt(),
            Gamma(_a, _b) => self.var().sqrt(),
            LogNormal(_mu, _sigma) => self.var().sqrt(),
        }
    }

    fn cov(&self) -> Self::Array {
        unimplemented!()
    }

    fn cor(&self) -> Self::Array {
        unimplemented!()
    }
}

impl Statistics for WeightedUniform<f64> {
    type Array = Vec<f64>;
    type Value = f64;

    fn mean(&self) -> Self::Value {
        self.intervals()
            .iter()
            .zip(self.weights().iter())
            .map(|((l, r), w)| (r.powi(2) - l.powi(2)) / 2f64 * w)
            .sum::<f64>()
            / self.sum
    }

    fn var(&self) -> Self::Value {
        let mean = self.mean();
        self.intervals()
            .iter()
            .zip(self.weights().iter())
            .map(|((l, r), w)| w * (r.powi(3) - l.powi(3)) / 3f64)
            .sum::<f64>()
            / self.sum
            - mean * mean
    }

    fn sd(&self) -> Self::Value {
        self.var().sqrt()
    }

    fn cov(&self) -> Self::Array {
        vec![self.var()]
    }

    fn cor(&self) -> Self::Array {
        vec![1f64]
    }
}

/// Multivariate Random Number Generator Trait
pub trait MVRNG {
    /// Extract samples of multivariate distributions (Returns an n x k Matrix)
    fn sample(&self, n: usize) -> Matrix {
        let mut rng = rand::rng();
        self.sample_with_rng(&mut rng, n)
    }

    /// Extract samples of distributions with specific rng
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Matrix;

    /// Probability Density Function
    fn pdf(&self, x: &[f64]) -> f64 {
        self.ln_pdf(x).exp()
    }

    /// Log Probability Density Function
    fn ln_pdf(&self, x: &[f64]) -> f64;
}

impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> Statistics for MVDist<T> {
    type Array = Matrix;
    type Value = Vec<f64>;

    fn mean(&self) -> Self::Value {
        match self {
            MVDist::Dirichlet(alpha_t) => {
                let alpha: Vec<f64> = alpha_t.iter().map(|&a| a.into()).collect();
                let alpha0: f64 = alpha.iter().sum();
                alpha.iter().map(|&a| a / alpha0).collect()
            }
        }
    }

    fn var(&self) -> Self::Value {
        match self {
            MVDist::Dirichlet(alpha_t) => {
                let alpha: Vec<f64> = alpha_t.iter().map(|&a| a.into()).collect();
                let alpha0: f64 = alpha.iter().sum();
                let norm = alpha0.powi(2) * (alpha0 + 1.0);
                alpha.iter().map(|&a| a * (alpha0 - a) / norm).collect()
            }
        }
    }

    fn sd(&self) -> Self::Value {
        self.var().into_iter().map(|v| v.sqrt()).collect()
    }

    fn cov(&self) -> Self::Array {
        match self {
            MVDist::Dirichlet(alpha_t) => {
                let alpha: Vec<f64> = alpha_t.iter().map(|&a| a.into()).collect();
                let alpha0: f64 = alpha.iter().sum();
                let k = alpha.len();
                let norm = alpha0.powi(2) * (alpha0 + 1.0);
                let mut cov_data = vec![0f64; k * k];

                for i in 0..k {
                    for j in 0..k {
                        let idx = i * k + j;
                        if i == j {
                            cov_data[idx] = alpha[i] * (alpha0 - alpha[i]) / norm;
                        } else {
                            cov_data[idx] = -alpha[i] * alpha[j] / norm;
                        }
                    }
                }

                matrix(cov_data, k, k, Row)
            }
        }
    }

    fn cor(&self) -> Self::Array {
        let cov_matrix = self.cov();
        let sd_vec = self.sd();
        let k = sd_vec.len();

        let mut cor_data = vec![0f64; k * k];

        for i in 0..k {
            for j in 0..k {
                let idx = i * k + j;
                cor_data[idx] = cov_matrix[(i, j)] / (sd_vec[i] * sd_vec[j]);
            }
        }
        matrix(cor_data, k, k, Row)
    }
}

impl<T: PartialOrd + SampleUniform + Copy + Into<f64>> MVRNG for MVDist<T> {
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Matrix {
        match self {
            MVDist::Dirichlet(alpha_t) => {
                let k = alpha_t.len();
                let mut sample_data = vec![0f64; n * k];
                if n == 0 || k == 0 {
                    return matrix(sample_data, n, k, Row);
                }

                let gammas: Vec<rand_distr::Gamma<f64>> = alpha_t
                    .iter()
                    .map(|&a| rand_distr::Gamma::new(a.into(), 1.0).unwrap())
                    .collect();

                for row in sample_data.chunks_exact_mut(k) {
                    let mut sum = 0f64;
                    for (y, gamma_dist) in row.iter_mut().zip(gammas.iter()) {
                        *y = gamma_dist.sample(rng);
                        sum += *y;
                    }
                    for y in row.iter_mut() {
                        *y /= sum;
                    }
                }

                matrix(sample_data, n, k, Row)
            }
        }
    }

    fn ln_pdf(&self, x: &[f64]) -> f64 {
        match self {
            MVDist::Dirichlet(alpha_t) => {
                let alpha: Vec<f64> = alpha_t.iter().map(|&a| a.into()).collect();
                assert_eq!(
                    alpha.len(),
                    x.len(),
                    "Arguments must have correct dimensions."
                );

                let mut term = 0f64;
                let mut sum_x = 0f64;
                let mut sum_alpha_ln_gamma = 0f64;
                let mut alpha0 = 0f64;

                for (&x_i, &alpha_i) in x.iter().zip(alpha.iter()) {
                    assert!(x_i > 0f64 && x_i < 1f64, "Arguments must be in (0, 1)");

                    term += (alpha_i - 1.0) * x_i.ln();
                    sum_alpha_ln_gamma += ln_gamma(alpha_i);
                    sum_x += x_i;
                    alpha0 += alpha_i;
                }

                assert!((sum_x - 1.0).abs() < 1e-4, "Arguments must sum up to 1");

                term + ln_gamma(alpha0) - sum_alpha_ln_gamma
            }
        }
    }
}

/// Matrix-Variate Random Number Generator Trait
pub trait MatRNG {
    /// Extract samples of matrix-variate distributions
    fn sample(&self, n: usize) -> Vec<Matrix> {
        let mut rng = rand::rng();
        self.sample_with_rng(&mut rng, n)
    }

    /// Extract samples of distributions with specific rng
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Vec<Matrix>;

    /// Probability Density Function
    fn pdf(&self, x: &Matrix) -> f64 {
        self.ln_pdf(x).exp()
    }

    /// Log Probability Density Function
    fn ln_pdf(&self, x: &Matrix) -> f64;
}

impl Statistics for MatDist {
    type Array = Matrix;
    type Value = Matrix;

    fn mean(&self) -> Self::Value {
        match self {
            MatDist::Wishart(df, scale) => scale.clone() * *df,
        }
    }

    fn var(&self) -> Self::Value {
        match self {
            MatDist::Wishart(df, scale) => {
                let p = scale.row;
                let mut v = matrix(vec![0f64; p * p], p, p, Row);
                for i in 0..p {
                    for j in 0..p {
                        v[(i, j)] = *df * (scale[(i, j)].powi(2) + scale[(i, i)] * scale[(j, j)]);
                    }
                }
                v
            }
        }
    }

    fn sd(&self) -> Self::Value {
        self.var().fmap(|x| x.sqrt())
    }

    fn cov(&self) -> Self::Array {
        match self {
            MatDist::Wishart(df, scale) => {
                let p = scale.row;
                let p_sq = p * p;

                // Allocate a flattened p^2 x p^2 covariance matrix
                let mut cov_mat = zeros(p_sq, p_sq);

                for i in 0..p {
                    for j in 0..p {
                        for k in 0..p {
                            for l in 0..p {
                                let row_idx = i * p + j;
                                let col_idx = k * p + l;

                                cov_mat[(row_idx, col_idx)] = *df
                                    * (scale[(i, k)] * scale[(j, l)]
                                        + scale[(i, l)] * scale[(j, k)]);
                            }
                        }
                    }
                }
                cov_mat
            }
        }
    }

    fn cor(&self) -> Self::Array {
        let cov_mat = self.cov();
        let sd_mat = self.sd();
        let p = sd_mat.row;
        let p_sq = p * p;

        let mut cor_mat = zeros(p_sq, p_sq);

        for i in 0..p {
            for j in 0..p {
                for k in 0..p {
                    for l in 0..p {
                        let row_idx = i * p + j;
                        let col_idx = k * p + l;

                        // Scale the covariance element by the standard deviations
                        cor_mat[(row_idx, col_idx)] =
                            cov_mat[(row_idx, col_idx)] / (sd_mat[(i, j)] * sd_mat[(k, l)]);
                    }
                }
            }
        }
        cor_mat
    }
}

impl MatRNG for MatDist {
    #[cfg_attr(not(feature = "O3"), allow(unused))]
    fn sample_with_rng<R: Rng + Clone>(&self, rng: &mut R, n: usize) -> Vec<Matrix> {
        match self {
            MatDist::Wishart(df, scale) => {
                let p = scale.row;

                #[cfg(feature = "O3")]
                {
                    // Bartlett Decomposition Requires Cholesky on the Scale Matrix
                    let l_mat = scale.cholesky(UPLO::Lower);
                    let mut samples = Vec::with_capacity(n);
                    if n == 0 {
                        return samples;
                    }
                    let normal = rand_distr::StandardNormal;
                    let chis: Vec<rand_distr::ChiSquared<f64>> = (0..p)
                        .map(|i| rand_distr::ChiSquared::new(*df - i as f64).unwrap())
                        .collect();

                    for _ in 0..n {
                        let mut a_mat = matrix(vec![0f64; p * p], p, p, Row);

                        // Populate the Bartlett Matrix A
                        for i in 0..p {
                            for j in 0..=i {
                                if i == j {
                                    a_mat[(i, i)] = chis[i].sample(rng).sqrt();
                                } else {
                                    a_mat[(i, j)] = rng.sample(normal);
                                }
                            }
                        }

                        // Compute X = L * A * A^T * L^T
                        let la = &l_mat * &a_mat;
                        let x = &la * &la.t();

                        samples.push(x);
                    }

                    samples
                }
                #[cfg(not(feature = "O3"))]
                {
                    unimplemented!(
                        "Wishart sampling requires the 'O3' feature for Cholesky decomposition."
                    );
                }
            }
        }
    }

    fn ln_pdf(&self, x: &Matrix) -> f64 {
        match self {
            MatDist::Wishart(df, scale) => {
                let p_usize = scale.row;
                let p = p_usize as f64;

                assert!(
                    *df > p - 1.0,
                    "Degrees of freedom must be greater than p - 1"
                );

                assert_eq!(
                    x.row, p_usize,
                    "Input matrix X dimensions must match scale matrix V"
                );

                assert_eq!(x.col, p_usize, "Input matrix X must be a square matrix");

                // X must be symmetric and have strictly positive diagonals
                for i in 0..p_usize {
                    // A positive definite matrix must have strictly positive diagonal elements
                    if x[(i, i)] <= 0f64 {
                        return std::f64::NEG_INFINITY;
                    }

                    for j in 0..i {
                        if (x[(i, j)] - x[(j, i)]).abs() > 1e-7 {
                            return std::f64::NEG_INFINITY;
                        }
                    }
                }

                // X must have a positive determinant
                let det_x = x.det();
                if det_x <= 0f64 {
                    return std::f64::NEG_INFINITY;
                }

                let det_v = scale.det();
                assert!(det_v > 0f64, "Scale matrix V must be positive definite");

                let inv_v = scale.inv();

                // Trace of (V^-1 * X)
                let v_inv_x = &inv_v * x;
                let tr_v_inv_x = v_inv_x.diag().iter().sum::<f64>();

                let term1 = (*df - p - 1.0) / 2.0 * det_x.ln();
                let term2 = -0.5 * tr_v_inv_x;
                let term3 = -(*df * p) / 2.0 * 2f64.ln();
                let term4 = -(*df / 2.0) * det_v.ln();
                let term5 = -mv_ln_gamma(p_usize, *df / 2.0);

                term1 + term2 + term3 + term4 + term5
            }
        }
    }
}

fn mv_ln_gamma(p: usize, a: f64) -> f64 {
    let p_f64 = p as f64;

    if a <= (p_f64 - 1.0) / 2.0 {
        return f64::NAN;
    }

    let mut sum = p_f64 * (p_f64 - 1.0) / 4.0 * std::f64::consts::PI.ln();
    for j in 1..=p {
        sum += ln_gamma(a + (1.0 - j as f64) / 2.0);
    }

    sum
}
