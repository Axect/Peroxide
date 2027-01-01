use crate::special::lanczos::{gamma_approx, ln_gamma_approx};
use std::f64::consts::PI;

/// Gaussian function
///
/// `N(x|μ,σ) = 1/√(2πσ^2) exp(-(x-μ)^2/(2σ^2))`
pub fn gaussian(x: f64, mu: f64, sigma: f64) -> f64 {
    1f64 / ((2f64 * PI).sqrt() * sigma) * (-0.5 * ((x - mu) / sigma).powi(2)).exp()
}

/// Gamma function
///
/// # Description
/// Lanczos approximation ($g=8.5, n=12$) in rational form for $x > 0$, an exact
/// table for integer $x \le 171$, and reflection with an exactly reduced
/// $\sin(\pi x)$ for $x < 0$.
///
/// Against 40-digit mpmath references on about 47,000 points in $(-200, 171.6)$,
/// including neighbors of every pole down to one ulp, the worst relative error
/// measured where the result is a normal f64 was $1.6 \times 10^{-15}$.
///
/// Special values: $\Gamma(+0) = +\infty$, $\Gamma(-0) = -\infty$, `NaN` at the
/// negative integers and $-\infty$, $+\infty$ for $x > 171.62\ldots$, and a signed
/// zero for $x < -200$, where $|\Gamma(x)|$ underflows.
///
/// # References
/// * [Robert Munafo, Coefficients for the Lanczos Approximation to the Gamma Function](https://mrob.com/pub/ries/lanczos-gamma.html)
/// * [Paul Godfrey, A note on the computation of the convergent Lanczos complex Gamma approximation (web page), 2001.](http://my.fit.edu/~gabdo/gamma.txt)
pub fn gamma(x: f64) -> f64 {
    gamma_approx(x)
}

/// Logarithm Gamma function
///
/// # Description
/// $\ln|\Gamma(x)|$. Uses a series for $\ln\Gamma(2+\epsilon)$ on $[-1/2, 7/2)$,
/// so the zeros at 1 and 2 keep full relative accuracy, the Lanczos approximation
/// ($g=8.5, n=12$) above, and reflection for $x \le -1/2$.
///
/// Against 40-digit mpmath references, the worst relative error measured for
/// $10^{-3} \le x \le 10^{300}$ was $6.1 \times 10^{-16}$. For $-200 < x < 0$ the
/// measured absolute error stayed below 3 ulps of $\max(1, |\ln|\Gamma(x)||,
/// \ln\Gamma(-x))$, so relative accuracy drops next to the zeros of
/// $\ln|\Gamma(x)|$, for example near $x = -2.457$.
///
/// Returns $+\infty$ at the poles ($0$ and the negative integers) and at $\pm\infty$.
///
/// # References
/// * [Robert Munafo, Coefficients for the Lanczos Approximation to the Gamma Function](https://mrob.com/pub/ries/lanczos-gamma.html)
/// * [Paul Godfrey, A note on the computation of the convergent Lanczos complex Gamma approximation (web page), 2001.](http://my.fit.edu/~gabdo/gamma.txt)
pub fn ln_gamma(x: f64) -> f64 {
    ln_gamma_approx(x)
}

/// Pochhammer symbol
pub fn poch(x: f64, n: usize) -> f64 {
    let mut s = 1f64;
    for i in 0..n {
        s *= x + i as f64;
    }
    s
}

// /// Digamma function
// ///
// /// Wrapper of `digamma` function of `special` crate
// pub fn digamma(x: f64) -> f64 {
//     x.digamma()
// }

/// Regularized incomplete gamma integral (Lower)
///
/// Uses a positive series at least five standard deviations below the
/// mean for shapes from 100 to 10^7, and `puruspe::gammp` elsewhere.
pub fn inc_gamma(a: f64, x: f64) -> f64 {
    // A fixed x/a threshold can cut through a representable tail
    // truncated to zero by the quadrature backend. Bound the shape too:
    // near the mean the cost of the series grows as sqrt(a).
    if !((100.0..=1e7).contains(&a) && x >= 0. && x <= a - 5. * a.sqrt()) {
        return puruspe::gammp(a, x);
    }
    if x == 0. {
        return 0.;
    }
    // P(a,x) = exp(-x) x^a / Gamma(a+1) times
    // 1 + x/(a+1) + x^2/((a+1)(a+2)) + ...
    // Use Stirling's expansion for the log prefactor, cancelling the
    // a*ln(a) terms analytically. The next term is 1/(1188 a^9).
    let inv = a.recip();
    let z = inv * inv;
    let correction = inv * (1. / 12. + z * (-1. / 360. + z * (1. / 1260. - z / 1680.)));
    let delta = (x - a) / a;
    let log_prefactor = a * (delta.ln_1p() - delta)
        - 0.5 * (a.ln() + (2. * std::f64::consts::PI).ln())
        - correction;
    // Every successive ratio is bounded by x/a. The unsummed tail
    // after each term is therefore at most term * x/(a-x).
    let bound = x / (a - x);
    let mut sum = 1.;
    let mut term = 1.;
    let mut k = 1.;
    while bound * term > f64::EPSILON * sum {
        term *= x / (a + k);
        sum += term;
        k += 1.;
    }
    (log_prefactor + sum.ln()).exp()
}

/// Inverse of regularized incomplete gamma integral (Lower)
///
/// Wrapper of `invgammp` function of `puruspe` crate
pub fn inv_inc_gamma(p: f64, a: f64) -> f64 {
    puruspe::invgammp(p, a)
}

/// Error function
///
/// Wrapper of `erf` function of `puruspe` crate
pub fn erf(x: f64) -> f64 {
    puruspe::erf(x)
}

/// Complement error function
///
/// Wrapper of `erfc` function of `puruspe` crate
pub fn erfc(x: f64) -> f64 {
    puruspe::erfc(x)
}

/// Inverse error function
///
/// Wrapper of `inverf` function of `puruspe` crate
pub fn inv_erf(x: f64) -> f64 {
    puruspe::inverf(x)
}

/// Inverse complementary error function
///
/// Wrapper of `inverfc` function of `puruspe` crate
pub fn inv_erfc(p: f64) -> f64 {
    puruspe::inverfc(p)
}

/// Beta function
///
/// Wrapper of `beta` function of `puruspe` crate
pub fn beta(a: f64, b: f64) -> f64 {
    puruspe::beta(a, b)
}

/// Regularized incomplete Beta function
///
/// Wrapper of `betai` function of `puruspe` crate
pub fn inc_beta(a: f64, b: f64, x: f64) -> f64 {
    puruspe::betai(a, b, x)
}

/// Inverse regularized incomplete beta function
///
/// Wrapper of `invbetai` function of `puruspe` crate
pub fn inv_inc_beta(p: f64, a: f64, b: f64) -> f64 {
    puruspe::invbetai(p, a, b)
}

/// Phi (CDF for Normal Dist)
///
/// $$\Phi(x) = \frac{1}{2}\left[1 + \text{erf}\left(\frac{x}{\sqrt{2}}\right) \right]$$
pub fn phi(x: f64) -> f64 {
    0.5 * (1f64 + erf(x / 2f64.sqrt()))
}

/// The principal branch of the Lambert W function, W_0(`z`).
///
/// Returns [`NAN`](f64::NAN) if the given input is smaller than -1/e (≈ -0.36787944117144233).
///
/// Use [`Precise`](LambertWAccuracyMode::Precise) for 50 bits of accuracy and the [`Simple`](LambertWAccuracyMode::Simple) mode
/// for only 24 bits, but with faster execution time.
///
/// Wrapper of the `lambert_w_0` and `sp_lambert_w_0` functions of the `puruspe` crate.
///
/// # Reference
///
/// [Toshio Fukushima, Precise and fast computation of Lambert W function by piecewise minimax rational function approximation with variable transformation](https://www.researchgate.net/publication/346309410_Precise_and_fast_computation_of_Lambert_W_function_by_piecewise_minimax_rational_function_approximation_with_variable_transformation)
pub fn lambert_w0(z: f64, mode: LambertWAccuracyMode) -> f64 {
    match mode {
        LambertWAccuracyMode::Precise => puruspe::lambert_w0(z),
        LambertWAccuracyMode::Simple => puruspe::sp_lambert_w0(z),
    }
}

/// The secondary branch of the Lambert W function, W_-1(`z`).
///
/// Returns [`NAN`](f64::NAN) if the given input is positive or smaller than -1/e (≈ -0.36787944117144233).
///
/// Use [`Precise`](LambertWAccuracyMode::Precise) for 50 bits of accuracy and the [`Simple`](LambertWAccuracyMode::Simple) mode
/// for only 24 bits, but with faster execution time.
///
/// Wrapper of the `lambert_w_m1` and `sp_lambert_w_m1` functions of the `puruspe` crate.
///
/// # Reference
///
/// [Toshio Fukushima, Precise and fast computation of Lambert W function by piecewise minimax rational function approximation with variable transformation](https://www.researchgate.net/publication/346309410_Precise_and_fast_computation_of_Lambert_W_function_by_piecewise_minimax_rational_function_approximation_with_variable_transformation)
pub fn lambert_wm1(z: f64, mode: LambertWAccuracyMode) -> f64 {
    match mode {
        LambertWAccuracyMode::Precise => puruspe::lambert_wm1(z),
        LambertWAccuracyMode::Simple => puruspe::sp_lambert_wm1(z),
    }
}

/// Decides the accuracy mode of the Lambert W functions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LambertWAccuracyMode {
    /// Faster, 24 bits of accuracy.
    Simple,
    /// Slower, 50 bits of accuracy.
    Precise,
}
