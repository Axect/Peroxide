use crate::special::lanczos::{gamma_approx, lanczos_sum, ln_gamma_approx};
use std::f64::consts::PI;

/// Gaussian function
///
/// `N(x|μ,σ) = 1/√(2πσ^2) exp(-(x-μ)^2/(2σ^2))`
#[inline]
pub fn gaussian(x: f64, mu: f64, sigma: f64) -> f64 {
    gaussian_density(x, mu, sigma, gaussian_norm(sigma))
}

#[inline]
pub(crate) fn gaussian_norm(sigma: f64) -> f64 {
    // Dividing last avoids overflow of sqrt(2 pi) * sigma.
    (2. * PI).sqrt().recip() / sigma
}

#[cfg(feature = "rand")]
#[inline]
pub(crate) fn standardize(x: f64, mu: f64, sigma: f64) -> f64 {
    let diff = x - mu;
    if difference_overflowed(diff, x, mu) {
        x / sigma - mu / sigma
    } else {
        diff / sigma
    }
}

#[inline]
fn difference_overflowed(diff: f64, x: f64, mu: f64) -> bool {
    diff.is_infinite() && x.is_finite() && mu.is_finite()
}

#[inline(always)]
pub(crate) fn gaussian_density(x: f64, mu: f64, sigma: f64, norm: f64) -> f64 {
    let diff = x - mu;
    let z = diff / sigma;
    let exponent = -0.5 * z * z;
    // A finite exponent in this range rules out overflow of x - mu.
    // For |sigma| <= 1 a scaled subtraction still overflows if x - mu did,
    // and a normalizer of magnitude <= 1 cannot amplify an underflowed exp.
    // When both bounds are known at compile time, no per-sample guard is needed.
    if (exponent >= -708. && norm.is_finite()) || (sigma.abs() <= 1. && norm.abs() <= 1.) {
        norm * exponent.exp()
    } else {
        gaussian_density_extreme(x, mu, sigma, norm, diff, exponent)
    }
}

#[cold]
#[inline(never)]
fn gaussian_density_extreme(
    x: f64,
    mu: f64,
    sigma: f64,
    norm: f64,
    diff: f64,
    exponent: f64,
) -> f64 {
    let exponent = if difference_overflowed(diff, x, mu) {
        let z = x / sigma - mu / sigma;
        -0.5 * z * z
    } else {
        exponent
    };
    // The exponential can underflow before multiplication by a large
    // normalizer, or the normalizer alone can overflow.
    if sigma > 0. && (!norm.is_finite() || (norm > 1. && exponent < -708.)) {
        (exponent - sigma.ln() - 0.5 * (2. * PI).ln()).exp()
    } else {
        norm * exponent.exp()
    }
}

/// Gamma function
///
/// # Description
/// Uses a rational Lanczos approximation ($g=8.5, n=12$) for positive arguments
/// and reflection with reduced sine arguments for negative nonintegers. A
/// precomputed table of factorials rounded to `f64` is used for positive integer
/// arguments from 1 through 171. Accuracy depends on floating-point rounding and
/// the underlying elementary functions.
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
/// $\ln|\Gamma(x)|$. A local series for $\ln\Gamma(2+\epsilon)$, $|\epsilon| \le 1/2$,
/// combined with exact unit shifts for $-1/2 < x < 8$, reduces cancellation near
/// the zeros at 1 and 2. The rational Lanczos approximation ($g=8.5, n=12$) is
/// used for larger arguments and reflection for $x \le -1/2$. Relative accuracy
/// can deteriorate near the negative zeros of $\ln|\Gamma(x)|$.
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
/// Both shapes must be positive. The result is symmetric in `a` and `b`.
pub fn beta(a: f64, b: f64) -> f64 {
    assert!(
        a > 0. && b > 0.,
        "Bad args in beta: z and w must be positive"
    );
    let (x, y) = if a < b { (a, b) } else { (b, a) };
    // B(1,y) = 1/y and B(k+1,y) = B(k,y) k/(y+k).
    // For short integer products all intermediate factors are <= 1.
    if x <= 16. && x.fract() == 0. {
        let mut value = y.recip();
        for k in 1..x as usize {
            let k = k as f64;
            value *= k / (y + k);
        }
        return value;
    }
    if y == 1. {
        return x.recip();
    }
    if y < 8. {
        // B(x,y) = (1/x + 1/y) B(1+x,1+y) (1+x+y).
        // The last two factors together differ from 1 by O(x) uniformly
        // for y < 8. Avoid overflowing the unnormalized Lanczos sums.
        if x <= 1e-300 {
            return x.recip() + y.recip();
        }
        return small_beta(x, y);
    }
    log_beta(x, y).exp()
}

// B(x,y) for 1e-300 < x <= y < 8 from the Lanczos form of the three Gamma values,
// Gamma(z) = L(z) t^(z-1/2) e^(-t) with t = z + 8. The exponentials cancel to
// e^-8 exactly, and the powers are regrouped into bases below one with
// exponents below 8, so rounding each t costs only a few ulps.
#[inline]
fn small_beta(x: f64, y: f64) -> f64 {
    const EXP_MINUS_8: f64 = 3.3546262790251185e-4;
    let s = x + y;
    let (tx, ty, ts) = (x + 8., y + 8., s + 8.);
    // Divide first to avoid forming L(x) L(y) when both shapes are tiny.
    let l = lanczos_sum(x) * (lanczos_sum(y) / lanczos_sum(s));
    l * EXP_MINUS_8 * (x * (tx / ts).ln() + (y - 0.5) * (ty / ts).ln()).exp() / tx.sqrt()
}

// Remainder of Stirling's log-gamma formula, through x^-11 for x >= 8.
// The first omitted term is 1/(156 x^13).
pub(crate) fn stirling_tail(x: f64) -> f64 {
    let t = x.recip();
    let z = t * t;
    t * (1. / 12.
        + z * (-1. / 360.
            + z * (1. / 1260. + z * (-1. / 1680. + z * (1. / 1188. - z * 691. / 360360.)))))
}

pub(crate) fn log_beta(a: f64, b: f64) -> f64 {
    if !(a > 0. && b > 0.) {
        return f64::NAN;
    }
    let (x, y) = if a < b { (a, b) } else { (b, a) };
    if x == 1. {
        return -y.ln();
    }
    if y == 1. {
        return -x.ln();
    }
    if y < 8. {
        // Below 1e-300 the Beta value itself can overflow.
        return if x > 1e-300 {
            small_beta(x, y).ln()
        } else {
            ln_gamma(x) + ln_gamma(y) - ln_gamma(x + y)
        };
    }
    // Cancel the large terms in log Gamma(y) - log Gamma(x+y)
    // analytically. Even x+y == y in floating point is harmless here.
    let r = x / y;
    let l = r.ln_1p();
    let tail = stirling_tail(y) - stirling_tail(x + y);
    if x < 8. {
        ln_gamma(x) - x * y.ln() + (x - y * l) - (x - 0.5) * l + tail
    } else {
        0.5 * ((2. * PI).ln() - y.ln()) + (x - 0.5) * (r.ln() - l) - y * l + stirling_tail(x) + tail
    }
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
#[inline]
pub fn phi(x: f64) -> f64 {
    // Avoid cancellation of 1 + erf in the lower tail.
    0.5 * erfc(-x * std::f64::consts::FRAC_1_SQRT_2)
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
