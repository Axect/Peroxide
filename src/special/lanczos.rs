//! Gamma and log-Gamma evaluation, and the Lanczos coefficient generator

use crate::statistics::ops::{double_factorial, C};
use crate::structure::matrix::Matrix;
use crate::traits::matrix::MatrixTrait;
use crate::traits::pointer::{Oxide, RedoxCommon};
use crate::util::non_macro::zeros;
use crate::util::useful::sgn;
use std::f64::consts::PI;

/// Lanczos parameter `g`. `g - 1/2 = 8` is exact, which keeps the shifted base cheap.
const LANCZOS_G: f64 = 8.5;
const LANCZOS_G_MINUS_HALF: f64 = 8.0;

// Gamma(x) = P(x) / Q(x) * t^(x - 1/2) * e^(-t) with t = x + g - 1/2, g = 8.5, n = 12.
// Godfrey's coefficients for (g, n) were computed in 80-digit arithmetic and
// converted to this rational form, whose coefficients are all positive, so the
// sums do not cancel for x > 0. Q(x) = x (x + 1) ... (x + 10). Coefficients in
// ascending order.
const LANCZOS_P: [f64; 12] = [
    30595945707.73385,
    40839806335.932495,
    24768555728.64465,
    9009143721.136768,
    2183655336.992927,
    370327432.5013047,
    44839082.39567132,
    3876057.355573869,
    234425.95331810892,
    9447.281784965086,
    228.31205868097362,
    2.5066282746310007,
];
const LANCZOS_Q: [f64; 12] = [
    0.0, 3628800.0, 10628640.0, 12753576.0, 8409500.0, 3416930.0, 902055.0, 157773.0, 18150.0,
    1320.0, 55.0, 1.0,
];

// ln Gamma(2 + e) = sum_{k >= 1} c_k e^k with c_1 = 1 - euler and
// c_k = (-1)^k (zeta(k) - 1) / k, truncated after k = 28. Since zeta(k) - 1 is
// about 2^-k, the terms decay like (|e| / 2)^k / k, so |e| <= 1/2 is used.
const LN_GAMMA_2_SERIES: [f64; 28] = [
    0.42278433509846713,
    0.3224670334241132,
    -0.0673523010531981,
    0.020580808427784546,
    -0.007385551028673986,
    0.0028905103307415234,
    -0.001192753911703261,
    0.0005096695247430425,
    -0.00022315475845357939,
    9.945751278180853e-05,
    -4.492623673813314e-05,
    2.050721277567069e-05,
    -9.439488275268397e-06,
    4.374866789907488e-06,
    -2.039215753801366e-06,
    9.55141213040742e-07,
    -4.492469198764566e-07,
    2.1207184805554665e-07,
    -1.0043224823968099e-07,
    4.7698101693639804e-08,
    -2.2711094608943164e-08,
    1.0838659214896955e-08,
    -5.183475041970047e-09,
    2.4836745438024785e-09,
    -1.1921401405860912e-09,
    5.731367241678862e-10,
    -2.7595228851242334e-10,
    1.330476437424449e-10,
];

/// `FACTORIAL[n] = n!` rounded to f64, for `n <= 170` (171! overflows).
const FACTORIAL: [f64; 171] = [
    1.0,
    1.0,
    2.0,
    6.0,
    24.0,
    120.0,
    720.0,
    5040.0,
    40320.0,
    362880.0,
    3628800.0,
    39916800.0,
    479001600.0,
    6227020800.0,
    87178291200.0,
    1307674368000.0,
    20922789888000.0,
    355687428096000.0,
    6402373705728000.0,
    1.21645100408832e+17,
    2.43290200817664e+18,
    5.109094217170944e+19,
    1.1240007277776077e+21,
    2.585201673888498e+22,
    6.204484017332394e+23,
    1.5511210043330986e+25,
    4.0329146112660565e+26,
    1.0888869450418352e+28,
    3.0488834461171387e+29,
    8.841761993739702e+30,
    2.6525285981219107e+32,
    8.222838654177922e+33,
    2.631308369336935e+35,
    8.683317618811886e+36,
    2.9523279903960416e+38,
    1.0333147966386145e+40,
    3.7199332678990125e+41,
    1.3763753091226346e+43,
    5.230226174666011e+44,
    2.0397882081197444e+46,
    8.159152832478977e+47,
    3.345252661316381e+49,
    1.40500611775288e+51,
    6.041526306337383e+52,
    2.658271574788449e+54,
    1.1962222086548019e+56,
    5.502622159812089e+57,
    2.5862324151116818e+59,
    1.2413915592536073e+61,
    6.082818640342675e+62,
    3.0414093201713376e+64,
    1.5511187532873822e+66,
    8.065817517094388e+67,
    4.2748832840600255e+69,
    2.308436973392414e+71,
    1.2696403353658276e+73,
    7.109985878048635e+74,
    4.0526919504877214e+76,
    2.3505613312828785e+78,
    1.3868311854568984e+80,
    8.32098711274139e+81,
    5.075802138772248e+83,
    3.146997326038794e+85,
    1.98260831540444e+87,
    1.2688693218588417e+89,
    8.247650592082472e+90,
    5.443449390774431e+92,
    3.647111091818868e+94,
    2.4800355424368305e+96,
    1.711224524281413e+98,
    1.1978571669969892e+100,
    8.504785885678623e+101,
    6.1234458376886085e+103,
    4.4701154615126844e+105,
    3.307885441519386e+107,
    2.48091408113954e+109,
    1.8854947016660504e+111,
    1.4518309202828587e+113,
    1.1324281178206297e+115,
    8.946182130782976e+116,
    7.156945704626381e+118,
    5.797126020747368e+120,
    4.753643337012842e+122,
    3.945523969720659e+124,
    3.314240134565353e+126,
    2.81710411438055e+128,
    2.4227095383672734e+130,
    2.107757298379528e+132,
    1.8548264225739844e+134,
    1.650795516090846e+136,
    1.4857159644817615e+138,
    1.352001527678403e+140,
    1.2438414054641308e+142,
    1.1567725070816416e+144,
    1.087366156656743e+146,
    1.032997848823906e+148,
    9.916779348709496e+149,
    9.619275968248212e+151,
    9.426890448883248e+153,
    9.332621544394415e+155,
    9.332621544394415e+157,
    9.42594775983836e+159,
    9.614466715035127e+161,
    9.90290071648618e+163,
    1.0299016745145628e+166,
    1.081396758240291e+168,
    1.1462805637347084e+170,
    1.226520203196138e+172,
    1.324641819451829e+174,
    1.4438595832024937e+176,
    1.588245541522743e+178,
    1.7629525510902446e+180,
    1.974506857221074e+182,
    2.2311927486598138e+184,
    2.5435597334721877e+186,
    2.925093693493016e+188,
    3.393108684451898e+190,
    3.969937160808721e+192,
    4.684525849754291e+194,
    5.574585761207606e+196,
    6.689502913449127e+198,
    8.094298525273444e+200,
    9.875044200833601e+202,
    1.214630436702533e+205,
    1.506141741511141e+207,
    1.882677176888926e+209,
    2.372173242880047e+211,
    3.0126600184576594e+213,
    3.856204823625804e+215,
    4.974504222477287e+217,
    6.466855489220474e+219,
    8.47158069087882e+221,
    1.1182486511960043e+224,
    1.4872707060906857e+226,
    1.9929427461615188e+228,
    2.6904727073180504e+230,
    3.659042881952549e+232,
    5.012888748274992e+234,
    6.917786472619489e+236,
    9.615723196941089e+238,
    1.3462012475717526e+241,
    1.898143759076171e+243,
    2.695364137888163e+245,
    3.854370717180073e+247,
    5.5502938327393044e+249,
    8.047926057471992e+251,
    1.1749972043909107e+254,
    1.727245890454639e+256,
    2.5563239178728654e+258,
    3.80892263763057e+260,
    5.713383956445855e+262,
    8.62720977423324e+264,
    1.3113358856834524e+267,
    2.0063439050956823e+269,
    3.0897696138473508e+271,
    4.789142901463394e+273,
    7.471062926282894e+275,
    1.1729568794264145e+278,
    1.853271869493735e+280,
    2.9467022724950384e+282,
    4.7147236359920616e+284,
    7.590705053947219e+286,
    1.2296942187394494e+289,
    2.0044015765453026e+291,
    3.287218585534296e+293,
    5.423910666131589e+295,
    9.003691705778438e+297,
    1.503616514864999e+300,
    2.5260757449731984e+302,
    4.269068009004705e+304,
    7.257415615307999e+306,
];

const LN_PI: f64 = 1.1447298858494002;
const LN_SQRT_2PI: f64 = 0.9189385332046728;
// std::f64::consts::EULER_GAMMA requires Rust 1.94; our minimum is 1.91.
#[allow(clippy::approx_constant)]
const EULER_GAMMA: f64 = 0.5772156649015329;

/// Below this magnitude Gamma(x) = 1/x - euler + c x + O(x^2) with c = 0.989...,
/// so dropping `c x` costs at most c x^2 < 1e-18 relative.
const TINY: f64 = 9.313225746154785e-10; // 2^-30

#[inline]
fn horner<const K: usize>(c: &[f64; K], x: f64) -> f64 {
    let mut s = c[K - 1];
    for &ci in c[..K - 1].iter().rev() {
        s = s * x + ci;
    }
    s
}

/// Rational Lanczos sum `P(x) / Q(x)`, with `Gamma(x) = P/Q * t^(x - 1/2) e^(-t)`
/// and `t = x + 8`, for `x > 0`.
#[inline]
pub(crate) fn lanczos_sum(x: f64) -> f64 {
    horner(&LANCZOS_P, x) / horner(&LANCZOS_Q, x)
}

/// `(r, t, y)` with `Gamma(x) = r * t^y` for `0 < x <= 200`.
///
/// `t = x + 8` is rounded; the first-order effect of that rounding on
/// `t^y e^(-t)` is `1 - g t_lo / t`, folded into `r`, since it would otherwise
/// cost up to `g` ulps.
#[inline]
fn lanczos_parts(x: f64) -> (f64, f64, f64) {
    let t = x + LANCZOS_G_MINUS_HALF;
    let b = t - x;
    let t_lo = (x - (t - b)) + (LANCZOS_G_MINUS_HALF - b);
    let num = horner(&LANCZOS_P, x) * (t - LANCZOS_G * t_lo);
    let den = horner(&LANCZOS_Q, x) * t;
    (num / den * (-t).exp(), t, x - 0.5)
}

/// Gamma(x) for `0 < x <= 172`.
#[inline]
fn gamma_pos(x: f64) -> f64 {
    let (r, t, y) = lanczos_parts(x);
    if x < 140.0 {
        r * t.powf(y)
    } else {
        // t^y overflows first; split it so only the final product can overflow.
        let h = t.powf(0.5 * y);
        r * h * h
    }
}

/// `sin(pi x)` with the argument reduced exactly, so it keeps full relative
/// accuracy next to every integer.
#[inline]
fn sin_pi(x: f64) -> f64 {
    let n = x.round();
    let s = (PI * (x - n)).sin();
    if (0.5 * n).fract() == 0.0 {
        s
    } else {
        -s
    }
}

/// ln Gamma(2 + e) for |e| <= 1/2.
///
/// The even and odd coefficients run as two independent Horner chains in `e^2`,
/// reducing the dependency depth of the 28-term sum.
#[inline]
fn ln_gamma_2(e: f64) -> f64 {
    let c = &LN_GAMMA_2_SERIES;
    let e2 = e * e;
    let mut even = c[26];
    let mut odd = c[27];
    for j in (0..13).rev() {
        even = even * e2 + c[2 * j];
        odd = odd * e2 + c[2 * j + 1];
    }
    e * (even + e * odd)
}

/// ln Gamma(x) for `x >= 0.5`.
fn ln_gamma_pos(x: f64) -> f64 {
    if x < 1.5 {
        // Gamma(x) = Gamma(x + 1) / x; x - 1 is exact.
        let e = x - 1.0;
        ln_gamma_2(e) - e.ln_1p()
    } else if x < 2.5 {
        ln_gamma_2(x - 2.0)
    } else if x < 8.0 {
        // Gamma(x) = (x - 1) ... (y) Gamma(y) with y in [1.5, 2.5); the shifts are
        // exact and the product of at most six factors is rounded once per factor.
        let mut y = x - 1.0;
        let mut p = y;
        while y >= 2.5 {
            y -= 1.0;
            p *= y;
        }
        p.ln() + ln_gamma_2(y - 2.0)
    } else if x <= 171.0 && x.fract() == 0.0 {
        FACTORIAL[x as usize - 1].ln()
    } else {
        let t = x + LANCZOS_G_MINUS_HALF;
        let l = if x < 1e15 {
            (horner(&LANCZOS_P, x) / horner(&LANCZOS_Q, x)).ln()
        } else {
            // The leading correction to ln(P/Q) is approximately 36.0833/x.
            // For x >= 1e15 it is negligible compared with one ulp of ln Gamma(x).
            LN_SQRT_2PI
        };
        // Rearrange y ln t - t with t = y + g and y = x - 1/2.
        (x - 0.5) * (t.ln() - 1.0) + (l - LANCZOS_G)
    }
}

/// Logarithm of the absolute value of the Gamma function.
///
/// Returns `+inf` at the poles (zero and the negative integers) and for `x = ±inf`.
pub fn ln_gamma_approx(z: f64) -> f64 {
    if z.is_nan() {
        return z;
    }
    if z.is_infinite() || (z <= 0.0 && z.fract() == 0.0) {
        return f64::INFINITY;
    }
    if z >= 0.5 {
        return ln_gamma_pos(z);
    }
    if z > -0.5 {
        // Gamma(z) = Gamma(2 + z) / (z (1 + z)). Rounding 1 + z costs at most
        // 1.2e-16 absolute against |ln Gamma(z)| > 0.57 here.
        return ln_gamma_2(z) - (z * (1.0 + z)).abs().ln();
    }
    // Reflection with Gamma(1 - z) = -z Gamma(-z), where -z is exact.
    LN_PI - (z * sin_pi(z)).abs().ln() - ln_gamma_pos(-z)
}

/// Gamma function.
///
/// Returns `+inf` at `+0.0` and for `x > 171.62...`, `-inf` at `-0.0`, `NaN` at the
/// negative integers and `-inf`, and a signed zero once Gamma underflows for `x < -200`.
pub fn gamma_approx(z: f64) -> f64 {
    if z.is_nan() {
        return z;
    }
    if z <= 0.0 && z.fract() == 0.0 {
        if z == 0.0 {
            // tgamma(+0.0) is +inf and tgamma(-0.0) is -inf (C99, and what scipy
            // returns). Plain `z == 0.0` matches both zeros, so branch on the sign.
            return if z.is_sign_negative() {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            };
        } else {
            return f64::NAN;
        }
    }
    if z == f64::NEG_INFINITY {
        return f64::NAN;
    }
    if z > 0.0 {
        if z.fract() == 0.0 {
            // Gamma(n) = (n - 1)!, correctly rounded; Gamma(172) = 171! overflows.
            return if z <= 171.0 {
                FACTORIAL[z as usize - 1]
            } else {
                f64::INFINITY
            };
        }
        if z > 172.0 {
            return f64::INFINITY;
        }
        if z < TINY {
            return 1.0 / z - EULER_GAMMA;
        }
        return gamma_pos(z);
    }
    if z > -TINY {
        return 1.0 / z - EULER_GAMMA;
    }
    if z > -0.5 {
        return PI / (sin_pi(z) * gamma_pos(1.0 - z));
    }
    // Reflection with Gamma(1 - z) = -z Gamma(-z), where -z is exact.
    let s = sin_pi(z);
    if z < -200.0 {
        // |Gamma(z)| = pi / (|z sin(pi z)| Gamma(-z)) with |sin(pi z)| >= pi ulp(200)
        // and Gamma(-z) >= 199!, so |Gamma(z)| < 1e-360 underflows to zero.
        return 0f64.copysign(s);
    }
    let w = -z;
    if w < 140.0 {
        PI / (w * s * gamma_pos(w))
    } else {
        let (r, t, y) = lanczos_parts(w);
        let h = t.powf(0.5 * y);
        PI / (w * s * r * h) / h
    }
}

/// Lanczos Approximation Coefficient
pub fn tlg1(g: f64, n: usize) -> Vec<f64> {
    (lanczos_coeff(g, n - 1).ox() * g.exp() / (2f64 * PI).sqrt()).red()
}

fn lanczos_coeff(g: f64, n: usize) -> Vec<f64> {
    let m = dr_gen(n) * b_gen(n) * (c_gen(n) * dc_gen(n));
    let f = f_gen(g, n);
    m * f
}

fn b_gen(n: usize) -> Matrix {
    Matrix::from_index(
        |i, j| {
            if i == 0 {
                1f64
            } else if j >= i {
                sgn(j - i) * C(i + j - 1, j - i) as f64
            } else {
                0f64
            }
        },
        (n + 1, n + 1),
    )
}

fn c_gen(n: usize) -> Matrix {
    Matrix::from_index(
        |i, j| {
            if i == 0 && j == 0 {
                0.5
            } else if j > i {
                0f64
            } else {
                sgn(i - j) * 4f64.powi(j as i32) * (i as f64) * (C(i + j, 2 * j) as f64)
                    / (i + j) as f64
            }
        },
        (n + 1, n + 1),
    )
}

fn dc_gen(n: usize) -> Matrix {
    let mut m = zeros(n + 1, n + 1);
    m[(0, 0)] = 2f64;
    for i in 1..n + 1 {
        m[(i, i)] = 2f64 * double_factorial(2 * i - 1) as f64;
    }
    m
}

fn dr_gen(n: usize) -> Matrix {
    let mut m = zeros(n + 1, n + 1);
    m[(0, 0)] = 1f64;
    for i in 1..n + 1 {
        m[(i, i)] = -((i * C(2 * i - 1, i)) as f64);
    }
    m
}

fn f(g: f64, n: usize) -> f64 {
    2f64.sqrt() * (n as f64 + 0.5).exp() / (2f64 * (n as f64 + g) + 1f64).powf(n as f64 + 0.5)
}

fn f_gen(g: f64, n: usize) -> Vec<f64> {
    let mut v = vec![0f64; n + 1];
    for (i, slot) in v.iter_mut().enumerate() {
        *slot = f(g, i);
    }
    v
}
