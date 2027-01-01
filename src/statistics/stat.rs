//! Basic statistics
//!
//! ## `Statistics` trait
//!
//! * To make generic code, there is `Statistics` trait
//!     * `mean`: just mean
//!     * `var` : variance
//!     * `sd` : standard deviation (R-like notation)
//!     * `cov` : covariance
//!     * `cor` : correlation coefficient
//!     ```rust
//!     pub trait Statistics {
//!         type Array;
//!         type Value;
//!
//!         fn mean(&self) -> Self::Value;
//!         fn var(&self) -> Self::Value;
//!         fn sd(&self) -> Self::Value;
//!         fn cov(&self) -> Self::Array;
//!         fn cor(&self) -> Self::Array;
//!     }
//!     ```
//!
//! ### For `Vec<f64>`
//!
//! * Caution: For `Vec<f64>`, `cov` & `cor` are unimplemented (those for `Matrix`)
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = c!(1,2,3,4,5);
//!         a.mean().print(); // 3
//!         a.var().print();  // 2.5
//!         a.sd().print();   // 1.5811388300841898
//!     }
//!     ```
//!
//! * But there are other functions to calculate `cov` & `cor`
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let v1 = c!(1,2,3);
//!         let v2 = c!(3,2,1);
//!
//!         cov(&v1, &v2).print(); // -0.9999999999999998
//!         cor(&v1, &v2).print(); // -0.9999999999999993
//!     }
//!     ```
//!
//! ### For `Matrix`
//!
//! * For `Matrix`, `mean, var, sd` means column operations
//! * `cov` means covariance matrix & `cor` means also correlation coefficient matrix
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let m = matrix(c!(1,2,3,3,2,1), 3, 2, Col);
//!
//!         m.mean().print(); // [2, 2]
//!         m.var().print();  // [1.0000, 1.0000]
//!         m.sd().print();   // [1.0000, 1.0000]
//!
//!         m.cov().print();
//!         //         c[0]    c[1]
//!         // r[0]  1.0000 -1.0000
//!         // r[1] -1.0000  1.0000
//!
//!         m.cor().print();
//!         //         c[0]    c[1]
//!         // r[0]       1 -1.0000
//!         // r[1] -1.0000       1
//!     }
//!     ```
//!
//! ### For `DataFrame`
//!
//! * Similar to Matrix but, `Value` is `DataFrame`
//! * `cov` means covariance matrix.
//!
//! ```rust
//! #[macro_use]
//! extern crate peroxide;
//! use peroxide::fuga::*;
//!
//! fn main() {
//!     #[cfg(feature = "dataframe")]
//!     {
//!         let mut m = DataFrame::with_header(vec!["x", "y"]);
//!         m["x"] = c!(1,2,3);
//!         m["y"] = c!(3,2,1);
//!
//!         m.cov().print();
//!         //         c[0]    c[1]
//!         // r[0]  1.0000 -1.0000
//!         // r[1] -1.0000  1.0000
//!     }
//! }
//! ```
//!
//! ## Confusion Matrix
//!
//! * `ConfusionMatrix` is a struct to calculate confusion matrix
//! * The reference is [here](https://en.wikipedia.org/wiki/Confusion_matrix)
//!
//! ### Example
//!
//! ```rust
//! use peroxide::fuga::*;
//!
//! let y     = vec![1usize, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0];
//! let y_hat = vec![0usize, 0, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0];
//! let true_val = 1usize;
//!
//! let cm = ConfusionMatrix::new(&y, &y_hat, true_val);
//! cm.print();
//! //         c[0]    c[1]
//! // r[0]       6       2
//! // r[1]       1       3
//!
//! // to matrix
//! let cm_mat = cm.to_matrix();
//!
//! // Calculate accuracy
//! cm.ACC().print(); // 0.75
//!
//! // Calculate TPR (Sensitivity or Recall)
//! cm.TPR().print(); // 0.6666....
//!
//! // Calculate some metrics
//! let metrics = cm.calc_metrics(&[ACC, TPR, TNR, F1]);
//!
//! // Print some metrics
//! cm.summary(&[ACC, TPR, TNR, F1]);
//! ```

use std::fmt;

use self::QType::*;
//use crate::structure::dataframe::*;
use crate::structure::matrix::*;
use crate::traits::matrix::{LinearAlgebra, MatrixTrait};
use order_stat::kth_by;

/// Statistics Trait
///
/// It contains `mean`, `var`, `sd`, `cov`
pub trait Statistics {
    type Array;
    type Value;

    fn mean(&self) -> Self::Value;
    fn var(&self) -> Self::Value;
    fn sd(&self) -> Self::Value;
    fn cov(&self) -> Self::Array;
    fn cor(&self) -> Self::Array;
}

// Compensated summation reduces loss of small terms during cancellation.
// Retry with power-of-two scaling only if a partial sum overflowed.
fn stable_mean(xs: impl ExactSizeIterator<Item = f64> + Clone) -> f64 {
    let len = xs.len();
    if len == 0 {
        return 0.;
    }
    let sum = |scale: f64| {
        let (mut s, mut e) = (0f64, 0f64);
        for x in xs.clone() {
            let v = x * scale;
            let t = s + v;
            e += if s.abs() >= v.abs() {
                (s - t) + v
            } else {
                (v - t) + s
            };
            s = t;
        }
        s + e
    };
    let n = len as f64;
    let total = sum(1.);
    if total.is_finite() {
        return total / n;
    }
    if xs.clone().any(|x| !x.is_finite()) {
        // Retain the online convention for infinities and NaNs.
        return xs
            .enumerate()
            .fold(0., |m, (i, x)| m + (x - m) / (i + 1) as f64);
    }
    let scale = 1. / len.next_power_of_two() as f64;
    let scaled = sum(scale);
    // If cancellation brought the total back into range, restore any
    // subnormal bits lost by scaling individual observations before division.
    let restored = scaled / scale;
    if restored.is_finite() {
        let residual: f64 = xs.map(|x| x - (x * scale) / scale).sum();
        (restored + residual) / n
    } else {
        (scaled / (n * scale)).clamp(-f64::MAX, f64::MAX)
    }
}

// Correct for rounding of the mean before dividing by the sample degrees
// of freedom. Take the square root before undoing the scale for sd: the
// variance itself can overflow or underflow even when sd is representable.
fn spread(xs: impl ExactSizeIterator<Item = f64> + Clone, sd: bool) -> f64 {
    let n = xs.len() as f64;
    assert_ne!(n, 1.);
    if n == 0. {
        return -0.;
    }
    let mean = stable_mean(xs.clone());
    if !mean.is_finite() {
        return f64::NAN;
    }
    let centered = |scale: f64| {
        let (mut s, mut q) = (0., 0.);
        for x in xs.clone() {
            let d = x * scale - mean * scale;
            s += d;
            q += d * d;
        }
        (q - (s / n) * s) / (n - 1.)
    };
    let v = centered(1.);
    if v.is_normal() && v > 0. {
        return if sd { v.sqrt() } else { v };
    }
    let peak = xs.clone().fold(0f64, |m, x| m.max(x.abs()));
    if peak == 0. {
        return 0.;
    }
    let scale = 2f64.powi(-(peak.log2().floor() as i32).clamp(-1023, 1023));
    let scaled = nonneg(centered(scale));
    if sd {
        scaled.sqrt() / scale
    } else {
        scaled / scale / scale
    }
}

impl Statistics for Vec<f64> {
    type Array = Vec<f64>;
    type Value = f64;

    /// Mean
    ///
    /// Uses compensated summation in double precision.
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = c!(1,2,3,4,5);
    ///     assert_eq!(a.mean(), 3.0);
    /// }
    /// ```
    fn mean(&self) -> f64 {
        stable_mean(self.iter().copied())
    }

    /// Sample variance using a corrected second pass about the compensated mean.
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = c!(1,2,3,4,5);
    ///     assert_eq!(a.var(), 2.5);
    /// }
    /// ```
    fn var(&self) -> f64 {
        spread(self.iter().copied(), false)
    }

    /// Standard Deviation
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = c!(1,2,3);
    ///     assert!(nearly_eq(a.sd(), 1f64)); // Floating Number Error
    /// }
    /// ```
    fn sd(&self) -> f64 {
        spread(self.iter().copied(), true)
    }

    fn cov(&self) -> Vec<f64> {
        unimplemented!()
    }
    fn cor(&self) -> Vec<f64> {
        unimplemented!()
    }
}

impl Statistics for Vec<f32> {
    type Array = Vec<f32>;
    type Value = f32;

    /// Mean
    ///
    /// Uses compensated summation in double precision.
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = c!(1,2,3,4,5);
    ///     assert_eq!(a.mean(), 3.0);
    /// }
    /// ```
    fn mean(&self) -> f32 {
        stable_mean(self.iter().copied().map(f64::from)) as f32
    }

    /// Sample variance using a corrected second pass about the compensated mean.
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = c!(1,2,3,4,5);
    ///     assert_eq!(a.var(), 2.5);
    /// }
    /// ```
    fn var(&self) -> f32 {
        spread(self.iter().copied().map(f64::from), false) as f32
    }

    /// Standard Deviation
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = c!(1,2,3);
    ///     assert!(nearly_eq(a.sd(), 1f64)); // Floating Number Error
    /// }
    /// ```
    fn sd(&self) -> f32 {
        spread(self.iter().copied().map(f64::from), true) as f32
    }

    fn cov(&self) -> Vec<f32> {
        unimplemented!()
    }
    fn cor(&self) -> Vec<f32> {
        unimplemented!()
    }
}

/// Scale before subtracting: even the difference of two finite values can
/// overflow. Powers of two leave room for both sums and products.
fn dev_params(x: &[f64]) -> (f64, f64) {
    let peak = x.iter().fold(0f64, |acc, v| acc.max(v.abs()));
    // Allow headroom for n squared deviations and the mean correction,
    // without shrinking unrelated, small cross-products more than needed.
    let factor = if peak > 0. && peak.is_finite() {
        let exponent = peak.log2().ceil() as i32;
        let upper = 508 - (x.len().next_power_of_two().trailing_zeros() as i32 + 1) / 2;
        2f64.powi(exponent.clamp(-440, upper) - exponent)
    } else {
        1.
    };
    let origin = x.first().copied().unwrap_or(0.) * factor;
    let mean = origin + x.iter().map(|v| v * factor - origin).sum::<f64>() / x.len() as f64;
    (mean, factor)
}

fn sample_cov(g: f64, n: f64, inv_x: f64, inv_y: f64, original: impl FnOnce() -> f64) -> f64 {
    // Large entries in different rows can force both columns to scale down
    // even when the only overlapping products are tiny. Recover those terms
    // from the original observations, not the already rounded deviations.
    // Do not infer the loss from the final sum: other terms may survive.
    if inv_x > 1. || inv_y > 1. {
        let raw = original();
        if raw.is_finite() {
            return raw;
        }
    }
    let value = g / (n - 1.);
    let combined = inv_x * inv_y;
    if combined.is_normal() {
        value * combined
    } else {
        value * inv_x * inv_y
    }
}

fn unscaled_cov(n: usize, pair: impl Fn(usize) -> (f64, f64)) -> f64 {
    // Preserve exact cancellation of opposite terms. Only move division
    // inside the sum if the sum itself overflows.
    let mean = |coordinate: fn((f64, f64)) -> f64| {
        let sum: f64 = (0..n).map(|i| coordinate(pair(i))).sum();
        if sum.is_finite() {
            sum / n as f64
        } else {
            (0..n).map(|i| coordinate(pair(i)) / n as f64).sum()
        }
    };
    let (mx, my) = (mean(|p| p.0), mean(|p| p.1));
    // In exact arithmetic the correction makes covariance invariant to either shift.
    // Centering both columns can itself overflow (a large entry originally
    // paired with zero). Retry one-sided and original products in that case.
    let nf = n as f64;
    for (ox, oy) in [(mx, my), (mx, 0.), (0., my), (0., 0.)] {
        let (mut sx, mut sy, mut xy) = (0., 0., 0.);
        for i in 0..n {
            let (a, b) = pair(i);
            let (a, b) = (a - ox, b - oy);
            sx += a;
            sy += b;
            xy += a * b;
        }
        let cov = (xy - (sx / nf) * sy) / (nf - 1.);
        if cov.is_finite() {
            return cov;
        }
    }
    f64::NAN
}

/// Clamp a rounded diagonal second moment at zero, keeping NaN.
fn nonneg(x: f64) -> f64 {
    if x < 0f64 {
        0f64
    } else {
        x
    }
}

/// Pearson correlation from (scaled, centered) second moments.
fn normalize_cor(g: f64, g_ii: f64, g_jj: f64) -> f64 {
    let (a, b) = (nonneg(g_ii), nonneg(g_jj));
    // Avoid an extra rounding step when possible. Use separate square
    // roots if the product overflows or loses precision near underflow.
    let p = a * b;
    let denom = if p.is_normal() {
        p.sqrt()
    } else {
        a.sqrt() * b.sqrt()
    };
    (g / denom).clamp(-1f64, 1f64)
}

/// Compute only the upper triangle of the centered Gram matrix. Subtract
/// the residual mean product to correct for rounding in the first pass.
fn column_gram(m: &Matrix, correlation: bool) -> Matrix {
    let (n, c) = (m.row, m.col);
    if c == 0 {
        return matrix(Vec::<f64>::new(), 0, 0, m.shape);
    }
    assert_ne!(n, 1);

    // Column-major copy, centered and scaled in place.
    let mut dev = match m.shape {
        Shape::Col => m.data.clone(),
        Shape::Row => m.change_shape().into_vec(),
    };
    let nf = n as f64;
    let mut sums = vec![0f64; c];
    let mut inv = vec![1f64; c];
    // `max(1)` only guards the empty (n = 0) case, which yields no chunks.
    for (j, col) in dev.chunks_exact_mut(n.max(1)).enumerate() {
        let (mean, f) = dev_params(col);
        let mut s = 0f64;
        for v in col.iter_mut() {
            *v = *v * f - mean;
            s += *v;
        }
        sums[j] = s;
        inv[j] = 1f64 / f;
    }
    let dot = |i: usize, j: usize| -> f64 {
        let (a, b) = (&dev[i * n..(i + 1) * n], &dev[j * n..(j + 1) * n]);
        crate::structure::vector::dot_f64_unrolled(a, b) - (sums[i] / nf) * sums[j]
    };
    let diag: Vec<f64> = (0..c).map(|i| nonneg(dot(i, i))).collect();

    let mut out = vec![0f64; c.checked_mul(c).expect("covariance size overflow")];
    for i in 0..c {
        for j in i..c {
            let g = if i == j { diag[i] } else { dot(i, j) };
            let v = if correlation {
                normalize_cor(g, diag[i], diag[j])
            } else {
                sample_cov(g, nf, inv[i], inv[j], || {
                    unscaled_cov(n, |r| (m[(r, i)], m[(r, j)]))
                })
            };
            out[i * c + j] = v;
            out[j * c + i] = v;
        }
    }
    matrix(out, c, c, m.shape)
}

/// Corrected two-pass centered moments `(sxy, sxx, syy, n, inv_x, inv_y)`
/// over the common prefix of `v1` and `v2`.
fn centered_moments(v1: &[f64], v2: &[f64]) -> (f64, f64, f64, f64, f64, f64) {
    let n = v1.len().min(v2.len());
    assert_ne!(n, 1);
    let (x, y) = (&v1[..n], &v2[..n]);
    let (mx, fx) = dev_params(x);
    let (my, fy) = dev_params(y);
    let (mut sx, mut sy, mut sxy, mut sxx, mut syy) = (0f64, 0f64, 0f64, 0f64, 0f64);
    for (a, b) in x.iter().zip(y) {
        let dx = a * fx - mx;
        let dy = b * fy - my;
        sx += dx;
        sy += dy;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    let nf = n as f64;
    (
        sxy - (sx / nf) * sy,
        nonneg(sxx - (sx / nf) * sx),
        nonneg(syy - (sy / nf) * sy),
        nf,
        1f64 / fx,
        1f64 / fy,
    )
}

impl Statistics for Matrix {
    type Array = Matrix;
    type Value = Vec<f64>;

    /// Column Mean
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let m = matrix(c!(1,3,3,1), 2, 2, Col);
    ///     assert_eq!(m.mean(), c!(2,2));
    /// }
    /// ```
    fn mean(&self) -> Vec<f64> {
        column_stats(self, Moment::Mean)
    }

    /// Column variance
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let m = matrix(c!(1,2,3,3,2,1), 3, 2, Col);
    ///     assert!(nearly_eq(m.var()[0], 1));
    /// }
    /// ```
    fn var(&self) -> Vec<f64> {
        column_stats(self, Moment::Variance)
    }

    /// Column Standard Deviation
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let m = matrix(c!(1,2,3,3,2,1), 3, 2, Col);
    ///     assert!(nearly_eq(m.sd()[0], 1));
    /// }
    /// ```
    fn sd(&self) -> Vec<f64> {
        column_stats(self, Moment::Sd)
    }

    /// Covariance Matrix (Column based)
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let m = matrix(c!(1,2,3,3,2,1), 3, 2, Col);
    ///     println!("{}", m.cov());
    ///
    ///     //         c[0]    c[1]
    ///     // r[0]  1.0000 -1.0000
    ///     // r[1] -1.0000  1.0000
    /// }
    /// ```
    fn cov(&self) -> Self {
        column_gram(self, false)
    }

    fn cor(&self) -> Self {
        column_gram(self, true)
    }
}

#[derive(Clone, Copy)]
enum Moment {
    Mean,
    Variance,
    Sd,
}

fn column_stats(m: &Matrix, moment: Moment) -> Vec<f64> {
    fn compute(xs: impl ExactSizeIterator<Item = f64> + Clone, moment: Moment) -> f64 {
        match moment {
            Moment::Mean => stable_mean(xs),
            Moment::Variance => spread(xs, false),
            Moment::Sd => spread(xs, true),
        }
    }
    (0..m.col)
        .map(|j| match m.shape {
            Col => compute(m.data[j * m.row..(j + 1) * m.row].iter().copied(), moment),
            Row => compute(m.data.iter().skip(j).step_by(m.col).copied(), moment),
        })
        .collect()
}

//impl Statistics for DataFrame {
//    type Array = Matrix;
//    type Value = Self;
//
//    fn mean(&self) -> Self::Value {
//        let mut df = DataFrame::with_header(self.headers().map(|x| x.as_str()).collect());
//        for k in self.headers() {
//            df[k] = vec![self[k].mean()];
//        }
//        df
//    }
//
//    fn var(&self) -> Self::Value {
//        let mut df = DataFrame::with_header(self.headers().map(|x| x.as_str()).collect());
//        for k in self.headers() {
//            df[k] = vec![self[k].var()];
//        }
//        df
//    }
//
//    fn sd(&self) -> Self::Value {
//        let mut df = DataFrame::with_header(self.headers().map(|x| x.as_str()).collect());
//        for k in self.headers() {
//            df[k] = vec![self[k].sd()];
//        }
//        df
//    }
//
//    fn cov(&self) -> Self::Array {
//        let m: Matrix = self.into();
//        m.cov()
//    }
//
//    fn cor(&self) -> Self::Array {
//        self.to_matrix().cor()
//    }
//}

/// Covariance (to Value)
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let v1 = c!(1,2,3);
///     let v2 = c!(3,2,1);
///     assert!(nearly_eq(cov(&v1, &v2), -1f64));
/// }
/// ```
pub fn cov(v1: &[f64], v2: &[f64]) -> f64 {
    let (sxy, _, _, n, inv_x, inv_y) = centered_moments(v1, v2);
    sample_cov(sxy, n, inv_x, inv_y, || {
        unscaled_cov(v1.len().min(v2.len()), |i| (v1[i], v2[i]))
    })
}

/// Pearson's correlation coefficient
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = c!(1,2,3);
///     let b = c!(3,2,1);
///     assert!(nearly_eq(cor(&a, &b),-1));
/// }
/// ```
pub fn cor(v1: &Vec<f64>, v2: &Vec<f64>) -> f64 {
    if v1.len() == v2.len() {
        let (sxy, sxx, syy, _, _, _) = centered_moments(v1, v2);
        normalize_cor(sxy, sxx, syy)
    } else {
        // Mismatched lengths: covariance of the common prefix over the
        // standard deviations of the full inputs.
        cov(v1, v2) / (v1.sd() * v2.sd())
    }
}

/// R like linear regression
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     # #[cfg(feature = "rand")] {
///     let a: Matrix = c!(1,2,3,4,5).into();
///     let noise: Matrix = Normal(0,1).sample(5).into();
///     let b: Matrix = &a + &noise;
///     lm(&a, &b).print();
///
///     //        c[0]
///     // r[0] 0.7219
///     // r[1] 0.8058
///     # }
/// }
/// ```
pub fn lm(input: &Matrix, target: &Matrix) -> Matrix {
    // Design matrix: a column of ones, then the columns of the input
    let mut data = vec![1f64; input.row];
    for i in 0..input.col {
        data.extend(input.col(i));
    }
    let x = matrix(data, input.row, input.col + 1, Col);
    &x.pseudo_inv() * target
}

// =============================================================================
// Ordered Statistics (Use `order-stat`)
// =============================================================================
/// Trait for Ordered Statistics
///
/// * `median`
/// * `quantile`
///
/// Implements the nine Hyndman–Fan (1996) sample quantile definitions used by R, with
/// explicit handling of empty samples and `NaN` values. Probabilities within
/// `100 * f64::EPSILON` of the interval `[0, 1]` are clamped to its endpoints; other
/// out-of-range probabilities panic. A `NaN` probability, an empty sample, or a sample
/// containing `NaN` produces `NaN`.
pub trait OrderedStat {
    type Array;
    type Value;

    fn median(&self) -> Self::Value;
    fn quantile(&self, q: f64, qtype: QType) -> Self::Value;
    fn quantiles(&self, q: Vec<f64>, qtype: QType) -> Self::Array;
}

/// R Quantile Type enums
///
/// `Type1`-`Type3` are discontinuous (inverse of the empirical CDF, its averaged version,
/// and the nearest even order statistic). `Type4`-`Type9` interpolate linearly between
/// order statistics; `Type7` is the default of R and NumPy.
#[derive(Debug, Copy, Clone)]
pub enum QType {
    Type1,
    Type2,
    Type3,
    Type4,
    Type5,
    Type6,
    Type7,
    Type8,
    Type9,
}

impl OrderedStat for Vec<f64> {
    type Array = Self;
    type Value = f64;

    fn median(&self) -> Self::Value {
        self.quantile(0.5, Type2)
    }

    fn quantile(&self, q: f64, qtype: QType) -> Self::Value {
        let q = checked_prob(q);
        if q.is_nan() || self.is_empty() || self.iter().any(|x| x.is_nan()) {
            return f64::NAN;
        }
        let (lo, g) = quantile_position(q, self.len(), qtype);
        let mut m = self.clone();
        quantile_value(&mut m, lo, g)
    }

    fn quantiles(&self, q: Vec<f64>, qtype: QType) -> Self::Array {
        let q: Vec<f64> = q.into_iter().map(checked_prob).collect();
        if self.is_empty() || self.iter().any(|x| x.is_nan()) {
            return vec![f64::NAN; q.len()];
        }
        let mut m = self.clone();
        q.into_iter()
            .map(|q| {
                if q.is_nan() {
                    return f64::NAN;
                }
                let (lo, g) = quantile_position(q, m.len(), qtype);
                quantile_value(&mut m, lo, g)
            })
            .collect()
    }
}

/// Validate a probability as R does: panic outside `[0, 1]` (up to a small tolerance),
/// clamp into `[0, 1]` otherwise, and keep `NaN`.
fn checked_prob(q: f64) -> f64 {
    let eps = 100f64 * f64::EPSILON;
    assert!(
        q.is_nan() || (-eps..=1f64 + eps).contains(&q),
        "quantile: probability {} is outside [0, 1]",
        q
    );
    q.clamp(0f64, 1f64)
}

/// Order statistic position of the `q` quantile of `n > 0` values.
///
/// Returns the 0-based index `lo` and the weight `g` in `[0, 1)` such that the quantile is
/// `(1 - g) * x[lo] + g * x[lo + 1]` over the sorted values `x`; `g` is `0` when `lo` is
/// the last index.
fn quantile_position(q: f64, n: usize, t: QType) -> (usize, f64) {
    let nf = n as f64;
    // Position rules of R's `quantile.default`. `fuzz` absorbs a relative rounding error
    // just below a whole position, as `q * n` may be slightly off a whole number.
    let fuzz = 4f64 * f64::EPSILON;
    // 1-based order statistic `j` and weight `g` of `x_(j+1)`, with `x_(0) = x_(1)` and
    // `x_(n+1) = x_(n)`.
    let (j, g) = match t {
        Type1 | Type2 => {
            let h = q * nf;
            let j = (h * (1f64 + fuzz)).floor();
            if h > j {
                (j + 1f64, 0f64)
            } else if let Type1 = t {
                (j, 0f64)
            } else {
                (j, 0.5)
            }
        }
        Type3 => {
            // Nearest order statistic; ties go to the even one.
            let h = q * nf - 0.5;
            let j = (h * (1f64 + fuzz)).floor();
            if h != j || j.rem_euclid(2f64) == 1f64 {
                (j + 1f64, 0f64)
            } else {
                (j, 0f64)
            }
        }
        _ => {
            let (a, b) = match t {
                Type4 => (0f64, 1f64),
                Type5 => (0.5, 0.5),
                Type6 => (0f64, 0f64),
                Type7 => (1f64, 1f64),
                Type8 => (1f64 / 3f64, 1f64 / 3f64),
                _ => (3f64 / 8f64, 3f64 / 8f64),
            };
            // Type7 uses the exact position; the others also drop a weight below `fuzz`.
            let fuzz = if let Type7 = t { 0f64 } else { fuzz };
            let h = a + q * (nf + 1f64 - a - b);
            let j = (h * (1f64 + fuzz)).floor();
            let g = h - j;
            (j, if g < fuzz { 0f64 } else { g })
        }
    };
    if j < 1f64 {
        (0, 0f64)
    } else if j >= nf {
        (n - 1, 0f64)
    } else {
        (j as usize - 1, g)
    }
}

/// `(1 - g) * x[lo] + g * x[lo + 1]` over the sorted values of `v` (no `NaN`).
fn quantile_value(v: &mut [f64], lo: usize, g: f64) -> f64 {
    let a = *kth_by(v, lo, |x, y| x.partial_cmp(y).unwrap());
    if g == 0f64 {
        return a;
    }
    let b = *kth_by(v, lo + 1, |x, y| x.partial_cmp(y).unwrap());
    interpolate(a, b, g)
}

fn interpolate(a: f64, b: f64, g: f64) -> f64 {
    if a == b {
        a
    } else if g == 0.5 {
        // Correctly rounded and free of overflow and underflow
        a.midpoint(b)
    } else {
        (1f64 - g) * a + g * b
    }
}

pub fn quantile(v: &Vec<f64>, qtype: QType) -> Vec<f64> {
    let q_vec = vec![0.0, 0.25, 0.5, 0.75, 1.0];
    v.quantiles(q_vec, qtype)
}

// =============================================================================
// Confusion Matrix
// =============================================================================
/// Confusion Matrix
///
/// * `TP` : True Positive
/// * `TN` : True Negative
/// * `FP` : False Positive
/// * `FN` : False Negative
///
/// # Examples
/// ```
/// use peroxide::fuga::*;
///
/// let y           = vec![1usize, 1, 1, 0, 0, 0];
/// let y_hat       = vec![1usize, 0, 1, 0, 0, 1];
/// let true_val    = 1usize;
///
/// // Create Confusion Matrix
/// let cm = ConfusionMatrix::new(&y, &y_hat, true_val);
///
/// // Print
/// cm.print();
/// //        c[0]  c[1]
/// // r[0]  2.0000  1.0000
/// // r[1]  1.0000  2.0000
///
/// // To Matrix
/// let cm_mat = cm.to_matrix();
///
/// // Calculate Accuracy
/// let acc = cm.ACC();
///
/// // Calculate for some metrics
/// let metrics = cm.calc_metrics(&[ACC, TPR, FPR, F1]);
///
/// // Print summary for some metrics
/// cm.summary(&[ACC, TPR, FPR, F1]);
/// ```
#[allow(non_snake_case)]
#[derive(Debug, Clone, PartialEq)]
pub struct ConfusionMatrix {
    pub TP: usize,
    pub TN: usize,
    pub FP: usize,
    pub FN: usize,
}

impl ConfusionMatrix {
    /// Create Confusion Matrix
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let y           = vec![1usize, 1, 1, 0, 0, 0];
    /// let y_hat       = vec![1usize, 0, 1, 0, 0, 1];
    /// let true_val    = 1usize;
    ///
    /// let cm = ConfusionMatrix::new(&y, &y_hat, true_val);
    /// cm.print();
    /// //        c[0]  c[1]
    /// // r[0]  2.0000  1.0000
    /// // r[1]  1.0000  2.0000
    /// ```
    #[allow(non_snake_case)]
    pub fn new<T: PartialEq + Clone + Copy>(y: &[T], y_hat: &[T], true_val: T) -> Self {
        let mut TP = 0;
        let mut TN = 0;
        let mut FP = 0;
        let mut FN = 0;

        for (&y, &y_hat) in y.iter().zip(y_hat.iter()) {
            if y == true_val && y_hat == true_val {
                TP += 1;
            } else if y != true_val && y_hat != true_val {
                TN += 1;
            } else if y != true_val && y_hat == true_val {
                FP += 1;
            } else if y == true_val && y_hat != true_val {
                FN += 1;
            }
        }

        Self { TP, TN, FP, FN }
    }

    /// Condition Positive
    #[allow(non_snake_case)]
    pub fn P(&self) -> usize {
        self.TP + self.FN
    }

    /// Condition Negative
    #[allow(non_snake_case)]
    pub fn N(&self) -> usize {
        self.TN + self.FP
    }

    /// True Positive Rate (Sensitivity, Recall, Hit-rate)
    #[allow(non_snake_case)]
    pub fn TPR(&self) -> f64 {
        self.TP as f64 / (self.TP + self.FN) as f64
    }

    /// True Negative Rate (Specificity, Selectivity)
    #[allow(non_snake_case)]
    pub fn TNR(&self) -> f64 {
        self.TN as f64 / (self.TN + self.FP) as f64
    }

    /// Positive Predictive Value (Precision)
    #[allow(non_snake_case)]
    pub fn PPV(&self) -> f64 {
        self.TP as f64 / (self.TP + self.FP) as f64
    }

    /// Negative Predictive Value
    #[allow(non_snake_case)]
    pub fn NPV(&self) -> f64 {
        self.TN as f64 / (self.TN + self.FN) as f64
    }

    /// False Negative Rate (Miss-rate)
    #[allow(non_snake_case)]
    pub fn FNR(&self) -> f64 {
        self.FN as f64 / (self.FN + self.TP) as f64
    }

    /// False Positive Rate (Fall-out)
    #[allow(non_snake_case)]
    pub fn FPR(&self) -> f64 {
        self.FP as f64 / (self.FP + self.TN) as f64
    }

    /// False Discovery Rate
    #[allow(non_snake_case)]
    pub fn FDR(&self) -> f64 {
        self.FP as f64 / (self.FP + self.TP) as f64
    }

    /// False Omission Rate
    #[allow(non_snake_case)]
    pub fn FOR(&self) -> f64 {
        self.FN as f64 / (self.FN + self.TN) as f64
    }

    /// Positive Likelihood Ratio
    #[allow(non_snake_case)]
    pub fn LR_plus(&self) -> f64 {
        self.TPR() / self.FPR()
    }

    /// Negative Likelihood Ratio
    #[allow(non_snake_case)]
    pub fn LR_minus(&self) -> f64 {
        self.FNR() / self.TNR()
    }

    /// Prevalence Threshold
    #[allow(non_snake_case)]
    pub fn PT(&self) -> f64 {
        self.FPR().sqrt() / (self.TPR().sqrt() + self.FPR().sqrt())
    }

    /// Threat Score (Critical Success Index)
    #[allow(non_snake_case)]
    pub fn TS(&self) -> f64 {
        self.TP as f64 / (self.TP + self.FP + self.FN) as f64
    }

    /// Prevalence
    #[allow(non_snake_case)]
    pub fn prevalence(&self) -> f64 {
        self.P() as f64 / (self.P() + self.N()) as f64
    }

    /// Accuracy
    #[allow(non_snake_case)]
    pub fn ACC(&self) -> f64 {
        (self.TP + self.TN) as f64 / (self.P() + self.N()) as f64
    }

    /// Balanced Accuracy
    #[allow(non_snake_case)]
    pub fn BA(&self) -> f64 {
        (self.TPR() + self.TNR()) / 2f64
    }

    /// F1 Score
    #[allow(non_snake_case)]
    pub fn F1(&self) -> f64 {
        2f64 * self.TP as f64 / (2f64 * self.TP as f64 + self.FP as f64 + self.FN as f64)
    }

    /// Matthews Correlation Coefficient (Phi Coefficient)
    #[allow(non_snake_case)]
    pub fn MCC(&self) -> f64 {
        let a = self.TP as f64;
        let b = self.FP as f64;
        let c = self.FN as f64;
        let d = self.TN as f64;
        (a * d - b * c) / ((a + b) * (a + c) * (d + b) * (d + c)).sqrt()
    }

    /// Fowlkes-Mallows Index
    #[allow(non_snake_case)]
    pub fn FM(&self) -> f64 {
        (self.PPV() * self.TPR()).sqrt()
    }

    /// Bookmaker Informedness (Informedness)
    #[allow(non_snake_case)]
    pub fn BM(&self) -> f64 {
        self.TPR() + self.TNR() - 1f64
    }

    /// Markedness (deltaP)
    #[allow(non_snake_case)]
    pub fn MK(&self) -> f64 {
        self.PPV() + self.NPV() - 1f64
    }

    /// Diagnostic Odds Ratio
    #[allow(non_snake_case)]
    pub fn DOR(&self) -> f64 {
        self.LR_plus() / self.LR_minus()
    }

    /// To Matrix
    pub fn to_matrix(&self) -> Matrix {
        let mut m = matrix(vec![0f64; 4], 2, 2, Row);
        m[(0, 0)] = self.TP as f64;
        m[(0, 1)] = self.FP as f64;
        m[(1, 0)] = self.FN as f64;
        m[(1, 1)] = self.TN as f64;
        m
    }

    /// Calculate a specific metric
    pub fn calc_metric(&self, metric: Metric) -> f64 {
        match metric {
            Metric::TPR => self.TPR(),
            Metric::TNR => self.TNR(),
            Metric::PPV => self.PPV(),
            Metric::NPV => self.NPV(),
            Metric::FNR => self.FNR(),
            Metric::FPR => self.FPR(),
            Metric::FDR => self.FDR(),
            Metric::FOR => self.FOR(),
            Metric::LR_plus => self.LR_plus(),
            Metric::LR_minus => self.LR_minus(),
            Metric::PT => self.PT(),
            Metric::TS => self.TS(),
            Metric::prevalence => self.prevalence(),
            Metric::ACC => self.ACC(),
            Metric::BA => self.BA(),
            Metric::F1 => self.F1(),
            Metric::MCC => self.MCC(),
            Metric::FM => self.FM(),
            Metric::BM => self.BM(),
            Metric::MK => self.MK(),
            Metric::DOR => self.DOR(),
        }
    }

    /// Calculate for some metrics
    pub fn calc_metrics(&self, metrics: &[Metric]) -> Vec<f64> {
        metrics.iter().map(|m| self.calc_metric(*m)).collect()
    }

    /// Summarize some metrics
    pub fn summary(&self, metrics: &[Metric]) {
        let width = metrics.iter().fold(0, |acc, m| {
            if m.to_string().len() > acc {
                m.to_string().len()
            } else {
                acc
            }
        });
        println!("============================================================");
        println!("Summary of metrics");
        println!("============================================================");
        for m in metrics {
            println!("{:width$}:\t{:.4}", m.to_string(), self.calc_metric(*m));
        }
        println!("============================================================");
    }
}

#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy)]
pub enum Metric {
    TPR,
    TNR,
    PPV,
    NPV,
    FNR,
    FPR,
    FDR,
    FOR,
    LR_plus,
    LR_minus,
    PT,
    TS,
    prevalence,
    ACC,
    BA,
    F1,
    MCC,
    FM,
    BM,
    MK,
    DOR,
}

impl fmt::Display for Metric {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Metric::TPR => write!(f, "TPR"),
            Metric::TNR => write!(f, "TNR"),
            Metric::PPV => write!(f, "PPV"),
            Metric::NPV => write!(f, "NPV"),
            Metric::FNR => write!(f, "FNR"),
            Metric::FPR => write!(f, "FPR"),
            Metric::FDR => write!(f, "FDR"),
            Metric::FOR => write!(f, "FOR"),
            Metric::LR_plus => write!(f, "LR+"),
            Metric::LR_minus => write!(f, "LR-"),
            Metric::PT => write!(f, "PT"),
            Metric::TS => write!(f, "TS"),
            Metric::prevalence => write!(f, "prevalence"),
            Metric::ACC => write!(f, "ACC"),
            Metric::BA => write!(f, "BA"),
            Metric::F1 => write!(f, "F1"),
            Metric::MCC => write!(f, "MCC"),
            Metric::FM => write!(f, "FM"),
            Metric::BM => write!(f, "BM"),
            Metric::MK => write!(f, "MK"),
            Metric::DOR => write!(f, "DOR"),
        }
    }
}
