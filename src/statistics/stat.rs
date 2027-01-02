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
use crate::structure::vector::dot_f64_unrolled;
use crate::traits::matrix::MatrixTrait;
use crate::util::non_macro::zeros;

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
#[inline]
fn add_compensated(s: &mut f64, e: &mut f64, v: f64) {
    let t = *s + v;
    *e += if s.abs() >= v.abs() {
        (*s - t) + v
    } else {
        (v - t) + *s
    };
    *s = t;
}

// Retry with power-of-two scaling only if a partial sum overflowed.
pub(crate) fn stable_mean(xs: impl ExactSizeIterator<Item = f64> + Clone) -> f64 {
    let len = xs.len();
    if len == 0 {
        return 0.;
    }
    let sum = |scale: f64| {
        let (mut s, mut e) = (0f64, 0f64);
        for x in xs.clone() {
            add_compensated(&mut s, &mut e, x * scale);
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
    // Independent maxima shorten the dependency chain without reordering
    // any sums or products.
    let mut peaks = [0f64; 4];
    let blocks = x.chunks_exact(4);
    let tail = blocks.remainder();
    for block in blocks {
        for j in 0..4 {
            peaks[j] = peaks[j].max(block[j].abs());
        }
    }
    let peak = peaks.iter().chain(tail).fold(0f64, |m, v| m.max(v.abs()));
    // Allow headroom for n squared deviations and the mean correction,
    // without shrinking unrelated, small cross-products more than needed.
    // Even at the largest possible slice length this range needs no scaling.
    let factor = if (1e-130..=1e140).contains(&peak) {
        1.
    } else if peak > 0. && peak.is_finite() {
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

    // Read column-major inputs directly. For row-major inputs transpose
    // once to keep each of the subsequent dot products contiguous.
    let mut dev = match m.shape {
        Shape::Col => vec![0.; m.data.len()],
        Shape::Row => m.change_shape().into_vec(),
    };
    let nf = n as f64;
    let mut params = vec![(0., 1.); c];
    let prepare = |(j, (col, params)): (usize, (&mut [f64], &mut (f64, f64)))| {
        let mut sum = 0.;
        let factor = match m.shape {
            Col => {
                let src = &m.data[j * n..(j + 1) * n];
                let (mean, f) = dev_params(src);
                for (v, &x) in col.iter_mut().zip(src) {
                    *v = x * f - mean;
                    sum += *v;
                }
                f
            }
            Row => {
                let (mean, f) = dev_params(col);
                for v in col.iter_mut() {
                    *v = *v * f - mean;
                    sum += *v;
                }
                f
            }
        };
        *params = (sum, 1. / factor);
    };
    #[cfg(feature = "parallel")]
    let parallel = c >= 8
        && n.saturating_mul(c).saturating_mul(c) >= 2_000_000
        && crate::rayon::current_num_threads() > 1;
    #[cfg(feature = "parallel")]
    if parallel {
        use crate::rayon::prelude::*;
        dev.par_chunks_mut(n.max(1))
            .zip(params.par_iter_mut())
            .enumerate()
            .for_each(prepare);
    } else {
        dev.chunks_mut(n.max(1))
            .zip(&mut params)
            .enumerate()
            .for_each(prepare);
    }
    #[cfg(not(feature = "parallel"))]
    dev.chunks_mut(n.max(1))
        .zip(&mut params)
        .enumerate()
        .for_each(prepare);
    let dot = |i: usize, j: usize| -> f64 {
        let (a, b) = (&dev[i * n..(i + 1) * n], &dev[j * n..(j + 1) * n]);
        crate::structure::vector::dot_f64_unrolled(a, b) - (params[i].0 / nf) * params[j].0
    };
    let diag: Vec<f64> = (0..c).map(|i| nonneg(dot(i, i))).collect();

    let mut out = vec![0f64; c.checked_mul(c).expect("covariance size overflow")];
    let entry = |i: usize, j: usize| {
        let g = if i == j { diag[i] } else { dot(i, j) };
        if correlation {
            normalize_cor(g, diag[i], diag[j])
        } else {
            sample_cov(g, nf, params[i].1, params[j].1, || {
                unscaled_cov(n, |r| (m[(r, i)], m[(r, j)]))
            })
        }
    };
    #[cfg(feature = "parallel")]
    if parallel {
        use crate::rayon::prelude::*;
        // Disjoint row slices keep dot-product order deterministic. Mirror
        // after joining so no two workers can touch the same output row.
        out.par_chunks_mut(c).enumerate().for_each(|(i, row)| {
            for (j, v) in row.iter_mut().enumerate().skip(i) {
                *v = entry(i, j);
            }
        });
        for i in 0..c {
            for j in 0..i {
                out[i * c + j] = out[j * c + i];
            }
        }
        return matrix(out, c, c, m.shape);
    }
    for i in 0..c {
        for j in i..c {
            let v = entry(i, j);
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
    let column = |j| match m.shape {
        Col => compute(m.data[j * m.row..(j + 1) * m.row].iter().copied(), moment),
        Row => compute(m.data.iter().skip(j).step_by(m.col).copied(), moment),
    };
    if m.shape == Col || m.col < 4 || m.row < 32 {
        return (0..m.col).map(column).collect();
    }

    // Visit adjacent columns together. Each column keeps exactly the
    // scalar accumulation order, including the compensation term.
    let mut means = vec![0f64; m.col];
    let mut residuals = vec![0f64; m.col];
    for row in m.data.chunks_exact(m.col) {
        for ((sum, err), &x) in means.iter_mut().zip(&mut residuals).zip(row) {
            add_compensated(sum, err, x);
        }
    }
    let n = m.row as f64;
    for (s, &e) in means.iter_mut().zip(&residuals) {
        *s = (*s + e) / n;
    }
    if matches!(moment, Moment::Mean) {
        for (j, m) in means.iter_mut().enumerate() {
            if !m.is_finite() {
                *m = column(j);
            }
        }
        return means;
    }
    residuals.fill(0.);
    let mut squares = vec![0.; m.col];
    for row in m.data.chunks_exact(m.col) {
        for (((s, q), &mean), &x) in residuals.iter_mut().zip(&mut squares).zip(&means).zip(row) {
            let d = x - mean;
            *s += d;
            *q += d * d;
        }
    }
    for (j, (q, &s)) in squares.iter_mut().zip(&residuals).enumerate() {
        let v = (*q - (s / n) * s) / (n - 1.);
        *q = if !v.is_normal() || v < 0. {
            // Recover overflow and underflow using the shared scaled path.
            column(j)
        } else if matches!(moment, Moment::Sd) {
            v.sqrt()
        } else {
            v
        };
    }
    squares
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
/// # Description
/// Least-squares coefficients `$X^+ Y$` of `target` on the design matrix `$X$`, a column of
/// ones followed by the columns of `input`, one column of coefficients per column of
/// `target`. For a rank deficient or underdetermined design, a null-space correction
/// minimizes the coefficient norm including the intercept. The correction is omitted when
/// the projection of the input rows onto that null space is indistinguishable from rounding
/// error, which can happen when every row of the input is large, and for a target whose
/// fitted values it would move by more than `1e-6` of their largest magnitude.
///
/// The input is shifted by its first row and then centered. Its economy Householder QR is
/// applied to the centered targets, and the SVD of the triangular factor gives the singular
/// values of the centered input. Singular values at or below
/// `$\max(m, n)\, \epsilon\, \sigma_{\max}$` are treated as zero, so the rank is judged on
/// the centered input. The shift and centering reduce the
/// rounding error from a large common offset in the input.
///
/// # Panics
/// If `input` and `target` have different numbers of rows.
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
    assert_eq!(
        input.row, target.row,
        "lm: input and target must have the same number of rows"
    );
    let (m, n, k) = (input.row, input.col, target.col);
    let mut coef = zeros(n + 1, k);
    if m == 0 {
        return coef;
    }
    // Column-major copies, each column shifted by an origin and then centered in place:
    // x = origin + mean + centered
    let mut a = lm_col_major(input).into_owned();
    let mut b = lm_col_major(target).into_owned();
    // Protect centering per column, then choose a common QR scale from
    // nonconstant predictors only. A large constant column must not
    // erase a small varying column. Keep the means in original units.
    let mut x_exp = i32::MIN;
    let x_stats: Vec<_> = a
        .chunks_exact_mut(m)
        .map(|col| {
            let e = lm_exponent(col.iter().fold(0f64, |p, v| p.max(v.abs())));
            if e != 0 {
                let factor = 2f64.powi(-e);
                col.iter_mut().for_each(|v| *v *= factor);
            }
            let (origin, mean) = lm_center(col);
            if col.iter().any(|&v| v != 0.) {
                x_exp = x_exp.max(e);
            }
            let factor = 2f64.powi(e);
            let shift = mean * factor;
            if shift.is_infinite() && mean.is_finite() {
                // The offset from the first observation may overflow even
                // though the original mean lies between the finite extrema.
                (0., ((origin + mean) * factor).clamp(-f64::MAX, f64::MAX), e)
            } else {
                (origin * factor, shift, e)
            }
        })
        .collect();
    if x_exp == i32::MIN {
        x_exp = 0;
    }
    for (col, &(_, _, e)) in a.chunks_exact_mut(m).zip(&x_stats) {
        if e != x_exp {
            let factor = 2f64.powi(e - x_exp);
            col.iter_mut().for_each(|v| *v *= factor);
        }
    }
    // Keep both scales near their original magnitudes. Normalizing just
    // the predictors to unit size can overflow a representable slope.
    let y_exp: Vec<i32> = b
        .chunks_exact(m)
        .map(|y| lm_exponent(y.iter().fold(0f64, |a, &b| a.max(b.abs()))))
        .collect();
    let y_stats: Vec<(f64, f64)> = b
        .chunks_exact_mut(m)
        .zip(&y_exp)
        .map(|(y, &e)| {
            if e != 0 {
                y.iter_mut().for_each(|v| *v = lm_scale2(*v, -e));
            }
            lm_center(y)
        })
        .collect();
    // Kept right singular vectors of the centered input
    let mut v_kept: Vec<Vec<f64>> = vec![];
    if n > 0 {
        // X_c = Q R with the economy Householder QR, applied to the targets as Q^T Y_c, so
        // X_c^+ Y_c = V S^+ U^T (Q^T Y_c). For tall inputs R is only n by n.
        let r = m.min(n);
        lm_householder(&mut a, m, n, &mut b, k);
        let mut r_data = vec![0f64; r * n];
        for j in 0..n {
            for i in 0..=j.min(r - 1) {
                r_data[i + j * r] = a[i + j * m];
            }
        }
        let svd = matrix(r_data, r, n, Col).thin_svd();
        let q = svd.s.len();
        let u = lm_col_major(&svd.u);
        let vt = lm_col_major(&svd.vt);
        let s_max = svd.s.iter().fold(0f64, |a, &b| a.max(b));
        let tol = m.max(n) as f64 * f64::EPSILON * s_max;
        // NaN singular values are kept so that they propagate
        let kept: Vec<usize> = (0..q).filter(|&i| !(svd.s[i] <= tol)).collect();
        for c in 0..k {
            let z = &b[c * m..c * m + r];
            for &i in &kept {
                let w = dot_f64_unrolled(&u[i * r..(i + 1) * r], z) / svd.s[i];
                for j in 0..n {
                    coef[(j + 1, c)] += w * vt[i + j * q];
                }
            }
        }
        v_kept = kept
            .iter()
            .map(|&i| (0..n).map(|j| vt[i + j * q]).collect())
            .collect();
    }
    // Restore slopes before computing the intercept in original predictor units.
    for c in 0..k {
        if x_exp != 0 {
            let factor = 2f64.powi(-x_exp);
            for j in 1..=n {
                coef[(j, c)] *= factor;
            }
        }
        let slope = |j: usize| coef[(j + 1, c)];
        let (y_origin, y_mean) = &y_stats[c];
        coef[(0, c)] = (y_origin - (0..n).map(|j| x_stats[j].0 * slope(j)).sum::<f64>())
            + (y_mean - (0..n).map(|j| x_stats[j].1 * slope(j)).sum::<f64>());
    }
    if v_kept.len() < n {
        // Rank deficient: the slopes above are minimal only among the slopes. The full
        // minimum-norm solution adds t w to the slopes and sets the intercept to t, where
        // w is mean(x) projected onto the null space of the centered input and
        // t = a / (1 + |w|^2). On the exact null space every row x_i has the projection of
        // mean(x), so the row of smallest magnitude is tried first to limit cancellation.
        // After truncating nonzero singular values the identity need not hold, so each
        // candidate is used only when the correction keeps the fitted values
        // (x_i^T w = |w|^2 for every row), the mean is the fallback, and no correction is
        // applied when both fail.
        let x = lm_col_major(input);
        let mut row_max = vec![0f64; m];
        for col in x.chunks_exact(m) {
            for (r, v) in row_max.iter_mut().zip(col) {
                *r = r.max(v.abs());
            }
        }
        let smallest = (1..m).fold(
            0,
            |best, i| if row_max[i] < row_max[best] { i } else { best },
        );
        let row: Vec<f64> = (0..n).map(|j| x[smallest + j * m]).collect();
        let Some(dir) = lm_null_direction(&x, m, &v_kept, row).or_else(|| {
            lm_null_direction(&x, m, &v_kept, x_stats.iter().map(|s| s.0 + s.1).collect())
        }) else {
            return lm_unscale(coef, &y_exp);
        };
        let LmNullDirection { u, h, g_max, large } = dir;
        // 1 / sigma and d
        let inv_sigma = if large { 1f64 / h / g_max } else { 1f64 };
        let d = inv_sigma * inv_sigma + dot_f64_unrolled(&u, &u);
        // Test in the original target units: a finite sum in scaled
        // coordinates may overflow after restoring the coefficients.
        let predict = |beta: &[f64], fit: &mut [f64]| {
            fit.fill(beta[0]);
            for (col, b_j) in x.chunks_exact(m).zip(&beta[1..]) {
                for (f, x_ij) in fit.iter_mut().zip(col) {
                    *f += x_ij * b_j;
                }
            }
        };
        let mut fit_before = row_max;
        let mut fit_after = vec![0.; m];
        let mut before = vec![0.; n + 1];
        let mut after = vec![0.; n + 1];
        for (c, &e) in y_exp.iter().enumerate() {
            for i in 0..=n {
                before[i] = coef[(i, c)];
            }
            let scaled = if large {
                before[0] / h / g_max / d
            } else {
                before[0] / d
            };
            after[0] = if large { scaled / h / g_max } else { scaled };
            for j in 0..n {
                after[j + 1] = before[j + 1] + scaled * u[j];
            }
            if e != 0 {
                for v in before.iter_mut().chain(&mut after) {
                    *v = lm_scale2(*v, e);
                }
            }
            predict(&before, &mut fit_before);
            predict(&after, &mut fit_after);
            let scale = fit_before.iter().fold(0f64, |a, &b| a.max(b.abs()));
            let kept = after.iter().all(|v| v.is_finite())
                && fit_before
                    .iter()
                    .zip(&fit_after)
                    .all(|(b, a)| b.is_finite() && a.is_finite() && (a - b).abs() <= 1e-6 * scale);
            let selected = if kept { &after } else { &before };
            for (i, &v) in selected.iter().enumerate() {
                coef[(i, c)] = v;
            }
        }
        return coef;
    }
    lm_unscale(coef, &y_exp)
}

// Shift only the extreme exponents, leaving headroom for QR products
// and retaining the sign of the exponent of each nonzero scale.
fn lm_exponent(peak: f64) -> i32 {
    if peak == 0. || !peak.is_finite() || (2f64.powi(-900)..=2f64.powi(900)).contains(&peak) {
        return 0;
    }
    let e = peak.log2().floor() as i32;
    e - e.clamp(-900, 900)
}

/// Multiplies each coefficient column by `2^e` of its target scaling
fn lm_unscale(mut coef: Matrix, y_exp: &[i32]) -> Matrix {
    for (c, &e) in y_exp.iter().enumerate() {
        if e != 0 {
            for i in 0..coef.row {
                coef[(i, c)] = lm_scale2(coef[(i, c)], e);
            }
        }
    }
    coef
}

/// Column-major data of `a`, borrowed when `a` is already column-major
fn lm_col_major(a: &Matrix) -> std::borrow::Cow<'_, [f64]> {
    match a.shape {
        Col => std::borrow::Cow::Borrowed(&a.data),
        Row => {
            let mut data = Vec::with_capacity(a.row * a.col);
            for j in 0..a.col {
                data.extend(a.data.iter().skip(j).step_by(a.col));
            }
            std::borrow::Cow::Owned(data)
        }
    }
}

/// Null-space direction `w = h g_max u` (`large`) or `w = u` (not `large`) of the
/// minimum-norm correction in `lm`, with `h = max(1, max |x_0|)` and `sigma = max(1, max |w|)`
struct LmNullDirection {
    u: Vec<f64>,
    h: f64,
    g_max: f64,
    large: bool,
}

/// Projects `x_0` onto the orthogonal complement of `v_kept`, or `None` when the result
/// does not keep the fitted values of the rows of the column-major `m x n` input `x`
fn lm_null_direction(
    x: &[f64],
    m: usize,
    v_kept: &[Vec<f64>],
    mut g: Vec<f64>,
) -> Option<LmNullDirection> {
    let n = g.len();
    let h = g.iter().fold(1f64, |a, &b| a.max(b.abs()));
    for g_j in g.iter_mut() {
        *g_j /= h;
    }
    // Componentwise magnitude of the projection, |g_j| + sum_i |v_ij| (|v_i^T g| +
    // |v_i|^T |g|), which bounds the rounding error of each projected component
    let mut bound: Vec<f64> = g.iter().map(|g_j| g_j.abs()).collect();
    for v in v_kept {
        let proj = dot_f64_unrolled(v, &g).abs()
            + v.iter()
                .zip(&g)
                .map(|(v_j, g_j)| (v_j * g_j).abs())
                .sum::<f64>();
        for (b_j, v_j) in bound.iter_mut().zip(v) {
            *b_j += v_j.abs() * proj;
        }
    }
    // Project twice, since a large vector leaves a small remainder after one pass
    for _ in 0..2 {
        for v in v_kept {
            let proj = dot_f64_unrolled(v, &g);
            for (g_j, v_j) in g.iter_mut().zip(v) {
                *g_j -= proj * v_j;
            }
        }
    }
    // If every component is within the rounding level of its projection, the vector lies
    // in the kept subspace and needs no correction. Otherwise the whole projected vector
    // is kept: zeroing only some components would leave the null space.
    let eps_level = 16f64 * n as f64 * f64::EPSILON;
    if g.iter()
        .zip(&bound)
        .all(|(g_j, b_j)| g_j.abs() <= eps_level * b_j)
    {
        g.iter_mut().for_each(|g_j| *g_j = 0f64);
    }
    let g_max = g.iter().fold(0f64, |a, &b| a.max(b.abs()));
    // max |w| = h g_max, compared without forming the product
    let large = g_max > 1f64 / h;
    // u = w / sigma
    let u_scale = if large { 1f64 / g_max } else { h };
    let u: Vec<f64> = g.iter().map(|g_j| g_j * u_scale).collect();
    let u_norm2 = dot_f64_unrolled(&u, &u);
    // A projected row is only a candidate after numerical rank truncation. The correction
    // keeps the fitted values when x_i^T u / sigma = |u|^2 for every row; this is checked
    // against the rounding level of the products actually formed in that row, independent
    // of the estimated uncertainty of the projection
    let mut residual = vec![-u_norm2; m];
    let mut level = vec![u_norm2; m];
    for (col, u_j) in x.chunks_exact(m).zip(&u) {
        for ((r, l), &x_ij) in residual.iter_mut().zip(level.iter_mut()).zip(col) {
            let xs = if large { x_ij / h / g_max } else { x_ij };
            *r += xs * u_j;
            *l += (xs * u_j).abs();
        }
    }
    residual
        .iter()
        .zip(&level)
        .all(|(r, l)| r.is_finite() && l.is_finite() && r.abs() <= eps_level * l)
        .then_some(LmNullDirection { u, h, g_max, large })
}

/// `x * 2^e` for `|e| <= 1023`, applied in two steps to keep both factors finite and normal.
/// The result remains subject to the floating-point range.
fn lm_scale2(x: f64, e: i32) -> f64 {
    let half = e / 2;
    x * 2f64.powi(half) * 2f64.powi(e - half)
}

/// Householder QR of the column-major `m x n` matrix `a` in place, leaving `R` in its upper
/// triangle, with the same reflectors applied to the column-major `m x k` matrix `b`
fn lm_householder(a: &mut [f64], m: usize, n: usize, b: &mut [f64], k: usize) {
    for j in 0..m.min(n) {
        let (head, tail) = a.split_at_mut((j + 1) * m);
        let x = &mut head[j * m + j..];
        let alpha = x[0];
        let x_norm = lm_norm(&x[1..]);
        if x_norm == 0f64 {
            continue;
        }
        // H = I - tau [1; v] [1; v]^T maps x to beta e_1, as in LAPACK dlarfg
        let beta = -alpha.hypot(x_norm).copysign(alpha);
        // The input is scaled before QR. A nearly dependent trailing
        // column can still be subnormal, so avoid an infinite reciprocal.
        let tau = (beta - alpha) / beta;
        let scale = 1. / (alpha - beta);
        if scale.is_finite() {
            x[1..].iter_mut().for_each(|v| *v *= scale);
        } else {
            x[1..].iter_mut().for_each(|v| *v = -(*v / beta) / tau);
        }
        x[0] = beta;
        let v = &x[1..];
        for col in tail.chunks_exact_mut(m) {
            lm_reflect(v, tau, &mut col[j..]);
        }
        for col in b.chunks_exact_mut(m).take(k) {
            lm_reflect(v, tau, &mut col[j..]);
        }
    }
}

/// `y = (I - tau [1; v] [1; v]^T) y`
fn lm_reflect(v: &[f64], tau: f64, y: &mut [f64]) {
    let s = tau * (y[0] + dot_f64_unrolled(v, &y[1..]));
    y[0] -= s;
    for (y_i, v_i) in y[1..].iter_mut().zip(v) {
        *y_i -= s * v_i;
    }
}

/// Euclidean norm, rescaled when the plain sum of squares overflows or underflows
fn lm_norm(x: &[f64]) -> f64 {
    let d = dot_f64_unrolled(x, x);
    if d.is_finite() && d >= f64::MIN_POSITIVE {
        return d.sqrt();
    }
    let s = x.iter().fold(0f64, |a, &b| a.max(b.abs()));
    if s == 0f64 || !s.is_finite() {
        return s;
    }
    s * x.iter().map(|v| (v / s) * (v / s)).sum::<f64>().sqrt()
}

/// `sum_i (x_i - c)` with four independent accumulators
fn lm_sum_shifted(x: &[f64], c: f64) -> f64 {
    let mut acc = [0f64; 4];
    let chunks = x.chunks_exact(4);
    let tail: f64 = chunks.remainder().iter().map(|v| v - c).sum();
    for ch in chunks {
        for l in 0..4 {
            acc[l] += ch[l] - c;
        }
    }
    (acc[0] + acc[1]) + (acc[2] + acc[3]) + tail
}

/// `(origin, mean)` with `x = origin + mean + centered`, leaving the centered values in `x`.
///
/// The origin is the first entry, so that nearby large values subtract exactly, unless a
/// finite difference from it overflows. If the shifted sum overflows, the mean is retried by
/// dividing each value by the count before the summation; one correction pass follows.
fn lm_center(x: &mut [f64]) -> (f64, f64) {
    let mut origin = x[0];
    if x.iter()
        .any(|&v| v.is_finite() && !(v - origin).is_finite())
    {
        origin = 0f64;
    }
    if origin != 0f64 {
        for v in x.iter_mut() {
            *v -= origin;
        }
    }
    let m = x.len() as f64;
    let mut mean = lm_sum_shifted(x, 0f64) / m;
    if !mean.is_finite() {
        mean = x.iter().map(|v| v / m).sum::<f64>();
    }
    let shifted = lm_sum_shifted(x, mean);
    let correction = if shifted.is_finite() {
        shifted / m
    } else {
        x.iter().map(|v| (v - mean) / m).sum::<f64>()
    };
    if correction.is_finite() {
        mean += correction;
    }
    for v in x.iter_mut() {
        *v -= mean;
    }
    (origin, mean)
}

// =============================================================================
// Ordered Statistics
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
        if q.is_nan() {
            return f64::NAN;
        }
        let Some(mut m) = order_keys(self) else {
            return f64::NAN;
        };
        let (lo, g) = quantile_position(q, m.len(), qtype);
        let (_, &mut a, right) = m.select_nth_unstable(lo);
        let a = from_order_key(a);
        if g == 0f64 {
            return a;
        }
        // The next order statistic is the smallest value above the selected one.
        interpolate(a, from_order_key(*right.iter().min().unwrap()), g)
    }

    fn quantiles(&self, q: Vec<f64>, qtype: QType) -> Self::Array {
        if q.iter().all(|p| p.is_nan()) {
            return q;
        }
        let mut q = q;
        for p in &mut q {
            *p = checked_prob(*p);
        }
        let Some(mut m) = order_keys(self) else {
            q.fill(f64::NAN);
            return q;
        };
        let n = m.len();
        let pos: Vec<Option<(usize, f64)>> = q
            .iter()
            .map(|&q| (!q.is_nan()).then(|| quantile_position(q, n, qtype)))
            .collect();
        place_quantile_keys(&mut m, pos.iter().flatten().copied(), pos.len());
        for (result, p) in q.iter_mut().zip(pos) {
            if let Some(position) = p {
                *result = read_quantile_keys(&m, position);
            }
        }
        q
    }
}

/// Batch mixed quantile types after the caller validates the sample and probabilities.
pub(crate) fn prepared_quantiles(v: &[f64], requests: &[(f64, QType)]) -> Vec<f64> {
    let positions = || {
        requests
            .iter()
            .map(|&(q, kind)| quantile_position(q, v.len(), kind))
    };
    let mut keys: Vec<_> = v.iter().copied().map(order_key).collect();
    place_quantile_keys(&mut keys, positions(), requests.len());
    positions()
        .map(|pos| read_quantile_keys(&keys, pos))
        .collect()
}

// Place every order statistic the quantiles need by a sort or one multi-selection.
fn place_quantile_keys(
    keys: &mut [i64],
    positions: impl Iterator<Item = (usize, f64)>,
    request_count: usize,
) {
    let mut idx = Vec::with_capacity(2 * request_count);
    for (lo, g) in positions {
        idx.push(lo);
        if g != 0. {
            idx.push(lo + 1);
        }
    }
    idx.sort_unstable();
    idx.dedup();
    if idx.len() > keys.len() / 8 {
        // Dense requests: one sort is cheaper than many selections.
        keys.sort_unstable();
    } else {
        multiselect(keys, &idx, 0);
    }
}

fn read_quantile_keys(keys: &[i64], (lo, g): (usize, f64)) -> f64 {
    let a = from_order_key(keys[lo]);
    if g == 0. {
        a
    } else {
        interpolate(a, from_order_key(keys[lo + 1]), g)
    }
}

/// Integer keys whose order is `f64::total_cmp`, so selection runs on plain integer
/// comparisons. `None` for an empty sample or one containing `NaN`.
fn order_keys(v: &[f64]) -> Option<Vec<i64>> {
    let m: Vec<i64> = v.iter().map(|&x| order_key(x)).collect();
    // `NaN` keys lie outside the keys of the infinities.
    let (lo, hi) = (order_key(f64::NEG_INFINITY), order_key(f64::INFINITY));
    let has_nan = m.iter().fold(false, |nan, &k| nan | (k < lo) | (k > hi));
    (!m.is_empty() && !has_nan).then_some(m)
}

/// Flip the magnitude bits of negative values; this map is its own inverse.
fn order_key(x: f64) -> i64 {
    let b = x.to_bits() as i64;
    b ^ (((b >> 63) as u64 >> 1) as i64)
}

fn from_order_key(k: i64) -> f64 {
    f64::from_bits((k ^ (((k >> 63) as u64 >> 1) as i64)) as u64)
}

/// Reorder `v` so that `v[k - offset]` is its `(k - offset)`-th smallest value for every `k`
/// in the sorted, distinct indices `idx`.
fn multiselect(v: &mut [i64], idx: &[usize], offset: usize) {
    if idx.is_empty() {
        return;
    }
    let mid = idx.len() / 2;
    let k = idx[mid];
    let (left, _, right) = v.select_nth_unstable(k - offset);
    multiselect(left, &idx[..mid], offset);
    multiselect(right, &idx[mid + 1..], k + 1);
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
