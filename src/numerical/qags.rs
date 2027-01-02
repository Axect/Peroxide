//! Adaptive quadrature with extrapolation, for integrable singularities
//!
//! Port of QAGS of QUADPACK (public domain) with the 21-point Gauss-Kronrod rule.
//!
//! # Reference
//! * R. Piessens, E. de Doncker-Kapenga, C. W. Überhuber and D. K. Kahaner, *QUADPACK: A Subroutine
//!   Package for Automatic Integration*, Springer (1983)

use crate::numerical::integral::{gauss_legendre_table, kronrod_table, GKIntegrable};
use std::convert::TryFrom;

const EPS: f64 = f64::EPSILON;

/// Gauss-Kronrod estimate over one interval
struct Estimate<Y> {
    value: Y,
    error: f64,
    /// Integral of |f|
    abs: f64,
    /// Integral of |f - mean of f|
    asc: f64,
}

/// (a + b) / 2, also if a + b overflows
fn midpoint(a: f64, b: f64) -> f64 {
    let sum = a + b;
    if sum.is_finite() {
        0.5 * sum
    } else {
        0.5 * a + 0.5 * b
    }
}

fn estimate<F, Y>(f: &F, a: f64, b: f64) -> Estimate<Y>
where
    F: Fn(f64) -> Y,
    Y: GKIntegrable,
{
    let (_, nodes) = kronrod_table(21);
    let center = midpoint(a, b);
    let half = midpoint(-a, b);

    let nodes = <&[f64; 21]>::try_from(nodes).unwrap();
    // Keep the 21 samples on the stack for scalar and complex values,
    // but do not require a large stack frame for user-defined types.
    if std::mem::size_of::<Y>() > 256 {
        let mut ys: Vec<Y> = nodes.iter().map(|&x| f(center + half * x)).collect();
        return estimate_scaled(&mut ys, half);
    }
    let mut ys: [Y; 21] = std::array::from_fn(|i| f(center + half * nodes[i]));
    estimate_scaled(&mut ys, half)
}

fn estimate_scaled<Y: GKIntegrable>(ys: &mut [Y], half: f64) -> Estimate<Y> {
    let result = estimate_from_values(ys, half);
    let is_finite = result.value.is_finite()
        && [result.error, result.abs, result.asc]
            .iter()
            .all(|x| x.is_finite());
    if is_finite || ys.iter().any(|y| !y.is_finite()) {
        return result;
    }
    // The weights add up to 2, so the sums can overflow even if the integral doesn't
    for y in ys.iter_mut() {
        *y = y.clone() * 0.0625;
    }
    let result = estimate_from_values(ys, half);
    Estimate {
        value: result.value * 16f64,
        error: result.error * 16f64,
        abs: result.abs * 16f64,
        asc: result.asc * 16f64,
    }
}

fn estimate_from_values<Y: GKIntegrable>(ys: &[Y], half: f64) -> Estimate<Y> {
    let (weights, _) = kronrod_table(21);
    let (gauss_weights, _) = gauss_legendre_table(10);
    let mut kronrod = Y::ZERO;
    let mut gauss = Y::ZERO;
    let mut abs = 0f64;
    for (i, (y, &w)) in ys.iter().zip(weights).enumerate() {
        kronrod = kronrod + y.clone() * w;
        abs += w * y.gk_norm();
        // Every second node belongs to the Gauss rule
        if i % 2 == 1 {
            gauss = gauss + y.clone() * gauss_weights[i / 2];
        }
    }
    let mean = kronrod.clone() * 0.5;
    let asc = ys
        .iter()
        .zip(weights)
        .map(|(y, w)| w * (y.clone() - mean.clone()).gk_norm())
        .sum::<f64>();
    let abs = abs * half.abs();
    let asc = asc * half.abs();

    let mut error = (kronrod.clone() - gauss).gk_norm() * half.abs();
    if asc != 0f64 && error != 0f64 {
        error = asc * (200f64 * (error / asc)).powf(1.5).min(1f64);
    }
    if abs > f64::MIN_POSITIVE / (50f64 * EPS) {
        error = error.max(50f64 * EPS * abs);
    }
    Estimate {
        value: kronrod * half,
        error,
        abs,
        asc,
    }
}

struct Interval<Y> {
    a: f64,
    b: f64,
    value: Y,
    error: f64,
    /// Number of bisections
    level: usize,
}

/// Inserts an interval, keeping the errors in descending order
fn insert<Y>(intervals: &mut Vec<Interval<Y>>, new: Interval<Y>) {
    let i = intervals
        .iter()
        .position(|x| x.error < new.error)
        .unwrap_or(intervals.len());
    intervals.insert(i, new);
}

/// Samelson inverse, which is 1 / y for a real number
///
/// With this inverse, the epsilon algorithm extrapolates vectors, like a complex number, as well.
fn inverse<Y: GKIntegrable>(y: Y) -> Y {
    let c = 1f64 / y.gk_norm();
    y * c * c
}

/// Epsilon algorithm of Wynn (QELG of QUADPACK)
struct Extrapolation<Y> {
    /// Last elements of the columns of the epsilon table
    table: Vec<Y>,
    last_results: Vec<Y>,
}

impl<Y: GKIntegrable> Extrapolation<Y> {
    const MAX_LEN: usize = 49;

    /// Adds the next element of a sequence, and returns the extrapolated limit and its error
    fn push(&mut self, y: Y) -> (Y, f64) {
        self.table.push(y.clone());
        let n = self.table.len() - 1;
        if n < 2 {
            return (y, f64::MAX);
        }

        // The new element has to survive the update of the table
        self.table.extend([y.clone(), y.clone()]);
        let e = &mut self.table;
        let mut result = y.clone();
        let mut error = f64::MAX;
        let mut last = n;
        let mut e2 = y;
        for i in 0..n / 2 {
            let k = n - 2 * i;
            let e0 = e[k - 2].clone();
            let e1 = e[k - 1].clone();
            let e3 = std::mem::replace(&mut e[k], e1.clone());

            let difference = |x: &Y, y: &Y| {
                let d = x.clone() - y.clone();
                let norm = d.gk_norm();
                let is_zero = norm <= EPS * x.gk_norm().max(y.gk_norm());
                (d, norm, is_zero)
            };
            let (delta2, err2, is_zero2) = difference(&e2, &e1);
            let (delta3, err3, is_zero3) = difference(&e1, &e0);
            if is_zero2 && is_zero3 {
                // Converged
                self.table.truncate(n + 1);
                let error = (err2 + err3).max(5f64 * EPS * e2.gk_norm());
                return (e2, error);
            }
            // For i = 0, the element e3 is infinite
            let (delta1, _, is_zero1) = difference(&e1, &e3);
            if is_zero2 || is_zero3 || (i > 0 && is_zero1) {
                last = 2 * i;
                break;
            }
            let mut s = inverse(delta2) - inverse(delta3);
            if i > 0 {
                s = s + inverse(delta1);
            }
            if s.gk_norm() * e1.gk_norm() <= 1e-4 || !s.is_finite() {
                // Irregular behavior of the table
                last = 2 * i;
                break;
            }
            let next = e1 + inverse(s);
            e[k] = next.clone();
            let err = err2 + (next.clone() - e2).gk_norm() + err3;
            if err <= error {
                error = err;
                result = next.clone();
            }
            e2 = next;
        }

        if last == Self::MAX_LEN {
            last -= 1;
        }
        for i in (n % 2..=n).step_by(2) {
            e[i] = e[i + 2].clone();
        }
        e.drain(..n - last);
        e.truncate(last + 1);

        // The first results are not reliable
        if self.last_results.len() < 3 {
            error = f64::MAX;
        } else {
            error = self
                .last_results
                .iter()
                .map(|x| (result.clone() - x.clone()).gk_norm())
                .sum();
            self.last_results.remove(0);
        }
        self.last_results.push(result.clone());
        let error = error.max(5f64 * EPS * result.gk_norm());
        (result, error)
    }
}

/// Integrates f from a to b with at most `limit` subintervals
///
/// Returns the best estimate if the tolerance can't be reached. A value of f that isn't finite
/// results in a value that isn't finite.
pub(crate) fn qags<F, Y>(f: F, (a, b): (f64, f64), tol: f64, is_relative: bool, limit: u32) -> Y
where
    F: Fn(f64) -> Y,
    Y: GKIntegrable,
{
    if a == b {
        return Y::ZERO;
    }
    let tolerance = |y: &Y| if is_relative { tol * y.gk_norm() } else { tol };

    let first = estimate(&f, a, b);
    let is_exact = first.error.is_finite() && first.error <= 100f64 * EPS * first.abs;
    let is_converged = first.error <= tolerance(&first.value) && first.error != first.asc;
    if !first.value.is_finite() || is_exact || is_converged || first.error == 0f64 || limit <= 1 {
        return first.value;
    }

    let mut area = first.value.clone();
    let mut error_sum = first.error;
    let mut extrapolation = Extrapolation {
        table: vec![area.clone()],
        last_results: vec![],
    };
    let mut intervals = vec![Interval {
        a,
        b,
        value: first.value,
        error: first.error,
        level: 0,
    }];
    // Position in `intervals` of the next one to bisect
    let mut next = 0;
    let mut max_level = 0;

    let mut best = area.clone();
    let mut best_error = f64::MAX;
    let mut correction = 0f64;
    let mut n_no_progress = 0;
    // The smallest intervals are left out while the error of the larger ones is reduced
    let mut is_reducing_large = false;
    let mut large_error = 0f64;
    let mut large_tolerance = 0f64;
    let mut can_extrapolate = true;
    let (mut roundoff1, mut roundoff2, mut roundoff3) = (0, 0, 0);
    let mut is_failed = false;
    let mut is_extrapolation_inexact = false;

    for iteration in 2..=limit {
        let old = intervals.remove(next);
        let c = midpoint(old.a, old.b);
        let level = old.level + 1;
        let left = estimate(&f, old.a, c);
        let right = estimate(&f, c, old.b);
        for e in [&left, &right].iter() {
            if !e.value.is_finite() {
                return e.value.clone();
            }
        }

        let value = left.value.clone() + right.value.clone();
        let error = left.error + right.error;
        error_sum += error - old.error;
        area = area + (value.clone() - old.value.clone());
        let current_tolerance = tolerance(&area);

        if left.asc != left.error && right.asc != right.error {
            let delta = (old.value - value.clone()).gk_norm();
            if delta <= 1e-5 * value.gk_norm() && error >= 0.99 * old.error {
                if is_reducing_large {
                    roundoff2 += 1;
                } else {
                    roundoff1 += 1;
                }
            }
            if iteration > 10 && error > old.error {
                roundoff3 += 1;
            }
        }
        is_extrapolation_inexact |= roundoff2 >= 5;
        let is_too_small = old.a.abs().max(old.b.abs())
            <= (1f64 + 100f64 * EPS) * (c.abs() + 1000f64 * f64::MIN_POSITIVE);
        is_failed |= roundoff1 + roundoff2 >= 10 || roundoff3 >= 20 || is_too_small;

        max_level = max_level.max(level);
        let largest = left.error.max(right.error);
        for (a, b, e) in [(old.a, c, left), (c, old.b, right)].iter() {
            insert(
                &mut intervals,
                Interval {
                    a: *a,
                    b: *b,
                    value: e.value.clone(),
                    error: e.error,
                    level,
                },
            );
        }
        while next > 0 && largest > intervals[next].error {
            next -= 1;
        }

        if error_sum <= current_tolerance {
            best_error = f64::MAX;
            break;
        }
        if is_failed {
            break;
        }
        if iteration == limit {
            is_failed = true;
            break;
        }
        if iteration == 2 {
            large_error = error_sum;
            large_tolerance = current_tolerance;
            extrapolation.push(area.clone());
            continue;
        }
        if !can_extrapolate {
            continue;
        }

        large_error -= old.error;
        if level < max_level {
            large_error += error;
        }
        if !is_reducing_large {
            if intervals[next].level < max_level {
                continue;
            }
            is_reducing_large = true;
            next = 1;
        }
        if !is_extrapolation_inexact && large_error > large_tolerance {
            // Bisect the next large interval, if there is one
            let n = intervals.len();
            let limit = limit as usize;
            // The errors of the last intervals don't matter if only a few bisections are left
            let max_next = if n > 2 + limit / 2 {
                limit - n + 2
            } else {
                n - 1
            };
            if let Some(i) = (next..=max_next).find(|&i| intervals[i].level < max_level) {
                next = i;
                continue;
            }
        }

        let (limit_value, limit_error) = extrapolation.push(area.clone());
        n_no_progress += 1;
        if n_no_progress > 5 && best_error < 1e-3 * error_sum {
            is_failed = true;
        }
        if limit_error < best_error {
            n_no_progress = 0;
            best_error = limit_error;
            best = limit_value;
            correction = large_error;
            large_tolerance = tolerance(&best);
            if best_error <= large_tolerance {
                break;
            }
        }
        if extrapolation.table.len() == 1 {
            can_extrapolate = false;
        }
        if is_failed {
            break;
        }
        next = 0;
        is_reducing_large = false;
        large_error = error_sum;
    }

    if is_extrapolation_inexact {
        best_error += correction;
    }
    let (best_norm, area_norm) = (best.gk_norm(), area.gk_norm());
    let is_sum_better = if best_norm != 0f64 && area_norm != 0f64 {
        best_error / best_norm > error_sum / area_norm
    } else {
        best_error > error_sum
    };
    if best_error >= f64::MAX || ((is_failed || is_extrapolation_inexact) && is_sum_better) {
        // Without the rounding errors of the updates of `area`
        return intervals
            .into_iter()
            .fold(Y::ZERO, |sum, interval| sum + interval.value);
    }
    best
}
