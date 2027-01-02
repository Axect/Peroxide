use std::convert::Into;
use std::f64::consts::PI;

/// First-kind Chebyshev nodes, ordered from the `end` side toward `start`.
/// Very narrow intervals can give repeated nodes after rounding.
pub fn chebyshev_nodes<T>(num: usize, start: T, end: T) -> Vec<f64>
where
    T: Into<f64> + Copy,
{
    let mut v = vec![0f64; num];
    let a = start.into();
    let b = end.into();
    if a.is_nan() || b.is_nan() {
        v.fill(f64::NAN);
        return v;
    }
    let (lo, hi) = (a.min(b), a.max(b));
    let center = a.midpoint(b);
    let radius = (-a).midpoint(b);
    for i in 0..num / 2 {
        let offset = radius * ((2 * i + 1) as f64 * PI / (2 * num) as f64).cos();
        v[i] = (center + offset).clamp(lo, hi);
        v[num - 1 - i] = (center - offset).clamp(lo, hi);
    }
    if num % 2 == 1 {
        v[num / 2] = center;
    }
    v
}
