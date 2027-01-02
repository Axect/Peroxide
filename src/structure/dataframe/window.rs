use super::*;
use anyhow::{ensure, Result};

fn source(i: usize, periods: isize, len: usize) -> Option<usize> {
    if periods >= 0 {
        i.checked_sub(periods as usize)
    } else {
        i.checked_add(periods.unsigned_abs()).filter(|&j| j < len)
    }
}

// Neumaier compensation, without manufacturing NaN on a single infinity.
#[derive(Clone, Copy, Default)]
struct Sum(f64, f64);
impl Sum {
    fn add(mut self, x: f64) -> Self {
        let t = self.0 + x;
        if t.is_finite() {
            self.1 += if self.0.abs() >= x.abs() {
                (self.0 - t) + x
            } else {
                (x - t) + self.0
            };
        } else {
            self.1 = 0.;
        }
        self.0 = t;
        self
    }
    fn value(self) -> f64 {
        self.0 + self.1
    }
}

// Parallel variance formula, with means relative to each block's first
// observation. Keep sqrt(M2) to avoid squaring extreme deviations.
#[derive(Clone, Copy)]
struct Spread {
    origin: f64,
    offset: f64,
    norm: f64,
    n: f64,
}
impl Spread {
    fn one(x: f64) -> Self {
        Self {
            origin: x,
            offset: 0.,
            norm: if x.is_finite() { 0. } else { f64::NAN },
            n: 1.,
        }
    }
    fn merge(self, b: Self) -> Self {
        let n = self.n + b.n;
        let delta = (b.origin - self.origin) + (b.offset - self.offset);
        let norm = if self.norm.is_nan() || b.norm.is_nan() {
            f64::NAN
        } else {
            self.norm
                .hypot(b.norm)
                .hypot(delta * (self.n * b.n / n).sqrt())
        };
        Self {
            origin: self.origin,
            offset: self.offset + delta * (b.n / n),
            norm,
            n,
        }
    }
}

fn lesser(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}
fn greater(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

/// Numeric time-series transforms accept integers and floats and produce F64.
/// Conversion before arithmetic may round integers beyond 2^53. IEEE overflow
/// can affect intermediate sums, products and deviations. Null rows emit null
/// and leave cumulative state unchanged; present NaNs propagate.
///
/// ```
/// use peroxide::fuga::*;
/// let s = Series::from_options(vec![Some(2), None, Some(4), Some(6)]);
/// assert_eq!(s.cumsum()?.to_options::<f64>(), [Some(2.), None, Some(6.), Some(12.)]);
/// assert_eq!(s.rolling_mean(2)?.to_options::<f64>(), [None, None, None, Some(5.)]);
/// assert_eq!(s.diff(-1)?.get(2), Some(Scalar::new(-2.0)));
/// # Ok::<(), anyhow::Error>(())
/// ```
impl Series {
    fn numeric_window(
        &self,
        op: impl FnOnce(&dyn Fn(usize) -> Option<f64>) -> Series,
    ) -> Result<Self> {
        ensure!(
            self.dtype.is_integer() || matches!(self.dtype, F32 | F64),
            "Expected numeric Series, got {}",
            self.dtype
        );
        macro_rules! apply {
            ($t:ty) => {{
                let xs: &[$t] = self.values.raw();
                op(&|i| (!self.is_null(i)).then(|| xs[i] as f64))
            }};
        }
        Ok(dtype_match!(N; self.dtype, apply))
    }

    /// Move rows right by `periods` (negative moves left), padding with nulls.
    /// Preserves the dtype and length, including for shifts beyond either end.
    pub fn shift(&self, periods: isize) -> Self {
        let len = self.len();
        self.gather_optional(
            (0..len).map(|i| source(i, periods, len).filter(|&j| !self.is_null(j))),
        )
    }

    /// Current minus shifted numeric value. Only the two endpoints must exist.
    pub fn diff(&self, periods: isize) -> Result<Self> {
        let len = self.len();
        self.numeric_window(|get| {
            Self::from_optional_iter(
                (0..len).map(|i| Some(get(i)? - get(source(i, periods, len)?)?)),
            )
        })
    }

    fn scan_present(&self, mut update: impl FnMut(f64) -> f64) -> Result<Self> {
        self.numeric_window(|get| {
            Self::from_optional_iter((0..self.len()).map(|i| get(i).map(&mut update)))
        })
    }

    /// Compensated cumulative sum, skipping nulls but not NaNs.
    pub fn cumsum(&self) -> Result<Self> {
        let mut sum = Sum::default();
        self.scan_present(|x| {
            sum = sum.add(x);
            sum.value()
        })
    }

    /// Cumulative product, skipping nulls but not NaNs.
    pub fn cumprod(&self) -> Result<Self> {
        let mut product = 1.;
        self.scan_present(|x| {
            product *= x;
            product
        })
    }

    /// Cumulative minimum, skipping nulls but not NaNs.
    pub fn cummin(&self) -> Result<Self> {
        let mut min = f64::INFINITY;
        self.scan_present(|x| {
            min = lesser(min, x);
            min
        })
    }

    /// Cumulative maximum, skipping nulls but not NaNs.
    pub fn cummax(&self) -> Result<Self> {
        let mut max = f64::NEG_INFINITY;
        self.scan_present(|x| {
            max = greater(max, x);
            max
        })
    }

    /// Mean of all present observations so far. Nulls emit null without updating.
    pub fn expanding_mean(&self) -> Result<Self> {
        let mut sum = Sum::default();
        let mut n = 0usize;
        self.scan_present(|x| {
            sum = sum.add(x);
            n += 1;
            sum.value() / n as f64
        })
    }

    /// Recursive mean, seeded by the first present value, with new weight
    /// `0 < alpha <= 1`. Nulls emit null without decay. At alpha=1 even a
    /// previous NaN is discarded; otherwise NaNs propagate.
    pub fn ewm_mean(&self, alpha: f64) -> Result<Self> {
        ensure!(alpha > 0. && alpha <= 1., "alpha must be in (0, 1]");
        let mut prev = None;
        self.scan_present(|x| {
            let y = match prev {
                Some(p) if alpha < 1. => blend(p, x, alpha),
                _ => x,
            };
            prev = Some(y);
            y
        })
    }

    // Split each window into a suffix of the previous block and a prefix
    // of the current block. No subtractive updates, so NaNs and outliers
    // cannot poison a window after they leave. O(n) time, O(width) storage.
    fn rolling<T: Copy>(
        &self,
        width: usize,
        one: impl Fn(f64) -> T,
        merge: impl Fn(T, T) -> T,
        finish: impl Fn(T) -> f64,
    ) -> Result<Self> {
        ensure!(width > 0, "Window must be positive");
        let len = self.len();
        self.numeric_window(|get| {
            // A whole-column window is also absent if any row is null.
            // Only use the count when it describes the current buffer length.
            let whole_has_null = width == len
                && self
                    .validity
                    .as_ref()
                    .is_some_and(|mask| mask.len == len && mask.count > 0);
            if width > len || whole_has_null {
                return Self::from_optional_iter((0..len).map(|_| None::<f64>));
            }
            if width == 1 {
                return Self::from_optional_iter((0..len).map(|i| get(i).map(|x| finish(one(x)))));
            }

            let mut suffix = Vec::new();
            let mut prefix = None;
            let mut k = 0;
            Self::from_optional_iter((0..len).map(|i| {
                let x = get(i).map(&one);
                if k == 0 {
                    prefix = x;
                    if i != 0 {
                        let start = i - width + 1;
                        let count = (width - 1).min(len - i);
                        if i == width {
                            suffix.reserve_exact(count);
                        }
                        let end = start + count;
                        if end == i {
                            for j in (start..i).rev() {
                                let v = get(j).map(&one);
                                suffix.push(match suffix.last() {
                                    None => v,
                                    Some(&tail) => v.zip(tail).map(|(a, b)| merge(a, b)),
                                });
                                if v.is_none() {
                                    // Every longer suffix contains the same null.
                                    suffix.resize(count, None);
                                    break;
                                }
                            }
                        } else {
                            // The final partial block uses only the longest suffixes.
                            // Fold the shorter states into a single seed instead of storing them.
                            let mut tail = get(i - 1).map(&one).and_then(|seed| {
                                (end..i - 1)
                                    .rev()
                                    .try_fold(seed, |b, j| get(j).map(|x| merge(one(x), b)))
                            });
                            for j in (start..end).rev() {
                                tail = tail.and_then(|b| get(j).map(|x| merge(one(x), b)));
                                suffix.push(tail);
                            }
                        }
                    }
                } else {
                    prefix = prefix.zip(x).map(|(a, b)| merge(a, b));
                }
                k += 1;
                if k == width {
                    k = 0;
                    prefix.map(&finish)
                } else {
                    suffix.pop()?.zip(prefix).map(|(a, b)| finish(merge(a, b)))
                }
            }))
        })
    }

    /// Trailing compensated mean. Requires a full positive-width window
    /// without nulls; otherwise the row is null. Present NaNs propagate.
    pub fn rolling_mean(&self, width: usize) -> Result<Self> {
        self.rolling(
            width,
            |x| Sum(x, 0.),
            |a, b| a.add(b.0).add(b.1),
            |s| s.value() / width as f64,
        )
    }

    /// Trailing sample standard deviation (divisor `width - 1`, width >= 2).
    /// Incomplete or nullable windows emit null. Nonfinite observations yield NaN.
    pub fn rolling_std(&self, width: usize) -> Result<Self> {
        ensure!(width >= 2, "Sample SD requires width >= 2");
        self.rolling(width, Spread::one, Spread::merge, |s| {
            s.norm / (s.n - 1.).sqrt()
        })
    }

    /// Trailing minimum. Same full-window and gap policy as `rolling_mean`.
    pub fn rolling_min(&self, width: usize) -> Result<Self> {
        self.rolling(width, |x| x, lesser, |x| x)
    }

    /// Trailing maximum. Same full-window and gap policy as `rolling_mean`.
    pub fn rolling_max(&self, width: usize) -> Result<Self> {
        self.rolling(width, |x| x, greater, |x| x)
    }
}

fn blend(a: f64, b: f64, t: f64) -> f64 {
    if a.is_finite() && b.is_finite() && a.is_sign_negative() == b.is_sign_negative() {
        (b - a).mul_add(t, a)
    } else {
        (1. - t) * a + t * b
    }
}

/// Missing-data operations preserve dtype except for interpolation (F64).
///
/// ```
/// use peroxide::fuga::*;
/// let s = Series::from_options(vec![Some(1.), None, Some(3.), Some(f64::NAN)]);
/// assert_eq!(s.is_null_mask(), Series::new(vec![false, true, false, false]));
/// assert_eq!(s.interpolate_nulls()?.get(1), Some(Scalar::new(2.)));
/// assert_eq!(s.fill_nan(Scalar::new(0.))?.null_count(), 1);
/// assert_eq!(s.backward_fill().get(1), Some(Scalar::new(3.)));
/// # Ok::<(), anyhow::Error>(())
/// ```
impl Series {
    fn gather_optional(&self, indices: impl ExactSizeIterator<Item = Option<usize>>) -> Self {
        fn gather<T: Clone + Default>(
            xs: &[T],
            indices: impl ExactSizeIterator<Item = Option<usize>>,
        ) -> Series
        where
            Series: TypedVector<T>,
        {
            Series::from_optional_iter(indices.map(|idx| idx.map(|i| xs[i].clone())))
        }
        dtype_match!(self.dtype, self.values.raw(), |xs| gather(xs, indices); Slice)
    }

    /// True for a present row. Like `is_null`, false outside the series.
    pub fn is_not_null(&self, i: usize) -> bool {
        i < self.len() && !self.is_null(i)
    }

    /// Dense boolean mask of null rows, excluding present NaNs.
    pub fn is_null_mask(&self) -> Self {
        Self::new((0..self.len()).map(|i| self.is_null(i)).collect())
    }

    /// Dense boolean mask of present rows, including NaNs.
    pub fn is_not_null_mask(&self) -> Self {
        Self::new((0..self.len()).map(|i| !self.is_null(i)).collect())
    }

    /// Dense numeric mask: true only for present NaNs. Nulls are false.
    pub fn is_nan(&self) -> Result<Self> {
        self.numeric_window(|get| {
            Self::new(
                (0..self.len())
                    .map(|i| get(i).is_some_and(f64::is_nan))
                    .collect(),
            )
        })
    }

    /// Dense numeric mask: true only for present finite values.
    pub fn is_finite(&self) -> Result<Self> {
        self.numeric_window(|get| {
            Self::new(
                (0..self.len())
                    .map(|i| get(i).is_some_and(f64::is_finite))
                    .collect(),
            )
        })
    }

    /// Remove null rows, retaining order and present NaNs.
    pub fn drop_nulls(&self) -> Self {
        fn compact<T: Clone>(s: &Series, xs: &[T]) -> Series
        where
            Series: TypedVector<T>,
        {
            let mut out = Vec::with_capacity(xs.len() - s.null_count());
            out.extend(
                xs.iter()
                    .enumerate()
                    .filter(|(i, _)| !s.is_null(*i))
                    .map(|(_, x)| x.clone()),
            );
            Series::new(out)
        }
        dtype_match!(self.dtype, self.values.raw(), |xs| compact(self, xs); Slice)
    }

    /// Replace nulls with an exactly typed scalar, never casting or changing NaNs.
    pub fn fill_null(&self, value: Scalar) -> Result<Self> {
        ensure!(
            value.dtype == self.dtype,
            "Expected {} replacement",
            self.dtype
        );
        macro_rules! fill {
            ($($kind:ident),+) => {
                match (&self.values, value.value) {
                    $((DTypeArray::$kind(xs), DTypeValue::$kind(v)) if self.dtype == $kind =>
                        Ok(Self::new(xs.iter().enumerate().map(|(i,x)| if self.is_null(i) { &v } else { x }).cloned().collect())),)+
                    _ => anyhow::bail!("Replacement payload does not match dtype"),
                }
            }
        }
        fill!(USIZE, U8, U16, U32, U64, ISIZE, I8, I16, I32, I64, F32, F64, Bool, Char, Str)
    }

    /// Replace present NaNs in F32 or F64 with an exactly typed scalar.
    /// Nulls and infinities are unchanged. Other dtypes are rejected.
    pub fn fill_nan(&self, value: Scalar) -> Result<Self> {
        ensure!(
            value.dtype == self.dtype,
            "Expected {} replacement",
            self.dtype
        );
        match (self.dtype, value.value) {
            (F32, DTypeValue::F32(v)) => Ok(self.map(|x: f32| if x.is_nan() { v } else { x })),
            (F64, DTypeValue::F64(v)) => Ok(self.map(|x: f64| if x.is_nan() { v } else { x })),
            _ => anyhow::bail!("Expected matching float Series and scalar"),
        }
    }

    /// Carry the last present value (including NaN) forward. Leading nulls remain.
    pub fn forward_fill(&self) -> Self {
        let mut last = None;
        self.gather_optional((0..self.len()).map(|i| {
            if !self.is_null(i) {
                last = Some(i);
            }
            last
        }))
    }

    /// Carry the next present value (including NaN) backward. Trailing nulls remain.
    pub fn backward_fill(&self) -> Self {
        let len = self.len();
        let mut next = 0;
        self.gather_optional((0..len).map(|i| {
            next = next.max(i);
            while next < len && self.is_null(next) {
                next += 1;
            }
            (next < len).then_some(next)
        }))
    }

    /// Linearly interpolate runs of present NaNs by row position between two
    /// finite neighbors. Never extrapolate or cross a null or infinity.
    pub fn interpolate(&self) -> Result<Self> {
        self.interpolate_gaps(|x| x.is_some_and(f64::is_nan))
    }

    /// Linearly interpolate runs of nulls by row position between two finite
    /// neighbors. Never extrapolate or cross a NaN or infinity.
    pub fn interpolate_nulls(&self) -> Result<Self> {
        self.interpolate_gaps(|x| x.is_none())
    }

    fn interpolate_gaps(&self, gap: impl Fn(Option<f64>) -> bool) -> Result<Self> {
        let len = self.len();
        self.numeric_window(|get| {
            let mut start = 0;
            let mut end = 0;
            let mut bounds = None;
            Self::from_optional_iter((0..len).map(|i| {
                let x = get(i);
                if !gap(x) {
                    return x;
                }
                if i >= end {
                    start = i;
                    end = i + 1;
                    while end < len && gap(get(end)) {
                        end += 1;
                    }
                    bounds = start
                        .checked_sub(1)
                        .and_then(get)
                        .zip((end < len).then(|| get(end)).flatten())
                        .filter(|(a, b)| a.is_finite() && b.is_finite());
                }
                match bounds {
                    Some((a, b)) => Some(blend(
                        a,
                        b,
                        (i - start + 1) as f64 / (end - start + 1) as f64,
                    )),
                    None => x,
                }
            }))
        })
    }
}

/// Frame operations validate the header and rectangular shape first.
///
/// ```
/// use peroxide::fuga::*;
/// let mut df = DataFrame::new(vec![]);
/// df.push("x", Series::from_options(vec![None, Some(3)]));
/// df.push("y", Series::new(vec![true, false]));
/// assert_eq!(df.null_counts()?, [1, 0]);
/// assert_eq!(df.drop_nulls(&["x"])?.nrow(), 1);
/// assert_eq!(df.fill_null("x", Scalar::new(2))?.null_counts()?, [0, 0]);
/// # Ok::<(), anyhow::Error>(())
/// ```
impl DataFrame {
    /// Null count in each column, in header order. Present NaNs do not count.
    pub fn null_counts(&self) -> Result<Vec<usize>> {
        self.validate()?;
        Ok(self.data.iter().map(Series::null_count).collect())
    }

    fn window_column(&self, name: &str) -> Result<usize> {
        self.ics
            .iter()
            .position(|s| s == name)
            .ok_or_else(|| anyhow::anyhow!("Unknown column: {}", name))
    }

    /// Drop rows with a null in any named column. Empty selection checks all
    /// columns. Unknown names are errors. All original columns are returned.
    pub fn drop_nulls(&self, columns: &[&str]) -> Result<Self> {
        self.validate()?;
        let selected = columns
            .iter()
            .map(|name| self.window_column(name).map(|i| &self.data[i]))
            .collect::<Result<Vec<_>>>()?;
        let rows: Vec<_> = (0..self.nrow())
            .filter(|&i| {
                if selected.is_empty() {
                    self.data.iter().all(|s| !s.is_null(i))
                } else {
                    selected.iter().all(|s| !s.is_null(i))
                }
            })
            .collect();
        Ok(self.select_rows(&rows))
    }

    fn fill_column(
        &self,
        name: &str,
        fill: impl FnOnce(&Series) -> Result<Series>,
    ) -> Result<Self> {
        self.validate()?;
        let i = self.window_column(name)?;
        let mut data = Vec::with_capacity(self.data.len());
        let replacement = fill(&self.data[i])?;
        data.extend_from_slice(&self.data[..i]);
        data.push(replacement);
        data.extend_from_slice(&self.data[i + 1..]);
        Ok(Self {
            data,
            ics: self.ics.clone(),
        })
    }

    /// Fill nulls in one named column with a scalar of its exact dtype.
    pub fn fill_null(&self, name: &str, value: Scalar) -> Result<Self> {
        self.fill_column(name, |s| s.fill_null(value))
    }

    /// Fill present NaNs in one named float column with a matching scalar.
    pub fn fill_nan(&self, name: &str, value: Scalar) -> Result<Self> {
        self.fill_column(name, |s| s.fill_nan(value))
    }

    fn fill_each(&self, fill: fn(&Series) -> Series) -> Result<Self> {
        self.validate()?;
        Ok(Self {
            data: self.data.iter().map(fill).collect(),
            ics: self.ics.clone(),
        })
    }

    /// Forward-fill each column independently, retaining leading nulls.
    pub fn forward_fill(&self) -> Result<Self> {
        self.fill_each(Series::forward_fill)
    }

    /// Backward-fill each column independently, retaining trailing nulls.
    pub fn backward_fill(&self) -> Result<Self> {
        self.fill_each(Series::backward_fill)
    }
}
