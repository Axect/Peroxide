use super::{DTypeArray, DataFrame, Series, TypedVector};
use crate::statistics::stat::{
    cor, cov, prepared_quantiles, stable_mean, OrderedStat, QType, Statistics,
};
use crate::structure::matrix::{matrix, Matrix, Shape};
use crate::traits::matrix::MatrixTrait;
use anyhow::{ensure, Context, Result};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::convert::TryFrom;

macro_rules! move_vec {
    ($($tag:ident: $ty:ty),*) => {$(
        impl From<Vec<$ty>> for Series {
            fn from(v: Vec<$ty>) -> Self { Self::new(v) }
        }
        impl TryFrom<Series> for Vec<$ty> {
            type Error = anyhow::Error;
            fn try_from(s: Series) -> Result<Self> {
                ensure!(s.null_count() == 0, "Vec cannot represent nulls");
                match s.values {
                    DTypeArray::$tag(v) => Ok(v),
                    _ => anyhow::bail!("Expected {} Series", stringify!($tag)),
                }
            }
        }
    )*};
}
move_vec!(USIZE: usize, U8: u8, U16: u16, U32: u32, U64: u64,
    ISIZE: isize, I8: i8, I16: i16, I32: i32, I64: i64,
    F32: f32, F64: f64, Char: char, Str: String, Bool: bool);

/// Statistics for [`DataFrame::describe_with`]. SD and SEM use sample variance.
#[derive(Clone, Copy, Debug)]
pub enum DescribeStat {
    Count,
    Mean,
    Sd,
    Min,
    Max,
    Median,
    Quantile(f64),
    Sem,
    Mad,
    Skewness,
    Kurtosis,
}

fn finite(x: f64) -> Result<f64> {
    ensure!(x.is_finite(), "Nonfinite value or undefined statistic");
    Ok(x)
}

// Translate before scaling to retain small differences on a large offset.
fn center_scale(v: &mut [f64]) -> Result<()> {
    let origin = v[0];
    let mut scale = 0.0_f64;
    for x in v.iter_mut() {
        *x = finite(*x - origin)?;
        scale = scale.max(x.abs());
    }
    ensure!(scale > 0., "Constant sample");
    for x in v {
        *x /= scale;
    }
    Ok(())
}

fn mad_about(mut v: Vec<f64>, median: f64) -> Result<f64> {
    for x in &mut v {
        *x = finite((*x - median).abs())?;
    }
    finite(v.median())
}

struct CenteredSample {
    values: Vec<f64>,
    mean: f64,
    sd: f64,
}

impl CenteredSample {
    fn new(mut values: Vec<f64>) -> Result<Self> {
        center_scale(&mut values)?;
        let mean = values.mean();
        let sd = values.sd() * ((values.len() - 1) as f64 / values.len() as f64).sqrt();
        Ok(Self { values, mean, sd })
    }

    fn moment(&self, order: i32) -> Result<f64> {
        finite(stable_mean(
            self.values
                .iter()
                .map(|&x| ((x - self.mean) / self.sd).powi(order)),
        ))
    }
}

impl Series {
    /// Move the backing vector without casting or copying. Nulls and mismatched types error.
    /// ```
    /// use peroxide::fuga::*;
    /// let s = Series::from(vec![1u32, 2]);
    /// assert_eq!(s.into_vec::<u32>()?, [1, 2]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn into_vec<T>(self) -> Result<Vec<T>>
    where
        Vec<T>: TryFrom<Self, Error = anyhow::Error>,
    {
        Vec::try_from(self)
    }

    // Widen back through i128: casting to i64/u64 saturates at the endpoints.
    fn number(&self, i: usize) -> Result<f64> {
        macro_rules! exact {
            ($v:expr) => {{
                let n = $v[i] as i128;
                ensure!(n as f64 as i128 == n, "Inexact f64 conversion at row {}", i);
                n as f64
            }};
        }
        Ok(match &self.values {
            DTypeArray::USIZE(v) => exact!(v),
            DTypeArray::ISIZE(v) => exact!(v),
            DTypeArray::U64(v) => exact!(v),
            DTypeArray::I64(v) => exact!(v),
            DTypeArray::U8(v) => v[i] as f64,
            DTypeArray::U16(v) => v[i] as f64,
            DTypeArray::U32(v) => v[i] as f64,
            DTypeArray::I8(v) => v[i] as f64,
            DTypeArray::I16(v) => v[i] as f64,
            DTypeArray::I32(v) => v[i] as f64,
            DTypeArray::F32(v) => v[i] as f64,
            DTypeArray::F64(v) => v[i],
            _ => anyhow::bail!("Expected numeric Series"),
        })
    }

    fn science_numeric(&self) -> bool {
        self.dtype.is_numeric() || self.dtype.is_integer()
    }

    fn sample(&self) -> Result<Cow<'_, Vec<f64>>> {
        ensure!(self.science_numeric(), "Expected numeric Series");
        let n = self.len() - self.null_count();
        ensure!(n > 0, "No observations");
        if let DTypeArray::F64(v) = &self.values {
            if self.null_count() == 0 {
                ensure!(v.iter().all(|x| x.is_finite()), "Nonfinite observation");
                return Ok(Cow::Borrowed(v));
            }
        }
        let mut v = Vec::with_capacity(n);
        for i in 0..self.len() {
            if !self.is_null(i) {
                v.push(finite(self.number(i)?)?);
            }
        }
        Ok(Cow::Owned(v))
    }

    /// Median of present finite numbers. Like the other science statistics, skips
    /// nulls but rejects NaN, infinity, empty samples and inexact integer casts.
    pub fn median(&self) -> Result<f64> {
        self.quantile(0.5)
    }

    /// R Type 7 linear quantile, with probability in [0, 1].
    /// ```
    /// use peroxide::fuga::*;
    /// let s = Series::from_options(vec![Some(1), None, Some(3)]);
    /// assert_eq!(s.quantile(0.25)?, 1.5);
    /// assert_eq!(s.median()?, 2.);
    /// assert_eq!(s.mad()?, 1.);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn quantile(&self, q: f64) -> Result<f64> {
        ensure!((0.0..=1.0).contains(&q), "Invalid probability");
        finite(self.sample()?.quantile(q, QType::Type7))
    }

    /// Standard error of the mean: sample SD divided by sqrt(non-null count).
    pub fn sem(&self) -> Result<f64> {
        let v = self.sample()?;
        ensure!(v.len() >= 2, "SEM needs two observations");
        finite(v.sd() / (v.len() as f64).sqrt())
    }

    /// Raw median absolute deviation about the median (no normal consistency factor).
    pub fn mad(&self) -> Result<f64> {
        let v = self.sample()?.into_owned();
        let median = v.median();
        mad_about(v, median)
    }

    /// Population standardized third central moment (no bias correction).
    pub fn skewness(&self) -> Result<f64> {
        self.moment(3)
    }

    /// Population excess kurtosis (standardized fourth central moment minus three).
    pub fn kurtosis(&self) -> Result<f64> {
        Ok(self.moment(4)? - 3.)
    }

    fn moment(&self, order: i32) -> Result<f64> {
        CenteredSample::new(self.sample()?.into_owned())?.moment(order)
    }

    /// Nonnegative relative weights. Skip null pairs and zero weights; require
    /// positive total weight. Input and weights must have equal lengths.
    /// ```
    /// use peroxide::fuga::*;
    /// let x = Series::from(vec![1, 3]);
    /// let w = Series::from(vec![1, 3]);
    /// assert!((x.weighted_mean(&w)? - 2.5).abs() < 1e-14);
    /// assert!((x.weighted_var(&w)? - 0.75).abs() < 1e-14);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn weighted_mean(&self, weights: &Series) -> Result<f64> {
        self.weighted(weights, false)
    }

    /// Weighted population variance, sum(w * (x - mean)^2) / sum(w), not Bessel corrected.
    pub fn weighted_var(&self, weights: &Series) -> Result<f64> {
        self.weighted(weights, true)
    }

    fn weighted(&self, weights: &Series, variance: bool) -> Result<f64> {
        ensure!(self.len() == weights.len(), "Mismatched weights");
        let mut x = Vec::new();
        let mut w = Vec::new();
        let mut max_w = 0.0_f64;
        for i in 0..self.len() {
            if self.is_null(i) || weights.is_null(i) {
                continue;
            }
            let weight = finite(weights.number(i)?)?;
            ensure!(weight >= 0., "Negative weight");
            if weight > 0. {
                x.push(finite(self.number(i)?)?);
                w.push(weight);
                max_w = max_w.max(weight);
            }
        }
        ensure!(max_w > 0., "No positive weights");
        for weight in &mut w {
            *weight /= max_w;
            ensure!(*weight > 0., "Weight underflow");
        }
        let denominator = w.mean();
        // Only variance needs a shifted origin. For the mean a large origin
        // would lose small observations under cancellation.
        if !variance {
            for (value, weight) in x.iter_mut().zip(w) {
                *value *= weight;
            }
            return finite(x.mean() / denominator);
        }
        let origin = x[0];
        let mut terms = Vec::with_capacity(x.len());
        for (&value, &weight) in x.iter().zip(&w) {
            terms.push(finite(value - origin)? * weight);
        }
        let offset = finite(terms.mean() / denominator)?;
        for ((term, value), weight) in terms.iter_mut().zip(x).zip(w) {
            let delta = (value - origin) - offset;
            *term = weight * delta * delta;
        }
        finite(terms.mean() / denominator)
    }

    /// Counts in [left, right) bins, including the final right endpoint. Edges must
    /// increase strictly, be finite and cover every present observation.
    /// ```
    /// use peroxide::fuga::*;
    /// assert_eq!(Series::from(vec![0, 1, 2]).histogram(&[0., 1., 2.])?, [1, 2]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn histogram(&self, edges: &[f64]) -> Result<Vec<usize>> {
        ensure!(
            edges.len() >= 2
                && edges.iter().all(|x| x.is_finite())
                && edges.windows(2).all(|p| p[0] < p[1]),
            "Invalid bin edges"
        );
        let last = edges.len() - 1;
        let mut counts = vec![0; last];
        for &x in self.sample()?.iter() {
            ensure!(
                x >= edges[0] && x <= edges[last],
                "Observation outside bins"
            );
            counts[edges[1..last].partition_point(|&edge| edge <= x)] += 1;
        }
        Ok(counts)
    }

    /// Sample z-scores of present values; preserves null positions. Constants error.
    /// ```
    /// use peroxide::fuga::*;
    /// let x = Series::from(vec![1, 2, 3]);
    /// assert_eq!(x.standardize()?.into_vec::<f64>()?, [-1., 0., 1.]);
    /// assert_eq!(x.normalize()?.into_vec::<f64>()?, [0., 0.5, 1.]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn standardize(&self) -> Result<Self> {
        let mut v = self.sample()?.into_owned();
        center_scale(&mut v)?;
        let (mean, sd) = (v.mean(), v.sd());
        for x in &mut v {
            *x = finite((*x - mean) / sd)?;
        }
        Ok(self.restore_nulls(v))
    }

    /// Min-max scale to [0, 1], preserving null positions. Constants error.
    pub fn normalize(&self) -> Result<Self> {
        let mut v = self.sample()?.into_owned();
        center_scale(&mut v)?;
        let lo = v.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        for x in &mut v {
            *x = (*x - lo) / (hi - lo);
        }
        Ok(self.restore_nulls(v))
    }

    fn restore_nulls(&self, mut v: Vec<f64>) -> Self {
        if self.null_count() > 0 {
            let mut end = v.len();
            v.resize(self.len(), 0.);
            for i in (0..v.len()).rev() {
                if !self.is_null(i) {
                    end -= 1;
                    v[i] = v[end];
                }
            }
        }
        let mut out = Series::new(v);
        out.validity = self.validity.clone();
        out
    }
}

impl DataFrame {
    /// Sample covariance matrix, in numeric column order. Each pair uses its own
    /// complete rows, so the matrix need not be positive semidefinite. Errors on
    /// fewer than two paired observations, nonfinite results or no numeric columns.
    /// All present values in the numeric columns must be finite.
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::from(vec![1, 2]), Series::from(vec![4, 2])]);
    /// assert_eq!(df.cov()?[(0, 1)], -1.);
    /// assert!((df.corr()?[(0, 1)] + 1.).abs() < 1e-14);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn cov(&self) -> Result<Matrix> {
        self.pairwise(false)
    }

    /// Pairwise complete Pearson correlations. Constant paired samples error.
    /// All present values in the numeric columns must be finite.
    pub fn corr(&self) -> Result<Matrix> {
        self.pairwise(true)
    }

    fn pairwise(&self, correlation: bool) -> Result<Matrix> {
        self.validate()?;
        let cols: Vec<_> = self.data.iter().filter(|s| s.science_numeric()).collect();
        let k = cols.len();
        ensure!(k > 0, "No numeric columns");
        let samples = cols
            .iter()
            .map(|s| s.sample())
            .collect::<Result<Vec<_>>>()?;
        let size = k.checked_mul(k).context("Matrix too large")?;
        let mut result = Vec::new();
        result.try_reserve_exact(size)?;
        result.resize(size, 0.);
        let n = self.nrow();
        let (mut x, mut y) = (Vec::new(), Vec::new());
        for i in 0..k {
            for j in i..k {
                let (a, b) = if i == j || (cols[i].null_count() == 0 && cols[j].null_count() == 0) {
                    (samples[i].as_ref(), samples[j].as_ref())
                } else {
                    x.clear();
                    y.clear();
                    for row in 0..n {
                        if !cols[i].is_null(row) && !cols[j].is_null(row) {
                            x.push(cols[i].number(row)?);
                            y.push(cols[j].number(row)?);
                        }
                    }
                    (&x, &y)
                };
                ensure!(
                    a.len() >= 2,
                    "Insufficient paired rows for columns {} and {}",
                    i,
                    j
                );
                let value = finite(if correlation { cor(a, b) } else { cov(a, b) })?;
                result[i * k + j] = value;
                result[j * k + i] = value;
            }
        }
        Ok(matrix(result, k, k, Shape::Col))
    }

    /// Numeric summaries in requested order. The first column is named `stat`;
    /// a numeric input of that name or an undefined requested statistic errors.
    /// Count excludes nulls. Unlike `describe`, sample SD requires two values.
    /// ```
    /// use peroxide::fuga::*;
    /// use peroxide::structure::dataframe::DescribeStat::*;
    /// let df = DataFrame::new(vec![Series::from(vec![2, 4])]);
    /// let stats = df.describe_with(&[Median, Quantile(0.75)])?;
    /// assert_eq!(stats[1].to_f64_vec()?, [3., 3.5]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn describe_with(&self, stats: &[DescribeStat]) -> Result<Self> {
        use DescribeStat::*;
        self.validate()?;
        let mut labels = Vec::with_capacity(stats.len());
        let mut quantile_count = 0;
        let mut needs_median = false;
        for &stat in stats {
            labels.push(match stat {
                Count => "count".to_owned(),
                Mean => "mean".to_owned(),
                Sd => "sd".to_owned(),
                Min => "min".to_owned(),
                Max => "max".to_owned(),
                Median => {
                    needs_median = true;
                    "median".to_owned()
                }
                Quantile(q) => {
                    ensure!((0.0..=1.0).contains(&q), "Invalid probability");
                    quantile_count += 1;
                    format!("quantile({})", q)
                }
                Sem => "sem".to_owned(),
                Mad => {
                    needs_median = true;
                    "mad".to_owned()
                }
                Skewness => "skewness".to_owned(),
                Kurtosis => "kurtosis".to_owned(),
            });
        }
        let needs_sample = stats.iter().any(|stat| !matches!(stat, Count));
        let requests = (quantile_count + usize::from(needs_median) > 1).then(|| {
            stats
                .iter()
                .filter_map(|stat| match *stat {
                    Quantile(q) => Some((q, QType::Type7)),
                    _ => None,
                })
                // MAD and Median share the Type 2 median, not a Type 7 request.
                .chain(needs_median.then_some((0.5, QType::Type2)))
                .collect::<Vec<_>>()
        });
        let mut out = Self::new(vec![]);
        out.push("stat", Series::new(labels));
        for (name, s) in self.ics.iter().zip(&self.data) {
            if !s.science_numeric() {
                continue;
            }
            ensure!(name != "stat", "Reserved summary column: stat");
            if !needs_sample {
                let count = (s.len() - s.null_count()) as f64;
                out.push(name, Series::new(vec![count; stats.len()]));
                continue;
            }
            let v = s.sample()?;
            let mut quantiles = requests
                .as_ref()
                .map(|r| prepared_quantiles(&v, r).into_iter());
            let mut median = if needs_median {
                quantiles.as_mut().and_then(|q| q.next_back())
            } else {
                None
            };
            let (mut mean, mut sd, mut min, mut max) = (None, None, None, None);
            let (mut mad, mut centered) = (None, None);
            let mut moments = [None, None];
            let mut values = Vec::with_capacity(stats.len());
            for &stat in stats {
                let value = match stat {
                    Count => v.len() as f64,
                    Mean => *mean.get_or_insert_with(|| v.mean()),
                    Sd => {
                        ensure!(v.len() >= 2, "SD needs two observations");
                        *sd.get_or_insert_with(|| v.sd())
                    }
                    Min => {
                        *min.get_or_insert_with(|| v.iter().copied().fold(f64::INFINITY, f64::min))
                    }
                    Max => *max
                        .get_or_insert_with(|| v.iter().copied().fold(f64::NEG_INFINITY, f64::max)),
                    Median => *median.get_or_insert_with(|| v.median()),
                    Quantile(q) => match &mut quantiles {
                        Some(batch) => batch.next().unwrap(),
                        None => v.quantile(q, QType::Type7),
                    },
                    Sem => {
                        ensure!(v.len() >= 2, "SEM needs two observations");
                        *sd.get_or_insert_with(|| v.sd()) / (v.len() as f64).sqrt()
                    }
                    Mad => match mad {
                        Some(value) => value,
                        None => {
                            let center = *median.get_or_insert_with(|| v.median());
                            let value = mad_about(v.to_vec(), center)?;
                            mad = Some(value);
                            value
                        }
                    },
                    Skewness | Kurtosis => {
                        let i = usize::from(matches!(stat, Kurtosis));
                        match moments[i] {
                            Some(value) => value,
                            None => {
                                if centered.is_none() {
                                    centered = Some(CenteredSample::new(v.to_vec())?);
                                }
                                let moment = centered.as_ref().unwrap().moment(3 + i as i32)?;
                                let value = if i == 0 { moment } else { moment - 3. };
                                moments[i] = Some(value);
                                value
                            }
                        }
                    }
                };
                values.push(finite(value)?);
            }
            out.push(name, Series::new(values));
        }
        Ok(out)
    }

    /// Copy named numeric columns in order into a column-major matrix. Rejects
    /// nulls, duplicate selections and inexact integer casts; preserves NaN and infinity.
    /// ```
    /// use peroxide::fuga::*;
    /// let m = matrix(vec![1., 2., 3., 4.], 2, 2, Row);
    /// let df = DataFrame::from_matrix(&m, &["x", "y"])?;
    /// assert_eq!(df.to_matrix(&["y", "x"])?[(1, 0)], 4.);
    /// assert_eq!(df.design_matrix(&["x"], true)?[(0, 0)], 1.);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn to_matrix(&self, columns: &[&str]) -> Result<Matrix> {
        self.design_matrix(columns, false)
    }

    /// As `to_matrix`, optionally prepending a column of ones. Empty selection
    /// produces zero features (one column when the intercept is requested).
    pub fn design_matrix(&self, columns: &[&str], intercept: bool) -> Result<Matrix> {
        self.validate()?;
        let (n, k) = (self.nrow(), columns.len() + usize::from(intercept));
        ensure!(columns.len() <= self.ncol(), "Too many features");
        let mut seen = HashSet::new();
        let mut data = Vec::new();
        data.try_reserve_exact(n.checked_mul(k).context("Matrix too large")?)?;
        if intercept {
            data.resize(n, 1.);
        }
        for &name in columns {
            ensure!(seen.insert(name), "Repeated feature {}", name);
            ensure!(self.contains(name), "Unknown feature {}", name);
            let s = &self[name];
            ensure!(
                s.science_numeric() && s.null_count() == 0,
                "Expected complete numeric feature {}",
                name
            );
            if let DTypeArray::F64(v) = &s.values {
                data.extend_from_slice(v);
            } else {
                for i in 0..n {
                    data.push(s.number(i)?);
                }
            }
        }
        Ok(matrix(data, n, k, Shape::Col))
    }

    /// Copy either matrix layout to named F64 columns. Requires unique headers;
    /// a frame without columns cannot retain a nonzero row count.
    pub fn from_matrix(m: &Matrix, names: &[&str]) -> Result<Self> {
        ensure!(m.ncol() == names.len(), "Wrong header count");
        ensure!(
            m.ncol() > 0 || m.nrow() == 0,
            "Cannot retain rows without columns"
        );
        ensure!(
            names.iter().collect::<HashSet<_>>().len() == names.len(),
            "Duplicate headers"
        );
        let mut out = Self::with_column_capacity(names.len());
        for (j, name) in names.iter().enumerate() {
            out.ics.push((*name).to_owned());
            out.data.push(Series::new(m.col(j)));
        }
        Ok(out)
    }

    /// Dense U8 indicators for a string, char, boolean or integer column, in
    /// first-seen order. Null rows stay null in every indicator. No levels errors.
    /// Output storage is proportional to rows times distinct levels.
    /// ```
    /// use peroxide::fuga::*;
    /// let mut df = DataFrame::new(vec![Series::from(vec!['b', 'a', 'b'])]);
    /// df.set_header(vec!["tag"]);
    /// assert_eq!(df.one_hot("tag")?["tag=b"].to_f64_vec()?, [1., 0., 1.]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn one_hot(&self, name: &str) -> Result<Self> {
        self.validate()?;
        ensure!(self.contains(name), "Unknown category {}", name);
        let s = &self[name];
        ensure!(
            !matches!(s.values, DTypeArray::F32(_) | DTypeArray::F64(_)),
            "Floating categories unsupported"
        );
        let mut levels = HashMap::new();
        let mut columns: Vec<Vec<u8>> = Vec::new();
        let mut names = Vec::new();
        for i in 0..s.len() {
            if s.is_null(i) {
                continue;
            }
            let key = match &s.values {
                DTypeArray::Str(v) => Cow::Borrowed(v[i].as_str()),
                _ => Cow::Owned(s.at(i).to_string()),
            };
            let j = match levels.entry(key) {
                std::collections::hash_map::Entry::Occupied(e) => *e.get(),
                std::collections::hash_map::Entry::Vacant(e) => {
                    let mut indicator = Vec::new();
                    indicator.try_reserve_exact(s.len())?;
                    indicator.resize(s.len(), 0);
                    names.push(format!("{}={}", name, e.key()));
                    columns.push(indicator);
                    *e.insert(columns.len() - 1)
                }
            };
            columns[j][i] = 1;
        }
        ensure!(!columns.is_empty(), "No observed categories");
        let data = columns
            .into_iter()
            .map(|v| {
                let mut col = Series::new(v);
                col.validity = s.validity.clone();
                col
            })
            .collect();
        Ok(Self { data, ics: names })
    }

    /// Shuffled `(train, test)` without replacement. Test count is the nearest
    /// integer to `test_fraction * rows`; empty partitions error. Reproducible
    /// with the same rand version and platform, not stratified.
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::from(vec![1, 2, 3, 4])]);
    /// let (train, test) = df.train_test_split(0.25, 42)?;
    /// assert_eq!((train.nrow(), test.nrow()), (3, 1));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    #[cfg(feature = "rand")]
    pub fn train_test_split(&self, test_fraction: f64, seed: u64) -> Result<(Self, Self)> {
        use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
        self.validate()?;
        ensure!((0.0..1.0).contains(&test_fraction), "Invalid test fraction");
        let n = self.nrow();
        let test = (test_fraction * n as f64).round() as usize;
        ensure!(test > 0 && test < n, "Empty split");
        let mut rows: Vec<_> = (0..n).collect();
        rows.shuffle(&mut StdRng::seed_from_u64(seed));
        let (train, test) = rows.split_at(n - test);
        Ok((self.select_rows(train), self.select_rows(test)))
    }
}
