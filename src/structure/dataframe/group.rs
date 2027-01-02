use super::keys::{cell, key_columns, row_key};
use super::{DTypeArray, DataFrame, Series, TypedVector};
use crate::statistics::stat::{OrderedStat, QType, Statistics};
use anyhow::{bail, ensure, Context, Result};
use std::collections::{HashMap, HashSet};

/// One column reduction for [`GroupBy::agg`]. Names are `column_operation`,
/// e.g. `x_mean`, `x_nunique` or `x_quantile_0.25`.
#[derive(Clone, Copy, Debug)]
pub enum Agg<'a> {
    /// Number of non-null observations, including NaNs.
    Count(&'a str),
    /// Compensated floating-point sum.
    Sum(&'a str),
    /// Arithmetic mean.
    Mean(&'a str),
    /// Sample variance (ddof = 1).
    Var(&'a str),
    /// Sample standard deviation (ddof = 1).
    Std(&'a str),
    /// Sample standard deviation divided by the square root of the non-null count.
    Sem(&'a str),
    /// Smallest non-null value, preserving the input type.
    Min(&'a str),
    /// Largest non-null value, preserving the input type.
    Max(&'a str),
    /// Median, averaging the middle pair for even counts.
    Median(&'a str),
    /// Linearly interpolated type-7 quantile at a probability in [0, 1].
    Quantile(&'a str, f64),
    /// First row, even if null.
    First(&'a str),
    /// Last row, even if null.
    Last(&'a str),
    /// Distinct count including null, as in [`Series::nunique`].
    NUnique(&'a str),
}

/// Reusable grouping that borrows its frame and stores row indices, not subframes.
/// Construct with [`DataFrame::group_by`].
pub struct GroupBy<'a> {
    frame: &'a DataFrame,
    keys: Vec<&'a Series>,
    names: Vec<String>,
    groups: Vec<Vec<usize>>,
}

impl DataFrame {
    /// Group by one or more distinct columns. Groups appear in first-seen order;
    /// input order is preserved within each group. Nulls match nulls, all NaNs
    /// match one another, and signed zeros match. The first key represents each group.
    /// Invalid frames, empty key lists and unknown or repeated keys are errors.
    ///
    /// ```
    /// use peroxide::fuga::*;
    /// let mut df = DataFrame::new(vec![]);
    /// df.push("id", Series::new(vec![2, 1, 2]));
    /// df.push("x", Series::from_options(vec![Some(3), None, Some(5)]));
    /// let result = df.group_by(&["id"])?.agg(&[Agg::Mean("x"), Agg::Count("x")])?;
    /// assert_eq!(result["x_mean"].to_options::<f64>(), [Some(4.), None]);
    /// assert_eq!(result["x_count"], Series::new(vec![2usize, 0]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn group_by(&self, names: &[&str]) -> Result<GroupBy<'_>> {
        ensure!(!names.is_empty(), "group_by requires at least one key");
        let keys = key_columns(self, names)?;
        let mut indices = HashMap::new();
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for row in 0..keys[0].len() {
            let index = indices.entry(row_key(&keys, row)).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[*index].push(row);
        }
        drop(indices);
        Ok(GroupBy {
            frame: self,
            keys,
            names: names.iter().map(|&name| name.to_owned()).collect(),
            groups,
        })
    }
}

impl GroupBy<'_> {
    /// Return keys followed by reductions in request order. An empty request
    /// returns just the keys; an empty input retains the output schema. Duplicate
    /// output names (including key collisions) are errors, as are unknown columns,
    /// invalid probabilities and non-numeric inputs for arithmetic statistics.
    ///
    /// Counts are `usize`. First and last preserve nulls; distinct counts include
    /// null. Other reductions skip nulls and return null without observations
    /// (also with just one for Var, Std and Sem). NaNs propagate through arithmetic
    /// and extrema. First, last and extrema preserve type, including strings.
    /// Arithmetic results use `f64`, so large integers may round before reduction.
    pub fn agg(&self, requests: &[Agg<'_>]) -> Result<DataFrame> {
        let mut ics = self.names.clone();
        let mut columns = Vec::with_capacity(requests.len());
        for &request in requests {
            let (name, suffix) = match request {
                Agg::Count(s) => (s, "count"),
                Agg::Sum(s) => (s, "sum"),
                Agg::Mean(s) => (s, "mean"),
                Agg::Var(s) => (s, "var"),
                Agg::Std(s) => (s, "std"),
                Agg::Sem(s) => (s, "sem"),
                Agg::Min(s) => (s, "min"),
                Agg::Max(s) => (s, "max"),
                Agg::Median(s) => (s, "median"),
                Agg::Quantile(s, q) => {
                    ensure!((0.0..=1.0).contains(&q), "Invalid quantile: {}", q);
                    (s, "quantile")
                }
                Agg::First(s) => (s, "first"),
                Agg::Last(s) => (s, "last"),
                Agg::NUnique(s) => (s, "nunique"),
            };
            let output = match request {
                Agg::Quantile(_, q) => format!("{}_{}_{}", name, suffix, q.abs()),
                _ => format!("{}_{}", name, suffix),
            };
            ensure!(
                !ics.contains(&output),
                "Duplicate output column {:?}",
                output
            );
            let i = self
                .frame
                .ics
                .iter()
                .position(|s| s == name)
                .with_context(|| format!("Unknown column {:?}", name))?;
            columns.push(&self.frame.data[i]);
            ics.push(output);
        }
        let first: Vec<_> = self.groups.iter().map(|rows| rows[0]).collect();
        let mut data = Vec::with_capacity(ics.len());
        data.extend(self.keys.iter().map(|key| key.select_indices(&first)));
        for (&request, column) in requests.iter().zip(columns) {
            data.push(self.reduce(column, request, &first)?);
        }
        Ok(DataFrame { data, ics })
    }

    fn reduce(&self, column: &Series, request: Agg<'_>, first: &[usize]) -> Result<Series> {
        let groups = self.groups.iter();
        match request {
            Agg::First(_) => return Ok(column.select_indices(first)),
            Agg::Last(_) => {
                let last: Vec<_> = groups.map(|rows| rows[rows.len() - 1]).collect();
                return Ok(column.select_indices(&last));
            }
            Agg::Count(_) => {
                return Ok(Series::new(
                    groups
                        .map(|rows| {
                            if column.null_count() == 0 {
                                rows.len()
                            } else {
                                rows.iter().filter(|&&i| !column.is_null(i)).count()
                            }
                        })
                        .collect(),
                ))
            }
            Agg::NUnique(_) => {
                let mut seen = HashSet::new();
                return Ok(Series::new(
                    groups
                        .map(|rows| {
                            seen.clear();
                            seen.extend(rows.iter().map(|&i| cell(column, i)));
                            seen.len()
                        })
                        .collect(),
                ));
            }
            _ => {}
        }
        // Dispatch once per column. Borrow the original storage for comparisons
        // and reuse one numeric buffer across groups, including nullable columns.
        macro_rules! reduce_typed {
            ($v:expr) => {{
                if matches!(request, Agg::Min(_) | Agg::Max(_)) {
                    return Ok(Series::from_optional_iter(groups.map(|rows| {
                        rows.iter()
                            .filter(|&&i| !column.is_null(i))
                            .map(|&i| &$v[i])
                            .reduce(|a, b| match a.partial_cmp(b) {
                                None if b.partial_cmp(b).is_none() => b,
                                Some(ord)
                                    if (matches!(request, Agg::Min(_)) && ord.is_gt())
                                        || (matches!(request, Agg::Max(_)) && ord.is_lt()) =>
                                {
                                    b
                                }
                                _ => a,
                            })
                            .cloned()
                    })));
                }
            }};
        }
        macro_rules! numeric {
            ($v:expr) => {{
                reduce_typed!($v);
                let mut xs = Vec::new();
                return Ok(Series::from_optional_iter(groups.map(|rows| {
                    xs.clear();
                    xs.extend(
                        rows.iter()
                            .filter(|&&i| !column.is_null(i))
                            .map(|&i| $v[i] as f64),
                    );
                    statistic(request, &xs)
                })));
            }};
        }
        match &column.values {
            DTypeArray::USIZE(v) => numeric!(v),
            DTypeArray::U8(v) => numeric!(v),
            DTypeArray::U16(v) => numeric!(v),
            DTypeArray::U32(v) => numeric!(v),
            DTypeArray::U64(v) => numeric!(v),
            DTypeArray::ISIZE(v) => numeric!(v),
            DTypeArray::I8(v) => numeric!(v),
            DTypeArray::I16(v) => numeric!(v),
            DTypeArray::I32(v) => numeric!(v),
            DTypeArray::I64(v) => numeric!(v),
            DTypeArray::F32(v) => numeric!(v),
            DTypeArray::F64(v) => numeric!(v),
            DTypeArray::Bool(v) => reduce_typed!(v),
            DTypeArray::Char(v) => reduce_typed!(v),
            DTypeArray::Str(v) => reduce_typed!(v),
        };
        bail!("{:?} requires a numeric column", request)
    }
}

fn statistic(request: Agg<'_>, xs: &Vec<f64>) -> Option<f64> {
    if xs.is_empty() {
        return None;
    }
    Some(match request {
        Agg::Sum(_) => compensated_sum(xs),
        Agg::Mean(_) => xs.mean(),
        Agg::Var(_) | Agg::Std(_) | Agg::Sem(_) if xs.len() < 2 => return None,
        Agg::Var(_) => xs.var(),
        Agg::Std(_) => xs.sd(),
        Agg::Sem(_) => xs.sd() / (xs.len() as f64).sqrt(),
        Agg::Median(_) => xs.median(),
        Agg::Quantile(_, q) => xs.quantile(q, QType::Type7),
        _ => unreachable!("non-arithmetic request"),
    })
}

fn compensated_sum(xs: &[f64]) -> f64 {
    let (mut sum, mut correction) = (0.0_f64, 0.0);
    for &x in xs {
        let next = sum + x;
        if !next.is_finite() {
            return xs.iter().sum();
        }
        correction += if sum.abs() >= x.abs() {
            (sum - next) + x
        } else {
            (x - next) + sum
        };
        sum = next;
    }
    sum + correction
}
