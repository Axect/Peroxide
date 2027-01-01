use super::keys::{key_columns, row_key, RowKey};
use super::{DType::*, DTypeArray, DataFrame, Raw, Series, Slice, TypedVector, Validity};
use anyhow::{ensure, Context, Result};
use std::collections::{HashMap, HashSet};

impl DataFrame {
    /// Append rows with identical ordered names and types. See [`Self::concat`].
    pub fn vstack(&self, other: &Self) -> Result<Self> {
        Self::concat(&[self, other])
    }

    /// Stack rows in input order without coercion. Each frame must be rectangular
    /// with the same ordered names and dtypes. An empty slice gives a 0 by 0 frame.
    /// ```
    /// use peroxide::fuga::*;
    /// let a = DataFrame::new(vec![Series::new(vec![1])]);
    /// let b = DataFrame::new(vec![Series::from_options(vec![None, Some(2)])]);
    /// assert_eq!(a.vstack(&b)?, DataFrame::concat(&[&a, &b])?);
    /// assert_eq!(a.vstack(&b)?[0].to_options::<i32>(), [Some(1), None, Some(2)]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn concat(frames: &[&Self]) -> Result<Self> {
        let Some(first) = frames.first() else {
            return Ok(Self::new(vec![]));
        };
        let mut rows = 0usize;
        for frame in frames {
            frame.validate()?;
            ensure!(
                frame.ics == first.ics
                    && frame
                        .data
                        .iter()
                        .zip(&first.data)
                        .all(|(a, b)| a.dtype == b.dtype),
                "Incompatible vertical schemas"
            );
            rows = rows.checked_add(frame.nrow()).context("Too many rows")?;
        }
        let mut data = Vec::with_capacity(first.ncol());
        for (i, col) in first.data.iter().enumerate() {
            data.push(dtype_match!(col.dtype, col.values.raw(), |v| stack_column(v, frames, i, rows); Slice)?);
        }
        Ok(Self {
            data,
            ics: first.ics.clone(),
        })
    }

    /// Append columns by position. Row counts must agree and names must be disjoint.
    /// ```
    /// use peroxide::fuga::*;
    /// let a = DataFrame::new(vec![Series::new(vec![1])]);
    /// let b = DataFrame::new(vec![]).with_column("b", Series::new(vec![true]))?;
    /// assert_eq!(a.hstack(&b)?.column_names(), ["0", "b"]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn hstack(&self, other: &Self) -> Result<Self> {
        self.validate()?;
        other.validate()?;
        ensure!(self.nrow() == other.nrow(), "Unequal row counts");
        let names: HashSet<_> = self.ics.iter().collect();
        ensure!(
            other.ics.iter().all(|n| !names.contains(n)),
            "Overlapping column names"
        );
        Ok(Self {
            data: self.data.iter().chain(&other.data).cloned().collect(),
            ics: self.ics.iter().chain(&other.ics).cloned().collect(),
        })
    }

    /// All matching pairs in left order, then right order within each left row.
    /// Keys must be nonempty, distinct same-name columns with identical dtypes.
    /// Any null component prevents matching. NaNs match NaNs and signed zeros match.
    /// All joins keep left columns first. Right keys are omitted; other overlapping
    /// names gain `_right`. A remaining collision is an error (rename first).
    /// ```
    /// use peroxide::fuga::*;
    /// let a = DataFrame::new(vec![Series::new(vec![1, 2])]);
    /// let b = DataFrame::new(vec![Series::new(vec![2, 2, 3])]);
    /// assert_eq!(a.inner_join(&b, &["0"])?[0], Series::new(vec![2, 2]));
    /// assert_eq!(a.left_join(&b, &["0"] )?.nrow(), 3);
    /// assert_eq!(a.full_join(&b, &["0"] )?[0], Series::new(vec![1, 2, 2, 3]));
    /// assert_eq!(a.semi_join(&b, &["0"] )?[0], Series::new(vec![2]));
    /// assert_eq!(a.anti_join(&b, &["0"] )?[0], Series::new(vec![1]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn inner_join(&self, right: &Self, on: &[&str]) -> Result<Self> {
        self.hash_join(right, on, Join::Inner)
    }

    /// Like [`Self::inner_join`], retaining unmatched left rows with typed nulls.
    pub fn left_join(&self, right: &Self, on: &[&str]) -> Result<Self> {
        self.hash_join(right, on, Join::Left)
    }

    /// Like [`Self::left_join`], appending unmatched right rows in input order.
    /// Right-only rows contribute their keys and nulls for other left columns.
    pub fn full_join(&self, right: &Self, on: &[&str]) -> Result<Self> {
        self.hash_join(right, on, Join::Full)
    }

    /// Keep each left row once if it matches under [`Self::inner_join`] key rules.
    pub fn semi_join(&self, right: &Self, on: &[&str]) -> Result<Self> {
        self.filter_join(right, on, true)
    }

    /// Keep left rows without matches, including null keys. See [`Self::semi_join`].
    pub fn anti_join(&self, right: &Self, on: &[&str]) -> Result<Self> {
        self.filter_join(right, on, false)
    }

    fn filter_join(&self, right: &Self, on: &[&str], semi: bool) -> Result<Self> {
        let (a, b) = join_keys(self, right, on)?;
        let keys: HashSet<_> = (0..right.nrow())
            .filter_map(|i| present_key(&b, i))
            .collect();
        let rows: Vec<_> = (0..self.nrow())
            .filter(|&i| present_key(&a, i).is_some_and(|k| keys.contains(&k)) == semi)
            .collect();
        Ok(self.select_rows(&rows))
    }

    fn hash_join(&self, right: &Self, on: &[&str], how: Join) -> Result<Self> {
        let (a, b) = join_keys(self, right, on)?;
        let mut index: HashMap<_, Vec<usize>> = HashMap::new();
        let n = right.nrow();
        for j in 0..n {
            if let Some(key) = present_key(&b, j) {
                index.entry(key).or_default().push(j);
            }
        }
        let mut seen = matches!(how, Join::Full).then(|| vec![false; n]);
        let mut pairs = Vec::new();
        for i in 0..self.nrow() {
            if let Some(matches) = present_key(&a, i).and_then(|k| index.get(&k)) {
                pairs.try_reserve(matches.len())?;
                for &j in matches {
                    if let Some(flags) = &mut seen {
                        flags[j] = true;
                    }
                    pairs.push((Some(i), Some(j)));
                }
            } else if !matches!(how, Join::Inner) {
                pairs.try_reserve(1)?;
                pairs.push((Some(i), None));
            }
        }
        if let Some(flags) = seen {
            for (j, matched) in flags.into_iter().enumerate() {
                if !matched {
                    pairs.try_reserve(1)?;
                    pairs.push((None, Some(j)));
                }
            }
        }
        self.join_columns(right, on, pairs.iter().copied())
    }

    /// Cartesian product, right rows varying fastest. Uses [`Self::inner_join`]
    /// suffix rules. The result must fit in memory.
    /// ```
    /// use peroxide::fuga::*;
    /// let a = DataFrame::new(vec![Series::new(vec![1, 2])]);
    /// assert_eq!(a.cross_join(&a)?["0_right"], Series::new(vec![1, 2, 1, 2]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn cross_join(&self, right: &Self) -> Result<Self> {
        self.validate()?;
        right.validate()?;
        let n = right.nrow();
        let len = self
            .nrow()
            .checked_mul(n)
            .context("Cartesian product overflow")?;
        self.join_columns(right, &[], (0..len).map(|p| (Some(p / n), Some(p % n))))
    }

    fn join_columns(
        &self,
        right: &Self,
        on: &[&str],
        pairs: impl ExactSizeIterator<Item = (Option<usize>, Option<usize>)> + Clone,
    ) -> Result<Self> {
        let keys: HashSet<_> = on.iter().copied().collect();
        let left: HashSet<_> = self.ics.iter().collect();
        let mut ics = self.ics.clone();
        let mut columns = Vec::new();
        for (name, col) in right.ics.iter().zip(&right.data) {
            if keys.contains(name.as_str()) {
                continue;
            }
            ics.push(if left.contains(name) {
                format!("{}_right", name)
            } else {
                name.clone()
            });
            columns.push(col);
        }
        ensure!(
            ics.iter().collect::<HashSet<_>>().len() == ics.len(),
            "Ambiguous column name after adding _right"
        );
        let mut data = Vec::with_capacity(ics.len());
        for (name, col) in self.ics.iter().zip(&self.data) {
            let fallback = keys.contains(name.as_str()).then(|| &right[name.as_str()]);
            data.push(gather(
                col,
                pairs
                    .clone()
                    .map(|(i, j)| i.map(|i| (col, i)).or_else(|| fallback.zip(j))),
            )?);
        }
        for col in columns {
            data.push(gather(
                col,
                pairs.clone().map(|(_, j)| j.map(|j| (col, j))),
            )?);
        }
        Ok(Self { data, ics })
    }
}

fn stack_column<T: Clone>(_: &[T], frames: &[&DataFrame], i: usize, rows: usize) -> Result<Series>
where
    Series: TypedVector<T>,
    DTypeArray: Raw<T>,
{
    let mut values = Vec::new();
    values.try_reserve_exact(rows)?;
    let mut validity = None;
    for frame in frames {
        let col = &frame.data[i];
        if let Some(bits) = &col.validity {
            for j in 0..col.len() {
                if bits.contains(j) {
                    Validity::mark(&mut validity, rows, values.len() + j);
                }
            }
        }
        values.extend_from_slice(col.values.raw());
    }
    let mut out = Series::new(values);
    out.validity = validity;
    Ok(out)
}

fn gather<'a>(
    col: &Series,
    rows: impl ExactSizeIterator<Item = Option<(&'a Series, usize)>>,
) -> Result<Series> {
    fn typed<'a, T: Default>(
        _: &[T],
        rows: impl ExactSizeIterator<Item = Option<(&'a Series, usize)>>,
    ) -> Result<Series>
    where
        Series: TypedVector<T>,
    {
        std::alloc::Layout::array::<T>(rows.len())?;
        Ok(Series::from_optional_iter(rows.map(|r| {
            r.and_then(|(s, i)| (!s.is_null(i)).then(|| <Series as TypedVector<T>>::at_raw(s, i)))
        })))
    }
    dtype_match!(col.dtype, col.values.raw(), |v| typed(v, rows); Slice)
}

enum Join {
    Inner,
    Left,
    Full,
}

fn join_keys<'a>(
    a: &'a DataFrame,
    b: &'a DataFrame,
    on: &[&str],
) -> Result<(Vec<&'a Series>, Vec<&'a Series>)> {
    ensure!(!on.is_empty(), "Expected at least one key");
    let a = key_columns(a, on)?;
    let b = key_columns(b, on)?;
    for ((x, y), name) in a.iter().zip(&b).zip(on) {
        ensure!(x.dtype == y.dtype, "Mismatched key types for {:?}", name);
    }
    Ok((a, b))
}

fn present_key(cols: &[&Series], i: usize) -> Option<RowKey> {
    (!cols.iter().any(|s| s.is_null(i))).then(|| row_key(cols, i))
}

/// Selection policy for [`DataFrame::asof_join`].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AsofDirection {
    /// Last right key less than or equal to the left key.
    Backward,
    /// First right key greater than or equal to the left key.
    Forward,
    /// Closest right key. Prefer backward on ties, including exact duplicates.
    Nearest,
}

/// Inclusive maximum distance, in key units, for [`DataFrame::asof_join`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AsofTolerance {
    /// Exact distance for integer columns, including signed columns.
    Integer(u64),
    /// Finite, nonnegative distance for floating-point columns.
    Float(f64),
}

impl DataFrame {
    /// Left join on one ascending numeric key of identical type on both sides.
    /// Nulls do not participate in ordering or matching. Both columns must be
    /// nondecreasing after skipping nulls; infinite and NaN keys are errors.
    /// Distances use exact integer arithmetic or f64 subtraction for float keys.
    /// `None` imposes no distance limit. Only the left key is retained; see
    /// [`Self::inner_join`] for suffixes. The scan is linear in input rows.
    /// ```
    /// use peroxide::fuga::*;
    /// let a = DataFrame::new(vec![Series::new(vec![2, 5])]);
    /// let b = DataFrame::new(vec![Series::new(vec![1, 3]), Series::new(vec!['a', 'b'])]);
    /// let out = a.asof_join(&b, "0", AsofDirection::Nearest, Some(AsofTolerance::Integer(1)))?;
    /// assert_eq!(out["1"].to_options::<char>(), [Some('a'), None]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn asof_join(
        &self,
        right: &Self,
        on: &str,
        direction: AsofDirection,
        tolerance: Option<AsofTolerance>,
    ) -> Result<Self> {
        let (a, b) = join_keys(self, right, &[on])?;
        let (a, b) = (a[0], b[0]);
        macro_rules! scan {
            ($($int:ident),+) => {
                match (&a.values, &b.values) {
                    $((DTypeArray::$int(x), DTypeArray::$int(y)) => {
                        let limit = match tolerance {
                            None => None,
                            Some(AsofTolerance::Integer(n)) => Some(n as i128),
                            _ => anyhow::bail!("Expected integer tolerance"),
                        };
                        asof_rows(x.iter().map(|&v| v as i128), y.iter().map(|&v| v as i128), a, b, direction, limit, |_| true)
                    },)+
                    (DTypeArray::F32(_), _) | (DTypeArray::F64(_), _) => {
                        let limit = match tolerance {
                            None => None,
                            Some(AsofTolerance::Float(n)) if n.is_finite() && n >= 0. => Some(n),
                            _ => anyhow::bail!("Expected finite nonnegative float tolerance"),
                        };
                        let float = |s: &Series, i: usize| match &s.values {
                            DTypeArray::F32(v) => v[i] as f64,
                            DTypeArray::F64(v) => v[i],
                            _ => unreachable!(),
                        };
                        asof_rows((0..a.len()).map(|i| float(a,i)), (0..b.len()).map(|i| float(b,i)), a,b,direction,limit,f64::is_finite)
                    }
                    _ => anyhow::bail!("Expected numeric asof keys"),
                }
            }
        }
        let indices = scan!(USIZE, U8, U16, U32, U64, ISIZE, I8, I16, I32, I64)?;
        self.join_columns(
            right,
            &[on],
            indices.iter().enumerate().map(|(i, &j)| (Some(i), j)),
        )
    }
}

fn asof_rows<T: Copy + PartialOrd + std::ops::Sub<Output = T>>(
    x: impl Iterator<Item = T> + Clone,
    y: impl Iterator<Item = T> + Clone,
    a: &Series,
    b: &Series,
    direction: AsofDirection,
    limit: Option<T>,
    finite: impl Fn(T) -> bool,
) -> Result<Vec<Option<usize>>> {
    // Validate even an unused right tail, including when the left frame is empty.
    let check = |values: &mut dyn Iterator<Item = T>, column: &Series| -> Result<()> {
        let mut last = None;
        for (i, v) in values.enumerate() {
            if column.is_null(i) {
                continue;
            }
            ensure!(
                finite(v) && last.is_none_or(|p| p <= v),
                "Expected finite sorted keys at row {}",
                i
            );
            last = Some(v);
        }
        Ok(())
    };
    check(&mut x.clone(), a)?;
    check(&mut y.clone(), b)?;
    let mut right = y.enumerate().filter(|(i, _)| !b.is_null(*i)).peekable();
    let mut prev = None;
    let mut out = Vec::with_capacity(a.len());
    for (i, v) in x.enumerate() {
        if a.is_null(i) {
            out.push(None);
            continue;
        }
        while right
            .peek()
            .is_some_and(|&(_, w)| w < v || (w == v && direction != AsofDirection::Forward))
        {
            prev = right.next();
        }
        let before = prev.map(|(j, w)| (j, v - w));
        let after = right.peek().map(|&(j, w)| (j, w - v));
        let chosen = match direction {
            AsofDirection::Backward => before,
            AsofDirection::Forward => after,
            AsofDirection::Nearest => match (before, after) {
                (Some((_, d)), Some((_, e))) if e < d => after,
                _ => before.or(after),
            },
        };
        out.push(
            chosen
                .filter(|&(_, d)| limit.is_none_or(|max| d <= max))
                .map(|(j, _)| j),
        );
    }
    Ok(out)
}
