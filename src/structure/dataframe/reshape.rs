use super::keys::{key_columns, row_key};
use super::{DType, DType::*, DTypeArray, DataFrame, Series, TypedVector};
use anyhow::{bail, ensure, Context, Result};
use std::collections::{hash_map::Entry, HashMap, HashSet};

/// Numeric reductions for [`DataFrame::pivot_table`]. Missing observations are
/// skipped; empty and all-null cells are null. NaNs are observations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PivotAgg {
    /// Preserve the source dtype. Integer addition is checked in input order;
    /// floating-point addition uses the source precision and IEEE semantics.
    Sum,
    /// Sum in f64 and divide by the present count, with IEEE rounding and
    /// overflow. Reject integer inputs not exactly representable in f64.
    Mean,
}

// Dispatch once per output column. A missing position represents a pivot gap.
fn gather<'a>(
    dtype: DType,
    positions: impl ExactSizeIterator<Item = Option<(&'a Series, usize)>>,
) -> Series {
    fn collect<'a, T: Default>(
        _: Option<T>,
        positions: impl ExactSizeIterator<Item = Option<(&'a Series, usize)>>,
    ) -> Series
    where
        Series: TypedVector<T>,
    {
        Series::from_optional_iter::<T>(positions.map(|pos| {
            let (s, i) = pos?;
            (!s.is_null(i)).then(|| s.at_raw(i))
        }))
    }
    dtype_match!(dtype, None, |ty| collect(ty, positions); Option)
}

fn uniform(columns: &[&Series]) -> Result<DType> {
    let dtype = columns
        .first()
        .context("Need at least one value column")?
        .dtype;
    ensure!(
        columns.iter().all(|s| s.dtype == dtype),
        "Value columns must have the same dtype"
    );
    Ok(dtype)
}

// Each pair identifies the destination row and the source observation.
fn reduce(values: &Series, rows: &[(usize, usize)], len: usize, agg: PivotAgg) -> Result<Series> {
    macro_rules! numeric {
        ($v:expr, $add:expr) => {{
            match agg {
                PivotAgg::Sum => {
                    let mut sums = vec![None; len];
                    for &(dst, src) in rows {
                        if !values.is_null(src) {
                            let x = $v[src];
                            sums[dst] = Some(match sums[dst] {
                                None => x,
                                Some(y) => $add(x, y).context("Pivot sum overflow")?,
                            });
                        }
                    }
                    Series::from_options(sums)
                }
                PivotAgg::Mean => {
                    let mut totals = vec![(0.0, 0usize); len];
                    for &(dst, src) in rows {
                        if !values.is_null(src) {
                            let x = $v[src];
                            let number = x as f64;
                            ensure!(
                                !values.dtype.is_integer() || number as i128 == x as i128,
                                "Pivot mean would round an integer at row {}",
                                src
                            );
                            totals[dst].0 += number;
                            totals[dst].1 += 1;
                        }
                    }
                    Series::from_optional_iter(
                        totals
                            .into_iter()
                            .map(|(sum, n)| (n != 0).then(|| sum / n as f64)),
                    )
                }
            }
        }};
    }
    Ok(match &values.values {
        DTypeArray::USIZE(v) => numeric!(v, usize::checked_add),
        DTypeArray::ISIZE(v) => numeric!(v, isize::checked_add),
        DTypeArray::U8(v) => numeric!(v, u8::checked_add),
        DTypeArray::U16(v) => numeric!(v, u16::checked_add),
        DTypeArray::U32(v) => numeric!(v, u32::checked_add),
        DTypeArray::U64(v) => numeric!(v, u64::checked_add),
        DTypeArray::I8(v) => numeric!(v, i8::checked_add),
        DTypeArray::I16(v) => numeric!(v, i16::checked_add),
        DTypeArray::I32(v) => numeric!(v, i32::checked_add),
        DTypeArray::I64(v) => numeric!(v, i64::checked_add),
        DTypeArray::F32(v) => numeric!(v, |x, y| Some(x + y)),
        DTypeArray::F64(v) => numeric!(v, |x, y| Some(x + y)),
        _ => bail!("Pivot reduction requires numeric values"),
    })
}

impl DataFrame {
    /// Widen one value column. Index tuples (including nulls) and labels follow
    /// first appearance, with the same equality as grouping (NaNs compare equal,
    /// as do signed zeros). An empty index means one group for nonempty input.
    /// Labels become raw text headers; null labels, header collisions and repeated
    /// cells (even null values) are errors. Gaps are null. Empty input returns
    /// only the typed index columns. Output space is dense, rows times labels.
    /// ```
    /// use peroxide::fuga::*;
    /// let mut df = DataFrame::new(vec![Series::new(vec![1,1]), Series::new(vec!['x','y']), Series::new(vec![4,5])]);
    /// df.set_header(vec!["id","key","v"]);
    /// assert_eq!(df.pivot(&["id"], "key", "v")?["y"], Series::new(vec![5]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn pivot(&self, index: &[&str], names_from: &str, values_from: &str) -> Result<Self> {
        self.widen(index, names_from, values_from, None)
    }

    /// Like [`Self::pivot`], but aggregate numeric cells using [`PivotAgg`].
    /// ```
    /// use peroxide::structure::dataframe::*;
    /// let mut df = DataFrame::new(vec![Series::new(vec!['a','a']), Series::new(vec![2,3])]);
    /// df.set_header(vec!["key","v"]);
    /// assert_eq!(df.pivot_table(&[], "key", "v", PivotAgg::Mean)?["a"], Series::new(vec![2.5]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn pivot_table(
        &self,
        index: &[&str],
        names_from: &str,
        values_from: &str,
        agg: PivotAgg,
    ) -> Result<Self> {
        self.widen(index, names_from, values_from, Some(agg))
    }

    fn widen(
        &self,
        index: &[&str],
        names_from: &str,
        values_from: &str,
        agg: Option<PivotAgg>,
    ) -> Result<Self> {
        let mut names = index.to_vec();
        names.extend([names_from, values_from]);
        let columns = key_columns(self, &names)?;
        let (ids, pair) = columns.split_at(index.len());
        let (labels, values) = (pair[0], pair[1]);
        ensure!(
            agg.is_none() || values.dtype.is_integer() || matches!(values.dtype, F32 | F64),
            "Pivot reduction requires numeric values"
        );
        let mut groups = HashMap::new();
        let mut first = Vec::new();
        let mut headers: Vec<String> = index.iter().map(|s| s.to_string()).collect();
        let mut label_ids = HashMap::new();
        let mut buckets = Vec::new();
        for row in 0..values.len() {
            ensure!(!labels.is_null(row), "Null pivot label at row {}", row);
            let dst = *groups.entry(row_key(ids, row)).or_insert_with(|| {
                first.push(row);
                first.len() - 1
            });
            let col = match label_ids.entry(row_key(&[labels], row)) {
                Entry::Occupied(entry) => *entry.get(),
                Entry::Vacant(entry) => {
                    headers.push(labels.at(row).to_string());
                    buckets.push(Vec::new());
                    *entry.insert(buckets.len() - 1)
                }
            };
            buckets[col].push((dst, row));
        }
        ensure!(
            headers.iter().collect::<HashSet<_>>().len() == headers.len(),
            "Pivot header collision"
        );
        let mut data: Vec<_> = ids.iter().map(|s| s.select_indices(&first)).collect();
        for rows in buckets {
            data.push(if let Some(op) = agg {
                reduce(values, &rows, first.len(), op)?
            } else {
                let mut positions = vec![None; first.len()];
                for (dst, src) in rows {
                    ensure!(
                        positions[dst].is_none(),
                        "Duplicate pivot cell at row {}",
                        src
                    );
                    positions[dst] = Some((values, src));
                }
                gather(values.dtype, positions.into_iter())
            });
        }
        Ok(Self { data, ics: headers })
    }

    /// Emit one block per selected value column in caller order, retaining nulls.
    /// Identifiers may differ in type. Value columns must be nonempty as a list
    /// and agree in dtype, even for zero rows. Unselected columns are omitted.
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::new(vec![1]), Series::new(vec![2])]);
    /// let long = df.melt(&[], &["1","0"], "key", "v")?;
    /// assert_eq!(long["v"], Series::new(vec![2,1]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn melt(
        &self,
        index: &[&str],
        values: &[&str],
        variable: &str,
        value: &str,
    ) -> Result<Self> {
        let mut names = index.to_vec();
        names.extend_from_slice(values);
        let columns = key_columns(self, &names)?;
        let (ids, measures) = columns.split_at(index.len());
        let dtype = uniform(measures)?;
        ensure!(
            variable != value && !index.contains(&variable) && !index.contains(&value),
            "Melt header collision"
        );
        let n = measures[0].len();
        let len = n.checked_mul(values.len()).context("Melt size overflow")?;
        let mut data = Vec::with_capacity(index.len() + 2);
        for &id in ids {
            data.push(gather(id.dtype, (0..len).map(|i| Some((id, i % n)))));
        }
        data.push(Series::new(
            (0..len).map(|i| values[i / n].to_owned()).collect(),
        ));
        data.push(gather(
            dtype,
            (0..len).map(|i| Some((measures[i / n], i % n))),
        ));
        names.truncate(index.len());
        names.extend([variable, value]);
        Ok(Self {
            data,
            ics: names.into_iter().map(str::to_owned).collect(),
        })
    }

    /// Alias for [`Self::melt`], e.g. `df.unpivot(&["id"], &["x", "y"], "key", "v")?`.
    pub fn unpivot(
        &self,
        index: &[&str],
        values: &[&str],
        variable: &str,
        value: &str,
    ) -> Result<Self> {
        self.melt(index, values, variable, value)
    }

    /// Melt every non-index column in frame order. For nonempty frames with
    /// unique index tuples and leading index columns, unstack restores the frame.
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::new(vec![1,2]), Series::from_options(vec![Some(3),None])]);
    /// let long = df.stack(&["0"], "key", "v")?;
    /// assert_eq!(long.unstack(&["0"], "key", "v")?, df);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn stack(&self, index: &[&str], variable: &str, value: &str) -> Result<Self> {
        let values: Vec<_> = self
            .ics
            .iter()
            .map(String::as_str)
            .filter(|s| !index.contains(s))
            .collect();
        self.melt(index, &values, variable, value)
    }

    /// Alias for [`Self::pivot`]; see [`Self::stack`] for a round trip.
    pub fn unstack(&self, index: &[&str], variable: &str, value: &str) -> Result<Self> {
        self.pivot(index, variable, value)
    }

    /// Transpose same-dtype columns. The first output column contains original
    /// headers, followed by one column per source row named `0`, `1`, etc.
    /// Empty input retains the string label column. Name collisions are errors.
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::new(vec![1]), Series::new(vec![2])]);
    /// assert_eq!(df.transpose("field")?["0"], Series::new(vec![1,2]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn transpose(&self, label: &str) -> Result<Self> {
        self.validate()?;
        let mut ics = vec![label.to_owned()];
        let mut data = vec![Series::new(self.ics.clone())];
        if let Some(first) = self.data.first() {
            ensure!(
                self.data.iter().all(|s| s.dtype == first.dtype),
                "Transpose requires a single dtype"
            );
            for i in 0..first.len() {
                let name = i.to_string();
                ensure!(name != label, "Transpose header collision");
                ics.push(name);
                data.push(gather(first.dtype, self.data.iter().map(|s| Some((s, i)))));
            }
        }
        Ok(Self { data, ics })
    }
}
