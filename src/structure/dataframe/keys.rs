use super::{DTypeArray, DTypeValue, DataFrame, Scalar, Series, TypedVector};
use anyhow::{ensure, Context, Result};
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};

// Borrow strings in comparisons and single-column hash tables. Dtype is part
// of the key: in particular, never route large integer keys through f64.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Key<'a> {
    Usize(usize),
    U8(u8),
    U16(u16),
    U32(u32),
    U64(u64),
    Isize(isize),
    I8(i8),
    I16(i16),
    I32(i32),
    I64(i64),
    F32(u64),
    F64(u64),
    Bool(bool),
    Str(&'a str),
    Char(char),
    Null,
}

// Encode IEEE sign/magnitude in unsigned ascending order, collapsing the
// two zeros and placing every NaN (even negative ones) above +infinity.
fn float_key(x: f64) -> u64 {
    const SIGN: u64 = 1 << 63;
    if x.is_nan() {
        u64::MAX
    } else if x == 0.0 {
        SIGN
    } else if x < 0.0 {
        !x.to_bits()
    } else {
        x.to_bits() ^ SIGN
    }
}

macro_rules! key_impl {
    ($($tag:ident => $variant:ident),*) => {
        fn cell(s: &Series, i: usize) -> Key<'_> {
            if s.is_null(i) { return Key::Null; }
            match &s.values {
                $(DTypeArray::$tag(v) => Key::$variant(v[i]),)*
                DTypeArray::F32(v) => Key::F32(float_key(v[i] as f64)),
                DTypeArray::F64(v) => Key::F64(float_key(v[i])),
                DTypeArray::Str(v) => Key::Str(&v[i]),
            }
        }
        fn scalar_key(s: &Scalar) -> Key<'_> {
            match &s.value {
                $(DTypeValue::$tag(v) => Key::$variant(*v),)*
                DTypeValue::F32(v) => Key::F32(float_key(*v as f64)),
                DTypeValue::F64(v) => Key::F64(float_key(*v)),
                DTypeValue::Str(v) => Key::Str(v),
            }
        }
    };
}
key_impl!(USIZE => Usize, U8 => U8, U16 => U16, U32 => U32, U64 => U64,
    ISIZE => Isize, I8 => I8, I16 => I16, I32 => I32, I64 => I64, Bool => Bool, Char => Char);

pub(super) fn compare(a: &Scalar, b: &Scalar) -> Ordering {
    scalar_key(a).cmp(&scalar_key(b))
}

/// Owned for use by groups or joins after the source frame is released.
#[derive(Clone, Debug)]
pub(super) struct RowKey(Vec<Option<Scalar>>);

impl PartialEq for RowKey {
    fn eq(&self, other: &Self) -> bool {
        self.0.len() == other.0.len()
            && self.0.iter().zip(&other.0).all(|(a, b)| match (a, b) {
                (Some(a), Some(b)) => compare(a, b).is_eq(),
                (None, None) => true,
                _ => false,
            })
    }
}
impl Eq for RowKey {}
impl Hash for RowKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.len().hash(state);
        for value in &self.0 {
            value.as_ref().map_or(Key::Null, scalar_key).hash(state);
        }
    }
}

pub(super) fn row_key(columns: &[&Series], row: usize) -> RowKey {
    RowKey(
        columns
            .iter()
            .map(|s| {
                assert!(row < s.len(), "Row index out of bounds");
                s.get(row)
            })
            .collect(),
    )
}

fn index(df: &DataFrame, name: &str) -> Result<usize> {
    df.ics
        .iter()
        .position(|s| s == name)
        .with_context(|| format!("Unknown column {:?}", name))
}

pub(super) fn key_columns<'a>(df: &'a DataFrame, names: &[&str]) -> Result<Vec<&'a Series>> {
    df.validate()?;
    let mut seen = HashSet::with_capacity(names.len());
    names
        .iter()
        .map(|&name| {
            ensure!(seen.insert(name), "Repeated column {:?}", name);
            Ok(&df.data[index(df, name)?])
        })
        .collect()
}

fn check_column(df: &DataFrame, column: &Series) -> Result<()> {
    df.validate()?;
    let (dtype, len) = column.values.metadata();
    ensure!(dtype == column.dtype, "Invalid column dtype");
    ensure!(
        column.validity.as_ref().is_none_or(|bits| bits.len == len),
        "Invalid bitmap length"
    );
    ensure!(
        df.data.is_empty() || df.data[0].len() == len,
        "Unequal column lengths"
    );
    Ok(())
}

impl DataFrame {
    /// Append a new column, consuming the frame for chaining without copying.
    /// Rejects existing names; use `replace` for explicit replacement.
    /// ```
    /// use peroxide::fuga::*;
    /// let mut df = DataFrame::new(vec![]).with_column("a", Series::new(vec![2,1]))?;
    /// df.insert(0, "b", Series::new(vec![true,false]))?;
    /// df.rename_many(&[("a","b"), ("b","a")])?;
    /// assert_eq!(df.pop("b")?, Series::new(vec![2,1]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn with_column(mut self, name: &str, column: Series) -> Result<Self> {
        self.insert(self.ncol(), name, column)?;
        Ok(self)
    }

    /// Insert before `at` (or append at `ncol`), checking name, metadata and row count first.
    pub fn insert(&mut self, at: usize, name: &str, column: Series) -> Result<()> {
        check_column(self, &column)?;
        ensure!(at <= self.ncol(), "Column index out of bounds: {}", at);
        ensure!(!self.contains(name), "Duplicate column {:?}", name);
        self.ics.insert(at, name.to_owned());
        self.data.insert(at, column);
        Ok(())
    }

    /// Replace an existing column of the same length and return the previous column.
    pub fn replace(&mut self, name: &str, column: Series) -> Result<Series> {
        check_column(self, &column)?;
        let i = index(self, name)?;
        Ok(std::mem::replace(&mut self.data[i], column))
    }

    /// Remove and return a named column. Removing the last leaves a 0 by 0 frame.
    pub fn pop(&mut self, name: &str) -> Result<Series> {
        self.validate()?;
        let i = index(self, name)?;
        self.ics.remove(i);
        Ok(self.data.remove(i))
    }

    /// Atomically rename original headers. Swaps are allowed; repeated sources,
    /// missing names and collisions in the final header are errors.
    pub fn rename_many(&mut self, changes: &[(&str, &str)]) -> Result<()> {
        self.validate()?;
        let mut updates = HashMap::with_capacity(changes.len());
        for &(old, new) in changes {
            ensure!(
                updates.insert(index(self, old)?, new).is_none(),
                "Repeated source {:?}",
                old
            );
        }
        let mut seen = HashSet::with_capacity(self.ncol());
        for (i, old) in self.ics.iter().enumerate() {
            let new = updates.get(&i).copied().unwrap_or(old);
            ensure!(seen.insert(new), "Duplicate target {:?}", new);
        }
        for (i, new) in updates {
            self.ics[i] = new.to_owned();
        }
        Ok(())
    }

    /// Return a copy with columns in exactly the supplied order (a full permutation).
    pub fn reorder(&self, names: &[&str]) -> Result<Self> {
        ensure!(names.len() == self.ncol(), "Expected all columns");
        let columns = key_columns(self, names)?;
        Ok(Self {
            data: columns.into_iter().cloned().collect(),
            ics: names.iter().map(|&n| n.to_owned()).collect(),
        })
    }

    /// Copy all columns except the named ones, preserving order. Excluding all
    /// columns produces a 0 by 0 frame. Unknown or repeated names are errors.
    pub fn select_except(&self, names: &[&str]) -> Result<Self> {
        self.validate()?;
        let mut skip = HashSet::with_capacity(names.len());
        for &name in names {
            ensure!(
                skip.insert(index(self, name)?),
                "Repeated column {:?}",
                name
            );
        }
        let mut result = Self::with_column_capacity(self.ncol() - skip.len());
        for (i, column) in self.data.iter().enumerate() {
            if !skip.contains(&i) {
                result.push(&self.ics[i], column.clone());
            }
        }
        Ok(result)
    }

    /// Sample `n` rows without replacement in random order. An optional seed
    /// makes results repeatable within the same rand version and platform.
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::new(vec![1,2,3])]);
    /// assert_eq!(df.sample(2, Some(7))?, df.sample(2, Some(7))?);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    #[cfg(feature = "rand")]
    pub fn sample(&self, n: usize, seed: Option<u64>) -> Result<Self> {
        self.sample_rows(Some(n), seed)
    }

    #[cfg(feature = "rand")]
    fn sample_rows(&self, count: Option<usize>, seed: Option<u64>) -> Result<Self> {
        use rand::{rngs::StdRng, seq::index::sample, SeedableRng};
        self.validate()?;
        let rows = self.nrow();
        let n = count.unwrap_or(rows);
        ensure!(n <= rows, "Sample larger than row count");
        let mut rng = seed.map_or_else(StdRng::from_os_rng, StdRng::seed_from_u64);
        Ok(self.select_rows(&sample(&mut rng, rows, n).into_vec()))
    }

    /// Permute all rows using the same seed convention as `sample`.
    #[cfg(feature = "rand")]
    pub fn shuffle(&self, seed: Option<u64>) -> Result<Self> {
        self.sample_rows(None, seed)
    }

    /// Stable row permutation for a single key. Nulls always come last.
    pub fn argsort(&self, name: &str, descending: bool) -> Result<Vec<usize>> {
        self.argsort_many(&[(name, descending)])
    }

    /// Stable lexicographic row permutation by `(column, descending)` pairs,
    /// most significant first. Requires distinct, nonempty keys.
    pub fn argsort_many(&self, by: &[(&str, bool)]) -> Result<Vec<usize>> {
        ensure!(!by.is_empty(), "Expected at least one sort column");
        let names: Vec<_> = by.iter().map(|&(name, _)| name).collect();
        let columns = key_columns(self, &names)?;
        let mut rows: Vec<_> = (0..self.nrow()).collect();
        rows.sort_by(|&a, &b| {
            columns
                .iter()
                .zip(by)
                .map(|(s, &(_, desc))| order(s, a, b, desc))
                .find(|o| !o.is_eq())
                .unwrap_or(Ordering::Equal)
        });
        Ok(rows)
    }

    /// Stable sort by one column. NaNs follow all numbers ascending and
    /// precede them descending; nulls always come last.
    pub fn sort_by(&self, name: &str, descending: bool) -> Result<Self> {
        Ok(self.select_rows(&self.argsort(name, descending)?))
    }

    /// Stable lexicographic sort by `(column, descending)` pairs.
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::new(vec![2,1,1]), Series::new(vec![4,1,2])]);
    /// let sorted = df.sort_by_many(&[("0", false), ("1", true)])?;
    /// assert_eq!(sorted[1], Series::new(vec![2,1,4]));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn sort_by_many(&self, by: &[(&str, bool)]) -> Result<Self> {
        Ok(self.select_rows(&self.argsort_many(by)?))
    }

    /// Keep the first row for each key tuple in input order. An empty subset
    /// uses every column. Nulls, NaNs and signed zeros each form one class.
    pub fn distinct(&self, subset: &[&str]) -> Result<Self> {
        let columns = if subset.is_empty() {
            self.validate()?;
            self.data.iter().collect()
        } else {
            key_columns(self, subset)?
        };
        let mut seen = HashSet::new();
        let rows: Vec<_> = (0..self.nrow())
            .filter(|&i| seen.insert(row_key(&columns, i)))
            .collect();
        Ok(self.select_rows(&rows))
    }
}

fn order(s: &Series, a: usize, b: usize, descending: bool) -> Ordering {
    let (x, y) = (cell(s, a), cell(s, b));
    if descending && x != Key::Null && y != Key::Null {
        y.cmp(&x)
    } else {
        x.cmp(&y)
    }
}

/// Tie handling for one-based [`Series::rank_with`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RankMethod {
    /// Mean of tied positions.
    Average,
    /// First tied position.
    Min,
    /// Last tied position.
    Max,
    /// Consecutive ranks for distinct values, with no gaps.
    Dense,
    /// Break ties in original row order.
    Ordinal,
}

impl Series {
    /// Stable permutation, nulls last in both directions. All NaNs compare
    /// equal and larger than infinity; signed zeros compare equal.
    /// ```
    /// use peroxide::fuga::*;
    /// let s = Series::from_options(vec![Some(3), None, Some(1), Some(3)]);
    /// assert_eq!(s.argsort(true), vec![0,3,2,1]);
    /// assert_eq!(s.rank(false).to_options::<f64>(), vec![Some(2.5), None, Some(1.), Some(2.5)]);
    /// assert_eq!(s.nunique(), 3);
    /// ```
    pub fn argsort(&self, descending: bool) -> Vec<usize> {
        let mut rows: Vec<_> = (0..self.len()).collect();
        rows.sort_by(|&a, &b| order(self, a, b, descending));
        rows
    }

    fn first_occurrences(&self) -> impl Iterator<Item = bool> + '_ {
        let mut seen = HashSet::new();
        (0..self.len()).map(move |i| seen.insert(cell(self, i)))
    }

    /// First occurrence of each value, including null, in input order.
    pub fn unique(&self) -> Self {
        let rows: Vec<_> = self
            .first_occurrences()
            .enumerate()
            .filter_map(|(i, first)| first.then_some(i))
            .collect();
        self.select_indices(&rows)
    }

    /// Count distinct values including null. All NaNs count once, as do both zeros.
    pub fn nunique(&self) -> usize {
        self.first_occurrences().filter(|&first| first).count()
    }

    /// Boolean mask marking every occurrence after the first, including repeated nulls.
    pub fn duplicated(&self) -> Self {
        Self::new(self.first_occurrences().map(|first| !first).collect())
    }

    /// Return `value` and `count` (usize) columns in first-seen order, including nulls.
    pub fn value_counts(&self) -> DataFrame {
        let mut positions = HashMap::new();
        let mut rows = Vec::new();
        let mut counts = Vec::new();
        for i in 0..self.len() {
            let pos = *positions.entry(cell(self, i)).or_insert_with(|| {
                rows.push(i);
                counts.push(0usize);
                counts.len() - 1
            });
            counts[pos] += 1;
        }
        let mut df = DataFrame::new(vec![self.select_indices(&rows), Self::new(counts)]);
        df.set_header(vec!["value", "count"]);
        df
    }

    /// One-based average ranks as f64 in original order. Nulls stay null.
    pub fn rank(&self, descending: bool) -> Self {
        self.rank_with(descending, RankMethod::Average)
    }

    /// Rank present values using the requested tie policy. NaNs participate
    /// as one value above infinity; missing rows get no rank.
    pub fn rank_with(&self, descending: bool, method: RankMethod) -> Self {
        let rows = self.argsort(descending);
        let mut ranks = vec![0.; rows.len()];
        let mut start = 0;
        let mut dense = 0;
        let present = rows.len() - self.null_count();
        while start < present {
            let mut end = start + 1;
            let key = cell(self, rows[start]);
            while end < present && cell(self, rows[end]) == key {
                end += 1;
            }
            dense += 1usize;
            for i in start..end {
                ranks[rows[i]] = match method {
                    RankMethod::Average => ((start + 1) as f64 + end as f64) / 2.,
                    RankMethod::Min => (start + 1) as f64,
                    RankMethod::Max => end as f64,
                    RankMethod::Dense => dense as f64,
                    RankMethod::Ordinal => (i + 1) as f64,
                };
            }
            start = end;
        }
        let mut result = Self::new(ranks);
        result.validity.clone_from(&self.validity);
        result
    }

    /// Up to `k` greatest values, descending, ties stable and nulls last.
    pub fn top_k(&self, k: usize) -> Self {
        self.extremes(k, true)
    }

    /// Up to `k` least values, ascending, ties stable and nulls last.
    pub fn bottom_k(&self, k: usize) -> Self {
        self.extremes(k, false)
    }

    fn extremes(&self, k: usize, descending: bool) -> Self {
        if k == 0 {
            return self.select_indices(&[]);
        }
        let mut rows: Vec<_> = (0..self.len()).collect();
        let cmp = |&a: &usize, &b: &usize| order(self, a, b, descending).then_with(|| a.cmp(&b));
        if k < rows.len() {
            rows.select_nth_unstable_by(k, cmp);
            rows.truncate(k);
        }
        rows.sort_unstable_by(cmp);
        self.select_indices(&rows)
    }
}
