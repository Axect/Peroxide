//! Pandas-like dataframe & series.
//!
//! ## Series
//!
//! ### 1. Declare Series
//!
//! * To declare series, you should have `Vec<T>` where `T` is one of following types.
//!
//! | Primitive type | DType   |
//! | :-----:  | :-----: |
//! | `usize`  | `USIZE` |
//! | `u8`     | `U8`    |
//! | `u16`    | `U16`   |
//! | `u32`    | `U32`   |
//! | `u64`    | `U64`   |
//! | `isize`  | `ISIZE` |
//! | `i8`     | `I8`    |
//! | `i16`    | `I16`   |
//! | `i32`    | `I32`   |
//! | `i64`    | `I64`   |
//! | `f32`    | `F32`   |
//! | `f64`    | `F64`   |
//! | `bool`   | `Bool`  |
//! | `char`   | `Char`  |
//! | `String` | `Str`   |
//!
//! * If you prepare `Vec<T>`, then `Series::new(Vec<T>)`
//!
//! ### 2. Methods for Series
//!
//! * `TypedVector<T> trait for Series`
//!     
//!     ```ignore
//!     pub trait TypedVector<T> {
//!         fn new(v: Vec<T>) -> Self;
//!         fn to_vec(&self) -> Vec<T>;
//!         fn as_slice(&self) -> &[T];
//!         fn as_slice_mut(&mut self) -> &mut [T];
//!         fn at_raw(&self, i: usize) -> T;
//!         fn push(&mut self, elem: T);
//!     }
//!     ```
//!
//! * `Series` methods
//!
//!     ```ignore
//!     impl Series {
//!         // Core
//!         pub fn at(&self, i: usize) -> Scalar;
//!         pub fn len(&self) -> usize;
//!         pub fn to_type(&self, dtype: DType) -> Series;
//!         pub fn as_type(&mut self, dtype: DType);
//!         pub fn select_indices(&self, indices: &[usize]) -> Series;
//!         pub fn to_f64_vec(&self) -> anyhow::Result<Vec<f64>>;
//!
//!         // Statistics (numeric types only, except min/max)
//!         pub fn sum(&self) -> anyhow::Result<f64>;
//!         pub fn mean(&self) -> anyhow::Result<f64>;
//!         pub fn var(&self) -> anyhow::Result<f64>;
//!         pub fn sd(&self) -> anyhow::Result<f64>;
//!         pub fn min(&self) -> anyhow::Result<Scalar>;
//!         pub fn max(&self) -> anyhow::Result<Scalar>;
//!     }
//!     ```
//!
//!     * `at` is simple getter for `Series`. It returns `Scalar`.
//!     * `as_type` is a method for mutable type casting.
//!         * Numeric types and `Char` can be changed to `Str`.
//!         * All integer & float types can be exchanged.
//!         * `Bool` and `Char` can be changed to `U8`.
//!         * `U8` can be changed to all types.
//!     * `select_indices` selects elements by indices, returning a new Series.
//!     * `to_f64_vec` converts numeric Series to `Vec<f64>` (bridge for statistics).
//!     * `sum` converts each numeric element to `f64` as it accumulates.
//!       `mean`, `var`, `sd` and `describe` borrow `F64` columns and convert other numeric columns once.
//!     * `min`, `max` preserve the original type and return `Scalar`. Works on all ordered types including `Char` and `String`.
//!
//! ### 3. Example
//!
//! ```rust
//! extern crate peroxide;
//! use peroxide::fuga::*;
//!
//! fn main() {
//!     let a = Series::new(vec![1, 2, 3, 4]);
//!     let b = Series::new(vec!['a', 'b', 'c', 'd']);
//!     let mut c = Series::new(vec![true, false, false, true]);
//!
//!     a.print();       // print for Series
//!     b.dtype.print(); // print for dtype of Series (=Char)
//!     c.as_type(U8);   // Bool => U8
//!
//!     assert_eq!(c.dtype, U8);
//!
//!     // Select by indices
//!     let d = a.select_indices(&[0, 2]);
//!     assert_eq!(d, Series::new(vec![1, 3]));
//!
//!     // Statistics
//!     let e = Series::new(vec![1.0, 2.0, 3.0, 4.0, 5.0]);
//!     assert_eq!(e.sum().unwrap(), 15.0);
//!     assert_eq!(e.mean().unwrap(), 3.0);
//!     assert_eq!(e.min().unwrap(), Scalar::new(1.0f64));
//!     assert_eq!(e.max().unwrap(), Scalar::new(5.0f64));
//! }
//! ```
//!
//! ## DataFrame
//!
//! ### 1. Declare DataFrame
//!
//! * To declare dataframe, use constructor.
//!     * `DataFrame::new(Vec<Series>)`
//!
//! ```rust
//! extern crate peroxide;
//! use peroxide::fuga::*;
//!
//! fn main() {
//!     // 1-1. Empty DataFrame
//!     let mut df = DataFrame::new(vec![]);
//!
//!     // 1-2. Push Series
//!     df.push("a", Series::new(vec![1, 2, 3, 4]));
//!     df.push("b", Series::new(vec![0.1, 0.2, 0.3, 0.4]));
//!     df.push("c", Series::new(vec!['a', 'b', 'c', 'd']));
//!
//!     // 1-3. Print
//!     df.print();
//!
//!     // 2-1. Construct Series first
//!     let a = Series::new(vec![1, 2, 3, 4]);
//!     let b = Series::new(vec![0.1, 0.2, 0.3, 0.4]);
//!     let c = Series::new(vec!['a', 'b', 'c', 'd']);
//!
//!     // 2-2. Declare DataFrame with exist Series
//!     let mut dg = DataFrame::new(vec![a, b, c]);
//!
//!     // 2-3. Print or Set header
//!     dg.print();                         // But header: 0 1 2
//!     dg.set_header(vec!["a", "b", "c"]); // Change header
//! }
//! ```
//!
//! ### 2. Methods for DataFrame
//!
//! * `DataFrame` method
//!
//!     ```ignore
//!     impl DataFrame {
//!         // Constructor & Basic
//!         pub fn new(v: Vec<Series>) -> Self;
//!         pub fn header(&self) -> &Vec<String>;
//!         pub fn header_mut(&mut self) -> &mut Vec<String>;
//!         pub fn set_header(&mut self, new_header: Vec<&str>);
//!         pub fn push(&mut self, name: &str, series: Series);
//!         pub fn drop(&mut self, col_header: &str);
//!         pub fn row(&self, i: usize) -> DataFrame;
//!         pub fn spread(&self) -> String;
//!         pub fn as_types(&mut self, dtypes: Vec<DType>);
//!         pub fn filter_by<F>(&self, column: &str, f: F) -> anyhow::Result<DataFrame>;
//!         pub fn mask(&self, mask: &Series) -> anyhow::Result<DataFrame>;
//!         pub fn select_rows(&self, indices: &[usize]) -> DataFrame;
//!
//!         // Shape & Info
//!         pub fn nrow(&self) -> usize;
//!         pub fn ncol(&self) -> usize;
//!         pub fn shape(&self) -> (usize, usize);
//!         pub fn dtypes(&self) -> Vec<DType>;
//!         pub fn is_empty(&self) -> bool;
//!         pub fn contains(&self, col_header: &str) -> bool;
//!
//!         // Row Operations
//!         pub fn head(&self, n: usize) -> DataFrame;
//!         pub fn tail(&self, n: usize) -> DataFrame;
//!         pub fn slice(&self, offset: usize, length: usize) -> DataFrame;
//!
//!         // Column Operations
//!         pub fn select(&self, columns: &[&str]) -> DataFrame;
//!         pub fn rename(&mut self, old: &str, new: &str);
//!         pub fn column_names(&self) -> Vec<&str>;
//!         pub fn select_dtypes(&self, dtypes: &[DType]) -> DataFrame;
//!
//!         // Statistics (numeric columns only)
//!         pub fn describe(&self) -> DataFrame;
//!         pub fn sum(&self) -> DataFrame;
//!         pub fn mean(&self) -> DataFrame;
//!     }
//!     ```
//!
//!     * `push(&mut self, name: &str, series: Series)`: push head & Series pair
//!     * `drop(&mut self, col_header: &str)`: drop specific column by header
//!     * `row(&self, i: usize) -> DataFrame` : Extract $i$-th row as new DataFrame
//!     * `filter_by(&self, column, f)` : Filter DataFrame by specific column
//!     * `mask(&self, mask: &Series)` : Mask DataFrame by boolean Series
//!     * `select_rows(&self, indices)` : Select rows by indices
//!     * `nrow`, `ncol`, `shape` : Row count (max column length), column count, `(nrow, ncol)` tuple
//!     * `dtypes` : `Vec<DType>` of each column's type
//!     * `is_empty` : `true` if no columns or no rows
//!     * `contains(col_header)` : `true` if the column exists
//!     * `head(n)`, `tail(n)` : First / last `n` rows
//!     * `slice(offset, length)` : Row slice starting at `offset`
//!     * `select(columns)` : Select columns by name (panics on missing)
//!     * `rename(old, new)` : Rename a column in-place
//!     * `column_names` : `Vec<&str>` of all headers
//!     * `select_dtypes(dtypes)` : Select columns matching given DTypes
//!     * `describe` : Computes count / mean / sd / min / max for each numeric column
//!     * `sum`, `mean` : Single-row DataFrame with column-wise sum / mean
//!
//! * `WithCSV` trait
//!
//!     ```ignore
//!     pub trait WithCSV: Sized {
//!         fn write_csv(&self, file_path: &str) -> Result<(), Box<dyn Error>>;
//!         fn read_csv(file_path: &str, delimiter: char) -> Result<Self, Box<dyn Error>>;
//!     }
//!     ```
//!
//!     * `csv` feature should be required
//!
//!     ```rust
//!     // Example for CSV
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() -> Result<(), Box<dyn Error>> {
//!     # #[cfg(feature="csv")]
//!     # {
//!         // Write CSV
//!         let mut df = DataFrame::new(vec![]);
//!         df.push("a", Series::new(vec!['x', 'y', 'z']));
//!         df.push("b", Series::new(vec![0, 1, 2]));
//!         df.push("c", Series::new(c!(0.1, 0.2, 0.3)));
//!         df.write_csv("example_data/doc_csv.csv")?;
//!
//!         // Read CSV
//!         let mut dg = DataFrame::read_csv("example_data/doc_csv.csv", ',')?;
//!         dg.as_types(vec![Char, I32, F64]);
//!
//!         assert_eq!(df, dg);
//!     # }
//!
//!         Ok(())
//!     }
//!     ```
//!
//! * `WithNetCDF` trait
//!
//!     ```ignore
//!     pub trait WithNetCDF: Sized {
//!         fn write_nc(&self, file_path: &str) -> Result<(), Box<dyn Error>>;
//!         fn read_nc(file_path: &str) -> Result<Self, Box<dyn Error>>;
//!         fn read_nc_by_header(file_path: &str, header: Vec<&str>) -> Result<Self, Box<dyn Error>>;
//!     }
//!     ```
//!
//!     * `nc` feature should be required
//!     * `libnetcdf` dependency should be required
//!     * `Char`, `Bool` are saved as `U8` type. Thus, for reading `Char` or `Bool` type nc file, explicit type casting is required.
//!
//!     ```
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() -> Result<(), Box<dyn Error>> {
//!     #    #[cfg(feature = "nc")]
//!     #    {
//!         // Write netcdf
//!         let mut df = DataFrame::new(vec![]);
//!         df.push("a", Series::new(vec!['x', 'y', 'z']));
//!         df.push("b", Series::new(vec![0, 1, 2]));
//!         df.push("c", Series::new(c!(0.1, 0.2, 0.3)));
//!         df.write_nc("example_data/doc_nc.nc")?;
//!
//!         // Read netcdf
//!         let mut dg = DataFrame::read_nc("example_data/doc_nc.nc")?;
//!         dg["a"].as_type(Char); // Char, Bool are only read/written as U8 type
//!
//!         assert_eq!(df, dg);
//!     #    }
//!
//!         Ok(())
//!     }
//!     ```
//!
//! * `WithParquet` trait
//!
//!     ```ignore
//!     pub trait WithParquet: Sized {
//!         fn write_parquet(&self, file_path: &str, compression: Compression) -> Result<(), Box<dyn Error>>;
//!         fn read_parquet(file_path: &str) -> Result<Self, Box<dyn Error>>;
//!     }
//!     ```
//!
//!     * `parquet` feature should be required
//!     * `Char` is saved with `String` type. Thus, for reading `Char` type parquet file, the output type is `String`.
//!     * **Caution** : For different length `Bool` type column, missing values are filled with `false`.
//!     ```
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!     
//!     fn main() -> Result<(), Box<dyn Error>> {
//!     #    #[cfg(feature = "parquet")]
//!     #    {
//!         // Write parquet
//!         let mut df = DataFrame::new(vec![]);
//!         df.push("a", Series::new(vec!['x', 'y', 'z']));
//!         df.push("b", Series::new(vec![0, 1, 2]));
//!         df.push("c", Series::new(c!(0.1, 0.2, 0.3)));
//!         df.write_parquet("example_data/doc_pq.parquet", SNAPPY)?;
//!
//!         // Read parquet
//!         let mut dg = DataFrame::read_parquet("example_data/doc_pq.parquet")?;
//!         dg["a"].as_type(Char); // Char is only read/written as String type
//!
//!         assert_eq!(df, dg);
//!     #    }
//!
//!         Ok(())
//!     }
//!     ```

use crate::traits::math::Vector;
use crate::util::{print::LowerExpWithPlus, useful::tab};
#[cfg(feature = "parquet")]
use arrow::datatypes::{
    Float32Type, Float64Type, Int16Type, Int32Type, Int64Type, Int8Type, UInt16Type, UInt32Type,
    UInt64Type, UInt8Type,
};
#[cfg(feature = "parquet")]
use indexmap::IndexMap;
use std::cmp::{max, min};
#[cfg(any(feature = "csv", feature = "nc", feature = "parquet"))]
use std::error::Error;
use std::fmt;
use std::ops::{Index, IndexMut};
#[cfg(feature = "parquet")]
use std::sync::Arc;
use DType::{Bool, Char, Str, F32, F64, I16, I32, I64, I8, ISIZE, U16, U32, U64, U8, USIZE};

#[cfg(feature = "parquet")]
use arrow::{
    array::{
        Array, ArrayBuilder, ArrayRef, BooleanArray, PrimitiveArray, StringArray, StringBuilder,
    },
    datatypes::{DataType, Field, Schema},
};
#[cfg(feature = "csv")]
use csv::{ReaderBuilder, WriterBuilder};
#[cfg(feature = "nc")]
use netcdf::{types::VariableType, variable::Variable, Numeric};
#[cfg(feature = "parquet")]
use parquet::{
    arrow::arrow_reader::ParquetRecordBatchReaderBuilder,
    arrow::arrow_writer::compute_leaves,
    arrow::arrow_writer::get_column_writers,
    arrow::ArrowSchemaConverter,
    basic::Compression,
    file::properties::WriterProperties,
    file::writer::{SerializedFileWriter, SerializedRowGroupWriter},
};

// =============================================================================
// Enums
// =============================================================================

/// Data Type enum
#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum DType {
    USIZE,
    U8,
    U16,
    U32,
    U64,
    ISIZE,
    I8,
    I16,
    I32,
    I64,
    F32,
    F64,
    Bool,
    Str,
    Char,
}

/// Vector with `DType`
#[derive(Debug, Clone, PartialEq)]
pub enum DTypeArray {
    USIZE(Vec<usize>),
    U8(Vec<u8>),
    U16(Vec<u16>),
    U32(Vec<u32>),
    U64(Vec<u64>),
    ISIZE(Vec<isize>),
    I8(Vec<i8>),
    I16(Vec<i16>),
    I32(Vec<i32>),
    I64(Vec<i64>),
    F32(Vec<f32>),
    F64(Vec<f64>),
    Bool(Vec<bool>),
    Str(Vec<String>),
    Char(Vec<char>),
}

/// Scalar with `DType`
#[derive(Debug, Clone, PartialEq, PartialOrd)]
pub enum DTypeValue {
    USIZE(usize),
    U8(u8),
    U16(u16),
    U32(u32),
    U64(u64),
    ISIZE(isize),
    I8(i8),
    I16(i16),
    I32(i32),
    I64(i64),
    F32(f32),
    F64(f64),
    Bool(bool),
    Str(String),
    Char(char),
}

// =============================================================================
// Structs
// =============================================================================

/// Generic `DataFrame` structure
///
/// # Example
///
/// ```rust
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     // 1. Series to DataFrame
///     // 1-1. Declare Series
///     let a = Series::new(vec![1, 2, 3, 4]);
///     let b = Series::new(vec![true, false, false, true]);
///     let c = Series::new(vec![0.1, 0.2, 0.3, 0.4]);
///
///     // 1-2. Declare DataFrame (default header: 0, 1, 2)
///     let mut df = DataFrame::new(vec![a, b, c]);
///     df.set_header(vec!["a", "b", "c"]);
///     df.print(); // Pretty print for DataFrame
///
///     // 2. Empty DataFrame
///     let mut dg = DataFrame::new(vec![]);
///     dg.push("a", Series::new(vec![1,2,3,4]));
///     dg.push("b", Series::new(vec![true, false, false, true]));
///     dg.push("c", Series::new(vec![0.1, 0.2, 0.3, 0.4]));
///     dg.print();
///
///     assert_eq!(df, dg);
/// }
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct DataFrame {
    pub data: Vec<Series>,
    pub ics: Vec<String>,
}

/// A typed column. Use constructors rather than struct literals. `values` is
/// physical storage only: slots marked null have unspecified contents. Never
/// resize it directly. Use `get` or `to_options` to read nullable data.
///
/// Maps and casts preserve nulls. Zip and arithmetic propagate either null
/// and stop at the shorter input. Folds, filters and statistics skip nulls;
/// a null ends a `take_while` or `skip_while` prefix. NaN is a present value.
///
/// # Example
///
/// ```rust
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     // Declare Series with Vec<T> (T: primitive type)
///     let a = Series::new(vec![1i32, 2, 3, 4]);
///     a.print();                      // print for Series
///     a.dtype.print();              // print for dtype of Series
///
///     let b: &[i32] = a.as_slice();   // Borrow series to &[T]
///     let c: Vec<i32> = a.to_vec();   // Series to Vec<T> (clone)
///     
///     // ...
/// }
/// ```
#[derive(Clone)]
pub struct Series {
    pub values: DTypeArray,
    pub dtype: DType,
    validity: Option<Validity>,
}

// Allocate only on the first null. One bit per row, set for missing.
// Track the logical length separately to detect direct changes to `values`.
#[derive(Clone)]
struct Validity {
    missing: Vec<u64>,
    len: usize,
    count: usize,
}

impl Validity {
    fn mark(mask: &mut Option<Self>, len: usize, i: usize) {
        let bits = mask.get_or_insert_with(|| Self {
            missing: vec![0; len.div_ceil(64)],
            len,
            count: 0,
        });
        let word = &mut bits.missing[i / 64];
        let flag = 1 << (i % 64);
        if *word & flag == 0 {
            bits.count += 1;
            *word |= flag;
        }
    }

    fn contains(&self, i: usize) -> bool {
        self.missing[i / 64] & (1 << (i % 64)) != 0
    }

    fn extend(&mut self, len: usize) {
        self.missing.resize(len.div_ceil(64), 0);
        self.len = len;
    }
}

impl PartialEq for Series {
    fn eq(&self, other: &Self) -> bool {
        if self.dtype != other.dtype {
            return false;
        }
        match (&self.validity, &other.validity) {
            (None, None) => self.values == other.values,
            (Some(a), Some(b)) if a.len == b.len && a.missing == b.missing => {
                dtype_match!(self.dtype, self.values.raw(), |v: &[_]| {
                    fn equal<T: PartialEq>(v: &[T], w: &[T], mask: &Validity) -> bool {
                        v.len() == w.len() && v.iter().zip(w).enumerate()
                            .all(|(i, (x, y))| mask.contains(i) || x == y)
                    }
                    equal(v, other.values.raw(), a)
                }; Slice)
            }
            _ => false,
        }
    }
}

impl fmt::Display for Series {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.validity.is_none() {
            return self.values.fmt(f);
        }
        write!(f, "array: [")?;
        dtype_match!(self.dtype, self.values.raw(), |v: &[_]| {
            for (i, value) in v.iter().enumerate() {
                if i > 0 { write!(f, ", ")?; }
                if self.is_null(i) { write!(f, "null")?; }
                else { write!(f, "{:?}", value)?; }
            }
            Ok(())
        }; Slice)?;
        write!(f, "]\ndtype: {}", self.dtype)
    }
}

impl fmt::Debug for Series {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, f)
    }
}

/// Generic Scalar
#[derive(Debug, Clone, PartialEq)]
pub struct Scalar {
    pub value: DTypeValue,
    pub dtype: DType,
}

// =============================================================================
// Traits
// =============================================================================
pub trait TypedScalar<T> {
    fn new(s: T) -> Self
    where
        Self: Sized;
    fn unwrap(self) -> T;
}

trait Raw<T> {
    fn raw(&self) -> &[T];
}

/// Typed access panics on a mismatched dtype. `to_vec`, `as_slice` and
/// `as_slice_mut` also panic if any value is null; use `Series::to_options`
/// instead. `at_raw` panics for a null or out-of-range element.
pub trait TypedVector<T> {
    fn new(v: Vec<T>) -> Self;
    fn to_vec(&self) -> Vec<T>;
    fn as_slice(&self) -> &[T];
    fn as_slice_mut(&mut self) -> &mut [T];
    fn at_raw(&self, i: usize) -> T;
    fn push(&mut self, elem: T);
    fn map<F: Fn(T) -> T>(&self, f: F) -> Self;
    fn mut_map<F: Fn(&mut T)>(&mut self, f: F);
    fn fold<F: Fn(T, T) -> T>(&self, init: T, f: F) -> T;
    fn filter<F: Fn(&T) -> bool>(&self, f: F) -> Self;
    fn take(&self, n: usize) -> Self;
    fn skip(&self, n: usize) -> Self;
    fn take_while<F: Fn(&T) -> bool>(&self, f: F) -> Self;
    fn skip_while<F: Fn(&T) -> bool>(&self, f: F) -> Self;
    fn zip_with<F: Fn(T, T) -> T>(&self, f: F, other: &Self) -> Self;
}

// =============================================================================
// Macros & Private functions
// =============================================================================
macro_rules! impl_typed_scalar {
    ($type:ty, $dtype:ident) => {
        impl TypedScalar<$type> for Scalar {
            fn new(s: $type) -> Self {
                Self {
                    value: DTypeValue::$dtype(s),
                    dtype: DType::$dtype,
                }
            }

            fn unwrap(self) -> $type {
                match self.value {
                    DTypeValue::$dtype(s) => s,
                    _ => panic!("Can't unwrap {:?} value", $dtype),
                }
            }
        }
    };
}

macro_rules! impl_typed_vector {
    ($type:ty, $dtype:ident) => {
        impl Raw<$type> for DTypeArray {
            fn raw(&self) -> &[$type] {
                match self {
                    DTypeArray::$dtype(v) => v,
                    _ => panic!("Can't convert to {:?} vector", $dtype),
                }
            }
        }

        impl TypedVector<$type> for Series {
            fn new(v: Vec<$type>) -> Self {
                Self {
                    values: DTypeArray::$dtype(v),
                    dtype: DType::$dtype,
                    validity: None,
                }
            }

            fn to_vec(&self) -> Vec<$type> {
                self.as_slice().to_vec()
            }

            fn as_slice(&self) -> &[$type] {
                assert!(self.validity.is_none(), "Nullable Series: use to_options");
                self.values.raw()
            }

            fn as_slice_mut(&mut self) -> &mut [$type] {
                assert!(self.validity.is_none(), "Nullable Series: use mut_map");
                match &mut self.values {
                    DTypeArray::$dtype(v) => v,
                    _ => panic!("Can't convert to {:?} vector", $dtype),
                }
            }

            fn at_raw(&self, i: usize) -> $type {
                assert!(!self.is_null(i), "Null Series element at {}", i);
                let v: &[$type] = self.values.raw();
                v[i].clone()
            }

            fn push(&mut self, elem: $type) {
                let v: &mut Vec<$type> = match &mut self.values {
                    DTypeArray::$dtype(v) => v,
                    _ => panic!("Can't convert to {:?} vector", $dtype),
                };
                v.push(elem);
                if let Some(bits) = &mut self.validity {
                    bits.extend(v.len());
                }
            }

            fn map<F: Fn($type) -> $type>(&self, f: F) -> Self {
                let v: &[$type] = self.values.raw();
                if let Some(bits) = &self.validity {
                    return Series::from_optional_iter(
                        v.iter()
                            .enumerate()
                            .map(|(i, x)| (!bits.contains(i)).then(|| f(x.clone()))),
                    );
                }
                Series::new(v.iter().cloned().map(f).collect::<Vec<$type>>())
            }

            fn mut_map<F: Fn(&mut $type)>(&mut self, f: F) {
                let DTypeArray::$dtype(v) = &mut self.values else {
                    panic!("Can't convert to {:?} vector", $dtype);
                };
                if let Some(bits) = &self.validity {
                    for (i, value) in v.iter_mut().enumerate() {
                        if !bits.contains(i) {
                            f(value);
                        }
                    }
                } else {
                    v.iter_mut().for_each(f);
                }
            }

            fn fold<F: Fn($type, $type) -> $type>(&self, init: $type, f: F) -> $type {
                let v: &[$type] = self.values.raw();
                if let Some(bits) = &self.validity {
                    return v
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| !bits.contains(*i))
                        .map(|(_, x)| x.clone())
                        .fold(init, f);
                }
                v.iter().cloned().fold(init, f)
            }

            fn filter<F: Fn(&$type) -> bool>(&self, f: F) -> Self {
                if let Some(bits) = &self.validity {
                    let v: &[$type] = self.values.raw();
                    return Series::new(
                        v.iter()
                            .enumerate()
                            .filter(|(i, x)| !bits.contains(*i) && f(x))
                            .map(|(_, x)| x.clone())
                            .collect::<Vec<$type>>(),
                    );
                }
                // Compact Copy values in place; only clone retained strings.
                if $dtype == Str {
                    let v: &[$type] = self.as_slice();
                    Series::new(v.iter().filter(|x| f(x)).cloned().collect::<Vec<$type>>())
                } else {
                    let v: Vec<$type> = self.to_vec();
                    Series::new(v.into_iter().filter(f).collect::<Vec<$type>>())
                }
            }

            fn take(&self, n: usize) -> Self {
                let v: &[$type] = self.values.raw();
                self.copy_range(v, 0, n.min(v.len()))
            }

            fn skip(&self, n: usize) -> Self {
                let v: &[$type] = self.values.raw();
                self.copy_range(v, n.min(v.len()), v.len())
            }

            fn take_while<F: Fn(&$type) -> bool>(&self, f: F) -> Self {
                let v: &[$type] = self.values.raw();
                let end = v
                    .iter()
                    .enumerate()
                    .position(|(i, x)| self.is_null(i) || !f(x))
                    .unwrap_or(v.len());
                self.copy_range(v, 0, end)
            }

            fn skip_while<F: Fn(&$type) -> bool>(&self, f: F) -> Self {
                let v: &[$type] = self.values.raw();
                let start = v
                    .iter()
                    .enumerate()
                    .position(|(i, x)| self.is_null(i) || !f(x))
                    .unwrap_or(v.len());
                self.copy_range(v, start, v.len())
            }

            fn zip_with<F: Fn($type, $type) -> $type>(&self, f: F, other: &Self) -> Self {
                let v: &[$type] = self.values.raw();
                let w: &[$type] = other.values.raw();
                if self.validity.is_some() || other.validity.is_some() {
                    return Series::from_optional_iter(v.iter().zip(w).enumerate().map(
                        |(i, (x, y))| {
                            (!self.is_null(i) && !other.is_null(i)).then(|| f(x.clone(), y.clone()))
                        },
                    ));
                }
                Series::new(
                    v.iter()
                        .zip(w)
                        .map(|(x, y)| f(x.clone(), y.clone()))
                        .collect::<Vec<$type>>(),
                )
            }
        }
    };
}

macro_rules! dtype_case {
    ($type:ty, $value:expr, $wrapper: expr) => {{
        let x: $type = $value;
        $wrapper(x)
    }};
}

macro_rules! dtype_match {
    ($dtype:expr, $value:expr, $wrapper:expr) => {{
        match $dtype {
            USIZE => dtype_case!(usize, $value, $wrapper),
            U8 => dtype_case!(u8, $value, $wrapper),
            U16 => dtype_case!(u16, $value, $wrapper),
            U32 => dtype_case!(u32, $value, $wrapper),
            U64 => dtype_case!(u64, $value, $wrapper),
            ISIZE => dtype_case!(isize, $value, $wrapper),
            I8 => dtype_case!(i8, $value, $wrapper),
            I16 => dtype_case!(i16, $value, $wrapper),
            I32 => dtype_case!(i32, $value, $wrapper),
            I64 => dtype_case!(i64, $value, $wrapper),
            F32 => dtype_case!(f32, $value, $wrapper),
            F64 => dtype_case!(f64, $value, $wrapper),
            Bool => dtype_case!(bool, $value, $wrapper),
            Char => dtype_case!(char, $value, $wrapper),
            Str => dtype_case!(String, $value, $wrapper),
        }
    }};

    ($dtype:expr, $value:expr, $wrapper:expr; $functor:ident) => {{
        match $dtype {
            USIZE => dtype_case!($functor<usize>, $value, $wrapper),
            U8 => dtype_case!($functor<u8>, $value, $wrapper),
            U16 => dtype_case!($functor<u16>, $value, $wrapper),
            U32 => dtype_case!($functor<u32>, $value, $wrapper),
            U64 => dtype_case!($functor<u64>, $value, $wrapper),
            ISIZE => dtype_case!($functor<isize>, $value, $wrapper),
            I8 => dtype_case!($functor<i8>, $value, $wrapper),
            I16 => dtype_case!($functor<i16>, $value, $wrapper),
            I32 => dtype_case!($functor<i32>, $value, $wrapper),
            I64 => dtype_case!($functor<i64>, $value, $wrapper),
            F32 => dtype_case!($functor<f32>, $value, $wrapper),
            F64 => dtype_case!($functor<f64>, $value, $wrapper),
            Bool => dtype_case!($functor<bool>, $value, $wrapper),
            Char => dtype_case!($functor<char>, $value, $wrapper),
            Str => dtype_case!($functor<String>, $value, $wrapper),
        }
    }};

    (N; $dtype:expr, $op:ident) => {{
        match $dtype {
            USIZE => $op!(usize),
            U8 => $op!(u8),
            U16 => $op!(u16),
            U32 => $op!(u32),
            U64 => $op!(u64),
            ISIZE => $op!(isize),
            I8 => $op!(i8),
            I16 => $op!(i16),
            I32 => $op!(i32),
            I64 => $op!(i64),
            F32 => $op!(f32),
            F64 => $op!(f64),
            _ => panic!("Can't use {} to numeric", $dtype),
        }
    }};

    (N; $dtype:expr, $value:expr, $wrapper:expr; $functor:ident) => {{
        match $dtype {
            U8 => dtype_case!($functor<u8>, $value, $wrapper),
            U16 => dtype_case!($functor<u16>, $value, $wrapper),
            U32 => dtype_case!($functor<u32>, $value, $wrapper),
            U64 => dtype_case!($functor<u64>, $value, $wrapper),
            I8 => dtype_case!($functor<i8>, $value, $wrapper),
            I16 => dtype_case!($functor<i16>, $value, $wrapper),
            I32 => dtype_case!($functor<i32>, $value, $wrapper),
            I64 => dtype_case!($functor<i64>, $value, $wrapper),
            F32 => dtype_case!($functor<f32>, $value, $wrapper),
            F64 => dtype_case!($functor<f64>, $value, $wrapper),
            _ => panic!("Can't use {} to numeric", $dtype),
        }
    }};
}

// Also make dispatch available to the formatting and equality impls above.
use dtype_case;
use dtype_match;

macro_rules! set_space {
    ($elem:expr) => {{
        match $elem.dtype {
            F32 => {
                let elem: f32 = $elem.unwrap();
                let st1 = elem.fmt_lower_exp(2);
                let st2 = elem.to_string();

                if st1.len() < st2.len() {
                    st1
                } else {
                    st2
                }
            }
            F64 => {
                let elem: f64 = $elem.unwrap();
                let st1 = elem.fmt_lower_exp(2);
                let st2 = elem.to_string();

                if st1.len() < st2.len() {
                    st1
                } else {
                    st2
                }
            }
            _ => $elem.to_string(),
        }
    }};

    ($elem:expr, $space:expr) => {{
        match $elem.dtype {
            F32 => {
                let elem: f32 = $elem.unwrap();
                $space = max(
                    $space,
                    min(elem.fmt_lower_exp(2).len(), elem.to_string().len()),
                );
            }
            F64 => {
                let elem: f64 = $elem.unwrap();
                $space = max(
                    $space,
                    min(elem.fmt_lower_exp(2).len(), elem.to_string().len()),
                );
            }
            _ => {
                $space = max($space, $elem.to_string().len());
            }
        }
    }};
}

macro_rules! format_float_vec {
    ($self:expr) => {{
        let mut result = String::new();
        result.push_str("[");
        for i in 0..$self.len() {
            let st1 = $self[i].fmt_lower_exp(2);
            let st2 = $self[i].to_string();
            let st = if st1.len() < st2.len() { st1 } else { st2 };
            result.push_str(&st);
            if i == $self.len() - 1 {
                break;
            }
            result.push_str(", ");
        }
        result.push_str("]");
        result
    }};
}

/// ty1 -> ty2
macro_rules! type_cast_vec {
    ($ty1:ty, $ty2:ty, $to_vec:expr, $wrapper:expr) => {{
        let y: &[$ty1] = $to_vec;
        let x: Vec<$ty2> = y.iter().map(|&x| x as $ty2).collect();
        $wrapper(x)
    }};
}

macro_rules! string_cast_vec {
    ($ty1:ty, $to_vec:expr, $wrapper:expr) => {{
        let y: &[$ty1] = $to_vec;
        let x: Vec<String> = y.iter().map(|x| x.to_string()).collect();
        $wrapper(x)
    }};
}

macro_rules! type_parse_vec {
    ($ty2:ty, $series:expr, $wrapper:expr) => {{
        let y: &[String] = $series.values.raw();
        let x: Vec<$ty2> = if let Some(bits) = &$series.validity {
            y.iter()
                .enumerate()
                .map(|(i, x)| {
                    if bits.contains(i) {
                        <$ty2>::default()
                    } else {
                        x.parse().unwrap()
                    }
                })
                .collect()
        } else {
            y.iter().map(|x| x.parse().unwrap()).collect()
        };
        $wrapper(x)
    }};
}

macro_rules! dtype_parse_vec_part {
    ($dt2:expr, $to_vec:expr, $wrapper:expr) => {{
        match $dt2 {
            USIZE => type_parse_vec!(usize, $to_vec, $wrapper),
            U8 => type_parse_vec!(u8, $to_vec, $wrapper),
            U16 => type_parse_vec!(u16, $to_vec, $wrapper),
            U32 => type_parse_vec!(u32, $to_vec, $wrapper),
            U64 => type_parse_vec!(u64, $to_vec, $wrapper),
            ISIZE => type_parse_vec!(isize, $to_vec, $wrapper),
            I8 => type_parse_vec!(i8, $to_vec, $wrapper),
            I16 => type_parse_vec!(i16, $to_vec, $wrapper),
            I32 => type_parse_vec!(i32, $to_vec, $wrapper),
            I64 => type_parse_vec!(i64, $to_vec, $wrapper),
            F32 => type_parse_vec!(f32, $to_vec, $wrapper),
            F64 => type_parse_vec!(f64, $to_vec, $wrapper),
            Bool => type_parse_vec!(bool, $to_vec, $wrapper),
            Char => type_parse_vec!(char, $to_vec, $wrapper),
            Str => type_parse_vec!(String, $to_vec, $wrapper),
        }
    }};
}

macro_rules! dtype_cast_vec_part {
    ($ty1:ty, $dt2:expr, $to_vec:expr, $wrapper:expr) => {{
        match $dt2 {
            USIZE => type_cast_vec!($ty1, usize, $to_vec, $wrapper),
            U8 => type_cast_vec!($ty1, u8, $to_vec, $wrapper),
            U16 => type_cast_vec!($ty1, u16, $to_vec, $wrapper),
            U32 => type_cast_vec!($ty1, u32, $to_vec, $wrapper),
            U64 => type_cast_vec!($ty1, u64, $to_vec, $wrapper),
            ISIZE => type_cast_vec!($ty1, isize, $to_vec, $wrapper),
            I8 => type_cast_vec!($ty1, i8, $to_vec, $wrapper),
            I16 => type_cast_vec!($ty1, i16, $to_vec, $wrapper),
            I32 => type_cast_vec!($ty1, i32, $to_vec, $wrapper),
            I64 => type_cast_vec!($ty1, i64, $to_vec, $wrapper),
            F32 => type_cast_vec!($ty1, f32, $to_vec, $wrapper),
            F64 => type_cast_vec!($ty1, f64, $to_vec, $wrapper),
            Str => string_cast_vec!($ty1, $to_vec, $wrapper),
            _ => panic!("Can't convert to {}", $dt2),
        }
    }};
}

macro_rules! dtype_cast_vec {
    ($dt1:expr, $dt2:expr, $to_vec:expr, $wrapper:expr, $series:expr) => {{
        match $dt1 {
            USIZE => dtype_cast_vec_part!(usize, $dt2, $to_vec, $wrapper),
            U8 => match $dt2 {
                Bool => {
                    let y: &[u8] = $to_vec;
                    let x: Vec<bool> = y.iter().map(|&x| x != 0).collect();
                    $wrapper(x)
                }
                Char => type_cast_vec!(u8, char, $to_vec, $wrapper),
                _ => dtype_cast_vec_part!(u8, $dt2, $to_vec, $wrapper),
            },
            U16 => dtype_cast_vec_part!(u16, $dt2, $to_vec, $wrapper),
            U32 => dtype_cast_vec_part!(u32, $dt2, $to_vec, $wrapper),
            U64 => dtype_cast_vec_part!(u64, $dt2, $to_vec, $wrapper),
            ISIZE => dtype_cast_vec_part!(isize, $dt2, $to_vec, $wrapper),
            I8 => dtype_cast_vec_part!(i8, $dt2, $to_vec, $wrapper),
            I16 => dtype_cast_vec_part!(i16, $dt2, $to_vec, $wrapper),
            I32 => dtype_cast_vec_part!(i32, $dt2, $to_vec, $wrapper),
            I64 => dtype_cast_vec_part!(i64, $dt2, $to_vec, $wrapper),
            F32 => dtype_cast_vec_part!(f32, $dt2, $to_vec, $wrapper),
            F64 => dtype_cast_vec_part!(f64, $dt2, $to_vec, $wrapper),
            Str => dtype_parse_vec_part!($dt2, $series, $wrapper),
            Char => match $dt2 {
                Str => string_cast_vec!(char, $to_vec, $wrapper),
                U8 => type_cast_vec!(char, u8, $to_vec, $wrapper),
                _ => panic!("Can't convert char type to {}", $dt2),
            },
            Bool => match $dt2 {
                U8 => type_cast_vec!(bool, u8, $to_vec, $wrapper),
                Bool => {
                    let y: &[bool] = $to_vec;
                    $wrapper(y.to_vec())
                }
                _ => panic!("Can't convert bool type to {}", $dt2),
            },
        }
    }};
}

// Borrowed counterpart to Vec<T> for dtype_match!
type Slice<'a, T> = &'a [T];

fn to_string<T: fmt::Display>(x: T) -> String {
    x.to_string()
}

#[cfg(feature = "nc")]
fn dtype_to_vtype(dt: DType) -> netcdf::types::BasicType {
    match dt {
        USIZE => netcdf::types::BasicType::Uint64,
        U8 => netcdf::types::BasicType::Ubyte,
        U16 => netcdf::types::BasicType::Ushort,
        U32 => netcdf::types::BasicType::Uint,
        U64 => netcdf::types::BasicType::Uint64,
        ISIZE => netcdf::types::BasicType::Int64,
        I8 => netcdf::types::BasicType::Byte,
        I16 => netcdf::types::BasicType::Short,
        I32 => netcdf::types::BasicType::Int,
        I64 => netcdf::types::BasicType::Int64,
        F32 => netcdf::types::BasicType::Float,
        F64 => netcdf::types::BasicType::Double,
        Bool => netcdf::types::BasicType::Ubyte,
        Char => netcdf::types::BasicType::Ubyte,
        _ => panic!("Can't convert type to netcdf::types::BasicType"),
    }
}

#[cfg(feature = "nc")]
fn vtype_to_dtype(dv: netcdf::types::BasicType) -> DType {
    match dv {
        netcdf::types::BasicType::Ubyte => U8,
        netcdf::types::BasicType::Ushort => U16,
        netcdf::types::BasicType::Uint => U32,
        netcdf::types::BasicType::Uint64 => U64,
        netcdf::types::BasicType::Byte => I8,
        netcdf::types::BasicType::Short => I16,
        netcdf::types::BasicType::Int => I32,
        netcdf::types::BasicType::Int64 => I64,
        netcdf::types::BasicType::Float => F32,
        netcdf::types::BasicType::Double => F64,
        netcdf::types::BasicType::Char => Char,
    }
}

#[cfg(feature = "nc")]
fn nc_read_value<T: Numeric + Default + Clone>(
    val: &Variable,
    v: Vec<T>,
) -> Result<Series, netcdf::error::Error>
where
    Series: TypedVector<T>,
{
    let mut v = v;
    v.resize_with(val.len(), Default::default);
    val.values_to(&mut v, None, None)?;
    Ok(Series::new(v))
}

#[cfg(feature = "nc")]
fn nc_read_column(v: &Variable) -> Result<Series, netcdf::error::Error> {
    let kind = v.vartype();
    if kind.is_string() {
        let data = (0..v.len())
            .map(|i| v.string_value(Some(&[i])))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Series::new(data))
    } else {
        let dtype = vtype_to_dtype(kind.as_basic().unwrap());
        dtype_match!(N; dtype, vec![], |vec| nc_read_value(v, vec); Vec)
    }
}

#[cfg(feature = "parquet")]
fn dtype_to_arrow(dt: DType) -> DataType {
    match dt {
        USIZE => panic!("Can't convert to U64 vector"),
        U8 => DataType::UInt8,
        U16 => DataType::UInt16,
        U32 => DataType::UInt32,
        U64 => DataType::UInt64,
        ISIZE => panic!("Can't convert to I64 vector"),
        I8 => DataType::Int8,
        I16 => DataType::Int16,
        I32 => DataType::Int32,
        I64 => DataType::Int64,
        F32 => DataType::Float32,
        F64 => DataType::Float64,
        Bool => DataType::Boolean,
        Str => DataType::Utf8,
        Char => DataType::Utf8,
    }
}

#[cfg(feature = "parquet")]
fn arrow_column(series: &Series, rows: usize) -> ArrayRef {
    macro_rules! primitive {
        ($ty:ty) => {{
            let values: &[_] = series.as_slice();
            let mut data = Vec::with_capacity(rows);
            data.extend_from_slice(values);
            data.resize(rows, Default::default());
            Arc::new(PrimitiveArray::<$ty>::new(data.into(), None))
        }};
    }

    // The file schema is required, so padded slots are written as the
    // underlying default values, not as nullable Parquet fields.
    match series.dtype {
        U8 => primitive!(UInt8Type),
        U16 => primitive!(UInt16Type),
        U32 => primitive!(UInt32Type),
        U64 => primitive!(UInt64Type),
        I8 => primitive!(Int8Type),
        I16 => primitive!(Int16Type),
        I32 => primitive!(Int32Type),
        I64 => primitive!(Int64Type),
        USIZE | ISIZE => unreachable!(),
        F32 => primitive!(Float32Type),
        F64 => primitive!(Float64Type),
        Bool => {
            let values: &[bool] = series.as_slice();
            Arc::new(
                (0..rows)
                    .map(|i| values.get(i).copied())
                    .collect::<BooleanArray>(),
            )
        }
        Str | Char => {
            let mut builder = StringBuilder::with_capacity(rows, rows);
            match &series.values {
                DTypeArray::Str(v) => {
                    for s in v {
                        builder.append_value(s);
                    }
                }
                DTypeArray::Char(v) => {
                    for c in v {
                        builder.append_value(c.encode_utf8(&mut [0; 4]));
                    }
                }
                _ => unreachable!(),
            }
            for _ in builder.len()..rows {
                builder.append_value("");
            }
            Arc::new(builder.finish())
        }
    }
}

// Dispatch on the actual variant, not the publicly mutable dtype tag.
macro_rules! column_types {
    ($($kind:ident),+) => {
        impl DTypeArray {
            fn metadata(&self) -> (DType, usize) {
                match self { $(Self::$kind(v) => ($kind, v.len()),)+ }
            }

            fn resize(&mut self, len: usize) {
                match self { $(Self::$kind(v) => v.resize(len, Default::default()),)+ }
            }
        }

        impl Series {
            /// Build an explicitly typed column, even if empty or entirely null.
            /// Both the scalar tag and payload must match; no implicit casts.
            ///
            /// ```
            /// use peroxide::fuga::*;
            /// let s = Series::from_scalars(I32, vec![None, Some(Scalar::new(4))]).unwrap();
            /// assert_eq!(s.to_options::<i32>(), [None, Some(4)]);
            /// ```
            pub fn from_scalars(dtype: DType, values: Vec<Option<Scalar>>) -> anyhow::Result<Self> {
                let mut validity = None;
                let len = values.len();
                let values = match dtype {
                    $($kind => {
                        let mut data = Vec::with_capacity(len);
                        for (i, cell) in values.into_iter().enumerate() {
                            match cell {
                                Some(Scalar { dtype: $kind, value: DTypeValue::$kind(x) }) => data.push(x),
                                None => {
                                    Validity::mark(&mut validity, len, i);
                                    data.push(Default::default());
                                }
                                _ => anyhow::bail!("Expected {} scalar at row {}", dtype, i),
                            }
                        }
                        DTypeArray::$kind(data)
                    },)+
                };
                Ok(Self { values, dtype, validity })
            }
        }
    };
}

column_types!(USIZE, U8, U16, U32, U64, ISIZE, I8, I16, I32, I64, F32, F64, Bool, Char, Str);

// =============================================================================
// Implementations of DType variables
// =============================================================================
impl DType {
    /// Check for static numeric type
    pub fn is_numeric(&self) -> bool {
        !matches!(self, Bool | Str | Char | USIZE | ISIZE)
    }

    pub fn is_integer(&self) -> bool {
        !matches!(self, Bool | Str | Char | F32 | F64)
    }
}

impl fmt::Display for DType {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let st = match self {
            USIZE => "usize",
            U8 => "u8",
            U16 => "u16",
            U32 => "u32",
            U64 => "u64",
            ISIZE => "isize",
            I8 => "i8",
            I16 => "i16",
            I32 => "i32",
            I64 => "i64",
            F32 => "f32",
            F64 => "f64",
            Bool => "bool",
            Char => "char",
            Str => "String",
        };
        write!(f, "{}", st)
    }
}

impl fmt::Display for DTypeArray {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let st = match self {
            DTypeArray::USIZE(v) => format!("array: {:?}\ndtype: usize", v),
            DTypeArray::U8(v) => format!("array: {:?}\ndtype: u8", v),
            DTypeArray::U16(v) => format!("array: {:?}\ndtype: u16", v),
            DTypeArray::U32(v) => format!("array: {:?}\ndtype: u32", v),
            DTypeArray::U64(v) => format!("array: {:?}\ndtype: u64", v),
            DTypeArray::ISIZE(v) => format!("array: {:?}\ndtype: isize", v),
            DTypeArray::I8(v) => format!("array: {:?}\ndtype: i8", v),
            DTypeArray::I16(v) => format!("array: {:?}\ndtype: i16", v),
            DTypeArray::I32(v) => format!("array: {:?}\ndtype: i32", v),
            DTypeArray::I64(v) => format!("array: {:?}\ndtype: i64", v),
            DTypeArray::F32(v) => format!("array: {}\ndtype: f32", format_float_vec!(v)),
            DTypeArray::F64(v) => format!("array: {}\ndtype: f64", format_float_vec!(v)),
            DTypeArray::Bool(v) => format!("array: {:?}\ndtype: bool", v),
            DTypeArray::Str(v) => format!("array: {:?}\ndtype: String", v),
            DTypeArray::Char(v) => format!("array: {:?}\ndtype: char", v),
        };
        write!(f, "{}", st)
    }
}

// =============================================================================
// Implementations for Scalar & Series
// =============================================================================

impl Scalar {
    /// Scalar to length 1 Series
    pub fn to_series(self) -> Series {
        dtype_match!(self.dtype, vec![self.unwrap()], Series::new; Vec)
    }

    // The inherent `to_string` returns the raw value (no dtype annotation),
    // while `Display::to_string` adds `, dtype:...`. Clippy flags the name
    // collision; renaming would be a public API break, so silence the lint
    // for now and revisit when bumping the major version.
    #[allow(clippy::inherent_to_string_shadow_display)]
    pub fn to_string(self) -> String {
        dtype_match!(self.dtype, self.unwrap(), to_string)
    }
}

impl Series {
    /// Construct a nullable column. All-present data needs no bitmap.
    ///
    /// ```
    /// use peroxide::fuga::*;
    /// let mut s = Series::from_options(vec![Some(5), None, Some(8)]);
    /// s.set_null(0);
    /// assert_eq!(s.null_count(), 2);
    /// assert_eq!(s.get(1), None);
    /// assert_eq!(s.to_options::<i32>(), [None, None, Some(8)]);
    /// ```
    pub fn from_options<T: Default>(values: Vec<Option<T>>) -> Self
    where
        Self: TypedVector<T>,
    {
        Self::from_optional_iter(values.into_iter())
    }

    fn from_optional_iter<T: Default>(values: impl ExactSizeIterator<Item = Option<T>>) -> Self
    where
        Self: TypedVector<T>,
    {
        let len = values.len();
        let mut validity = None;
        let data = values
            .enumerate()
            .map(|(i, value)| {
                value.unwrap_or_else(|| {
                    Validity::mark(&mut validity, len, i);
                    T::default()
                })
            })
            .collect();
        let mut result = Self::new(data);
        result.validity = validity;
        result
    }

    /// Clone present values in row order. Panics on a mismatched type.
    pub fn to_options<T: Clone>(&self) -> Vec<Option<T>>
    where
        Self: TypedVector<T>,
    {
        if self.validity.is_none() {
            return self.as_slice().iter().cloned().map(Some).collect();
        }
        let expected = <Self as TypedVector<T>>::new(Vec::new()).dtype;
        assert_eq!(expected, self.dtype, "Invalid Series type");
        (0..self.len())
            .map(|i| (!self.is_null(i)).then(|| self.at_raw(i)))
            .collect()
    }

    /// Return None for a missing or out-of-range value.
    pub fn get(&self, i: usize) -> Option<Scalar> {
        (i < self.len() && !self.is_null(i)).then(|| self.at(i))
    }

    /// True only for a marked row. Out-of-range positions return false.
    pub fn is_null(&self, i: usize) -> bool {
        self.validity
            .as_ref()
            .is_some_and(|bits| i < bits.len && bits.contains(i))
    }

    /// Number of missing rows, excluding present NaNs.
    pub fn null_count(&self) -> usize {
        self.validity.as_ref().map_or(0, |bits| bits.count)
    }

    /// Mark an existing row missing. Panics if out of bounds.
    pub fn set_null(&mut self, i: usize) {
        let len = self.len();
        assert!(i < len, "Series index out of bounds");
        Validity::mark(&mut self.validity, len, i);
    }

    fn copy_range<T: Clone>(&self, values: &[T], start: usize, end: usize) -> Self
    where
        Self: TypedVector<T>,
    {
        let mut result = Self::new(values[start..end].to_vec());
        if let Some(bits) = &self.validity {
            for i in start..end {
                if bits.contains(i) {
                    Validity::mark(&mut result.validity, end - start, i - start);
                }
            }
        }
        result
    }

    /// Getter for Series. Panics on null or out of bounds; use `get` instead
    /// when either is possible.
    ///
    /// # Examples
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(vec![1i32,2,3,4]);
    ///     let x = a.at(0);
    ///
    ///     assert_eq!(x, Scalar::new(1i32));
    /// }
    /// ```
    pub fn at(&self, i: usize) -> Scalar {
        dtype_match!(self.dtype, self.at_raw(i), Scalar::new)
    }

    /// Length for Series
    pub fn len(&self) -> usize {
        let (dtype, len) = self.values.metadata();
        assert_eq!(self.dtype, dtype, "Mismatched Series dtype");
        len
    }

    /// True if the Series has no elements.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Explicit type casting for Series
    pub fn to_type(&self, dtype: DType) -> Series {
        let mut result = dtype_cast_vec!(self.dtype, dtype, self.values.raw(), Series::new, self);
        result.validity = self.validity.clone();
        result
    }

    /// Type casting for Series
    ///
    /// # Examples
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let mut a = Series::new(vec![1i32, 2, 3, 4]);
    ///     a.as_type(USIZE);
    ///     
    ///     assert_eq!(a, Series::new(vec![1usize, 2, 3, 4]));
    /// }
    /// ```
    pub fn as_type(&mut self, dtype: DType) {
        // Char does not support a Char-to-Char cast.
        if self.dtype == dtype && dtype != Char {
            self.len(); // Validate the public dtype against the stored array.
            return;
        }
        *self = self.to_type(dtype);
    }

    /// Select elements by indices, returning a new Series
    ///
    /// # Examples
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(vec![10, 20, 30, 40, 50]);
    ///     let b = a.select_indices(&[0, 2, 4]);
    ///     assert_eq!(b, Series::new(vec![10, 30, 50]));
    /// }
    /// ```
    pub fn select_indices(&self, indices: &[usize]) -> Series {
        macro_rules! extract_by_indices {
            ($array:expr, $type:ty) => {{
                if let Some(bits) = &self.validity {
                    return Self::from_optional_iter(indices.iter().map(|&i| {
                        let value = &$array[i];
                        (!bits.contains(i)).then(|| value.clone())
                    }));
                }
                let values: Vec<$type> = indices.iter().map(|&i| $array[i].clone()).collect();
                Series::new(values)
            }};
        }

        match &self.values {
            DTypeArray::USIZE(v) => extract_by_indices!(v, usize),
            DTypeArray::U8(v) => extract_by_indices!(v, u8),
            DTypeArray::U16(v) => extract_by_indices!(v, u16),
            DTypeArray::U32(v) => extract_by_indices!(v, u32),
            DTypeArray::U64(v) => extract_by_indices!(v, u64),
            DTypeArray::ISIZE(v) => extract_by_indices!(v, isize),
            DTypeArray::I8(v) => extract_by_indices!(v, i8),
            DTypeArray::I16(v) => extract_by_indices!(v, i16),
            DTypeArray::I32(v) => extract_by_indices!(v, i32),
            DTypeArray::I64(v) => extract_by_indices!(v, i64),
            DTypeArray::F32(v) => extract_by_indices!(v, f32),
            DTypeArray::F64(v) => extract_by_indices!(v, f64),
            DTypeArray::Bool(v) => extract_by_indices!(v, bool),
            DTypeArray::Str(v) => extract_by_indices!(v, String),
            DTypeArray::Char(v) => extract_by_indices!(v, char),
        }
    }
}

// Dispatch once per column. Cast before summing, including for large integers.
macro_rules! numeric_f64 {
    ($series:expr, $op:ident) => {{
        macro_rules! convert {
            ($v:expr) => {{
                if let Some(bits) = &$series.validity {
                    $v.iter()
                        .enumerate()
                        .filter(|(i, _)| !bits.contains(*i))
                        .map(|(_, &x)| x as f64)
                        .$op()
                } else {
                    $v.iter().map(|&x| x as f64).$op()
                }
            }};
        }
        match &$series.values {
            DTypeArray::USIZE(v) => convert!(v),
            DTypeArray::U8(v) => convert!(v),
            DTypeArray::U16(v) => convert!(v),
            DTypeArray::U32(v) => convert!(v),
            DTypeArray::U64(v) => convert!(v),
            DTypeArray::ISIZE(v) => convert!(v),
            DTypeArray::I8(v) => convert!(v),
            DTypeArray::I16(v) => convert!(v),
            DTypeArray::I32(v) => convert!(v),
            DTypeArray::I64(v) => convert!(v),
            DTypeArray::F32(v) => convert!(v),
            DTypeArray::F64(v) => convert!(v),
            DTypeArray::Bool(_) | DTypeArray::Char(_) | DTypeArray::Str(_) => {
                anyhow::bail!("Cannot convert {} Series to f64", $series.dtype)
            }
        }
    }};
}

impl Series {
    /// Convert numeric Series to `Vec<f64>`. Returns an error on any null.
    ///
    /// Supports all integer and float types. Non-numeric types (Bool, Char, Str) return an error.
    pub fn to_f64_vec(&self) -> anyhow::Result<Vec<f64>> {
        anyhow::ensure!(self.validity.is_none(), "Cannot represent null in Vec<f64>");
        Ok(numeric_f64!(self, collect))
    }

    // Statistics is implemented for Vec<f64>, not slices.
    fn stats_values(&self) -> anyhow::Result<std::borrow::Cow<'_, Vec<f64>>> {
        use std::borrow::Cow;
        match &self.values {
            DTypeArray::F64(v) if self.validity.is_none() => Ok(Cow::Borrowed(v)),
            _ => Ok(Cow::Owned(numeric_f64!(self, collect))),
        }
    }

    // =========================================================================
    // Statistics
    // =========================================================================

    /// Sum of all elements (numeric types only)
    pub fn sum(&self) -> anyhow::Result<f64> {
        Ok(numeric_f64!(self, sum))
    }

    /// Mean of all elements (numeric types only, compensated summation)
    pub fn mean(&self) -> anyhow::Result<f64> {
        use crate::statistics::stat::Statistics;
        let v = self.stats_values()?;
        anyhow::ensure!(!v.is_empty(), "Cannot compute mean of empty Series");
        Ok(v.mean())
    }

    /// Variance of all elements (numeric types only, sample variance)
    pub fn var(&self) -> anyhow::Result<f64> {
        use crate::statistics::stat::Statistics;
        let v = self.stats_values()?;
        anyhow::ensure!(
            v.len() > 1,
            "Cannot compute variance of Series with fewer than 2 elements"
        );
        Ok(v.var())
    }

    /// Standard deviation of all elements (numeric types only)
    pub fn sd(&self) -> anyhow::Result<f64> {
        use crate::statistics::stat::Statistics;
        let v = self.stats_values()?;
        anyhow::ensure!(
            v.len() > 1,
            "Cannot compute sd of Series with fewer than 2 elements"
        );
        Ok(v.sd())
    }

    /// Minimum present value, preserving original type. Errors if none.
    pub fn min(&self) -> anyhow::Result<Scalar> {
        self.extreme(false)
    }

    /// Maximum present value, preserving original type. Errors if none.
    pub fn max(&self) -> anyhow::Result<Scalar> {
        self.extreme(true)
    }

    fn extreme(&self, maximum: bool) -> anyhow::Result<Scalar> {
        fn reduce<T: PartialOrd + Clone>(
            v: &[T],
            mask: Option<&Validity>,
            maximum: bool,
        ) -> Option<Scalar>
        where
            Scalar: TypedScalar<T>,
        {
            let pick = |a, b| {
                if if maximum { a >= b } else { a <= b } {
                    a
                } else {
                    b
                }
            };
            let value = match mask {
                Some(bits) => v
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| !bits.contains(*i))
                    .map(|(_, x)| x)
                    .reduce(pick),
                None => v.iter().reduce(pick),
            };
            value.cloned().map(Scalar::new)
        }
        dtype_match!(self.dtype, self.values.raw(), |v| reduce(v, self.validity.as_ref(), maximum); Slice)
            .ok_or_else(|| anyhow::anyhow!("No present values in Series"))
    }
}

impl Vector for Series {
    type Scalar = Scalar;

    /// Add series
    ///
    /// # Example
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(vec![1,2,3]);
    ///     let b = Series::new(vec![3,2,1]);
    ///     let c = a.add_vec(&b);
    ///     assert_eq!(c, Series::new(vec![4,4,4]));
    /// }
    /// ```
    fn add_vec(&self, rhs: &Self) -> Self {
        assert_eq!(self.dtype, rhs.dtype, "DTypes are not same (add_vec)");
        macro_rules! add {
            ($t:ty) => {
                self.zip_with(|x: $t, y| x + y, rhs)
            };
        }
        dtype_match!(N; self.dtype, add)
    }

    /// Sub series
    ///
    /// # Example
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(vec![4,5,6]);
    ///     let b = Series::new(vec![1,2,3]);
    ///     let c = a.sub_vec(&b);
    ///     assert_eq!(c, Series::new(vec![3,3,3]));
    /// }
    /// ```
    fn sub_vec(&self, rhs: &Self) -> Self {
        assert_eq!(self.dtype, rhs.dtype, "DTypes are not same (sub_vec)");
        macro_rules! subtract {
            ($t:ty) => {
                self.zip_with(|x: $t, y| x - y, rhs)
            };
        }
        dtype_match!(N; self.dtype, subtract)
    }

    /// Mul Scalar
    ///
    /// # Example
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(vec![1,2,3]);
    ///     let b = Scalar::new(2);
    ///     let c = a.mul_scalar(b);
    ///     assert_eq!(c, Series::new(vec![2,4,6]));
    /// }
    /// ```
    fn mul_scalar(&self, rhs: Self::Scalar) -> Self {
        assert_eq!(self.dtype, rhs.dtype, "DTypes are not same (mul_scalar)");

        macro_rules! multiply {
            ($t:ty) => {{
                let scalar: $t = rhs.unwrap();
                self.map(|x: $t| x * scalar)
            }};
        }
        dtype_match!(N; self.dtype, multiply)
    }
}

impl_typed_scalar!(usize, USIZE);
impl_typed_scalar!(u8, U8);
impl_typed_scalar!(u16, U16);
impl_typed_scalar!(u32, U32);
impl_typed_scalar!(u64, U64);
impl_typed_scalar!(isize, ISIZE);
impl_typed_scalar!(i8, I8);
impl_typed_scalar!(i16, I16);
impl_typed_scalar!(i32, I32);
impl_typed_scalar!(i64, I64);
impl_typed_scalar!(f32, F32);
impl_typed_scalar!(f64, F64);
impl_typed_scalar!(bool, Bool);
impl_typed_scalar!(char, Char);
impl_typed_scalar!(String, Str);

impl_typed_vector!(usize, USIZE);
impl_typed_vector!(u8, U8);
impl_typed_vector!(u16, U16);
impl_typed_vector!(u32, U32);
impl_typed_vector!(u64, U64);
impl_typed_vector!(isize, ISIZE);
impl_typed_vector!(i8, I8);
impl_typed_vector!(i16, I16);
impl_typed_vector!(i32, I32);
impl_typed_vector!(i64, I64);
impl_typed_vector!(f32, F32);
impl_typed_vector!(f64, F64);
impl_typed_vector!(bool, Bool);
impl_typed_vector!(char, Char);
impl_typed_vector!(String, Str);

impl fmt::Display for Scalar {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let st = format!("{}, dtype:{}", self.clone().to_string(), self.dtype);
        write!(f, "{}", st)
    }
}

// impl FPVector for Series {
//     type Scalar = Scalar;
//
//     fn fmap<F>(&self, f: F) -> Self where
//         F: Fn(Self::Scalar) -> Self::Scalar {
//         dtype_match!(
//             self.dtype,
//             self.to_vec(),
//             |x| map(x, f);
//             Vec
//         )
//     }
//
//     fn reduce<F, T>(&self, init: T, f: F) -> Self::Scalar where
//         F: Fn(Self::Scalar, Self::Scalar) -> Self::Scalar,
//         T: Into<Self::Scalar> {
//         dtype_match!(
//             self.dtype,
//             self.to_vec(),
//             |x| reduce(x, f);
//             Vec
//         )
//     }
//
//     fn zip_with<F>(&self, f: F, other: &Self) -> Self where
//         F: Fn(Self::Scalar, Self::Scalar) -> Self::Scalar {
//         dtype_match!(
//             self.dtype,
//             self.to_vec(),
//             |x| zip_with(x, other.to_vec(), f);
//             Vec
//         )
//     }
//
//     fn filter<F>(&self, f: F) -> Self where
//         F: Fn(Self::Scalar) -> bool {
//         dtype_match!(
//             self.dtype,
//             self.to_vec(),
//             |x| filter(x, f);
//             Vec
//         )
//     }
//
//     fn take(&self, n: usize) -> Self {
//         dtype_match!(
//             self.dtype,
//             self.to_vec(),
//             |x| take(x, n);
//             Vec
//         )
//     }
//
//     fn skip(&self, n: usize) -> Self {
//         dtype_match!(
//             self.dtype,
//             self.to_vec(),
//             |x| skip(x, n);
//             Vec
//         )
//     }
//
//     fn sum(&self) -> Self::Scalar {
//         todo!()
//     }
//
//     fn prod(&self) -> Self::Scalar {
//         todo!()
//     }
// }

// =============================================================================
// Implementation for DataFrame
// =============================================================================

impl DataFrame {
    /// Declare new DataFrame with `Vec<Series>`
    pub fn new(v: Vec<Series>) -> Self {
        let ics = (0usize..v.len()).map(|x| x.to_string()).collect();

        Self { data: v, ics }
    }

    /// Check public metadata, unique headers, physical types, bitmap lengths
    /// and equal column lengths. An empty frame is valid.
    ///
    /// ```
    /// use peroxide::fuga::*;
    /// let df = DataFrame::new(vec![Series::new(vec![1]), Series::new(vec![2,3])]);
    /// assert!(!df.is_rectangular());
    /// assert!(df.validate().is_err());
    /// assert!(df.pad_nulls().validate().is_ok());
    /// assert_eq!(df.truncate_to_shortest().shape(), (1, 2));
    /// ```
    pub fn validate(&self) -> anyhow::Result<()> {
        self.validate_metadata()?;
        anyhow::ensure!(self.is_rectangular(), "Unequal column lengths");
        Ok(())
    }

    fn validate_metadata(&self) -> anyhow::Result<()> {
        anyhow::ensure!(
            self.ics.len() == self.data.len(),
            "Header count does not match columns"
        );
        let mut names = std::collections::HashSet::with_capacity(self.ncol());
        for (name, column) in self.ics.iter().zip(&self.data) {
            anyhow::ensure!(names.insert(name), "Duplicate column {:?}", name);
            let (dtype, len) = column.values.metadata();
            anyhow::ensure!(dtype == column.dtype, "Invalid dtype for {:?}", name);
            if let Some(bits) = &column.validity {
                anyhow::ensure!(bits.len == len, "Invalid bitmap length for {:?}", name);
            }
        }
        Ok(())
    }

    /// Whether all physical column lengths agree, independent of header validity.
    pub fn is_rectangular(&self) -> bool {
        self.data
            .windows(2)
            .all(|pair| pair[0].values.metadata().1 == pair[1].values.metadata().1)
    }

    /// Copy the frame, padding each short column to the longest with nulls.
    pub fn pad_nulls(&self) -> Self {
        let rows = self.nrow();
        self.map_columns(|column| {
            let mut out = column.clone();
            let len = out.len();
            if len < rows {
                out.values.resize(rows);
                if let Some(bits) = &mut out.validity {
                    bits.extend(rows);
                }
                for i in len..rows {
                    Validity::mark(&mut out.validity, rows, i);
                }
            }
            out
        })
    }

    /// Copy only rows present in every column. Existing nulls remain null.
    pub fn truncate_to_shortest(&self) -> Self {
        self.head(self.data.iter().map(Series::len).min().unwrap_or(0))
    }

    pub fn header(&self) -> &Vec<String> {
        &self.ics
    }

    pub fn header_mut(&mut self) -> &mut Vec<String> {
        &mut self.ics
    }

    /// Change header
    pub fn set_header(&mut self, new_header: Vec<&str>) {
        assert_eq!(self.ics.len(), new_header.len(), "Improper Header length!");
        self.ics = new_header.into_iter().map(|x| x.to_string()).collect();
    }

    /// Push new pair of head, Series to DataFrame
    pub fn push(&mut self, name: &str, series: Series) {
        if !self.ics.is_empty() {
            assert_eq!(
                self.ics.iter().find(|x| x.as_str() == name),
                None,
                "Repetitive index!"
            );
        }
        self.ics.push(name.to_string());
        self.data.push(series);
    }

    /// Extract specific row as DataFrame
    pub fn row(&self, i: usize) -> DataFrame {
        self.select_rows(&[i])
    }

    pub fn spread(&self) -> String {
        let r: usize = self
            .data
            .iter()
            .fold(0, |max_len, column| max(max_len, column.len()));
        let h = self.header();

        let mut result = String::new();

        if r > 100 {
            let lc1 = ((r as f64).log10() as usize) + 5;
            result.push_str(&tab("", lc1));

            let mut space_vec: Vec<usize> = vec![];
            for i in 0..self.data.len() {
                let v = &self[i];
                let mut space = 0usize;
                for j in 0..v.len().min(5) {
                    if let Some(elem) = v.get(j) {
                        set_space!(elem, space);
                    }
                }
                if v.len() >= r - 5 {
                    for j in v.len() - 5..v.len() {
                        if let Some(elem) = v.get(j) {
                            set_space!(elem, space);
                        }
                    }
                }
                space = max(space + 1, 5);
                let k = &h[i];
                if k.len() >= space {
                    space = k.len() + 1;
                }
                result.push_str(&tab(k, space));
                space_vec.push(space);
            }
            result.push('\n');

            for i in 0..5 {
                result.push_str(&tab(&format!("r[{}]", i), lc1));
                for j in 0..self.data.len() {
                    let v = &self[j];
                    let space = space_vec[j];
                    if i < v.len() {
                        let st = v
                            .get(i)
                            .map_or_else(|| "null".to_owned(), |elem| set_space!(elem));
                        result.push_str(&tab(&st, space));
                    } else {
                        result.push_str(&tab("", space));
                    }
                }
                result.push('\n');
            }
            result.push_str(&tab("...", lc1));
            for &space in space_vec.iter() {
                result.push_str(&tab("...", space));
            }
            result.push('\n');
            for i in r - 5..r {
                result.push_str(&tab(&format!("r[{}]", i), lc1));
                for j in 0..self.data.len() {
                    let v = &self[j];
                    let space = space_vec[j];
                    if i < v.len() {
                        let st = v
                            .get(i)
                            .map_or_else(|| "null".to_owned(), |elem| set_space!(elem));
                        result.push_str(&tab(&st, space));
                    } else {
                        result.push_str(&tab("", space));
                    }
                }
                if i == r - 1 {
                    break;
                }
                result.push('\n');
            }
            return result;
        }

        result.push_str(&tab("", 5));
        let mut space_vec: Vec<usize> = vec![];

        for i in 0..self.data.len() {
            let v = &self[i];
            let mut space = 0usize;
            for j in 0..v.len() {
                if let Some(elem) = v.get(j) {
                    set_space!(elem, space);
                }
            }
            space = max(space + 1, 5);
            let k = &h[i];
            if k.len() >= space {
                space = k.len() + 1;
            }
            result.push_str(&tab(k, space));
            space_vec.push(space);
        }
        result.push('\n');

        for i in 0..r {
            result.push_str(&tab(&format!("r[{}]", i), 5));
            for j in 0..self.data.len() {
                let v = &self[j];
                let space = space_vec[j];
                if i < v.len() {
                    let st = v
                        .get(i)
                        .map_or_else(|| "null".to_owned(), |elem| set_space!(elem));
                    result.push_str(&tab(&st, space));
                } else {
                    result.push_str(&tab("", space));
                }
            }
            if i == (r - 1) {
                break;
            }
            result.push('\n');
        }
        result
    }

    /// Type casting for DataFrame
    ///
    /// # Examples
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(vec![1i32, 2, 3, 4]);
    ///     let b = Series::new(vec![true, false, false, true]);
    ///     
    ///     let mut df = DataFrame::new(vec![a, b]);    // I32, Bool
    ///     df.as_types(vec![USIZE, U8]);               // USIZE, U8
    ///
    ///     let c = Series::new(vec![1usize, 2, 3, 4]);
    ///     let d = Series::new(vec![1u8, 0, 0, 1]);
    ///     let dg = DataFrame::new(vec![c, d]);
    ///
    ///     assert_eq!(df, dg);
    /// }
    /// ```
    pub fn as_types(&mut self, dtypes: Vec<DType>) {
        assert_eq!(
            self.data.len(),
            dtypes.len(),
            "Length of dtypes are not compatible with DataFrame"
        );
        for (series, dtype) in self.data.iter_mut().zip(dtypes) {
            series.as_type(dtype);
        }
    }

    /// Drop specific column by header
    ///
    /// # Examples
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(vec![1,2,3,4]);
    ///     let b = Series::new(vec![5,6,7,8]);
    ///
    ///     let mut df = DataFrame::new(vec![a.clone(), b]);
    ///     df.set_header(vec!["a", "b"]);
    ///
    ///     let mut dg = DataFrame::new(vec![a]);
    ///     dg.set_header(vec!["a"]);
    ///
    ///     df.drop("b");
    ///
    ///     assert_eq!(df, dg);
    /// }
    /// ```
    pub fn drop(&mut self, col_header: &str) {
        match self.ics.iter().position(|h| h == col_header) {
            Some(index) => {
                self.data.remove(index);
                self.ics.remove(index);
            }
            None => panic!("Can't drop header '{}'", col_header),
        }
    }

    /// Filter by present values only. Returns an error if a retained row
    /// is absent from another column; use `pad_nulls` to align first.
    pub fn filter_by<F>(&self, column: &str, predicate: F) -> anyhow::Result<DataFrame>
    where
        F: Fn(Scalar) -> bool,
    {
        let series = match self.ics.iter().position(|x| x.as_str() == column) {
            Some(i) => &self.data[i],
            None => anyhow::bail!("Column '{}' not found in DataFrame", column),
        };

        let mut indices = Vec::new();
        for i in 0..series.len() {
            if series.get(i).is_some_and(&predicate) {
                indices.push(i);
            }
        }

        if let Some(&last) = indices.last() {
            anyhow::ensure!(
                self.data.iter().all(|s| last < s.len()),
                "Selected row exceeds short column"
            );
        }
        Ok(self.select_rows(&indices))
    }

    /// Mask a rectangular frame with a boolean Series. Nulls act as false.
    pub fn mask(&self, mask: &Series) -> anyhow::Result<DataFrame> {
        anyhow::ensure!(
            self.is_rectangular(),
            "Mask requires a rectangular DataFrame"
        );
        if mask.len() != self.nrow() {
            anyhow::bail!(
                "Mask length ({}) does not match DataFrame row count ({})",
                mask.len(),
                self.nrow()
            );
        }

        if mask.dtype != DType::Bool {
            anyhow::bail!("Mask Series must be of type Bool, but got {}", mask.dtype);
        }

        let bool_mask: &[bool] = mask.values.raw();
        let ics: Vec<usize> = bool_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &b)| (b && !mask.is_null(i)).then_some(i))
            .collect();

        Ok(self.select_rows(&ics))
    }

    /// Select rows based on indices
    pub fn select_rows(&self, indices: &[usize]) -> DataFrame {
        self.map_columns(|series| series.select_indices(indices))
    }

    fn with_column_capacity(n: usize) -> Self {
        Self {
            data: Vec::with_capacity(n),
            ics: Vec::with_capacity(n),
        }
    }

    fn map_columns(&self, f: impl Fn(&Series) -> Series) -> Self {
        let mut result = Self::with_column_capacity(self.ncol());
        for (i, series) in self.data.iter().enumerate() {
            result.push(&self.ics[i], f(series));
        }
        result
    }

    // =========================================================================
    // Shape / Info
    // =========================================================================

    /// Number of rows (max column length)
    pub fn nrow(&self) -> usize {
        self.data.iter().fold(0, |acc, s| max(acc, s.len()))
    }

    /// Number of columns
    pub fn ncol(&self) -> usize {
        self.data.len()
    }

    /// Shape as (nrow, ncol)
    pub fn shape(&self) -> (usize, usize) {
        (self.nrow(), self.ncol())
    }

    /// DType of each column
    pub fn dtypes(&self) -> Vec<DType> {
        self.data.iter().map(|s| s.dtype).collect()
    }

    /// Check if the DataFrame has no columns or no rows
    pub fn is_empty(&self) -> bool {
        self.data.is_empty() || self.nrow() == 0
    }

    /// Check if the DataFrame contains a column with the given header
    pub fn contains(&self, col_header: &str) -> bool {
        self.ics.iter().any(|x| x.as_str() == col_header)
    }

    // =========================================================================
    // Row Operations
    // =========================================================================

    /// Return the first `n` rows
    pub fn head(&self, n: usize) -> DataFrame {
        self.slice(0, n)
    }

    /// Return the last `n` rows
    pub fn tail(&self, n: usize) -> DataFrame {
        let nrow = self.nrow();
        self.select_range(nrow.saturating_sub(n), nrow)
    }

    /// Select up to `length` rows from `offset`, clipped to the frame's row count.
    /// A nonempty selection must fit every column.
    pub fn slice(&self, offset: usize, length: usize) -> DataFrame {
        let nrow = self.nrow();
        let end = offset.saturating_add(length).min(nrow);
        self.select_range(offset, end)
    }

    fn select_range(&self, start: usize, end: usize) -> Self {
        // Empty selections are valid even beyond a shorter column's end.
        if start >= end {
            return self.select_rows(&[]);
        }
        self.map_columns(|series| {
            dtype_match!(series.dtype, series.values.raw(), |v| series.copy_range(v, start, end); Slice)
        })
    }

    // =========================================================================
    // Column Operations
    // =========================================================================

    /// Select specific columns by name, returning a new DataFrame
    ///
    /// Panics if any column name does not exist.
    pub fn select(&self, columns: &[&str]) -> DataFrame {
        let mut new_df = Self::with_column_capacity(columns.len());
        for &col in columns {
            let i = self
                .ics
                .iter()
                .position(|x| x.as_str() == col)
                .unwrap_or_else(|| panic!("Column '{}' not found in DataFrame", col));
            new_df.push(col, self.data[i].clone());
        }
        new_df
    }

    /// Rename a column in-place
    ///
    /// Panics if the old column name does not exist.
    pub fn rename(&mut self, old: &str, new: &str) {
        let i = self
            .ics
            .iter()
            .position(|x| x.as_str() == old)
            .unwrap_or_else(|| panic!("Column '{}' not found in DataFrame", old));
        self.ics[i] = new.to_string();
    }

    /// Return column names as `Vec<&str>`
    pub fn column_names(&self) -> Vec<&str> {
        self.ics.iter().map(|s| s.as_str()).collect()
    }

    /// Select columns whose dtype is in the given list
    pub fn select_dtypes(&self, dtypes: &[DType]) -> DataFrame {
        let mut new_df = DataFrame::new(vec![]);
        for (i, series) in self.data.iter().enumerate() {
            if dtypes.contains(&series.dtype) {
                new_df.push(&self.ics[i], series.clone());
            }
        }
        new_df
    }

    // =========================================================================
    // DataFrame-level Statistics
    // =========================================================================

    /// Compute descriptive statistics for numeric columns
    ///
    /// Returns a DataFrame with rows: count, mean, sd, min, max
    /// and one column per nonempty numeric column. Nulls do not count.
    /// All-null columns have count zero and null summaries.
    pub fn describe(&self) -> DataFrame {
        use crate::statistics::stat::Statistics;

        let stat_labels = ["count", "mean", "sd", "min", "max"];
        let mut result = DataFrame::new(vec![]);
        result.push(
            "stat",
            Series::new(
                stat_labels
                    .iter()
                    .map(|s| s.to_string())
                    .collect::<Vec<String>>(),
            ),
        );

        for (i, series) in self.data.iter().enumerate() {
            if let Ok(v) = series.stats_values() {
                if v.is_empty() {
                    if series.null_count() > 0 {
                        result.push(
                            &self.ics[i],
                            Series::from_options(vec![Some(0.), None, None, None, None]),
                        );
                    }
                    continue;
                }
                let count = v.len() as f64;
                let mean = v.mean();
                let sd = if v.len() > 1 { v.sd() } else { 0.0 };
                let (min_val, max_val) = v
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                        (lo.min(x), hi.max(x))
                    });
                result.push(
                    &self.ics[i],
                    Series::new(vec![count, mean, sd, min_val, max_val]),
                );
            }
        }

        result
    }

    /// Sum of each numeric column as a single-row DataFrame
    pub fn sum(&self) -> DataFrame {
        let mut result = DataFrame::new(vec![]);
        for (i, series) in self.data.iter().enumerate() {
            if let Ok(s) = series.sum() {
                result.push(&self.ics[i], Series::new(vec![s]));
            }
        }
        result
    }

    /// Mean of each numeric column as a single-row DataFrame
    pub fn mean(&self) -> DataFrame {
        let mut result = DataFrame::new(vec![]);
        for (i, series) in self.data.iter().enumerate() {
            if let Ok(m) = series.mean() {
                result.push(&self.ics[i], Series::new(vec![m]));
            } else if series.null_count() > 0
                && (series.dtype.is_integer() || matches!(series.dtype, F32 | F64))
            {
                result.push(&self.ics[i], Series::from_options(vec![None::<f64>]));
            }
        }
        result
    }
}

impl Index<&str> for DataFrame {
    type Output = Series;

    fn index(&self, index: &str) -> &Self::Output {
        let i = self.ics.iter().position(|x| x.as_str() == index).unwrap();
        &self.data[i]
    }
}

impl IndexMut<&str> for DataFrame {
    fn index_mut(&mut self, index: &str) -> &mut Self::Output {
        let i = self.ics.iter().position(|x| x.as_str() == index).unwrap();
        &mut self.data[i]
    }
}

impl Index<usize> for DataFrame {
    type Output = Series;

    fn index(&self, index: usize) -> &Self::Output {
        &self.data[index]
    }
}

impl IndexMut<usize> for DataFrame {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.data[index]
    }
}

impl fmt::Display for DataFrame {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.spread())
    }
}

// =============================================================================
// IO Implementations
// =============================================================================

/// CSV with a header and string-valued input. Empty fields (even quoted)
/// and missing trailing fields become null. Blank physical lines are skipped
/// by the CSV reader. Nulls and ragged tails write as empty fields, so an
/// empty string cannot round-trip distinctly from null. Extra fields,
/// duplicate headers and non-ASCII delimiters are errors.
///
/// ```no_run
/// use peroxide::fuga::*;
/// let df = DataFrame::read_csv("data.csv", ',').unwrap();
/// let cells = df[0].to_options::<String>();
/// ```
#[cfg(feature = "csv")]
pub trait WithCSV: Sized {
    fn write_csv(&self, file_path: &str) -> Result<(), Box<dyn Error>>;
    fn read_csv(file_path: &str, delimiter: char) -> Result<Self, Box<dyn Error>>;
}

#[cfg(feature = "csv")]
impl WithCSV for DataFrame {
    /// Write csv file
    fn write_csv(&self, file_path: &str) -> Result<(), Box<dyn Error>> {
        use std::fmt::Write;
        self.validate_metadata()?;
        let mut wtr = WriterBuilder::new().from_path(file_path)?;
        if self.ncol() == 0 {
            return Ok(());
        }
        wtr.write_record(self.header())?;
        let mut scratch = String::new();
        for i in 0..self.nrow() {
            for column in &self.data {
                if column.is_null(i) {
                    wtr.write_field("")?;
                } else if let DTypeArray::Str(strings) = &column.values {
                    wtr.write_field(strings.get(i).map_or("", String::as_str))?;
                } else {
                    scratch.clear();
                    dtype_match!(column.dtype, column.values.raw(), |values: &[_]| {
                        if let Some(value) = values.get(i) {
                            write!(scratch, "{}", value).unwrap();
                        }
                    }; Slice);
                    wtr.write_field(&scratch)?;
                }
            }
            wtr.write_record(None::<&str>)?;
        }
        wtr.flush()?;
        Ok(())
    }

    /// Read csv file with delimiter
    fn read_csv(file_path: &str, delimiter: char) -> Result<Self, Box<dyn Error>> {
        if !delimiter.is_ascii() {
            return Err("CSV delimiter must be ASCII".into());
        }
        let mut rdr = ReaderBuilder::new()
            .has_headers(true)
            .flexible(true)
            .delimiter(delimiter as u8)
            .from_path(file_path)?;

        let headers = rdr.headers()?;
        let mut result = DataFrame {
            ics: headers.iter().map(str::to_owned).collect(),
            data: (0..headers.len())
                .map(|_| Series::new(Vec::<String>::new()))
                .collect(),
        };
        result.validate()?;

        let mut record = csv::StringRecord::new();
        while rdr.read_record(&mut record)? {
            if record.len() > result.ncol() {
                return Err("CSV row has more fields than headers".into());
            }
            for (i, column) in result.data.iter_mut().enumerate() {
                let value = record.get(i).unwrap_or_default();
                column.push(value.to_owned());
                if value.is_empty() {
                    column.set_null(column.len() - 1);
                }
            }
        }

        Ok(result)
    }
}

/// To handle with NetCDF file format
#[cfg(feature = "nc")]
pub trait WithNetCDF: Sized {
    fn write_nc(&self, file_path: &str) -> Result<(), Box<dyn Error>>;
    fn read_nc(file_path: &str) -> Result<Self, Box<dyn Error>>;
    fn read_nc_by_header(file_path: &str, header: Vec<&str>) -> Result<Self, Box<dyn Error>>;
}

#[cfg(feature = "nc")]
impl WithNetCDF for DataFrame {
    /// write netcdf file
    fn write_nc(&self, file_path: &str) -> Result<(), Box<dyn Error>> {
        let mut f = netcdf::create(file_path)?;

        for (i, h) in self.header().iter().enumerate() {
            let dim_name = format!("{}th col", i);
            let v = &self[h.as_str()];
            let dim = v.len();
            f.add_dimension(&dim_name, dim)?;
            match v.dtype {
                dtype if dtype.is_numeric() => {
                    let vtype = dtype_to_vtype(dtype);
                    let var = &mut f.add_variable_with_type(
                        h,
                        &[&dim_name],
                        &VariableType::Basic(vtype),
                    )?;
                    dtype_match!(N; dtype, v.as_slice(), |values| {
                        var.put_values(values, None, None)
                    }; Slice)?;
                }
                Str => {
                    let var = &mut f.add_string_variable(h, &[&dim_name])?;
                    let v_s: &[String] = v.as_slice();
                    for (i, s) in v_s.iter().enumerate() {
                        var.put_string(s, Some(&[i]))?;
                    }
                }
                USIZE | ISIZE | Bool | Char => {
                    macro_rules! put_cast {
                        ($from:ty, $to:ty) => {{
                            let values: &[$from] = v.as_slice();
                            let data: Vec<_> = values.iter().map(|&x| x as $to).collect();
                            f.add_variable::<$to>(h, &[&dim_name])?
                                .put_values(&data, None, None)?;
                        }};
                    }
                    match v.dtype {
                        USIZE => put_cast!(usize, u64),
                        ISIZE => put_cast!(isize, i64),
                        Bool => put_cast!(bool, u8),
                        Char => put_cast!(char, u8),
                        _ => unreachable!(),
                    }
                }
                _ => unreachable!(),
            }
        }

        Ok(())
    }

    /// Read netcdf to DataFrame
    fn read_nc(file_path: &str) -> Result<Self, Box<dyn Error>> {
        let f = netcdf::open(file_path)?;
        let mut df = DataFrame::new(vec![]);
        for v in f.variables() {
            let h = v.name();
            df.push(&h, nc_read_column(&v)?);
        }
        Ok(df)
    }

    /// Read netcdf to DataFrame with specific header
    ///
    /// # Example
    ///
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() -> Result<(), Box<dyn Error>> {
    ///     let mut df = DataFrame::new(vec![]);
    ///     df.push("a", Series::new(vec![1,2,3,4]));
    ///     df.push("b", Series::new(vec!['a', 'b', 'c', 'd']));
    ///     df.push("c", Series::new(c!(0.1, 0.2, 0.3, 0.4)));
    ///     df.write_nc("example_data/doc_nc2.nc")?;
    ///
    ///     let dg = DataFrame::read_nc_by_header("example_data/doc_nc2.nc", vec!["a", "c"])?;
    ///
    ///     df.drop("b");
    ///
    ///     assert_eq!(df, dg);
    ///     
    ///     Ok(())
    /// }
    /// ```
    fn read_nc_by_header(file_path: &str, header: Vec<&str>) -> Result<Self, Box<dyn Error>> {
        let f = netcdf::open(file_path)?;
        let mut df = DataFrame::new(vec![]);
        for h in header {
            let v = match f.variable(h) {
                Some(val) => val,
                None => panic!("There are no corresponding values"),
            };
            df.push(&h, nc_read_column(&v)?);
        }
        Ok(df)
    }
}

/// To handle parquet format
#[cfg(feature = "parquet")]
pub trait WithParquet {
    fn write_parquet(
        &self,
        file_path: &str,
        compression: Compression,
    ) -> Result<(), Box<dyn Error>>;
    fn read_parquet(file_path: &str) -> Result<Self, Box<dyn Error>>
    where
        Self: Sized;
    // fn read_parquet_by_header(file_path: &str, header: Vec<&str>) -> Result<Self, Box<dyn Error>> where Self: Sized;
}

#[cfg(feature = "parquet")]
fn append_arrow_column(columns: &mut IndexMap<String, Series>, name: &str, array: &ArrayRef) {
    macro_rules! append {
        ($variant:ident, $ty:ty, |$src:ident, $dst:ident| $body:expr) => {{
            let $src = array.as_any().downcast_ref::<$ty>().unwrap();
            let column = match columns.get_mut(name) {
                Some(column) => column,
                None => columns.entry(name.to_owned()).or_insert_with(|| Series {
                    dtype: $variant,
                    values: DTypeArray::$variant(Vec::with_capacity(array.len())),
                    validity: None,
                }),
            };
            let DTypeArray::$variant($dst) = &mut column.values else {
                panic!("Can't convert to {:?} vector", $variant);
            };
            $body
        }};
    }
    macro_rules! primitive {
        ($variant:ident, $ty:ty) => {
            append!($variant, PrimitiveArray<$ty>, |src, dst| dst
                .extend_from_slice(src.values()))
        };
    }

    // As before, numeric and boolean columns retain physical null slots;
    // strings skip nulls but retain empty strings.
    match array.data_type() {
        DataType::UInt8 => primitive!(U8, UInt8Type),
        DataType::UInt16 => primitive!(U16, UInt16Type),
        DataType::UInt32 => primitive!(U32, UInt32Type),
        DataType::UInt64 => primitive!(U64, UInt64Type),
        DataType::Int8 => primitive!(I8, Int8Type),
        DataType::Int16 => primitive!(I16, Int16Type),
        DataType::Int32 => primitive!(I32, Int32Type),
        DataType::Int64 => primitive!(I64, Int64Type),
        DataType::Float32 => primitive!(F32, Float32Type),
        DataType::Float64 => primitive!(F64, Float64Type),
        DataType::Boolean => append!(Bool, BooleanArray, |src, dst| dst
            .extend(src.values().iter())),
        DataType::Utf8 => append!(Str, StringArray, |src, dst| {
            dst.reserve(src.len() - src.null_count());
            dst.extend(src.iter().flatten().map(str::to_owned));
        }),
        _ => unimplemented!(),
    }
}

#[cfg(feature = "parquet")]
impl WithParquet for DataFrame {
    /// Write DataFrame to parquet
    fn write_parquet(
        &self,
        file_path: &str,
        compression: Compression,
    ) -> Result<(), Box<dyn Error>> {
        let rows = self.nrow();
        let columns: Vec<_> = self.header().iter().map(|h| &self[h.as_str()]).collect();
        let fields = self
            .header()
            .iter()
            .zip(&columns)
            .map(|(h, v)| Field::new(h, dtype_to_arrow(v.dtype), false))
            .collect::<Vec<_>>();
        let schema = Arc::new(Schema::new(fields));
        let parquet_schema = ArrowSchemaConverter::new()
            .convert(&schema)
            .map_err(|e| format!("Failed to convert schema: {}", e))?;
        let writer_properties = WriterProperties::builder()
            .set_compression(compression)
            .build();
        let props = Arc::new(writer_properties);

        let col_writers = get_column_writers(&parquet_schema, &props, &schema)?;
        let root_schema = parquet_schema.root_schema_ptr();
        let output_file = std::fs::File::create(file_path)?;
        let mut writer = SerializedFileWriter::new(output_file, root_schema, props)?;
        let mut row_group_writer: SerializedRowGroupWriter<'_, _> = writer.next_row_group()?;

        // All supported fields are flat. Bound concurrent Arrow buffers and
        // compressed chunks, and append in schema order regardless of completion.
        let mut jobs = col_writers
            .into_iter()
            .zip(&schema.fields)
            .zip(columns)
            .map(|((mut writer, field), series)| {
                move || {
                    let array = arrow_column(series, rows);
                    for leaf in compute_leaves(field, &array)? {
                        writer.write(&leaf)?;
                    }
                    writer.close()
                }
            });
        while let Some(first) = jobs.next() {
            if rows < 8192 || jobs.len() == 0 {
                first()?.append_to_row_group(&mut row_group_writer)?;
                continue;
            }
            std::thread::scope(|scope| -> parquet::errors::Result<()> {
                let handles: Vec<_> = jobs.by_ref().take(3).map(|job| scope.spawn(job)).collect();
                first()?.append_to_row_group(&mut row_group_writer)?;
                for handle in handles {
                    handle
                        .join()
                        .unwrap()?
                        .append_to_row_group(&mut row_group_writer)?;
                }
                Ok(())
            })?;
        }
        row_group_writer.close()?;
        writer.close()?;

        Ok(())
    }

    /// Read parquet to DataFrame
    fn read_parquet(file_path: &str) -> Result<Self, Box<dyn Error>>
    where
        Self: Sized,
    {
        let file = std::fs::File::open(file_path)?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        let fields = builder.schema().fields.clone();
        let reader = builder.with_batch_size(16_384).build()?;
        let mut columns = IndexMap::with_capacity(fields.len());
        for batch in reader {
            let batch = batch?;
            for (field, array) in fields.iter().zip(batch.columns()) {
                append_arrow_column(&mut columns, field.name(), array);
            }
        }
        let (ics, data) = columns.into_iter().unzip();
        Ok(DataFrame { data, ics })
    }
}

mod keys;
pub use self::keys::RankMethod;

#[cfg(feature = "hdf5")]
pub(crate) static NETCDF_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
#[cfg(feature = "hdf5")]
mod hdf5_io;
