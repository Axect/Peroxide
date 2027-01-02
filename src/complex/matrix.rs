use std::{
    cmp::{max, min},
    fmt,
    ops::{Add, Div, Index, IndexMut, Mul, Neg, Sub},
};

use anyhow::{bail, Result};
use matrixmultiply::CGemmOption;
use num_complex::Complex;
use num_traits::{One, Zero};
use peroxide_num::{ExpLogOps, PowOps, TrigOps};

#[cfg(feature = "O3")]
use crate::traits::matrix::UPLO;
use crate::{
    complex::C64,
    structure::matrix::{matrix, max_abs_sum, Matrix, MatrixIter, Shape},
    traits::fp::{FPMatrix, FPVector},
    traits::general::Algorithm,
    traits::math::{InnerProduct, LinearOp, MatrixProduct, Norm, Normed, Vector},
    traits::matrix::{Form, LinearAlgebra, MatrixTrait, SolveKind, PQLU, QR, SVD, WAZD},
    traits::mutable::MutMatrix,
    util::low_level::swap_vec_ptr,
    util::non_macro::ConcatenateError,
    util::useful::{nearly_eq, tab},
};

/// R-like complex matrix structure
///
/// The fields are private to protect the invariant `data.len() == row * col`,
/// which the internal unsafe code relies on. Construct complex matrices with
/// [`cmatrix`] and friends, and read the dimensions back with
/// [`ComplexMatrix::nrow`], [`ComplexMatrix::ncol`], and
/// [`ComplexMatrix::layout`].
///
/// # Examples
///
/// ```rust
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::cmatrix;
///
/// let v1 = cmatrix(vec![
///     C64::new(1f64, 1f64),
///     C64::new(2f64, 2f64),
///     C64::new(3f64, 3f64),
///     C64::new(4f64, 4f64),
/// ], 2, 2, Row); // [[1+1i,2+2i],[3+3i,4+4i]]
/// assert_eq!(v1.nrow(), 2);
/// assert_eq!(v1.ncol(), 2);
/// ```
#[derive(Debug, Clone, Default)]
pub struct ComplexMatrix {
    pub(crate) data: Vec<C64>,
    pub(crate) row: usize,
    pub(crate) col: usize,
    pub(crate) shape: Shape,
}

impl<'a> IntoIterator for &'a ComplexMatrix {
    type Item = &'a C64;
    type IntoIter = MatrixIter<'a, C64>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// Row by row, like [`ComplexMatrix::iter`]
impl IntoIterator for ComplexMatrix {
    type Item = C64;
    type IntoIter = std::vec::IntoIter<C64>;

    fn into_iter(self) -> Self::IntoIter {
        if self.shape == Shape::Row || self.data.is_empty() {
            self.data.into_iter()
        } else {
            self.change_shape().data.into_iter()
        }
    }
}

impl ComplexMatrix {
    /// Number of rows
    pub fn nrow(&self) -> usize {
        self.row
    }

    /// Number of columns
    pub fn ncol(&self) -> usize {
        self.col
    }

    /// Storage order of the underlying buffer (row-major or column-major)
    pub fn layout(&self) -> Shape {
        self.shape
    }

    /// Consume the matrix and return the underlying buffer in storage order
    pub fn into_vec(self) -> Vec<C64> {
        self.data
    }

    /// Trace of a square complex matrix (sum of the diagonal entries)
    ///
    /// # Panics
    /// Panics if the matrix is not square.
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::cmatrix;
    ///
    /// let a = cmatrix(vec![
    ///     C64::new(1f64, 1f64),
    ///     C64::new(2f64, 2f64),
    ///     C64::new(3f64, 3f64),
    ///     C64::new(4f64, -1f64),
    /// ], 2, 2, Row);
    /// assert_eq!(a.trace(), C64::new(5f64, 0f64));
    /// ```
    pub fn trace(&self) -> C64 {
        let n = self.row;
        assert_eq!(n, self.col);
        (0..n).map(|i| self.data[i * (n + 1)]).sum()
    }

    /// Matrix exponential
    ///
    /// It is computed by scaling and squaring with Padé approximants. For the exponential of
    /// each element, use `exp` of [`ExpLogOps`].
    ///
    /// A matrix with a huge norm needs many squarings, which can make the result inaccurate if the
    /// scales in the matrix differ greatly. For triangular matrices, the diagonal is recomputed from
    /// the exponential of a scalar at each squaring.
    ///
    /// # Panics
    /// Panics if the matrix is not square, or contains NaN or infinity.
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::cmatrix;
    ///
    /// // exp(-i t X) = cos(t) I - i sin(t) X for the Pauli matrix X
    /// let t = 0.5f64;
    /// let (o, x) = (C64::new(0f64, 0f64), C64::new(0f64, -t));
    /// let u = cmatrix(vec![o, x, x, o], 2, 2, Row).expm();
    /// assert!((u[(0, 0)] - C64::new(t.cos(), 0f64)).norm() < 1e-15);
    /// assert!((u[(0, 1)] - C64::new(0f64, -t.sin())).norm() < 1e-15);
    /// ```
    pub fn expm(&self) -> Self {
        crate::numerical::expm::expm(self, C64::norm, C64::exp, |a, b| a * b)
    }

    /// Iterator over the elements, row by row
    ///
    /// The order doesn't depend on the layout. To visit the elements in storage order, use
    /// [`as_slice`](MatrixTrait::as_slice) or [`as_mut_slice`](MatrixTrait::as_mut_slice).
    pub fn iter(&self) -> MatrixIter<'_, C64> {
        MatrixIter::new(&self.data, self.row, self.col, self.shape)
    }

    /// Hermitian conjugate (conjugate transpose)
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::cmatrix;
    ///
    /// let a = cmatrix(vec![
    ///     C64::new(1f64, 1f64),
    ///     C64::new(2f64, -1f64),
    ///     C64::new(0f64, 2f64),
    ///     C64::new(3f64, 0f64),
    /// ], 2, 2, Row);
    /// let ah = a.h();
    /// assert_eq!(ah[(0, 1)], C64::new(0f64, -2f64));
    /// assert_eq!(ah[(1, 0)], C64::new(2f64, 1f64));
    /// ```
    pub fn h(&self) -> Self {
        let mut m = self.transpose();
        for x in m.as_mut_slice() {
            *x = x.conj();
        }
        m
    }

    /// Real part as a real matrix
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::cmatrix;
    ///
    /// let a = cmatrix(vec![C64::new(1f64, 2f64), C64::new(3f64, 4f64)], 1, 2, Row);
    /// assert_eq!(a.real()[(0, 1)], 3f64);
    /// ```
    pub fn real(&self) -> Matrix {
        matrix(
            self.data.iter().map(|c| c.re).collect::<Vec<f64>>(),
            self.row,
            self.col,
            self.shape,
        )
    }

    /// Imaginary part as a real matrix
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::cmatrix;
    ///
    /// let a = cmatrix(vec![C64::new(1f64, 2f64), C64::new(3f64, 4f64)], 1, 2, Row);
    /// assert_eq!(a.imag()[(0, 1)], 4f64);
    /// ```
    pub fn imag(&self) -> Matrix {
        matrix(
            self.data.iter().map(|c| c.im).collect::<Vec<f64>>(),
            self.row,
            self.col,
            self.shape,
        )
    }

    /// Elements of column `j` from top to bottom (`j < self.col`)
    fn col_iter(&self, j: usize) -> impl Iterator<Item = C64> + '_ {
        let (start, step) = match self.shape {
            Shape::Row => (j, self.col),
            Shape::Col => (j * self.row, 1),
        };
        self.data
            .iter()
            .skip(start)
            .step_by(step)
            .take(self.row)
            .copied()
    }

    /// Elements of row `i` from left to right (`i < self.row`)
    fn row_iter(&self, i: usize) -> impl Iterator<Item = C64> + '_ {
        let (start, step) = match self.shape {
            Shape::Row => (i * self.col, 1),
            Shape::Col => (i, self.row),
        };
        self.data
            .iter()
            .skip(start)
            .step_by(step)
            .take(self.col)
            .copied()
    }

    /// Apply `f(lhs[(i, j)], rhs[(i, j)])` over every element in `self`'s storage order
    ///
    /// # Panics
    /// Panics if the dimensions differ.
    fn zip_assign(&mut self, rhs: &ComplexMatrix, f: impl Fn(&mut C64, C64)) {
        assert_eq!(self.row, rhs.row);
        assert_eq!(self.col, rhs.col);
        if self.shape == rhs.shape {
            for (x, &y) in self.data.iter_mut().zip(&rhs.data) {
                f(x, y);
            }
        } else if !self.data.is_empty() {
            // `self` stores `outer` lines of length `inner`; `rhs` stores the transposed order.
            let (outer, inner) = match self.shape {
                Shape::Row => (self.row, self.col),
                Shape::Col => (self.col, self.row),
            };
            for (i, line) in self.data.chunks_exact_mut(inner).enumerate() {
                for (j, x) in line.iter_mut().enumerate() {
                    f(x, rhs.data[j * outer + i]);
                }
            }
        }
    }
}

// =============================================================================
// Various complex matrix constructor
// =============================================================================

/// R-like complex matrix constructor
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::cmatrix;
///
///  let a = cmatrix(vec![C64::new(1f64, 1f64),
///                    C64::new(2f64, 2f64),
///                    C64::new(3f64, 3f64),
///                    C64::new(4f64, 4f64)],
///                 2, 2, Row
///  );
///  a.ncol().print(); // Print number of columns
/// ```
pub fn cmatrix<T>(v: Vec<T>, r: usize, c: usize, shape: Shape) -> ComplexMatrix
where
    T: Into<C64>,
{
    let data = v.into_iter().map(|t| t.into()).collect::<Vec<C64>>();
    // `checked_mul`: a wrapped product must not pass the check in release builds
    assert_eq!(
        Some(data.len()),
        r.checked_mul(c),
        "cmatrix: data length ({}) does not match row * col ({} * {})",
        data.len(),
        r,
        c
    );
    ComplexMatrix {
        data,
        row: r,
        col: c,
        shape,
    }
}

/// R-like complex matrix constructor (Explicit ver.)
pub fn r_cmatrix<T>(v: Vec<T>, r: usize, c: usize, shape: Shape) -> ComplexMatrix
where
    T: Into<C64>,
{
    cmatrix(v, r, c, shape)
}

/// Python-like complex matrix constructor
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let a = py_cmatrix(vec![vec![C64::new(1f64, 1f64),
///                                      C64::new(2f64, 2f64)],
///                                 vec![C64::new(3f64, 3f64),
///                                      C64::new(4f64, 4f64)]
///  ]);
///  let b = cmatrix(vec![C64::new(1f64, 1f64),
///                              C64::new(2f64, 2f64),
///                              C64::new(3f64, 3f64),
///                              C64::new(4f64, 4f64)],
///                          2, 2, Row
///  );
///  assert_eq!(a, b);
/// ```
pub fn py_cmatrix<T>(v: Vec<Vec<T>>) -> ComplexMatrix
where
    T: Into<C64> + Copy,
{
    let r = v.len();
    let c = v[0].len();
    let data: Vec<T> = v.into_iter().flatten().collect();
    cmatrix(data, r, c, Shape::Row)
}

/// Matlab-like matrix constructor
///
/// Note that the entries to the `ml_cmatrix`
/// needs to be in the `a+bi` format
/// without any spaces between the real and imaginary
/// parts of the Complex number.
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let a = ml_cmatrix("1.0+1.0i 2.0+2.0i;
///                             3.0+3.0i 4.0+4.0i");
///  let b = cmatrix(vec![C64::new(1f64, 1f64),
///                              C64::new(2f64, 2f64),
///                              C64::new(3f64, 3f64),
///                              C64::new(4f64, 4f64)],
///                          2, 2, Row
///  );
///  assert_eq!(a, b);
/// ```
pub fn ml_cmatrix(s: &str) -> ComplexMatrix {
    let str_row = s.split(";").collect::<Vec<&str>>();
    let r = str_row.len();
    let str_data = str_row
        .iter()
        .map(|x| x.trim().split(" ").collect::<Vec<&str>>())
        .collect::<Vec<Vec<&str>>>();
    let c = str_data[0].len();
    let data = str_data
        .iter()
        .flat_map(|t| {
            t.iter()
                .map(|x| x.parse::<C64>().unwrap())
                .collect::<Vec<C64>>()
        })
        .collect::<Vec<C64>>();

    cmatrix(data, r, c, Shape::Row)
}

///  Pretty Print
impl fmt::Display for ComplexMatrix {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.spread())
    }
}

/// PartialEq implements
impl PartialEq for ComplexMatrix {
    fn eq(&self, other: &ComplexMatrix) -> bool {
        if self.shape() != other.shape() {
            return false;
        }
        if self.shape == other.shape {
            self.data
                .iter()
                .zip(&other.data)
                .all(|(x, y)| nearly_eq(x.re, y.re) && nearly_eq(x.im, y.im))
        } else {
            self.iter()
                .zip(other.iter())
                .all(|(x, y)| nearly_eq(x.re, y.re) && nearly_eq(x.im, y.im))
        }
    }
}

impl MatrixTrait for ComplexMatrix {
    type Scalar = C64;

    /// Raw pointer for `self.data`
    fn ptr(&self) -> *const C64 {
        self.data.as_ptr()
    }

    /// Raw mutable pointer for `self.data`
    fn mut_ptr(&mut self) -> *mut C64 {
        self.data.as_mut_ptr()
    }

    /// Slice of `self.data`
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    /// let a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                             C64::new(2f64, 2f64),
    ///                             C64::new(3f64, 3f64),
    ///                             C64::new(4f64, 4f64)],
    ///                             2, 2, Row
    ///     );
    /// let b = a.as_slice();
    /// assert_eq!(b, &[C64::new(1f64, 1f64),
    ///                 C64::new(2f64, 2f64),
    ///                 C64::new(3f64, 3f64),
    ///                 C64::new(4f64, 4f64)]);
    /// ```
    fn as_slice(&self) -> &[C64] {
        &self.data[..]
    }

    /// Mutable slice of `self.data`
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    /// let mut a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                                 C64::new(2f64, 2f64),
    ///                                 C64::new(3f64, 3f64),
    ///                                 C64::new(4f64, 4f64)],
    ///                             2, 2, Row
    ///     );
    /// let mut b = a.as_mut_slice();
    /// b[1] = C64::new(5f64, 5f64);
    /// assert_eq!(b, &[C64::new(1f64, 1f64),
    ///                 C64::new(5f64, 5f64),
    ///                 C64::new(3f64, 3f64),
    ///                 C64::new(4f64, 4f64)]);
    /// assert_eq!(a, cmatrix(vec![C64::new(1f64, 1f64),
    ///                                   C64::new(5f64, 5f64),
    ///                                   C64::new(3f64, 3f64),
    ///                                   C64::new(4f64, 4f64)],
    ///                               2, 2, Row));
    /// ```
    fn as_mut_slice(&mut self) -> &mut [C64] {
        &mut self.data[..]
    }

    /// Change Bindings
    ///
    /// `Row` -> `Col` or `Col` -> `Row`
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    /// let mut a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                                 C64::new(2f64, 2f64),
    ///                                 C64::new(3f64, 3f64),
    ///                                 C64::new(4f64, 4f64)],
    ///                             2, 2, Row
    ///     );
    /// assert_eq!(a.layout(), Row);
    /// let b = a.change_shape();
    /// assert_eq!(b.layout(), Col);
    /// ```
    fn change_shape(&self) -> Self {
        let (outer, inner, shape) = match self.shape {
            Shape::Row => (self.row, self.col, Shape::Col),
            Shape::Col => (self.col, self.row, Shape::Row),
        };
        Self {
            data: crate::structure::matrix::reorder(&self.data, outer, inner),
            row: self.row,
            col: self.col,
            shape,
        }
    }

    /// Change Bindings Mutably
    ///
    /// `Row` -> `Col` or `Col` -> `Row`
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    /// let mut a = cmatrix(vec![
    ///         C64::new(1f64, 1f64),
    ///         C64::new(2f64, 2f64),
    ///         C64::new(3f64, 3f64),
    ///         C64::new(4f64, 4f64)
    ///     ],
    ///     2, 2, Row
    /// );
    /// assert_eq!(a.layout(), Row);
    /// a.change_shape_mut();
    /// assert_eq!(a.layout(), Col);
    /// ```
    fn change_shape_mut(&mut self) {
        if self.row == self.col {
            crate::structure::matrix::reorder_square(&mut self.data, self.row);
        } else if self.row.min(self.col) > 1 {
            *self = self.change_shape();
            return;
        }
        self.shape = if self.shape == Shape::Row {
            Shape::Col
        } else {
            Shape::Row
        };
    }

    /// Spread data(1D vector) to 2D formatted String
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    /// let a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                                 C64::new(2f64, 2f64),
    ///                                 C64::new(3f64, 3f64),
    ///                                 C64::new(4f64, 4f64)],
    ///                             2, 2, Row
    ///     );
    /// println!("{}", a.spread()); // same as println!("{}", a);
    /// // Result:
    /// //       c[0]    c[1]
    /// // r[0]  1+1i    3+3i
    /// // r[1]  2+2i    4+4i
    /// ```
    fn spread(&self) -> String {
        assert_eq!(self.row * self.col, self.data.len());
        let r = self.row;
        let c = self.col;
        let mut key_row = 20usize;
        let mut key_col = 20usize;

        if r > 100 || c > 100 || (r > 20 && c > 20) {
            let part = if r <= 10 {
                key_row = r;
                key_col = 100;
                self.take_col(100)
            } else if c <= 10 {
                key_row = 100;
                key_col = c;
                self.take_row(100)
            } else {
                self.take_row(20).take_col(20)
            };
            return format!(
                "Result is too large to print - {}x{}\n only print {}x{} parts:\n{}",
                self.row,
                self.col,
                key_row,
                key_col,
                part.spread()
            );
        }

        // Find maximum length of data
        let sample = self.data.clone();
        let mut space: usize = sample
            .into_iter()
            .map(
                |x| min(format!("{:.4}", x).len(), x.to_string().len()), // Choose minimum of approx vs normal
            )
            .fold(0, max)
            + 1;

        if space < 5 {
            space = 5;
        }

        let mut result = String::new();

        result.push_str(&tab("", 5));
        for i in 0..c {
            result.push_str(&tab(&format!("c[{}]", i), space)); // Header
        }
        result.push('\n');

        for i in 0..r {
            result.push_str(&tab(&format!("r[{}]", i), 5));
            for j in 0..c {
                let st1 = format!("{:.4}", self[(i, j)]); // Round at fourth position
                let st2 = self[(i, j)].to_string(); // Normal string
                let mut st = st2.clone();

                // Select more small thing
                if st1.len() < st2.len() {
                    st = st1;
                }

                result.push_str(&tab(&st, space));
            }
            if i == (r - 1) {
                break;
            }
            result.push('\n');
        }

        result
    }

    /// Extract Column
    ///
    /// # Examples
    /// ```rust
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                          C64::new(2f64, 2f64),
    ///                          C64::new(3f64, 3f64),
    ///                          C64::new(4f64, 4f64)],
    ///                          2, 2, Row
    ///      );
    ///  assert_eq!(a.col(0), vec![C64::new(1f64, 1f64), C64::new(3f64, 3f64)]);
    /// ```
    fn col(&self, index: usize) -> Vec<C64> {
        assert!(index < self.col);
        match self.shape {
            Shape::Col => self.data[index * self.row..(index + 1) * self.row].to_vec(),
            Shape::Row => self.col_iter(index).collect(),
        }
    }

    /// Extract Row
    ///
    /// # Examples
    /// ```rust
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                          C64::new(2f64, 2f64),
    ///                          C64::new(3f64, 3f64),
    ///                          C64::new(4f64, 4f64)],
    ///                          2, 2, Row
    ///      );
    ///  assert_eq!(a.row(0), vec![C64::new(1f64, 1f64), C64::new(2f64, 2f64)]);
    /// ```
    fn row(&self, index: usize) -> Vec<C64> {
        assert!(index < self.row);
        match self.shape {
            Shape::Row => self.data[index * self.col..(index + 1) * self.col].to_vec(),
            Shape::Col => self.row_iter(index).collect(),
        }
    }

    /// Extract diagonal components
    ///
    /// # Examples
    /// ```rust
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                              C64::new(2f64, 2f64),
    ///                              C64::new(3f64, 3f64),
    ///                              C64::new(4f64, 4f64)],
    ///                          2, 2, Row
    ///       );
    ///  assert_eq!(a.diag(), vec![C64::new(1f64, 1f64) ,C64::new(4f64, 4f64)]);
    /// ```
    fn diag(&self) -> Vec<C64> {
        let n = self.row;
        assert_eq!(n, self.col);
        (0..n).map(|i| self.data[i * (n + 1)]).collect()
    }

    /// Transpose
    ///
    /// # Examples
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    /// let a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                             C64::new(2f64, 2f64),
    ///                             C64::new(3f64, 3f64),
    ///                             C64::new(4f64, 4f64)],
    ///                             2, 2, Row
    ///     );
    /// let a_t = cmatrix(vec![C64::new(1f64, 1f64),
    ///                               C64::new(2f64, 2f64),
    ///                               C64::new(3f64, 3f64),
    ///                               C64::new(4f64, 4f64)],
    ///                             2, 2, Col
    ///     );
    ///
    /// assert_eq!(a.transpose(), a_t);
    /// ```
    fn transpose(&self) -> Self {
        Self {
            data: self.data.clone(),
            row: self.col,
            col: self.row,
            shape: if self.shape == Shape::Row {
                Shape::Col
            } else {
                Shape::Row
            },
        }
    }

    /// Substitute Col
    #[inline]
    fn subs_col(&mut self, idx: usize, v: &[C64]) {
        let r = self.row;
        if r == 0 {
            return;
        }
        assert!(idx < self.col, "Index out of range");
        let v = &v[..r];
        match self.shape {
            Shape::Col => self.data[idx * r..(idx + 1) * r].copy_from_slice(v),
            Shape::Row => {
                let c = self.col;
                for (x, &y) in self.data[idx..].iter_mut().step_by(c).zip(v) {
                    *x = y;
                }
            }
        }
    }

    /// Substitute Row
    #[inline]
    fn subs_row(&mut self, idx: usize, v: &[C64]) {
        let c = self.col;
        if c == 0 {
            return;
        }
        assert!(idx < self.row, "Index out of range");
        let v = &v[..c];
        match self.shape {
            Shape::Row => self.data[idx * c..(idx + 1) * c].copy_from_slice(v),
            Shape::Col => {
                let r = self.row;
                for (x, &y) in self.data[idx..].iter_mut().step_by(r).zip(v) {
                    *x = y;
                }
            }
        }
    }

    /// From index operations
    fn from_index<F, G>(f: F, size: (usize, usize)) -> ComplexMatrix
    where
        F: Fn(usize, usize) -> G + Copy,
        G: Into<C64>,
    {
        let row = size.0;
        let col = size.1;

        let mut mat = cmatrix(vec![Complex::zero(); row * col], row, col, Shape::Row);

        for i in 0..row {
            for j in 0..col {
                mat[(i, j)] = f(i, j).into();
            }
        }
        mat
    }

    /// Matrix to `Vec<Vec<C64>>`
    ///
    /// To send `Matrix` to `inline-python`
    fn to_vec(&self) -> Vec<Vec<C64>> {
        let mut result = vec![vec![Complex::zero(); self.col]; self.row];
        for (i, slot) in result.iter_mut().enumerate().take(self.row) {
            *slot = self.row(i);
        }
        result
    }

    fn to_diag(&self) -> ComplexMatrix {
        assert_eq!(self.row, self.col, "Should be square matrix");
        let mut result = cmatrix(
            vec![Complex::zero(); self.row * self.col],
            self.row,
            self.col,
            Shape::Row,
        );
        let diag = self.diag();
        for i in 0..self.row {
            result[(i, i)] = diag[i];
        }
        result
    }

    /// Submatrix
    ///
    /// # Description
    /// Return below elements of complex matrix to a new complex matrix
    ///
    /// $$
    /// \begin{pmatrix}
    /// \\ddots & & & & \\\\
    ///   & start & \\cdots & end.1 & \\\\
    ///   & \\vdots & \\ddots & \\vdots & \\\\
    ///   & end.0 & \\cdots & end & \\\\
    ///   & & & & \\ddots
    /// \end{pmatrix}
    /// $$
    ///
    /// # Examples
    /// ```rust
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let a = ml_cmatrix("1.0+1.0i 2.0+2.0i 3.0+3.0i;
    ///                             4.0+4.0i 5.0+5.0i 6.0+6.0i;
    ///                             7.0+7.0i 8.0+8.0i 9.0+9.0i");
    ///  let b = cmatrix(vec![C64::new(5f64, 5f64),
    ///                              C64::new(6f64, 6f64),
    ///                              C64::new(8f64, 8f64),
    ///                              C64::new(9f64, 9f64)],
    ///                          2, 2, Row
    ///  );
    ///  let c = a.submat((1, 1), (2, 2));
    ///  assert_eq!(b, c);
    /// ```
    fn submat(&self, start: (usize, usize), end: (usize, usize)) -> ComplexMatrix {
        let row = end.0 - start.0 + 1;
        let col = end.1 - start.1 + 1;
        let mut result = cmatrix(vec![Complex::zero(); row * col], row, col, self.shape);
        for i in 0..row {
            for j in 0..col {
                result[(i, j)] = self[(start.0 + i, start.1 + j)];
            }
        }
        result
    }

    /// Substitute complex matrix to specific position
    ///
    /// # Description
    /// Substitute below elements of complex matrix
    ///
    /// $$
    /// \begin{pmatrix}
    /// \\ddots & & & & \\\\
    ///   & start & \\cdots & end.1 & \\\\
    ///   & \\vdots & \\ddots & \\vdots & \\\\
    ///   & end.0 & \\cdots & end & \\\\
    ///   & & & & \\ddots
    /// \end{pmatrix}
    /// $$
    ///
    /// # Examples
    /// ```
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let mut a = ml_cmatrix("1.0+1.0i 2.0+2.0i 3.0+3.0i;
    ///                             4.0+4.0i 5.0+5.0i 6.0+6.0i;
    ///                             7.0+7.0i 8.0+8.0i 9.0+9.0i");
    ///  let b = cmatrix(vec![C64::new(1f64, 1f64),
    ///                              C64::new(2f64, 2f64),
    ///                              C64::new(3f64, 3f64),
    ///                              C64::new(4f64, 4f64)],
    ///                          2, 2, Row);
    ///  let c = ml_cmatrix("1.0+1.0i 2.0+2.0i 3.0+3.0i;
    ///                             4.0+4.0i 1.0+1.0i 2.0+2.0i;
    ///                             7.0+7.0i 3.0+3.0i 4.0+4.0i");
    ///  a.subs_mat((1,1), (2,2), &b);
    ///  assert_eq!(a, c);       
    /// ```
    fn subs_mat(&mut self, start: (usize, usize), end: (usize, usize), m: &ComplexMatrix) {
        let row = end.0 - start.0 + 1;
        let col = end.1 - start.1 + 1;
        for i in 0..row {
            for j in 0..col {
                self[(start.0 + i, start.1 + j)] = m[(i, j)];
            }
        }
    }

    fn shape(&self) -> (usize, usize) {
        (self.row, self.col)
    }
}

// =============================================================================
// Mathematics for Matrix
// =============================================================================
impl Vector for ComplexMatrix {
    type Scalar = C64;

    fn add_vec(&self, other: &Self) -> Self {
        let mut result = self.clone();
        result.zip_assign(other, |x, y| *x += y);
        result
    }

    fn sub_vec(&self, other: &Self) -> Self {
        let mut result = self.clone();
        result.zip_assign(other, |x, y| *x -= y);
        result
    }

    fn mul_scalar(&self, other: Self::Scalar) -> Self {
        let scalar = other;
        self.fmap(|x| x * scalar)
    }
}

impl Normed for ComplexMatrix {
    type UnsignedScalar = f64;

    fn norm(&self, kind: Norm) -> Self::UnsignedScalar {
        match kind {
            Norm::F => crate::complex::vector::l2_norm(&self.data),
            Norm::Lpq(p, q) => {
                let mut s = 0f64;
                for j in 0..self.col {
                    let mut s_row = 0f64;
                    for i in 0..self.row {
                        s_row += C64::norm(self[(i, j)]).powf(p);
                    }
                    s += s_row.powf(q / p);
                }
                s.powf(1f64 / q)
            }
            Norm::L1 => max_abs_sum(&self.data, self.col, self.shape == Shape::Col, C64::norm),
            Norm::LInf => max_abs_sum(&self.data, self.row, self.shape == Shape::Row, C64::norm),
            Norm::L2 => {
                unimplemented!()
            }
            Norm::Lp(_) => unimplemented!(),
        }
    }

    fn normalize(&self, _kind: Norm) -> Self
    where
        Self: Sized,
    {
        unimplemented!()
    }
}

/// Frobenius inner product
impl InnerProduct for ComplexMatrix {
    fn dot(&self, rhs: &Self) -> C64 {
        if self.shape == rhs.shape {
            self.data.dot(&rhs.data)
        } else if (self.row, self.col) == (rhs.row, rhs.col) {
            // Pair entries in `self`'s storage order without relayouting `rhs`.
            let (outer, inner) = match self.shape {
                Shape::Row => (self.row, self.col),
                Shape::Col => (self.col, self.row),
            };
            let mut s = C64::zero();
            if inner == 0 {
                return s;
            }
            for (i, line) in self.data.chunks_exact(inner).enumerate() {
                for (j, x) in line.iter().enumerate() {
                    s = s + x.conj() * rhs.data[j * outer + i];
                }
            }
            s
        } else {
            self.data.dot(&rhs.change_shape().data)
        }
    }
}

// TODO: Transpose

/// Matrix as Linear operator for Vector
#[allow(non_snake_case)]
impl LinearOp<Vec<C64>, Vec<C64>> for ComplexMatrix {
    fn apply(&self, other: &Vec<C64>) -> Vec<C64> {
        assert_eq!(self.col, other.len());
        let mut c = vec![Complex::zero(); self.row];
        cgemv(Complex::one(), self, other, Complex::zero(), &mut c);
        c
    }
}

/// R like cbind - concatenate two comlex matrix by column direction
pub fn complex_cbind(m1: ComplexMatrix, m2: ComplexMatrix) -> Result<ComplexMatrix> {
    if m1.shape != Shape::Col && m1.row.min(m1.col) > 1 {
        if m1.row != m2.row {
            bail!(ConcatenateError::DifferentLength);
        }
        return Ok(ComplexMatrix {
            data: bind_reordered_lhs(m1.data, m2.data, m1.row, m2.shape != Shape::Col),
            row: m1.row,
            col: m1.col + m2.col,
            shape: Shape::Col,
        });
    }

    let mut temp = m1;
    if temp.shape != Shape::Col {
        temp = temp.change_shape();
    }

    let mut temp2 = m2;
    if temp2.shape != Shape::Col {
        temp2 = temp2.change_shape();
    }

    let mut v = temp.data;
    let mut c = temp.col;
    let r = temp.row;

    if r != temp2.row {
        bail!(ConcatenateError::DifferentLength);
    }
    v.extend_from_slice(&temp2.data[..]);
    c += temp2.col;
    Ok(cmatrix(v, r, c, Shape::Col))
}

/// R like rbind - concatenate two complex matrix by row direction
pub fn complex_rbind(m1: ComplexMatrix, m2: ComplexMatrix) -> Result<ComplexMatrix> {
    if m1.shape != Shape::Row && m1.row.min(m1.col) > 1 {
        if m1.col != m2.col {
            bail!(ConcatenateError::DifferentLength);
        }
        return Ok(ComplexMatrix {
            data: bind_reordered_lhs(m1.data, m2.data, m1.col, m2.shape != Shape::Row),
            row: m1.row + m2.row,
            col: m1.col,
            shape: Shape::Row,
        });
    }

    let mut temp = m1;
    if temp.shape != Shape::Row {
        temp = temp.change_shape();
    }

    let mut temp2 = m2;
    if temp2.shape != Shape::Row {
        temp2 = temp2.change_shape();
    }

    let mut v = temp.data;
    let c = temp.col;
    let mut r = temp.row;

    if c != temp2.col {
        bail!(ConcatenateError::DifferentLength);
    }
    v.extend_from_slice(&temp2.data[..]);
    r += temp2.row;
    Ok(cmatrix(v, r, c, Shape::Row))
}

// The output consists of consecutive runs of `shared` elements.
fn bind_reordered_lhs(lhs: Vec<C64>, rhs: Vec<C64>, shared: usize, rhs_reorder: bool) -> Vec<C64> {
    let mut out = Vec::with_capacity(lhs.len() + rhs.len());
    append_reordered(&mut out, &lhs, shared);
    drop(lhs);
    // Empty and one-column/one-row inputs need no permutation.
    if rhs_reorder && rhs.len() > shared {
        append_reordered(&mut out, &rhs, shared);
    } else {
        out.extend_from_slice(&rhs);
    }
    out
}

fn append_reordered(out: &mut Vec<C64>, src: &[C64], outer: usize) {
    let inner = src.len() / outer;
    if outer.min(inner) < 16 || src.len() < 4096 {
        for j in 0..inner {
            out.extend(src[j..].iter().step_by(inner).copied());
        }
    } else {
        let start = out.len();
        out.resize(start + src.len(), C64::default());
        // Use narrower row tiles when the source stride is wide.
        let tile = if inner >= 128 { 8 } else { 32 };
        for (block, rows) in src.chunks(tile * inner).enumerate() {
            let first = tile * block;
            for (j, dst) in out[start..].chunks_exact_mut(outer).enumerate() {
                for (slot, &value) in dst[first..].iter_mut().zip(rows[j..].iter().step_by(inner)) {
                    *slot = value;
                }
            }
        }
    }
}

impl MatrixProduct for ComplexMatrix {
    fn kronecker(&self, other: &Self) -> Self {
        let (data, row, col, shape) = crate::structure::matrix::kron_data(self, other, other.shape);
        Self {
            data,
            row,
            col,
            shape,
        }
    }

    fn hadamard(&self, other: &Self) -> Self {
        let mut m = self.clone();
        m.zip_assign(other, |x, y| *x = *x * y);
        m
    }
}

// =============================================================================
// Common Properties of Matrix & Vec<f64>
// =============================================================================
/// `Complex Matrix` to `Vec<C64>`
impl From<ComplexMatrix> for Vec<C64> {
    fn from(val: ComplexMatrix) -> Self {
        val.data
    }
}

/// `&ComplexMatrix` to `&Vec<C64>`
impl<'a> From<&'a ComplexMatrix> for &'a Vec<C64> {
    fn from(val: &'a ComplexMatrix) -> Self {
        &val.data
    }
}

/// `Vec<C64>` to `ComplexMatrix`
impl From<Vec<C64>> for ComplexMatrix {
    fn from(val: Vec<C64>) -> Self {
        let l = val.len();
        cmatrix(val, l, 1, Shape::Col)
    }
}

/// `&Vec<C64>` to `ComplexMatrix`
impl From<&Vec<C64>> for ComplexMatrix {
    fn from(val: &Vec<C64>) -> Self {
        let l = val.len();
        cmatrix(val.clone(), l, 1, Shape::Col)
    }
}

// =============================================================================
// Standard Operation for Complex Matrix (ADD)
// =============================================================================

/// Element-wise addition of Complex Matrix
///
/// # Caution
/// > You should remember ownership.
/// > If you use ComplexMatrix `a,b` then you can't use them after.
impl Add<ComplexMatrix> for ComplexMatrix {
    type Output = Self;

    fn add(mut self, other: Self) -> Self {
        self.zip_assign(&other, |x, y| *x += y);
        self
    }
}

impl<'b> Add<&'b ComplexMatrix> for &ComplexMatrix {
    type Output = ComplexMatrix;

    fn add(self, rhs: &'b ComplexMatrix) -> Self::Output {
        self.add_vec(rhs)
    }
}

/// Element-wise addition between Complex Matrix & C64
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let mut a = ml_cmatrix("1.0+1.0i 2.0+2.0i;
///                                 4.0+4.0i 5.0+5.0i");
///  let a_exp = ml_cmatrix("2.0+2.0i 3.0+3.0i;
///                                 5.0+5.0i 6.0+6.0i");
///  assert_eq!(a + C64::new(1_f64, 1_f64), a_exp);
/// ```
impl<T> Add<T> for ComplexMatrix
where
    T: Into<C64> + Copy,
{
    type Output = Self;
    fn add(mut self, other: T) -> Self {
        let other: C64 = other.into();
        for x in &mut self.data {
            *x = *x + other;
        }
        self
    }
}

/// Element-wise addition between &ComplexMatrix & C64
impl<T> Add<T> for &ComplexMatrix
where
    T: Into<C64> + Copy,
{
    type Output = ComplexMatrix;

    fn add(self, other: T) -> Self::Output {
        self.fmap(|x| x + other.into())
    }
}

// Element-wise addition between C64 & ComplexMatrix
///
/// # Examples
///
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let mut a = ml_cmatrix("1.0+1.0i 2.0+2.0i;
///                                 4.0+4.0i 5.0+5.0i");
///  let a_exp = ml_cmatrix("2.0+2.0i 3.0+3.0i;
///                                 5.0+5.0i 6.0+6.0i");
///  assert_eq!(C64::new(1_f64, 1_f64) + a, a_exp);
/// ```
impl Add<ComplexMatrix> for C64 {
    type Output = ComplexMatrix;

    fn add(self, other: ComplexMatrix) -> Self::Output {
        other.add(self)
    }
}

/// Element-wise addition between C64 & &ComplexMatrix
impl<'a> Add<&'a ComplexMatrix> for C64 {
    type Output = ComplexMatrix;

    fn add(self, other: &'a ComplexMatrix) -> Self::Output {
        other.add(self)
    }
}

// =============================================================================
// Standard Operation for Matrix (Neg)
// =============================================================================
/// Negation of Complex Matrix
///
/// # Examples
/// ```rust
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
/// let a = cmatrix(vec![C64::new(1f64, 1f64),
///                             C64::new(2f64, 2f64),
///                             C64::new(3f64, 3f64),
///                             C64::new(4f64, 4f64)],
///                             2, 2, Row);
/// let a_neg = cmatrix(vec![C64::new(-1f64, -1f64),
///                                 C64::new(-2f64, -2f64),
///                                 C64::new(-3f64, -3f64),
///                                 C64::new(-4f64, -4f64)],
///                             2, 2, Row);
/// assert_eq!(-a, a_neg);
/// ```
impl Neg for ComplexMatrix {
    type Output = Self;

    fn neg(mut self) -> Self {
        for x in &mut self.data {
            *x = -*x;
        }
        self
    }
}

/// Negation of &'a Complex Matrix
impl Neg for &ComplexMatrix {
    type Output = ComplexMatrix;

    fn neg(self) -> Self::Output {
        self.fmap(|x| -x)
    }
}

// =============================================================================
// Standard Operation for Matrix (Sub)
// =============================================================================
/// Subtraction between Complex Matrix
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let a = ml_cmatrix("10.0+10.0i 20.0+20.0i;
///                             40.0+40.0i 50.0+50.0i");
///  let b = ml_cmatrix("1.0+1.0i 2.0+2.0i;
///                             4.0+4.0i 5.0+5.0i");
///  let diff = ml_cmatrix("9.0+9.0i 18.0+18.0i;
///                                36.0+36.0i 45.0+45.0i");
///  assert_eq!(a-b, diff);
/// ```
impl Sub<ComplexMatrix> for ComplexMatrix {
    type Output = Self;

    fn sub(mut self, other: Self) -> Self::Output {
        self.zip_assign(&other, |x, y| *x -= y);
        self
    }
}

impl<'b> Sub<&'b ComplexMatrix> for &ComplexMatrix {
    type Output = ComplexMatrix;

    fn sub(self, rhs: &'b ComplexMatrix) -> Self::Output {
        self.sub_vec(rhs)
    }
}

/// Subtraction between Complex Matrix & C64
impl<T> Sub<T> for ComplexMatrix
where
    T: Into<C64> + Copy,
{
    type Output = Self;

    fn sub(mut self, other: T) -> Self::Output {
        let other: C64 = other.into();
        for x in &mut self.data {
            *x = *x - other;
        }
        self
    }
}

/// Subtraction between &Complex Matrix & C64
impl<T> Sub<T> for &ComplexMatrix
where
    T: Into<C64> + Copy,
{
    type Output = ComplexMatrix;

    fn sub(self, other: T) -> Self::Output {
        self.fmap(|x| x - other.into())
    }
}

/// Subtraction Complex Matrix with C64
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let mut a = ml_cmatrix("1.0+1.0i 2.0+2.0i;
///                                 4.0+4.0i 5.0+5.0i");
///  let a_exp = ml_cmatrix("0.0+0.0i 1.0+1.0i;
///                                 3.0+3.0i 4.0+4.0i");
///  assert_eq!(a - C64::new(1_f64, 1_f64), a_exp);
/// ```
impl Sub<ComplexMatrix> for C64 {
    type Output = ComplexMatrix;

    fn sub(self, mut other: ComplexMatrix) -> Self::Output {
        // Same rounding and signed zeros as negating `other - self`
        for x in &mut other.data {
            *x = -(*x - self);
        }
        other
    }
}

impl<'a> Sub<&'a ComplexMatrix> for f64 {
    type Output = ComplexMatrix;

    fn sub(self, other: &'a ComplexMatrix) -> Self::Output {
        // Same rounding and signed zeros as negating `other - self`
        let s = C64::from(self);
        other.fmap(|x| -(x - s))
    }
}

// =============================================================================
// Multiplication for Complex Matrix
// =============================================================================
/// Element-wise multiplication between Complex Matrix vs C64
impl Mul<C64> for ComplexMatrix {
    type Output = Self;

    fn mul(mut self, other: C64) -> Self::Output {
        for x in &mut self.data {
            *x = *x * other;
        }
        self
    }
}

impl Mul<ComplexMatrix> for C64 {
    type Output = ComplexMatrix;

    fn mul(self, other: ComplexMatrix) -> Self::Output {
        other.mul(self)
    }
}

impl<'a> Mul<&'a ComplexMatrix> for C64 {
    type Output = ComplexMatrix;

    fn mul(self, other: &'a ComplexMatrix) -> Self::Output {
        other.mul_scalar(self)
    }
}

/// Matrix Multiplication
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let mut a = ml_cmatrix("1.0+1.0i 2.0+2.0i;
///                                 4.0+4.0i 5.0+5.0i");
///  let mut b = ml_cmatrix("2.0+2.0i 2.0+2.0i;
///                                 5.0+5.0i 5.0+5.0i");
///  let prod = ml_cmatrix("0.0+24.0i 0.0+24.0i;
///                                 0.0+66.0i 0.0+66.0i");
///  assert_eq!(a * b, prod);
/// ```
impl Mul<ComplexMatrix> for ComplexMatrix {
    type Output = Self;

    fn mul(self, other: Self) -> Self::Output {
        cmatmul(&self, &other)
    }
}

impl<'b> Mul<&'b ComplexMatrix> for &ComplexMatrix {
    type Output = ComplexMatrix;

    fn mul(self, other: &'b ComplexMatrix) -> Self::Output {
        cmatmul(self, other)
    }
}

#[allow(non_snake_case)]
impl Mul<Vec<C64>> for ComplexMatrix {
    type Output = Vec<C64>;

    fn mul(self, other: Vec<C64>) -> Self::Output {
        self.apply(&other)
    }
}

#[allow(non_snake_case)]
impl<'b> Mul<&'b Vec<C64>> for &ComplexMatrix {
    type Output = Vec<C64>;

    fn mul(self, other: &'b Vec<C64>) -> Self::Output {
        self.apply(other)
    }
}

/// Matrix multiplication for `Vec<C64>` vs `ComplexMatrix`
impl Mul<ComplexMatrix> for Vec<C64> {
    type Output = Vec<C64>;

    fn mul(self, other: ComplexMatrix) -> Self::Output {
        assert_eq!(self.len(), other.row);
        let mut c = vec![Complex::zero(); other.col];
        complex_gevm(Complex::one(), &self, &other, Complex::zero(), &mut c);
        c
    }
}

impl<'b> Mul<&'b ComplexMatrix> for &Vec<C64> {
    type Output = Vec<C64>;

    fn mul(self, other: &'b ComplexMatrix) -> Self::Output {
        assert_eq!(self.len(), other.row);
        let mut c = vec![Complex::zero(); other.col];
        complex_gevm(Complex::one(), self, other, Complex::zero(), &mut c);
        c
    }
}

// =============================================================================
// Standard Operation for Matrix (DIV)
// =============================================================================
/// Element-wise division between Complex Matrix vs C64
impl Div<C64> for ComplexMatrix {
    type Output = Self;

    fn div(mut self, other: C64) -> Self::Output {
        for x in &mut self.data {
            *x = *x / other;
        }
        self
    }
}

impl Div<C64> for &ComplexMatrix {
    type Output = ComplexMatrix;

    fn div(self, other: C64) -> Self::Output {
        self.fmap(|x| x / other)
    }
}

/// Index for Complex Matrix
///
/// `(usize, usize) -> C64`
///
/// # Examples
/// ```rust
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
/// let a = cmatrix(vec![C64::new(1f64, 1f64),
///                             C64::new(2f64, 2f64),
///                             C64::new(3f64, 3f64),
///                             C64::new(4f64, 4f64)],
///                             2, 2, Row
///     );
/// assert_eq!(a[(0,1)], C64::new(2f64, 2f64));
/// ```
impl Index<(usize, usize)> for ComplexMatrix {
    type Output = C64;

    fn index(&self, pair: (usize, usize)) -> &C64 {
        let p = self.ptr();
        let i = pair.0;
        let j = pair.1;
        assert!(i < self.row && j < self.col, "Index out of range");
        match self.shape {
            Shape::Row => unsafe { &*p.add(i * self.col + j) },
            Shape::Col => unsafe { &*p.add(i + j * self.row) },
        }
    }
}

/// IndexMut for Complex Matrix (Assign)
///
/// `(usize, usize) -> C64`
///
/// # Examples
/// ```rust
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
/// let mut a = cmatrix(vec![C64::new(1f64, 1f64),
///                             C64::new(2f64, 2f64),
///                             C64::new(3f64, 3f64),
///                             C64::new(4f64, 4f64)],
///                             2, 2, Row
///     );
/// assert_eq!(a[(0,1)], C64::new(2f64, 2f64));
/// ```
impl IndexMut<(usize, usize)> for ComplexMatrix {
    fn index_mut(&mut self, pair: (usize, usize)) -> &mut C64 {
        let i = pair.0;
        let j = pair.1;
        let r = self.row;
        let c = self.col;
        assert!(i < self.row && j < self.col, "Index out of range");
        let p = self.mut_ptr();
        match self.shape {
            Shape::Row => {
                let idx = i * c + j;
                unsafe { &mut *p.add(idx) }
            }
            Shape::Col => {
                let idx = i + j * r;
                unsafe { &mut *p.add(idx) }
            }
        }
    }
}

// =============================================================================
// Functional Programming Tools (Hand-written)
// =============================================================================

impl FPMatrix for ComplexMatrix {
    type Scalar = C64;

    fn take_row(&self, n: usize) -> Self {
        if n >= self.row {
            return self.clone();
        }
        let new_data = match self.shape {
            Shape::Row => self.data[..n * self.col].to_vec(),
            Shape::Col => {
                let mut temp_data = Vec::with_capacity(n * self.col);
                for i in 0..n {
                    temp_data.extend(self.row_iter(i));
                }
                temp_data
            }
        };
        cmatrix(new_data, n, self.col, Shape::Row)
    }

    fn take_col(&self, n: usize) -> Self {
        if n >= self.col {
            return self.clone();
        }
        let new_data = match self.shape {
            Shape::Col => self.data[..n * self.row].to_vec(),
            Shape::Row => {
                let mut temp_data = Vec::with_capacity(self.row * n);
                for j in 0..n {
                    temp_data.extend(self.col_iter(j));
                }
                temp_data
            }
        };
        cmatrix(new_data, self.row, n, Shape::Col)
    }

    fn skip_row(&self, n: usize) -> Self {
        assert!(n < self.row, "Skip range is larger than row of matrix");

        let temp_data = match self.shape {
            Shape::Row => self.data[n * self.col..].to_vec(),
            Shape::Col => {
                let mut temp_data = Vec::with_capacity((self.row - n) * self.col);
                for i in n..self.row {
                    temp_data.extend(self.row_iter(i));
                }
                temp_data
            }
        };
        cmatrix(temp_data, self.row - n, self.col, Shape::Row)
    }

    fn skip_col(&self, n: usize) -> Self {
        assert!(n < self.col, "Skip range is larger than col of matrix");

        let temp_data = match self.shape {
            Shape::Col => self.data[n * self.row..].to_vec(),
            Shape::Row => {
                let mut temp_data = Vec::with_capacity(self.row * (self.col - n));
                for j in n..self.col {
                    temp_data.extend(self.col_iter(j));
                }
                temp_data
            }
        };
        cmatrix(temp_data, self.row, self.col - n, Shape::Col)
    }

    fn fmap<F>(&self, f: F) -> Self
    where
        F: Fn(C64) -> C64,
    {
        let result = self.data.iter().map(|x| f(*x)).collect::<Vec<C64>>();
        cmatrix(result, self.row, self.col, self.shape)
    }

    /// Column map
    ///
    /// # Example
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    /// use peroxide::traits::fp::FPMatrix;
    ///
    ///  let x = cmatrix(vec![C64::new(1f64, 1f64),
    ///                              C64::new(2f64, 2f64),
    ///                              C64::new(3f64, 3f64),
    ///                              C64::new(4f64, 4f64)],
    ///                          2, 2, Row
    ///  );
    ///  let y = x.col_map(|r| r.fmap(|t| t + r[0]));
    ///
    ///  let y_col_map = cmatrix(vec![C64::new(2f64, 2f64),
    ///                                      C64::new(4f64, 4f64),
    ///                                      C64::new(4f64, 4f64),
    ///                                      C64::new(6f64, 6f64)],
    ///                          2, 2, Col
    ///  );
    ///
    ///  assert_eq!(y, y_col_map);
    /// ```
    fn col_map<F>(&self, f: F) -> ComplexMatrix
    where
        F: Fn(Vec<C64>) -> Vec<C64>,
    {
        let mut result = cmatrix(
            vec![Complex::zero(); self.row * self.col],
            self.row,
            self.col,
            Shape::Col,
        );

        for i in 0..self.col {
            result.subs_col(i, &f(self.col(i)));
        }

        result
    }

    /// Row map
    ///
    /// # Example
    /// ```rust
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    /// use peroxide::traits::fp::FPMatrix;
    ///
    ///  let x = cmatrix(vec![C64::new(1f64, 1f64),
    ///                              C64::new(2f64, 2f64),
    ///                              C64::new(3f64, 3f64),
    ///                              C64::new(4f64, 4f64)],
    ///                          2, 2, Row
    ///  );
    ///  let y = x.row_map(|r| r.fmap(|t| t + r[0]));
    ///
    ///  let y_row_map = cmatrix(vec![C64::new(2f64, 2f64),
    ///                                      C64::new(3f64, 3f64),
    ///                                      C64::new(6f64, 6f64),
    ///                                      C64::new(7f64, 7f64)],
    ///                          2, 2, Row
    ///  );
    ///
    ///  assert_eq!(y, y_row_map);
    /// ```
    fn row_map<F>(&self, f: F) -> ComplexMatrix
    where
        F: Fn(Vec<C64>) -> Vec<C64>,
    {
        let mut result = cmatrix(
            vec![Complex::zero(); self.row * self.col],
            self.row,
            self.col,
            Shape::Row,
        );

        for i in 0..self.row {
            result.subs_row(i, &f(self.row(i)));
        }

        result
    }

    fn col_mut_map<F>(&mut self, f: F)
    where
        F: Fn(Vec<C64>) -> Vec<C64>,
    {
        for i in 0..self.col {
            unsafe {
                let mut p = self.col_mut(i);
                let fv = f(self.col(i));
                for j in 0..p.len() {
                    *p[j] = fv[j];
                }
            }
        }
    }

    fn row_mut_map<F>(&mut self, f: F)
    where
        F: Fn(Vec<C64>) -> Vec<C64>,
    {
        for i in 0..self.row {
            unsafe {
                let mut p = self.row_mut(i);
                let fv = f(self.row(i));
                for j in 0..p.len() {
                    *p[j] = fv[j];
                }
            }
        }
    }

    fn reduce<F, T>(&self, init: T, f: F) -> C64
    where
        F: Fn(C64, C64) -> C64,
        T: Into<C64>,
    {
        self.data.iter().fold(init.into(), |x, y| f(x, *y))
    }

    fn zip_with<F>(&self, f: F, other: &ComplexMatrix) -> Self
    where
        F: Fn(C64, C64) -> C64,
    {
        assert_eq!(self.data.len(), other.data.len());
        let transposed;
        let rhs = if self.shape == other.shape {
            &other.data
        } else {
            transposed = other.change_shape();
            &transposed.data
        };
        let result = self
            .data
            .iter()
            .zip(rhs)
            .map(|(x, y)| f(*x, *y))
            .collect::<Vec<C64>>();
        cmatrix(result, self.row, self.col, self.shape)
    }

    fn col_reduce<F>(&self, f: F) -> Vec<C64>
    where
        F: Fn(Vec<C64>) -> C64,
    {
        let mut v = vec![Complex::zero(); self.col];
        for (i, slot) in v.iter_mut().enumerate().take(self.col) {
            *slot = f(self.col(i));
        }
        v
    }

    fn row_reduce<F>(&self, f: F) -> Vec<C64>
    where
        F: Fn(Vec<C64>) -> C64,
    {
        let mut v = vec![Complex::zero(); self.row];
        for (i, slot) in v.iter_mut().enumerate().take(self.row) {
            *slot = f(self.row(i));
        }
        v
    }
}

pub fn cdiag(n: usize) -> ComplexMatrix {
    let mut v: Vec<C64> = vec![Complex::zero(); n * n];
    for i in 0..n {
        let idx = i * (n + 1);
        v[idx] = Complex::one();
    }
    cmatrix(v, n, n, Shape::Row)
}

impl PQLU<ComplexMatrix> {
    /// Extract PQLU
    ///
    /// # Usage
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// let a = cmatrix(vec![C64::new(1f64, 1f64),
    ///                                 C64::new(2f64, 2f64),
    ///                                 C64::new(3f64, 3f64),
    ///                                 C64::new(4f64, 4f64)],
    ///                             2, 2, Row
    ///     );
    /// let pqlu = a.lu();
    /// let (p, q, l, u) = pqlu.extract();
    /// // p, q are permutations
    /// // l, u are matrices
    /// println!("{}", l); // lower triangular
    /// println!("{}", u); // upper triangular
    /// ```
    pub fn extract(&self) -> (Vec<usize>, Vec<usize>, ComplexMatrix, ComplexMatrix) {
        (
            self.p.clone(),
            self.q.clone(),
            self.l.clone(),
            self.u.clone(),
        )
    }

    pub fn det(&self) -> C64 {
        // sgn of perms
        let mut sgn_p = 1f64;
        let mut sgn_q = 1f64;
        for (i, &j) in self.p.iter().enumerate() {
            if i != j {
                sgn_p *= -1f64;
            }
        }
        for (i, &j) in self.q.iter().enumerate() {
            if i != j {
                sgn_q *= -1f64;
            }
        }

        self.u.diag().reduce(Complex::one(), |x, y| x * y) * sgn_p * sgn_q
    }

    pub fn inv(&self) -> ComplexMatrix {
        let mut m = complex_inv_u(self.u.clone()) * complex_inv_l(self.l.clone());
        // Q = Q1 Q2 Q3 ..
        for (idx1, &idx2) in self.q.iter().enumerate().rev() {
            unsafe {
                m.swap(idx1, idx2, Shape::Row);
            }
        }
        // P = Pn-1 .. P3 P2 P1
        for (idx1, &idx2) in self.p.iter().enumerate().rev() {
            unsafe {
                m.swap(idx1, idx2, Shape::Col);
            }
        }
        m
    }
}

/// MATLAB like eye - Identity matrix
pub fn ceye(n: usize) -> ComplexMatrix {
    let mut m = cmatrix(vec![Complex::zero(); n * n], n, n, Shape::Row);
    for i in 0..n {
        m[(i, i)] = Complex::one();
    }
    m
}

// =============================================================================
// Linear Algebra
// =============================================================================

impl LinearAlgebra<ComplexMatrix> for ComplexMatrix {
    /// Backward Substitution for Upper Triangular
    fn back_subs(&self, b: &[C64]) -> Vec<C64> {
        let mut y = b[..self.col].to_vec();
        self.back_subs_in_place(&mut y);
        y
    }

    /// Forward substitution for Lower Triangular
    fn forward_subs(&self, b: &[C64]) -> Vec<C64> {
        let mut y = b[..self.col].to_vec();
        self.forward_subs_in_place(&mut y);
        y
    }

    /// LU Decomposition Implements (Complete Pivot)
    ///
    /// # Description
    /// It use complete pivoting LU decomposition.
    /// You can get two permutations, and LU matrices.
    ///
    /// # Caution
    /// It returns `Option<PQLU>` - You should unwrap to obtain real value.
    /// `PQLU` has four field - `p`, `q`, `l`, `u`.
    /// `p`, `q` are permutations.
    /// `l`, `u` are matrices.
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let a = cmatrix(vec![
    ///          C64::new(1f64, 1f64),
    ///          C64::new(2f64, 2f64),
    ///          C64::new(3f64, 3f64),
    ///          C64::new(4f64, 4f64)
    ///      ],
    ///      2, 2, Row
    ///  );
    ///
    ///  let l_exp = cmatrix(vec![
    ///          C64::new(1f64, 0f64),
    ///          C64::new(0f64, 0f64),
    ///          C64::new(0.5f64, -0.0f64),
    ///          C64::new(1f64, 0f64)
    ///      ],
    ///      2, 2, Row
    ///  );
    ///
    ///  let u_exp = cmatrix(vec![
    ///          C64::new(4f64, 4f64),
    ///          C64::new(3f64, 3f64),
    ///          C64::new(0f64, 0f64),
    ///          C64::new(-0.5f64, -0.5f64)
    ///      ],
    ///      2, 2, Row
    ///  );
    ///  let pqlu = a.lu();
    ///  let (p,q,l,u) = (pqlu.p, pqlu.q, pqlu.l, pqlu.u);
    ///  assert_eq!(p, vec![1]); // swap 0 & 1 (Row)
    ///  assert_eq!(q, vec![1]); // swap 0 & 1 (Col)
    ///  assert_eq!(l, l_exp);
    ///  assert_eq!(u, u_exp);
    /// ```
    fn lu(&self) -> PQLU<ComplexMatrix> {
        assert_eq!(self.col, self.row);
        let n = self.row;
        let len: usize = n * n;

        let mut l = ceye(n);
        let mut u = cmatrix(vec![Complex::zero(); len], n, n, self.shape);

        let mut temp = self.clone();
        let (p, q) = gecp(&mut temp);
        for i in 0..n {
            for j in 0..i {
                // Inverse multiplier
                l[(i, j)] = -temp[(i, j)];
            }
            for j in i..n {
                u[(i, j)] = temp[(i, j)];
            }
        }
        // Pivoting L (`l` is row-major, so `l[(j, i)]` is `l.data[j * n + i]`)
        for i in 0..n - 1 {
            for j in i + 1..n - 1 {
                l.data.swap(j * n + i, p[j] * n + i);
            }
        }
        PQLU { p, q, l, u }
    }

    fn waz(&self, _d_form: Form) -> Option<WAZD<ComplexMatrix>> {
        unimplemented!()
    }

    fn qr(&self) -> QR<ComplexMatrix> {
        unimplemented!()
    }

    fn svd(&self) -> SVD<ComplexMatrix> {
        unimplemented!()
    }

    #[cfg(feature = "O3")]
    fn cholesky(&self, uplo: UPLO) -> ComplexMatrix {
        unimplemented!()
    }

    fn rref(&self) -> ComplexMatrix {
        unimplemented!()
    }

    /// Determinant
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let a = cmatrix(vec![
    ///          C64::new(1f64, 1f64),
    ///          C64::new(2f64, 2f64),
    ///          C64::new(3f64, 3f64),
    ///          C64::new(4f64, 4f64)
    ///      ],
    ///      2, 2, Row
    ///  );
    ///  assert_eq!(a.det().norm(), 4f64);
    /// ```
    fn det(&self) -> C64 {
        assert_eq!(self.row, self.col);
        self.lu().det()
    }

    /// Block Partition
    ///
    /// # Examples
    /// ```rust
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  let a = cmatrix(vec![
    ///          C64::new(1f64, 1f64),
    ///          C64::new(2f64, 2f64),
    ///          C64::new(3f64, 3f64),
    ///          C64::new(4f64, 4f64)
    ///      ],
    ///      2, 2, Row
    ///  );
    ///  let (m1, m2, m3, m4) = a.block();
    ///  assert_eq!(m1, ml_cmatrix("1.0+1.0i"));
    ///  assert_eq!(m2, ml_cmatrix("2.0+2.0i"));
    ///  assert_eq!(m3, ml_cmatrix("3.0+3.0i"));
    ///  assert_eq!(m4, ml_cmatrix("4.0+4.0i"));
    /// ```
    fn block(&self) -> (Self, Self, Self, Self) {
        let r = self.row;
        let c = self.col;
        let l_r = self.row / 2;
        let l_c = self.col / 2;
        let r_l = r - l_r;
        let c_l = c - l_c;

        let mut m1 = cmatrix(vec![Complex::zero(); l_r * l_c], l_r, l_c, self.shape);
        let mut m2 = cmatrix(vec![Complex::zero(); l_r * c_l], l_r, c_l, self.shape);
        let mut m3 = cmatrix(vec![Complex::zero(); r_l * l_c], r_l, l_c, self.shape);
        let mut m4 = cmatrix(vec![Complex::zero(); r_l * c_l], r_l, c_l, self.shape);

        for idx_row in 0..r {
            for idx_col in 0..c {
                match (idx_row, idx_col) {
                    (i, j) if (i < l_r) && (j < l_c) => {
                        m1[(i, j)] = self[(i, j)];
                    }
                    (i, j) if (i < l_r) && (j >= l_c) => {
                        m2[(i, j - l_c)] = self[(i, j)];
                    }
                    (i, j) if (i >= l_r) && (j < l_c) => {
                        m3[(i - l_r, j)] = self[(i, j)];
                    }
                    (i, j) if (i >= l_r) && (j >= l_c) => {
                        m4[(i - l_r, j - l_c)] = self[(i, j)];
                    }
                    _ => (),
                }
            }
        }
        (m1, m2, m3, m4)
    }

    /// Inverse of Matrix
    ///
    /// # Caution
    ///
    /// `inv` function returns `Option<Matrix>`
    /// Thus, you should use pattern matching or `unwrap` to obtain inverse.
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    /// use peroxide::complex::matrix::*;
    ///
    ///  // Non-singular
    ///  let a = cmatrix(vec![
    ///          C64::new(1f64, 1f64),
    ///          C64::new(2f64, 2f64),
    ///          C64::new(3f64, 3f64),
    ///          C64::new(4f64, 4f64)
    ///      ],
    ///      2, 2, Row
    ///  );
    ///
    ///  let a_inv_exp = cmatrix(vec![
    ///          C64::new(-1.0f64, 1f64),
    ///          C64::new(0.5f64, -0.5f64),
    ///          C64::new(0.75f64, -0.75f64),
    ///          C64::new(-0.25f64, 0.25f64)
    ///      ],
    ///      2, 2, Row
    ///  );
    ///  assert_eq!(a.inv(), a_inv_exp);
    /// ```
    fn inv(&self) -> Self {
        self.lu().inv()
    }

    fn pseudo_inv(&self) -> ComplexMatrix {
        unimplemented!()
    }

    /// Solve with Vector
    ///
    /// # Solve options
    ///
    /// * LU: Gaussian elimination with Complete pivoting LU (GECP)
    /// * WAZ: Solve with WAZ decomposition
    fn solve(&self, b: &[C64], sk: SolveKind) -> Vec<C64> {
        match sk {
            SolveKind::LU => {
                let PQLU { p, q, l, u } = self.lu();
                let mut v = b.to_vec();
                for (r, &s) in p.iter().enumerate() {
                    v.swap(r, s);
                }
                v.truncate(self.col);
                l.forward_subs_in_place(&mut v);
                u.back_subs_in_place(&mut v);
                for (r, &s) in q.iter().enumerate().rev() {
                    v.swap(r, s);
                }
                v
            }
            SolveKind::WAZ => {
                unimplemented!()
            }
        }
    }

    fn solve_mat(&self, m: &ComplexMatrix, sk: SolveKind) -> ComplexMatrix {
        match sk {
            SolveKind::LU => {
                let PQLU { p, q, l, u } = self.lu();
                let n = self.col;
                assert!(
                    m.col == 0 || m.row >= n,
                    "solve_mat: m.row must be at least self.col"
                );
                let mut x = cmatrix(vec![Complex::zero(); n * m.col], n, m.col, Shape::Col);
                // Solve each right-hand side in place in its column of `x`.
                for (i, v) in x.data.chunks_exact_mut(n).enumerate() {
                    // Rows past `n` never reach the solution, and pivots stay below `n`.
                    for (dst, src) in v.iter_mut().zip(m.col_iter(i)) {
                        *dst = src;
                    }
                    for (r, &s) in p.iter().enumerate() {
                        v.swap(r, s);
                    }
                    l.forward_subs_in_place(v);
                    u.back_subs_in_place(v);
                    for (r, &s) in q.iter().enumerate().rev() {
                        v.swap(r, s);
                    }
                }
                x
            }
            SolveKind::WAZ => {
                unimplemented!()
            }
        }
    }

    fn is_symmetric(&self) -> bool {
        if self.row != self.col {
            return false;
        }

        for i in 0..self.row {
            for j in i..self.col {
                if !nearly_eq(self[(i, j)].re, self[(j, i)].re)
                    || !nearly_eq(self[(i, j)].im, self[(j, i)].im)
                {
                    return false;
                }
            }
        }
        true
    }
}

impl ComplexMatrix {
    /// `y[..n] <- L^{-1} y[..n]` for lower triangular `self` with `n = self.col`
    fn forward_subs_in_place(&self, y: &mut [C64]) {
        let n = self.col;
        y[0] = y[0] / self[(0, 0)];
        for i in 1..n {
            let mut s = Complex::zero();
            for j in 0..i {
                s += self[(i, j)] * y[j];
            }
            y[i] = 1f64 / self[(i, i)] * (y[i] - s);
        }
    }

    /// `y[..n] <- U^{-1} y[..n]` for upper triangular `self` with `n = self.col`
    fn back_subs_in_place(&self, y: &mut [C64]) {
        let n = self.col;
        y[n - 1] = y[n - 1] / self[(n - 1, n - 1)];
        for i in (0..n - 1).rev() {
            let mut s = Complex::zero();
            for j in i + 1..n {
                s += self[(i, j)] * y[j];
            }
            y[i] = 1f64 / self[(i, i)] * (y[i] - s);
        }
    }
}

#[allow(non_snake_case)]
pub fn csolve(A: &ComplexMatrix, b: &ComplexMatrix, sk: SolveKind) -> ComplexMatrix {
    A.solve_mat(b, sk)
}

impl MutMatrix for ComplexMatrix {
    type Scalar = C64;

    unsafe fn col_mut(&mut self, idx: usize) -> Vec<*mut C64> {
        assert!(idx < self.col, "Index out of range");
        match self.shape {
            Shape::Col => {
                let mut v: Vec<*mut C64> = vec![&mut Complex::zero(); self.row];
                let start_idx = idx * self.row;
                let p = self.mut_ptr();
                for (i, j) in (start_idx..start_idx + v.len()).enumerate() {
                    v[i] = p.add(j);
                }
                v
            }
            Shape::Row => {
                let mut v: Vec<*mut C64> = vec![&mut Complex::zero(); self.row];
                let p = self.mut_ptr();
                for (i, slot) in v.iter_mut().enumerate() {
                    *slot = p.add(idx + i * self.col);
                }
                v
            }
        }
    }

    unsafe fn row_mut(&mut self, idx: usize) -> Vec<*mut C64> {
        assert!(idx < self.row, "Index out of range");
        match self.shape {
            Shape::Row => {
                let mut v: Vec<*mut C64> = vec![&mut Complex::zero(); self.col];
                let start_idx = idx * self.col;
                let p = self.mut_ptr();
                for (i, j) in (start_idx..start_idx + v.len()).enumerate() {
                    v[i] = p.add(j);
                }
                v
            }
            Shape::Col => {
                let mut v: Vec<*mut C64> = vec![&mut Complex::zero(); self.col];
                let p = self.mut_ptr();
                for (i, slot) in v.iter_mut().enumerate() {
                    *slot = p.add(idx + i * self.row);
                }
                v
            }
        }
    }

    unsafe fn swap(&mut self, idx1: usize, idx2: usize, shape: Shape) {
        match shape {
            Shape::Col => swap_vec_ptr(&mut self.col_mut(idx1), &mut self.col_mut(idx2)),
            Shape::Row => swap_vec_ptr(&mut self.row_mut(idx1), &mut self.row_mut(idx2)),
        }
    }

    unsafe fn swap_with_perm(&mut self, p: &[(usize, usize)], shape: Shape) {
        for (i, j) in p.iter() {
            self.swap(*i, *j, shape)
        }
    }
}

impl ExpLogOps for ComplexMatrix {
    type Float = C64;

    fn exp(&self) -> Self {
        self.fmap(|x| x.exp())
    }
    fn ln(&self) -> Self {
        self.fmap(|x| x.ln())
    }
    fn log(&self, base: Self::Float) -> Self {
        self.fmap(|x| x.ln() / base.ln()) // Using `Log: change of base` formula
    }
    fn log2(&self) -> Self {
        self.fmap(|x| x.ln() / 2.0.ln()) // Using `Log: change of base` formula
    }
    fn log10(&self) -> Self {
        self.fmap(|x| x.ln() / 10.0.ln()) // Using `Log: change of base` formula
    }
}

impl PowOps for ComplexMatrix {
    type Float = C64;

    fn powi(&self, n: i32) -> Self {
        self.fmap(|x| x.powi(n))
    }

    fn powf(&self, f: Self::Float) -> Self {
        self.fmap(|x| x.powc(f))
    }

    fn pow(&self, _f: Self) -> Self {
        unimplemented!()
    }

    fn sqrt(&self) -> Self {
        self.fmap(|x| x.sqrt())
    }
}

impl TrigOps for ComplexMatrix {
    fn sin_cos(&self) -> (Self, Self) {
        let (sin, cos) = self.data.iter().map(|x| (x.sin(), x.cos())).unzip();
        (
            cmatrix(sin, self.row, self.col, self.shape),
            cmatrix(cos, self.row, self.col, self.shape),
        )
    }

    fn sin(&self) -> Self {
        self.fmap(|x| x.sin())
    }

    fn cos(&self) -> Self {
        self.fmap(|x| x.cos())
    }

    fn tan(&self) -> Self {
        self.fmap(|x| x.tan())
    }

    fn sinh(&self) -> Self {
        self.fmap(|x| x.sinh())
    }

    fn cosh(&self) -> Self {
        self.fmap(|x| x.cosh())
    }

    fn tanh(&self) -> Self {
        self.fmap(|x| x.tanh())
    }

    fn asin(&self) -> Self {
        self.fmap(|x| x.asin())
    }

    fn acos(&self) -> Self {
        self.fmap(|x| x.acos())
    }

    fn atan(&self) -> Self {
        self.fmap(|x| x.atan())
    }

    fn asinh(&self) -> Self {
        self.fmap(|x| x.asinh())
    }

    fn acosh(&self) -> Self {
        self.fmap(|x| x.acosh())
    }

    fn atanh(&self) -> Self {
        self.fmap(|x| x.atanh())
    }
}

// =============================================================================
// Back-end Utils
// =============================================================================
/// Combine separated Complex Matrix to one Complex Matrix
///
/// # Examples
/// ```rust
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
/// use peroxide::traits::fp::FPMatrix;
///
///  let x1 = cmatrix(vec![C64::new(1f64, 1f64)], 1, 1, Row);
///  let x2 = cmatrix(vec![C64::new(2f64, 2f64)], 1, 1, Row);
///  let x3 = cmatrix(vec![C64::new(3f64, 3f64)], 1, 1, Row);
///  let x4 = cmatrix(vec![C64::new(4f64, 4f64)], 1, 1, Row);
///
///  let y = complex_combine(x1, x2, x3, x4);
///
///  let y_exp = cmatrix(vec![C64::new(1f64, 1f64),
///                                  C64::new(2f64, 2f64),
///                                  C64::new(3f64, 3f64),
///                                  C64::new(4f64, 4f64)],
///                          2, 2, Row
///  );
///
///  assert_eq!(y, y_exp);
/// ```
pub fn complex_combine(
    m1: ComplexMatrix,
    m2: ComplexMatrix,
    m3: ComplexMatrix,
    m4: ComplexMatrix,
) -> ComplexMatrix {
    let l_r = m1.row;
    let l_c = m1.col;
    let c_l = m2.col;
    let r_l = m3.row;

    let r = l_r + r_l;
    let c = l_c + c_l;

    let mut m = cmatrix(vec![Complex::zero(); r * c], r, c, m1.shape);

    for idx_row in 0..r {
        for idx_col in 0..c {
            match (idx_row, idx_col) {
                (i, j) if (i < l_r) && (j < l_c) => {
                    m[(i, j)] = m1[(i, j)];
                }
                (i, j) if (i < l_r) && (j >= l_c) => {
                    m[(i, j)] = m2[(i, j - l_c)];
                }
                (i, j) if (i >= l_r) && (j < l_c) => {
                    m[(i, j)] = m3[(i - l_r, j)];
                }
                (i, j) if (i >= l_r) && (j >= l_c) => {
                    m[(i, j)] = m4[(i - l_r, j - l_c)];
                }
                _ => (),
            }
        }
    }
    m
}

/// Inverse of Lower matrix
///
/// # Examples
///  ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let a = ml_cmatrix("2.0+2.0i 0.0+0.0i;
///                             2.0+2.0i 1.0+1.0i");
///  let b = cmatrix(vec![C64::new(2f64, 2f64),
///                              C64::new(0f64, 0f64),
///                              C64::new(-2f64, -2f64),
///                              C64::new(1f64, 1f64)],
///                          2, 2, Row
///  );
///  assert_eq!(complex_inv_l(a), b);
/// ```
pub fn complex_inv_l(l: ComplexMatrix) -> ComplexMatrix {
    let mut m = l.clone();

    match l.row {
        1 => l,
        2 => {
            m[(1, 0)] = -m[(1, 0)];
            m
        }
        _ => {
            let (l1, l2, l3, l4) = l.block();

            let m1 = complex_inv_l(l1);
            let m2 = l2;
            let m4 = complex_inv_l(l4);
            let m3 = -(&(&m4 * &l3) * &m1);

            complex_combine(m1, m2, m3, m4)
        }
    }
}

/// Inverse of upper triangular matrix
///
/// # Examples
///  ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
/// use peroxide::complex::matrix::*;
///
///  let a = ml_cmatrix("2.0+2.0i 2.0+2.0i;
///                             0.0+0.0i 1.0+1.0i");
///  let b = cmatrix(vec![C64::new(0.25f64, -0.25f64),
///                              C64::new(-0.5f64, 0.5f64),
///                              C64::new(0.0f64, 0.0f64),
///                              C64::new(0.5f64, -0.5f64)],
///                          2, 2, Row
///  );
///  assert_eq!(complex_inv_u(a), b);
/// ```
pub fn complex_inv_u(u: ComplexMatrix) -> ComplexMatrix {
    let mut w = u.clone();

    match u.row {
        1 => {
            w[(0, 0)] = 1f64 / w[(0, 0)];
            w
        }
        2 => {
            let a = w[(0, 0)];
            let b = w[(0, 1)];
            let c = w[(1, 1)];
            let d = a * c;

            w[(0, 0)] = 1f64 / a;
            w[(0, 1)] = -b / d;
            w[(1, 1)] = 1f64 / c;
            w
        }
        _ => {
            let (u1, u2, u3, u4) = u.block();
            let m1 = complex_inv_u(u1);
            let m3 = u3;
            let m4 = complex_inv_u(u4);
            let m2 = -(m1.clone() * u2 * m4.clone());

            complex_combine(m1, m2, m3, m4)
        }
    }
}

/// Matrix multiply back-ends
pub fn cmatmul(a: &ComplexMatrix, b: &ComplexMatrix) -> ComplexMatrix {
    assert_eq!(a.col, b.row);
    let mut c = cmatrix(vec![Complex::zero(); a.row * b.col], a.row, b.col, a.shape);
    cgemm(Complex::one(), a, b, Complex::zero(), &mut c);
    c
}

/// GEMM wrapper for Matrixmultiply
///
/// # Panics
/// Panics if `a.col != b.row` or `c` is not an `a.row` x `b.col` matrix.
///
/// # Examples
/// ```rust
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// use peroxide::complex::matrix::*;
///
///  let a = ml_cmatrix("1.0+1.0i 2.0+2.0i;
///                             0.0+0.0i 1.0+1.0i");
///  let b = ml_cmatrix("1.0+1.0i 0.0+0.0i;
///                             2.0+2.0i 1.0+1.0i");
///  let mut c1 = ml_cmatrix("1.0+1.0i 1.0+1.0i;
///                                 1.0+1.0i 1.0+1.0i");
///  let mul_val = ml_cmatrix("-10.0+10.0i -4.0+4.0i;
///                                   -4.0+4.0i -2.0+2.0i");
///
///  cgemm(C64::new(1.0, 1.0), &a, &b, C64::new(0.0, 0.0), &mut c1);
///  assert_eq!(c1, mul_val);
pub fn cgemm(alpha: C64, a: &ComplexMatrix, b: &ComplexMatrix, beta: C64, c: &mut ComplexMatrix) {
    assert_eq!(a.col, b.row, "cgemm: a.col must equal b.row");
    assert_eq!(
        (c.row, c.col),
        (a.row, b.col),
        "cgemm: c must be an a.row x b.col matrix"
    );
    let m = a.row;
    let k = a.col;
    let n = b.col;
    let (rsa, csa) = match a.shape {
        Shape::Row => (a.col as isize, 1isize),
        Shape::Col => (1isize, a.row as isize),
    };
    let (rsb, csb) = match b.shape {
        Shape::Row => (b.col as isize, 1isize),
        Shape::Col => (1isize, b.row as isize),
    };
    let (rsc, csc) = match c.shape {
        Shape::Row => (c.col as isize, 1isize),
        Shape::Col => (1isize, c.row as isize),
    };

    unsafe {
        matrixmultiply::zgemm(
            // Requires crate feature "cgemm"
            CGemmOption::Standard,
            CGemmOption::Standard,
            m,
            k,
            n,
            [alpha.re, alpha.im],
            a.ptr() as *const _,
            rsa,
            csa,
            b.ptr() as *const _,
            rsb,
            csb,
            [beta.re, beta.im],
            c.mut_ptr() as *mut _,
            rsc,
            csc,
        )
    }
}

/// General Matrix-Vector multiplication
///
/// # Panics
/// Panics if `b.len() != a.col` or `c.len() != a.row`.
pub fn cgemv(alpha: C64, a: &ComplexMatrix, b: &[C64], beta: C64, c: &mut [C64]) {
    assert_eq!(a.col, b.len(), "cgemv: b.len() must equal a.col");
    assert_eq!(a.row, c.len(), "cgemv: c.len() must equal a.row");
    let (m, k) = (a.row, a.col);
    if m == 0 {
        return;
    }
    if k == 0 {
        scale_by_beta(beta, c);
        return;
    }
    match a.shape {
        Shape::Row => {
            for (ci, row) in c.iter_mut().zip(a.data.chunks_exact(k)) {
                store_scaled(alpha, cdot(row, b), beta, ci);
            }
        }
        Shape::Col => {
            let accumulate = |acc: &mut [C64]| {
                for (col, &bj) in a.data.chunks_exact(m).zip(b) {
                    for (s, &x) in acc.iter_mut().zip(col) {
                        *s += x * bj;
                    }
                }
            };
            let retry = |i: usize| retry_dot(a.data[i..].iter().step_by(m).zip(b));
            if beta.is_zero() {
                // The old `c` is ignored, so accumulate in place.
                c.fill(C64::zero());
                accumulate(c);
                finish_in_place(alpha, c, retry);
                return;
            }
            let mut acc = vec![C64::zero(); m];
            accumulate(&mut acc);
            for (i, (ci, s)) in c.iter_mut().zip(acc).enumerate() {
                let s = if s.is_finite() { s } else { retry(i) };
                store_scaled(alpha, s, beta, ci);
            }
        }
    }
}

/// General Vector-Matrix multiplication
///
/// # Panics
/// Panics if `a.len() != b.row` or `c.len() != b.col`.
pub fn complex_gevm(alpha: C64, a: &[C64], b: &ComplexMatrix, beta: C64, c: &mut [C64]) {
    assert_eq!(a.len(), b.row, "complex_gevm: a.len() must equal b.row");
    assert_eq!(b.col, c.len(), "complex_gevm: c.len() must equal b.col");
    let (k, n) = (b.row, b.col);
    if n == 0 {
        return;
    }
    if k == 0 {
        scale_by_beta(beta, c);
        return;
    }
    match b.shape {
        Shape::Col => {
            for (cj, col) in c.iter_mut().zip(b.data.chunks_exact(k)) {
                store_scaled(alpha, cdot(a, col), beta, cj);
            }
        }
        Shape::Row => {
            let accumulate = |acc: &mut [C64]| {
                for (row, &ai) in b.data.chunks_exact(n).zip(a) {
                    for (s, &x) in acc.iter_mut().zip(row) {
                        *s += ai * x;
                    }
                }
            };
            let retry = |j: usize| retry_dot(a.iter().zip(b.data[j..].iter().step_by(n)));
            if beta.is_zero() {
                // The old `c` is ignored, so accumulate in place.
                c.fill(C64::zero());
                accumulate(c);
                finish_in_place(alpha, c, retry);
                return;
            }
            let mut acc = vec![C64::zero(); n];
            accumulate(&mut acc);
            for (j, (cj, s)) in c.iter_mut().zip(acc).enumerate() {
                let s = if s.is_finite() { s } else { retry(j) };
                store_scaled(alpha, s, beta, cj);
            }
        }
    }
}

/// Unconjugated dot product `sum_i x[i] * y[i]` of equally long slices
fn cdot(x: &[C64], y: &[C64]) -> C64 {
    let mut acc = [C64::zero(); 4];
    let (xc, yc) = (x.chunks_exact(4), y.chunks_exact(4));
    let tail = xc.remainder().iter().zip(yc.remainder());
    for (xs, ys) in xc.zip(yc) {
        for ((a, &p), &q) in acc.iter_mut().zip(xs).zip(ys) {
            *a += p * q;
        }
    }
    let mut s = (acc[0] + acc[1]) + (acc[2] + acc[3]);
    for (&p, &q) in tail {
        s += p * q;
    }
    if s.is_finite() {
        s
    } else {
        retry_dot(x.iter().zip(y))
    }
}

// Either a partial sum or one complex product can overflow before
// cancellation. Accumulate the four real terms in the original order.
fn retry_dot<'a>(pairs: impl Iterator<Item = (&'a C64, &'a C64)>) -> C64 {
    let mut s = C64::zero();
    for (p, q) in pairs {
        s.re += p.re * q.re;
        s.im += p.re * q.im;
        s.re -= p.im * q.im;
        s.im += p.im * q.re;
    }
    s
}

/// `c <- alpha * ab + beta * c`, where a zero `beta` ignores the old `c` (as in BLAS)
fn store_scaled(alpha: C64, ab: C64, beta: C64, c: &mut C64) {
    let ab = alpha * ab;
    *c = if beta.is_zero() { ab } else { *c * beta + ab };
}

/// `c[i] <- alpha * c[i]` for sums accumulated in `c`, recomputing nonfinite ones with `retry(i)`
fn finish_in_place(alpha: C64, c: &mut [C64], retry: impl Fn(usize) -> C64) {
    for (i, ci) in c.iter_mut().enumerate() {
        let s = if ci.is_finite() { *ci } else { retry(i) };
        *ci = alpha * s;
    }
}

/// `c <- beta * c` for an empty product, where a zero `beta` clears `c` (as in BLAS)
fn scale_by_beta(beta: C64, c: &mut [C64]) {
    for x in c {
        *x = if beta.is_zero() {
            C64::zero()
        } else {
            *x * beta
        };
    }
}

/// LU via Gaussian Elimination with Partial Pivoting
#[allow(dead_code)]
fn gepp(m: &mut ComplexMatrix) -> Vec<usize> {
    let mut r = vec![0usize; m.col - 1];
    for k in 0..(m.col - 1) {
        // Find the pivot row
        let r_k = m
            .col(k)
            .into_iter()
            .skip(k)
            .enumerate()
            .max_by(|x1, x2| x1.1.norm().partial_cmp(&x2.1.norm()).unwrap())
            .unwrap()
            .0
            + k;
        r[k] = r_k;

        // Interchange the rows r_k and k
        for j in k..m.col {
            unsafe {
                std::ptr::swap(&mut m[(k, j)], &mut m[(r_k, j)]);
                println!("Swap! k:{}, r_k:{}", k, r_k);
            }
        }
        // Form the multipliers
        for i in k + 1..m.col {
            m[(i, k)] = -m[(i, k)] / m[(k, k)];
        }
        // Update the entries
        for i in k + 1..m.col {
            for j in k + 1..m.col {
                let local_m = m[(i, k)] * m[(k, j)];
                m[(i, j)] += local_m;
            }
        }
    }
    r
}

/// LU via Gauss Elimination with Complete Pivoting
fn gecp(m: &mut ComplexMatrix) -> (Vec<usize>, Vec<usize>) {
    let n = m.col;
    let mut r = vec![0usize; n - 1];
    let mut s = vec![0usize; n - 1];
    for k in 0..n - 1 {
        // Find pivot
        // Line `i` (column for `Col`, row for `Row`) occupies `m.data[i * n..(i + 1) * n]`.
        let line_max = |i: usize| {
            m.data[i * n + k..(i + 1) * n]
                .iter()
                .enumerate()
                .max_by(|x1, x2| C64::norm(*x1.1).partial_cmp(&C64::norm(*x2.1)).unwrap())
                .unwrap()
        };
        let (r_k, s_k) = match m.shape {
            Shape::Col => {
                let mut row_ics = 0usize;
                let mut col_ics = 0usize;
                let mut max_val = 0f64;
                for i in k..n {
                    let c = line_max(i);
                    let c_ics = c.0 + k;
                    let c_val = C64::norm(*c.1);
                    if c_val > max_val {
                        row_ics = c_ics;
                        col_ics = i;
                        max_val = c_val;
                    }
                }
                (row_ics, col_ics)
            }
            Shape::Row => {
                let mut row_ics = 0usize;
                let mut col_ics = 0usize;
                let mut max_val = 0f64;
                for i in k..n {
                    let c = line_max(i);
                    let c_ics = c.0 + k;
                    let c_val = C64::norm(*c.1);
                    if c_val > max_val {
                        col_ics = c_ics;
                        row_ics = i;
                        max_val = c_val;
                    }
                }
                (row_ics, col_ics)
            }
        };
        r[k] = r_k;
        s[k] = s_k;

        // Interchange rows
        for j in k..n {
            let tmp = m[(k, j)];
            m[(k, j)] = m[(r_k, j)];
            m[(r_k, j)] = tmp;
        }

        // Interchange cols
        for i in 0..n {
            let tmp = m[(i, k)];
            m[(i, k)] = m[(i, s_k)];
            m[(i, s_k)] = tmp;
        }

        // Form the multipliers and update the trailing block. Each entry gets one
        // update `m[(i, j)] += m[(i, k)] * m[(k, j)]` from untouched row and column `k`,
        // so the storage-order traversal below matches the row-by-row reference.
        let pivot = m[(k, k)];
        match m.shape {
            Shape::Row => {
                let (head, tail) = m.data.split_at_mut((k + 1) * n);
                let row_k = &head[k * n + k + 1..];
                for row_i in tail.chunks_exact_mut(n) {
                    let mult = -row_i[k] / pivot;
                    row_i[k] = mult;
                    for (x, &ukj) in row_i[k + 1..].iter_mut().zip(row_k) {
                        *x += mult * ukj;
                    }
                }
            }
            Shape::Col => {
                let (head, tail) = m.data.split_at_mut((k + 1) * n);
                let col_k = &mut head[k * n + k + 1..];
                for x in col_k.iter_mut() {
                    *x = -*x / pivot;
                }
                let col_k = &*col_k;
                for col_j in tail.chunks_exact_mut(n) {
                    let ukj = col_j[k];
                    for (x, &mult) in col_j[k + 1..].iter_mut().zip(col_k) {
                        *x += mult * ukj;
                    }
                }
            }
        }
    }
    (r, s)
}
