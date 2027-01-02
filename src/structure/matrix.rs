//! Matrix for Scientific computation
//!
//! ## Declare matrix
//!
//! * You can declare matrix by various ways.
//!     * R's way - Default
//!     * MATLAB's way
//!     * Python's way
//!     * Other macro
//!
//! ### R's way
//!
//! * Description: Same as R - `matrix(Vec<f64>, Row, Col, Shape)`
//! * Type: `matrix(Vec<T>, usize, usize, Shape) where T: std::convert::Into<f64> + Copy`
//!     * `Shape`: `Enum` for matrix shape - `Row` & `Col`
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix(c!(1,2,3,4), 2, 2, Row);
//!         a.print();
//!         //       c[0] c[1]
//!         // r[0]     1    2
//!         // r[1]     3    4
//!
//!         let b = matrix(c!(1,2,3,4), 2, 2, Col);
//!         b.print();
//!         //       c[0] c[1]
//!         // r[0]     1    3
//!         // r[1]     2    4
//!     }
//!     ```
//!
//! ### MATLAB's way
//!
//! * Description: Similar to MATLAB (But should use `&str`)
//! * Type: `ml_matrix(&str)`
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = ml_matrix("1 2; 3 4");
//!         a.print();
//!         //       c[0] c[1]
//!         // r[0]     1    2
//!         // r[1]     3    4
//!     }
//!     ```
//!
//! ### Python's way
//!
//! * Description: Declare matrix as vector of vectors.
//! * Type: `py_matrix(Vec<Vec<T>>) where T: std::convert::Into<f64> + Copy`
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = py_matrix(vec![vec![1, 2], vec![3, 4]]);
//!         a.print();
//!         //       c[0] c[1]
//!         // r[0]     1    2
//!         // r[1]     3    4
//!     }
//!     ```
//!
//! ### Other macro
//!
//! * Description: R-like macro to declare matrix
//! * For `R`,
//!
//!     ```R
//!     # R
//!     a = matrix(1:4, nrow = 2, ncol = 2, byrow = T)
//!     print(a)
//!     #      [,1] [,2]
//!     # [1,]    1    2
//!     # [2,]    3    4
//!     ```
//!
//! * For `Peroxide`,
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix!(1;4;1, 2, 2, Row);
//!         a.print();
//!         //       c[0] c[1]
//!         // r[0]     1    2
//!         // r[1]     3    4
//!     }
//!     ```
//!
//! ## Basic Method for Matrix
//!
//! There are some useful methods for `Matrix`
//!
//! * `row(&self, index: usize) -> Vec<f64>` : Extract specific row as `Vec<f64>`
//! * `col(&self, index: usize) -> Vec<f64>` : Extract specific column as `Vec<f64>`
//! * `diag(&self) -> Vec<f64>`: Extract diagonal components as `Vec<f64>`
//! * `swap(&self, usize, usize, Shape)`: Swap two rows or columns (unsafe function)
//! * `subs_col(&mut self, usize, Vec<f64>)`: Substitute column with `Vec<f64>`
//! * `subs_row(&mut self, usize, Vec<f64>)`: Substitute row with `Vec<f64>`
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let mut a = ml_matrix("1 2; 3 4");
//!
//!         a.row(0).print(); // [1, 2]
//!         a.col(0).print(); // [1, 3]
//!         a.diag().print(); // [1, 4]
//!         unsafe {
//!             a.swap(0, 1, Row);
//!         }
//!         a.print();
//!         //      c[0] c[1]
//!         // r[0]    3    4
//!         // r[1]    1    2
//!
//!         let mut b = ml_matrix("1 2;3 4");
//!         b.subs_col(0, &c!(5, 6));
//!         b.subs_row(1, &c!(7, 8));
//!         b.print();
//!         //       c[0] c[1]
//!         // r[0]    5    2
//!         // r[1]    7    8
//!     }
//!     ```
//!
//! ## Read & Write
//!
//! In peroxide, we can write matrix to `csv`
//!
//! ### CSV (Not recommended)
//!
//! * `csv` feature should be required
//! * `write(&self, file_path: &str)`: Write matrix to csv
//! * `write_with_header(&self, file_path, header: Vec<&str>)`: Write with header
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!     # #[cfg(feature="csv")]
//!     # {
//!     #     struct ScratchDir(std::path::PathBuf);
//!     #     impl Drop for ScratchDir {
//!     #         fn drop(&mut self) { let _ = std::fs::remove_dir_all(&self.0); }
//!     #     }
//!     #     let dir = std::env::temp_dir().join(format!("peroxide-doc-matrix-csv-{}", std::process::id()));
//!     #     std::fs::create_dir(&dir).expect("create doctest directory");
//!     #     let dir = ScratchDir(dir);
//!         let matrix_path = "matrix.csv";
//!         let header_path = "header.csv";
//!     #     let matrix_path = dir.0.join(matrix_path);
//!     #     let header_path = dir.0.join(header_path);
//!     #     let matrix_path = matrix_path.to_str().expect("UTF-8 temp path");
//!     #     let header_path = header_path.to_str().expect("UTF-8 temp path");
//!         let a = ml_matrix("1 2;3 4");
//!         a.write(matrix_path).expect("Can't write file");
//!
//!         let b = ml_matrix("1 2; 3 4; 5 6");
//!         b.write_with_header(header_path, vec!["odd", "even"])
//!             .expect("Can't write header file");
//!     # }
//!         println!("Complete!")
//!     }
//!     ```
//!
//! Also, you can read matrix from csv.
//!
//! * Type: `read(&str, bool, char) -> Result<Matrix, Box<Error>>`
//! * Description: `read(file_path, is_header, delimiter)`
//!
//!     ```no_run
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         # #[cfg(feature="csv")]
//!         # {
//!         // `csv` feature should be required
//!         let a = Matrix::read("example_data/matrix.csv", false, ',')
//!             .expect("Can't read matrix.csv file");
//!         a.print();
//!         # }
//!         //       c[0] c[1]
//!         // r[0]     1    2
//!         // r[1]     3    4
//!     }
//!     ```
//!
//! ### Convert to DataFrame (Recommended)
//!
//! To write columns or rows, `DataFrame` and `nc` feature could be the best choice.
//!
//! * `nc` feature should be required - `netcdf` or `libnetcdf` are prerequisites.
//!
//! ```no_run
//! #[macro_use]
//! extern crate peroxide;
//! use peroxide::fuga::*;
//!
//! fn main() {
//!     let a = matrix(c!(1,2,3,4,5,6), 3, 2, Col);
//!
//!     // Construct DataFrame
//!     let mut df = DataFrame::new(vec![]);
//!     df.push("x", Series::new(a.col(0)));
//!     df.push("y", Series::new(a.col(1)));
//!
//!     // Write nc file (`nc` feature should be required)
//!     # #[cfg(feature="nc")]
//!     # {
//!     df.write_nc("data.nc").expect("Can't write data.nc");
//!
//!     // Read nc file (`nc` feature should be required)
//!     let dg = DataFrame::read_nc("data.nc").expect("Can't read data.nc");
//!     let x: Vec<f64> = dg["x"].to_vec();
//!     let y: Vec<f64> = dg["y"].to_vec();
//!
//!     assert_eq!(a.col(0), x);
//!     assert_eq!(a.col(1), y);
//!     # }
//! }
//! ```
//!
//! ## Concatenation
//!
//! There are two options to concatenate matrices.
//!
//! * `cbind`: Concatenate two matrices by column direction.
//! * `rbind`: Concatenate two matrices by row direction.
//!
//! ```rust
//! use peroxide::fuga::*;
//!
//! fn main() -> Result<(), Box<dyn Error>> {
//!     let a = ml_matrix("1 2;3 4");
//!     let b = ml_matrix("5 6;7 8");
//!
//!     cbind(a.clone(), b.clone())?.print();
//!     //      c[0] c[1] c[2] c[3]
//!     // r[0]    1    2    5    7
//!     // r[1]    3    4    6    8
//!
//!     rbind(a, b)?.print();
//!     //      c[0] c[1]
//!     // r[0]    1    2
//!     // r[1]    3    4
//!     // r[2]    5    6
//!     // r[3]    7    8
//!
//!     Ok(())
//! }
//! ```
//!
//! ## Matrix operations
//!
//! * In peroxide, can use basic operations between matrices. I'll show you by examples.
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix!(1;4;1, 2, 2, Row);
//!         (a.clone() + 1).print(); // -, *, / are also available
//!         //      c[0] c[1]
//!         // r[0]    2    3
//!         // r[1]    4    5
//!
//!         let b = matrix!(5;8;1, 2, 2, Row);
//!         (a.clone() + b.clone()).print(); // - is also available
//!         //      c[0] c[1]
//!         // r[0]    6    8
//!         // r[1]   10   12
//!
//!         (a.clone() * b.clone()).print(); // Matrix multiplication
//!         //      c[0] c[1]
//!         // r[0]   19   22
//!         // r[1]   43   50
//!     }
//!     ```
//!
//! * `clone` is too annoying - We can use reference operations!
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = ml_matrix("1 2;3 4");
//!         let b = ml_matrix("5 6;7 8");
//!
//!         (&a + 1).print();
//!         (&a + &b).print();
//!         (&a - &b).print();
//!         (&a * &b).print();
//!     }
//!     ```
//!
//! ## Extract & modify components
//!
//! * In peroxide, matrix data is saved as linear structure.
//! * But you can use two-dimensional index to extract or modify components.
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let mut a = matrix!(1;4;1, 2, 2, Row);
//!         a[(0,0)].print();   // 1
//!         a[(0,0)] = 2f64;    // Modify component
//!         a.print();
//!         //       c[0] c[1]
//!         //  r[0]    2    2
//!         //  r[1]    3    4
//!     }
//!     ```
//!
//! ## Conversion to `Vec<f64>`
//!
//! * Just use `row` or `col` method (I already showed at Basic method section).
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix!(1;4;1, 2, 2, Row);
//!         a.row(0).print(); // [1, 2]
//!         assert_eq!(a.row(0), vec![1f64, 2f64]);
//!     }
//!     ```
//!
//! ## Useful constructor
//!
//! * `zeros(usize, usize)`: Construct matrix which elements are all zero
//! * `eye(usize)`: Identity matrix
//! * `rand(usize, usize)`: Construct random uniform matrix (from 0 to 1)
//! * `rand_with_rng(usize, usize, &mut Rng)`: Construct random matrix with user-defined RNG
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = zeros(2, 2);
//!         assert_eq!(a, ml_matrix("0 0;0 0"));
//!
//!         let b = eye(2);
//!         assert_eq!(b, ml_matrix("1 0;0 1"));
//!
//!         # #[cfg(feature = "rand")] {
//!         let c = rand(2, 2);
//!         c.print(); // Random 2x2 matrix
//!         # }
//!     }
//!     ```
//! # Linear Algebra
//!
//! ## Transpose
//!
//! * Caution: Transpose does not consume the original value.
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix!(1;4;1, 2, 2, Row);
//!         a.transpose().print();
//!         // Or you can use shorter one
//!         a.t().print();
//!         //      c[0] c[1]
//!         // r[0]    1    3
//!         // r[1]    2    4
//!     }
//!     ```
//!
//! ## LU Decomposition
//!
//! * Peroxide uses **complete pivoting** for LU decomposition - Very stable
//! * Since there are lots of causes to generate error, you should use `Option`
//! * `lu` returns `PQLU`
//!     * `PQLU` has four field - `p`, `q`, `l` , `u`
//!     * `p` means row permutations
//!     * `q` means column permutations
//!     * `l` means lower triangular matrix
//!     * `u` menas upper triangular matrix
//! * The structure of `PQLU` is as follows:
//!
//!     ```rust
//!     use peroxide::fuga::*;
//!
//!     #[derive(Debug, Clone)]
//!     pub struct PQLU {
//!         pub p: Vec<usize>,
//!         pub q: Vec<usize>,
//!         pub l: Matrix,
//!         pub u: Matrix,
//!     }
//!     ```
//!
//! * Example of LU decomposition:
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix(c!(1,2,3,4), 2, 2, Row);
//!         let pqlu = a.lu();
//!         let (p,q,l,u) = (pqlu.p, pqlu.q, pqlu.l, pqlu.u);
//!         assert_eq!(p, vec![1]); // swap 0 & 1 (Row)
//!         assert_eq!(q, vec![1]); // swap 0 & 1 (Col)
//!         assert_eq!(l, matrix(c!(1,0,0.5,1),2,2,Row));
//!         //      c[0] c[1]
//!         // r[0]    1    0
//!         // r[1]  0.5    1
//!         assert_eq!(u, matrix(c!(4,3,0,-0.5),2,2,Row));
//!         //      c[0] c[1]
//!         // r[0]    4    3
//!         // r[1]    0 -0.5
//!     }
//!     ```
//!
//! ## Determinant
//!
//! * Peroxide uses LU decomposition to obtain determinant ($ \mathcal{O}(n^3) $)
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix!(1;4;1, 2, 2, Row);
//!         assert_eq!(a.det(), -2f64);
//!     }
//!     ```
//!
//! ## Inverse matrix
//!
//! * Peroxide uses LU decomposition (via GECP) to obtain inverse matrix.
//! * It needs two sub functions - `inv_l`, `inv_u`
//!     * For inverse of `L, U`, I use block partitioning. For example, for lower triangular matrix :
//!       $$ \begin{aligned} L &= \begin{pmatrix} L_1 & \mathbf{0} \\\ L_2 & L_3 \end{pmatrix} \\\ L^{-1} &= \begin{pmatrix} L_1^{-1} & \mathbf{0} \\\ -L_3^{-1}L_2 L_1^{-1} & L_3^{-1} \end{pmatrix} \end{aligned} $$
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix!(1;4;1, 2, 2, Row);
//!         a.inv().print();
//!         //      c[0] c[1]
//!         // r[0]   -2    1
//!         // r[1]  1.5 -0.5
//!     }
//!     ```
//!
//! ## Tips for LU, Det, Inverse
//!
//! * If you save `self.lu()` rather than the direct use of `self.det()` or `self.lu()` then you can get better performance (via memoization)
//!
//! ```rust
//! use peroxide::fuga::*;
//!
//! let a = ml_matrix("1 2;3 4");
//! let pqlu = a.lu();  // Memoization of LU
//! pqlu.det().print(); // Same as a.det() but do not need an additional LU
//! pqlu.inv().print(); // Same as a.inv() but do not need an additional LU
//! ```
//!
//! ## QR Decomposition
//!
//! * Use `dgeqrf` of LAPACK with the `O3` feature, and Householder reflections without it
//! * Return `QR` structure.
//!     
//!     ```ignore
//!     pub struct QR {
//!         pub q: Matrix,
//!         pub r: Matrix,
//!     }
//!     ```
//!
//! * Example
//!     
//!     ```ignore
//!     use peroxide::fuga::*;
//!
//!     let a = ml_matrix("
//!         1 -1 4;
//!         1 4 -2;
//!         1 4 2;
//!         1 -1 0
//!     ");
//!
//!     // QR decomposition
//!     let qr = a.qr();
//!
//!     qr.q().print();
//!     //         c[0]    c[1]    c[2]
//!     // r[0]    -0.5     0.5    -0.5
//!     // r[1]    -0.5 -0.5000  0.5000
//!     // r[2]    -0.5 -0.5000    -0.5
//!     // r[3]    -0.5     0.5  0.5000
//!
//!     qr.r().print();
//!     //      c[0] c[1] c[2]
//!     // r[0]   -2   -3   -2
//!     // r[1]    0   -5    2
//!     // r[2]    0    0   -4
//!     ```
//!
//! ## Singular Value Decomposition
//!
//! * Use `dgesvd` of LAPACK with the `O3` feature, and the Golub-Reinsch algorithm without it
//! * Return `SVD` structure
//!
//!     ```no_run
//!     use peroxide::fuga::*;
//!
//!     pub struct SVD {
//!         pub s: Vec<f64>,
//!         pub u: Matrix,
//!         pub vt: Matrix,
//!     }
//!     ```
//!
//! * Example
//!
//!     ```
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = ml_matrix("3 2 2;2 3 -2");
//!
//!         // Full SVD
//!         let svd = a.svd();
//!         assert!(eq_vec(&vec![5f64, 3f64], &svd.s, 1e-7));
//!
//!         // Or Truncated SVD
//!         let svd2 = svd.truncated();
//!         assert!(eq_vec(&vec![5f64, 3f64], &svd2.s, 1e-7));
//!
//!         // Or Thin SVD (much faster if the numbers of rows and columns are very different)
//!         let svd3 = a.thin_svd();
//!         assert!(eq_vec(&vec![5f64, 3f64], &svd3.s, 1e-7));
//!     }
//!     ```
//!
//! ## Cholesky Decomposition
//!
//! * Use `dpotrf` of LAPACK
//! * Return Matrix (But there can be panic! - Not symmetric or Not positive definite)
//! * Example
//!
//!     ```rust
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = ml_matrix("1 2;2 5");
//!         #[cfg(feature = "O3")]
//!         {
//!             let u = a.cholesky(Upper);
//!             assert_eq!(u, ml_matrix("1 2;0 1"));
//!
//!             let l = a.cholesky(Lower);
//!             assert_eq!(l, ml_matrix("1 0;2 1"));
//!         }
//!         a.print();
//!     }
//!     ```
//!
//! ## Moore-Penrose Pseudo Inverse
//!
//! * $ X^\dagger = \left(X^T X\right)^{-1} X^T $
//! * For `O3` feature, peroxide use SVD to obtain pseudo inverse
//!
//!     ```rust
//!     #[macro_use]
//!     extern crate peroxide;
//!     use peroxide::fuga::*;
//!
//!     fn main() {
//!         let a = matrix!(1;4;1, 2, 2, Row);
//!         let pinv_a = a.pseudo_inv();
//!         let inv_a = a.inv();
//!
//!         assert_eq!(inv_a, pinv_a); // Nearly equal (not actually equal)
//!     }
//!     ```

#[cfg(feature = "csv")]
extern crate csv;

#[cfg(feature = "csv")]
use self::csv::{ReaderBuilder, StringRecord, WriterBuilder};

#[cfg(feature = "O3")]
extern crate blas;
#[cfg(feature = "parallel")]
use rayon::iter::{IntoParallelIterator, IntoParallelRefIterator, ParallelIterator};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

pub use self::Shape::{Col, Row};
use crate::numerical::eigen::jacobi_eigenvalues;
#[cfg(feature = "O3")]
use crate::structure::blas_lapack::{
    dgecon, dgemm, dgemv, dgeqrf, dgesvd, dgetrf, dgetri, dgetrs, dorgqr, dpotrf,
};
use crate::structure::dataframe::{Series, TypedVector};
use crate::structure::vector::dot_f64_unrolled;
#[cfg(feature = "parallel")]
use crate::traits::math::{ParallelInnerProduct, ParallelNormed};
use crate::traits::sugar::ScalableMut;
use crate::traits::{
    fp::{FPMatrix, FPVector},
    general::Algorithm,
    math::{InnerProduct, LinearOp, MatrixProduct, Norm, Normed, Vector},
    matrix::{Form, LinearAlgebra, MatrixTrait, SolveKind, PQLU, QR, SVD, UPLO, WAZD},
    mutable::MutMatrix,
};
#[allow(unused_imports)]
use crate::util::{
    low_level::swap_vec_ptr,
    non_macro::{eye, zeros},
    useful::{nearly_eq, tab},
};
use peroxide_num::{ExpLogOps, Numeric, PowOps, TrigOps};
use std::cmp::{max, min};
#[cfg(feature = "O3")]
use std::convert::TryFrom;
pub use std::error::Error;
use std::fmt;
use std::ops::{Add, Div, Index, IndexMut, Mul, Neg, Sub};

pub type Perms = Vec<(usize, usize)>;

/// To select matrices' binding.
///
/// Row - Row binding
/// Col - Column binding
///
/// # Examples
/// ```
/// use peroxide::fuga::*;
///
/// let a = matrix(vec![1,2,3,4], 2, 2, Row);
/// let b = matrix(vec![1,2,3,4], 2, 2, Col);
/// println!("{}", a); // Similar to [[1,2],[3,4]]
/// println!("{}", b); // Similar to [[1,3],[2,4]]
/// ```
#[derive(Default, Debug, PartialEq, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
pub enum Shape {
    #[default]
    Col,
    Row,
}

/// Print for Shape
impl fmt::Display for Shape {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let to_display = match self {
            Row => "Row",
            Col => "Col",
        };
        write!(f, "{}", to_display)
    }
}

/// R-like matrix structure
///
/// The fields are private to protect the invariant `data.len() == row * col`,
/// which the internal unsafe code (raw pointers, BLAS calls) relies on.
/// Construct matrices with [`matrix`], the `ml_matrix!` / `py_matrix!` style
/// constructors, or [`MatrixTrait::from_index`], and read the dimensions back
/// with [`Matrix::nrow`], [`Matrix::ncol`], [`MatrixTrait::shape`], and
/// [`Matrix::layout`].
///
/// # Examples
///
/// ```
/// use peroxide::fuga::*;
///
/// let a = matrix(vec![1f64, 2f64, 3f64, 4f64], 2, 2, Row); // [[1,2],[3,4]]
/// assert_eq!(a.nrow(), 2);
/// assert_eq!(a.ncol(), 2);
/// assert_eq!(a.layout(), Row);
/// ```
#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(try_from = "RawMatrix"))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize),
    rkyv(bytecheck(verify))
)]
pub struct Matrix {
    pub(crate) data: Vec<f64>,
    pub(crate) row: usize,
    pub(crate) col: usize,
    pub(crate) shape: Shape,
}

/// Serialized form of [`Matrix`], checked before it becomes a `Matrix`
#[cfg(feature = "serde")]
#[derive(Deserialize)]
#[serde(rename = "Matrix")]
struct RawMatrix {
    data: Vec<f64>,
    row: usize,
    col: usize,
    shape: Shape,
}

#[cfg(feature = "serde")]
impl std::convert::TryFrom<RawMatrix> for Matrix {
    type Error = String;

    fn try_from(raw: RawMatrix) -> Result<Self, Self::Error> {
        let RawMatrix {
            data,
            row,
            col,
            shape,
        } = raw;
        if row.checked_mul(col) != Some(data.len()) {
            return Err(dimension_error(data.len(), row, col));
        }
        Ok(Matrix {
            data,
            row,
            col,
            shape,
        })
    }
}

// SAFETY: `verify` only returns `Ok` if `data.len() == row * col`, the invariant
// that the unsafe code of `Matrix` relies on. The fields are checked beforehand.
#[cfg(feature = "rkyv")]
unsafe impl<C> rkyv::bytecheck::Verify<C> for ArchivedMatrix
where
    C: rkyv::rancor::Fallible + ?Sized,
    C::Error: rkyv::rancor::Source,
{
    fn verify(&self, _: &mut C) -> Result<(), C::Error> {
        let (len, row, col) = (
            self.data.len(),
            self.row.to_native() as usize,
            self.col.to_native() as usize,
        );
        if row.checked_mul(col) != Some(len) {
            rkyv::rancor::fail!(InvalidDimension(dimension_error(len, row, col)));
        }
        Ok(())
    }
}

#[cfg(feature = "rkyv")]
#[derive(Debug)]
struct InvalidDimension(String);

#[cfg(feature = "rkyv")]
impl fmt::Display for InvalidDimension {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.0)
    }
}

#[cfg(feature = "rkyv")]
impl std::error::Error for InvalidDimension {}

#[cfg(any(feature = "serde", feature = "rkyv"))]
fn dimension_error(len: usize, row: usize, col: usize) -> String {
    format!("matrix: data length ({len}) does not match row * col ({row} * {col})")
}

impl Matrix {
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
    pub fn into_vec(self) -> Vec<f64> {
        self.data
    }

    /// Trace of a square matrix (sum of the diagonal entries)
    ///
    /// # Panics
    /// Panics if the matrix is not square.
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = ml_matrix("1 2; 3 4");
    /// assert_eq!(a.trace(), 5f64);
    /// ```
    pub fn trace(&self) -> f64 {
        assert_eq!(self.row, self.col);
        self.data.iter().step_by(self.col + 1).sum()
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
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// // Generator of rotations
    /// let t = 0.5;
    /// let a = matrix(vec![0f64, -t, t, 0f64], 2, 2, Row);
    /// let r = matrix(vec![t.cos(), -t.sin(), t.sin(), t.cos()], 2, 2, Row);
    /// assert_eq!(a.expm(), r); // Nearly equal
    /// ```
    pub fn expm(&self) -> Self {
        crate::numerical::expm::expm(self, f64::abs, f64::exp, |a, b| a * b)
    }

    /// Iterator over the elements, row by row
    ///
    /// The order doesn't depend on the layout. To visit the elements in storage order, use
    /// [`as_slice`](MatrixTrait::as_slice) or [`as_mut_slice`](MatrixTrait::as_mut_slice).
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = matrix(vec![1f64, 3f64, 2f64, 4f64], 2, 2, Col);
    /// assert_eq!(a.iter().sum::<f64>(), 10f64);
    /// assert_eq!(a.into_iter().collect::<Vec<f64>>(), vec![1f64, 2f64, 3f64, 4f64]);
    /// ```
    pub fn iter(&self) -> MatrixIter<'_, f64> {
        MatrixIter::new(&self.data, self.row, self.col, self.shape)
    }
}

/// Iterator over the elements of a matrix, row by row
///
/// It is created by `iter` of `Matrix` or `ComplexMatrix`.
#[derive(Debug, Clone)]
pub struct MatrixIter<'a, T> {
    data: &'a [T],
    row: usize,
    col: usize,
    shape: Shape,
    range: std::ops::Range<usize>,
}

impl<'a, T> MatrixIter<'a, T> {
    pub(crate) fn new(data: &'a [T], row: usize, col: usize, shape: Shape) -> Self {
        MatrixIter {
            data,
            row,
            col,
            shape,
            range: 0..data.len(),
        }
    }

    /// The `k`-th element row by row
    fn get(&self, k: usize) -> &'a T {
        match self.shape {
            Row => &self.data[k],
            Col => &self.data[k % self.col * self.row + k / self.col],
        }
    }
}

impl<'a, T> Iterator for MatrixIter<'a, T> {
    type Item = &'a T;

    fn next(&mut self) -> Option<Self::Item> {
        self.range.next().map(|k| self.get(k))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.range.size_hint()
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.range.nth(n).map(|k| self.get(k))
    }
}

impl<T> DoubleEndedIterator for MatrixIter<'_, T> {
    fn next_back(&mut self) -> Option<Self::Item> {
        self.range.next_back().map(|k| self.get(k))
    }
}

impl<T> ExactSizeIterator for MatrixIter<'_, T> {}

impl<'a> IntoIterator for &'a Matrix {
    type Item = &'a f64;
    type IntoIter = MatrixIter<'a, f64>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// Row by row, like [`Matrix::iter`]
impl IntoIterator for Matrix {
    type Item = f64;
    type IntoIter = std::vec::IntoIter<f64>;

    fn into_iter(self) -> Self::IntoIter {
        if self.shape == Row || self.data.is_empty() {
            self.data.into_iter()
        } else {
            self.change_shape().data.into_iter()
        }
    }
}

// =============================================================================
// Various matrix constructor
// =============================================================================

/// R-like matrix constructor
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix(c!(1,2,3,4), 2, 2, Row);
///     a.print(); // Print matrix
/// }
/// ```
pub fn matrix<T>(v: Vec<T>, r: usize, c: usize, shape: Shape) -> Matrix
where
    T: Into<f64>,
{
    let data = v.into_iter().map(|t| t.into()).collect::<Vec<f64>>();
    // `checked_mul`: a wrapped product must not pass the check in release builds
    assert_eq!(
        Some(data.len()),
        r.checked_mul(c),
        "matrix: data length ({}) does not match row * col ({} * {})",
        data.len(),
        r,
        c
    );
    Matrix {
        data,
        row: r,
        col: c,
        shape,
    }
}

/// R-like matrix constructor (Explicit ver.)
pub fn r_matrix<T>(v: Vec<T>, r: usize, c: usize, shape: Shape) -> Matrix
where
    T: Into<f64>,
{
    matrix(v, r, c, shape)
}

/// Python-like matrix constructor
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = py_matrix(vec![c!(1,2), c!(3,4)]);
///     let b = matrix(c!(1,2,3,4), 2, 2, Row);
///     assert_eq!(a, b);
/// }
/// ```
pub fn py_matrix<T>(v: Vec<Vec<T>>) -> Matrix
where
    T: Into<f64> + Copy,
{
    let r = v.len();
    let c = v[0].len();
    let mut data = vec![0f64; r * c];
    for (i, row) in v.iter().enumerate() {
        for (j, val) in row.iter().enumerate() {
            data[i * c + j] = (*val).into();
        }
    }
    matrix(data, r, c, Row)
}

/// Matlab-like matrix constructor
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = ml_matrix("1 2; 3 4");
///     let b = matrix(c!(1,2,3,4), 2, 2, Row);
///     assert_eq!(a, b);
/// }
/// ```
pub fn ml_matrix(s: &str) -> Matrix where {
    let str_rows: Vec<&str> = s.split(';').collect();
    let r = str_rows.len();
    let str_data = str_rows
        .into_iter()
        .map(|x| x.trim().split(' ').collect::<Vec<&str>>())
        .collect::<Vec<Vec<&str>>>();
    let c = str_data[0].len();
    let data = str_data
        .into_iter()
        .flat_map(|t| {
            t.into_iter()
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<f64>>()
        })
        .collect::<Vec<f64>>();
    matrix(data, r, c, Row)
}

/// Pretty Print
impl fmt::Display for Matrix {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.spread())
    }
}

/// PartialEq implements
impl PartialEq for Matrix {
    fn eq(&self, other: &Matrix) -> bool {
        if self.shape() != other.shape() {
            return false;
        }
        if self.shape == other.shape {
            self.data
                .iter()
                .zip(&other.data)
                .all(|(&x, &y)| nearly_eq(x, y))
        } else {
            self.iter()
                .zip(other.iter())
                .all(|(&x, &y)| nearly_eq(x, y))
        }
    }
}

// Change physical storage order without transposing the logical matrix.
// Group nearby source rows so a wide stride does not repeatedly evict
// cache lines before the next column can use them.
pub(crate) fn reorder<T: Copy + Default>(src: &[T], outer: usize, inner: usize) -> Vec<T> {
    if src.is_empty() || outer == 1 || inner == 1 {
        return src.to_vec();
    }
    if outer.min(inner) < 16 || src.len() < 4096 {
        let mut out = Vec::with_capacity(src.len());
        for j in 0..inner {
            out.extend((0..outer).map(|i| src[i * inner + j]));
        }
        return out;
    }
    let mut out = vec![T::default(); src.len()];
    for first in (0..outer).step_by(32) {
        let end = (first + 32).min(outer);
        for (j, dst) in out.chunks_exact_mut(outer).enumerate() {
            for (i, slot) in dst[first..end].iter_mut().enumerate() {
                *slot = src[(first + i) * inner + j];
            }
        }
    }
    out
}

pub(crate) fn reorder_square<T>(data: &mut [T], n: usize) {
    for base in (0..n).step_by(32) {
        let end = (base + 32).min(n);
        for j in base..n {
            for i in base..end.min(j) {
                data.swap(i * n + j, j * n + i);
            }
        }
    }
}

/// Main matrix structure
#[allow(dead_code)]
impl MatrixTrait for Matrix {
    type Scalar = f64;

    /// Raw pointer for `self.data`
    fn ptr(&self) -> *const f64 {
        self.data.as_ptr()
    }

    /// Raw mutable pointer for `self.data`
    fn mut_ptr(&mut self) -> *mut f64 {
        self.data.as_mut_ptr()
    }

    /// Slice of `self.data`
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = matrix(vec![1,2,3,4], 2, 2, Col);
    /// let b = a.as_slice();
    /// assert_eq!(b, &[1f64,2f64,3f64,4f64]);
    /// ```
    fn as_slice(&self) -> &[f64] {
        &self.data[..]
    }

    /// Mutable slice of `self.data`
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let mut a = matrix(vec![1,2,3,4], 2, 2, Col);
    /// let mut b = a.as_mut_slice();
    /// b[0] = 5f64;
    /// assert_eq!(b, &[5f64, 2f64, 3f64, 4f64]);
    /// assert_eq!(a, matrix(vec![5,2,3,4], 2, 2, Col));
    /// ```
    fn as_mut_slice(&mut self) -> &mut [f64] {
        &mut self.data[..]
    }

    /// Change Bindings
    ///
    /// `Row` -> `Col` or `Col` -> `Row`
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = matrix(vec![1,2,3,4],2,2,Row);
    /// assert_eq!(a.layout(), Row);
    /// let b = a.change_shape();
    /// assert_eq!(b.layout(), Col);
    /// ```
    fn change_shape(&self) -> Self {
        let (outer, inner, shape) = match self.shape {
            Row => (self.row, self.col, Col),
            Col => (self.col, self.row, Row),
        };
        Self {
            data: reorder(&self.data, outer, inner),
            shape,
            row: self.row,
            col: self.col,
        }
    }

    /// Change Bindings Mutably
    ///
    /// `Row` -> `Col` or `Col` -> `Row`
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = matrix(vec![1,2,3,4],2,2,Row);
    /// assert_eq!(a.layout(), Row);
    /// let b = a.change_shape();
    /// assert_eq!(b.layout(), Col);
    /// ```
    fn change_shape_mut(&mut self) {
        if self.row == self.col {
            reorder_square(&mut self.data, self.row);
        } else if self.row.min(self.col) > 1 {
            *self = self.change_shape();
            return;
        }
        self.shape = if self.shape == Row { Col } else { Row };
    }

    /// Spread data(1D vector) to 2D formatted String
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = matrix(vec![1,2,3,4],2,2,Row);
    /// println!("{}", a.spread()); // same as println!("{}", a);
    /// // Result:
    /// //       c[0] c[1]
    /// // r[0]     1    3
    /// // r[1]     2    4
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
                "Result is too large to print - {}x{}\nonly print {}x{} parts:\n{}",
                self.row,
                self.col,
                key_row,
                key_col,
                part.spread()
            );
        }

        // Find maximum length of data
        let mut space: usize = self
            .data
            .iter()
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

                // Select more small thing
                let st = if st1.len() < st2.len() { st1 } else { st2 };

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
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = matrix(c!(1,2,3,4), 2, 2, Row);
    ///     assert_eq!(a.col(0), c!(1,3));
    /// }
    /// ```
    fn col(&self, index: usize) -> Vec<f64> {
        assert!(index < self.col);
        match self.shape {
            Col => self.data[index * self.row..(index + 1) * self.row].to_vec(),
            Row => self
                .data
                .iter()
                .skip(index)
                .step_by(self.col)
                .copied()
                .collect(),
        }
    }

    /// Extract Row
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = matrix(c!(1,2,3,4), 2, 2, Row);
    ///     assert_eq!(a.row(0), c!(1,2));
    /// }
    /// ```
    fn row(&self, index: usize) -> Vec<f64> {
        assert!(index < self.row);
        match self.shape {
            Row => self.data[index * self.col..(index + 1) * self.col].to_vec(),
            Col => self
                .data
                .iter()
                .skip(index)
                .step_by(self.row)
                .copied()
                .collect(),
        }
    }

    /// Extract diagonal components
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = matrix!(1;4;1, 2, 2, Row);
    ///     assert_eq!(a.diag(), c!(1,4));
    /// }
    /// ```
    fn diag(&self) -> Vec<f64> {
        let mut container = vec![0f64; self.row];
        let r = self.row;
        let c = self.col;
        assert_eq!(r, c);
        let c2 = c + 1;
        for (i, slot) in container.iter_mut().enumerate().take(r) {
            *slot = self.data[i * c2];
        }
        container
    }

    /// Transpose
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = matrix(vec![1,2,3,4], 2, 2, Row);
    /// println!("{}", a); // [[1,3],[2,4]]
    /// ```
    fn transpose(&self) -> Self {
        Self {
            data: self.data.clone(),
            row: self.col,
            col: self.row,
            shape: if self.shape == Row { Col } else { Row },
        }
    }

    /// R-like transpose function
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = matrix!(1;4;1, 2, 2, Row);
    ///     assert_eq!(a.transpose(), a.t());
    /// }
    /// ```
    fn t(&self) -> Self {
        self.transpose()
    }

    /// Substitute Col
    #[inline]
    fn subs_col(&mut self, idx: usize, v: &[f64]) {
        for i in 0..self.row {
            self[(i, idx)] = v[i];
        }
    }

    /// Substitute Row
    #[inline]
    fn subs_row(&mut self, idx: usize, v: &[f64]) {
        for j in 0..self.col {
            self[(idx, j)] = v[j];
        }
    }

    /// From index operations
    fn from_index<F, G>(f: F, size: (usize, usize)) -> Matrix
    where
        F: Fn(usize, usize) -> G + Copy,
        G: Into<f64>,
    {
        let row = size.0;
        let col = size.1;

        let mut mat = matrix(vec![0f64; row * col], row, col, Row);

        for i in 0..row {
            for j in 0..col {
                mat[(i, j)] = f(i, j).into();
            }
        }
        mat
    }

    /// Matrix to `Vec<Vec<f64>>`
    ///
    /// To send `Matrix` to `inline-python`
    fn to_vec(&self) -> Vec<Vec<f64>> {
        (0..self.row).map(|i| self.row(i)).collect()
    }

    fn to_diag(&self) -> Matrix {
        assert_eq!(self.row, self.col, "Should be square matrix");
        let mut result = matrix(vec![0f64; self.row * self.col], self.row, self.col, Row);
        let diag = self.diag();
        for i in 0..self.row {
            result[(i, i)] = diag[i];
        }
        result
    }

    /// Submatrix
    ///
    /// # Description
    /// Return below elements of matrix to new matrix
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
    ///
    /// fn main() {
    ///     let a = ml_matrix("1 2 3;4 5 6;7 8 9");
    ///     let b = ml_matrix("5 6;8 9");
    ///     let c = a.submat((1, 1), (2, 2));
    ///     assert_eq!(b, c);   
    /// }
    /// ```
    fn submat(&self, start: (usize, usize), end: (usize, usize)) -> Matrix {
        let row = end.0 + 1 - start.0;
        let col = end.1 + 1 - start.1;
        let mut result = matrix(vec![0f64; row * col], row, col, self.shape);
        for i in 0..row {
            for j in 0..col {
                result[(i, j)] = self[(start.0 + i, start.1 + j)];
            }
        }
        result
    }

    /// Substitute matrix to specific position
    ///
    /// # Description
    /// Substitute below elements of matrix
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
    ///
    /// fn main() {
    ///     let mut a = ml_matrix("1 2 3;4 5 6;7 8 9");
    ///     let b = ml_matrix("1 2;3 4");
    ///     let c = ml_matrix("1 2 3;4 1 2;7 3 4");
    ///     a.subs_mat((1,1), (2,2), &b);
    ///     assert_eq!(a, c);       
    /// }
    /// ```
    fn subs_mat(&mut self, start: (usize, usize), end: (usize, usize), m: &Matrix) {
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

impl Matrix {
    /// Write to CSV
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() -> Result<(), Box<dyn Error>> {
    /// #     struct ScratchDir(std::path::PathBuf);
    /// #     impl Drop for ScratchDir {
    /// #         fn drop(&mut self) { let _ = std::fs::remove_dir_all(&self.0); }
    /// #     }
    /// #     let dir = std::env::temp_dir().join(format!("peroxide-doc-matrix-write-{}", std::process::id()));
    /// #     std::fs::create_dir(&dir)?;
    /// #     let dir = ScratchDir(dir);
    ///     let path = "matrix.csv";
    /// #     let path = dir.0.join(path);
    /// #     let path = path.to_str().expect("UTF-8 temp path");
    ///     let a = matrix(c!(1,2,3,3,2,1), 3, 2, Col);
    ///     a.write(path)?;
    ///
    ///     Ok(())
    /// }
    /// ```
    #[cfg(feature = "csv")]
    pub fn write(&self, file_path: &str) -> Result<(), Box<dyn Error>> {
        let mut wtr = WriterBuilder::new().from_path(file_path)?;
        let r = self.row;
        let c = self.col;
        for i in 0..r {
            let mut record: Vec<String> = vec!["".to_string(); c];
            for j in 0..c {
                record[j] = self[(i, j)].to_string();
            }
            wtr.write_record(record)?;
        }
        wtr.flush()?;
        Ok(())
    }

    /// Write to CSV (with round option)
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() -> Result<(), Box<dyn Error>> {
    /// #     struct ScratchDir(std::path::PathBuf);
    /// #     impl Drop for ScratchDir {
    /// #         fn drop(&mut self) { let _ = std::fs::remove_dir_all(&self.0); }
    /// #     }
    /// #     let dir = std::env::temp_dir().join(format!("peroxide-doc-matrix-write-round-{}", std::process::id()));
    /// #     std::fs::create_dir(&dir)?;
    /// #     let dir = ScratchDir(dir);
    ///     let path = "matrix.csv";
    /// #     let path = dir.0.join(path);
    /// #     let path = path.to_str().expect("UTF-8 temp path");
    ///     let a = matrix(c!(1,2,3,3,2,1), 3, 2, Col);
    ///     a.write_round(path, 0)?;
    ///
    ///     Ok(())
    /// }
    /// ```
    #[cfg(feature = "csv")]
    pub fn write_round(&self, file_path: &str, round: usize) -> Result<(), Box<dyn Error>> {
        let mut wtr = WriterBuilder::new().from_path(file_path)?;
        let r = self.row;
        let c = self.col;
        for i in 0..r {
            let mut record: Vec<String> = vec!["".to_string(); c];
            for j in 0..c {
                record[j] = format!("{:.*}", round, self[(i, j)]);
            }
            wtr.write_record(record)?;
        }
        wtr.flush()?;
        Ok(())
    }

    #[cfg(feature = "csv")]
    pub fn write_with_header(
        &self,
        file_path: &str,
        header: Vec<&str>,
    ) -> Result<(), Box<dyn Error>> {
        let mut wtr = WriterBuilder::new().from_path(file_path)?;
        let r = self.row;
        let c = self.col;
        assert_eq!(c, header.len());
        wtr.write_record(header)?;
        for i in 0..r {
            let mut record: Vec<String> = vec!["".to_string(); c];
            for j in 0..c {
                record[j] = self[(i, j)].to_string();
            }
            wtr.write_record(record)?;
        }
        wtr.flush()?;
        Ok(())
    }

    #[cfg(feature = "csv")]
    pub fn write_with_header_round(
        &self,
        file_path: &str,
        header: Vec<&str>,
        round: usize,
    ) -> Result<(), Box<dyn Error>> {
        let mut wtr = WriterBuilder::new().from_path(file_path)?;
        let r = self.row;
        let c = self.col;
        assert_eq!(c, header.len());
        wtr.write_record(header)?;
        for i in 0..r {
            let mut record: Vec<String> = vec!["".to_string(); c];
            for j in 0..c {
                record[j] = format!("{:.*}", round, self[(i, j)]);
            }
            wtr.write_record(record)?;
        }
        wtr.flush()?;
        Ok(())
    }

    /// Read from CSV
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() -> Result<(), Box<dyn Error>> {
    /// #     struct ScratchDir(std::path::PathBuf);
    /// #     impl Drop for ScratchDir {
    /// #         fn drop(&mut self) { let _ = std::fs::remove_dir_all(&self.0); }
    /// #     }
    /// #     let dir = std::env::temp_dir().join(format!("peroxide-doc-matrix-read-{}", std::process::id()));
    /// #     std::fs::create_dir(&dir)?;
    /// #     let dir = ScratchDir(dir);
    ///     let path = "matrix.csv";
    /// #     let path = dir.0.join(path);
    /// #     let path = path.to_str().expect("UTF-8 temp path");
    ///     let a = matrix(c!(1,2,3,3,2,1), 3, 2, Col);
    ///     a.write_round(path, 0)?;
    ///
    ///     let b = Matrix::read(path, false, ',')?; // header = false, delimiter = ','
    ///     println!("{}", b);
    ///
    ///     Ok(())
    /// }
    /// ```
    #[cfg(feature = "csv")]
    pub fn read(file_path: &str, header: bool, delimiter: char) -> Result<Matrix, Box<dyn Error>> {
        let mut rdr = ReaderBuilder::new()
            .has_headers(header)
            .delimiter(delimiter as u8)
            .from_path(file_path)?;

        let records = rdr
            .records()
            .collect::<Result<Vec<StringRecord>, csv::Error>>()?;
        let result = records;

        let l_row = result.len();
        let l_col = result[0].len();

        let mut m = matrix(vec![0f64; l_row * l_col], l_row, l_col, Row);

        for i in 0..l_row {
            for j in 0..l_col {
                m[(i, j)] = result[i][j].parse::<f64>().unwrap();
            }
        }

        Ok(m)
    }
    /// Matrix from series
    ///
    /// # Example
    /// ```rust
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = Series::new(c!(1,2,3,4));
    ///     let m = Matrix::from_series(&a, 2, 2, Row);
    ///     
    ///     assert_eq!(m, matrix(c!(1,2,3,4), 2, 2, Row));
    /// }
    /// ```
    pub fn from_series(series: &Series, row: usize, col: usize, shape: Shape) -> Self {
        let v: Vec<f64> = series.to_vec();
        matrix(v, row, col, shape)
    }

    /// From index operations in parallel
    #[cfg(feature = "parallel")]
    fn par_from_index<F, G>(f: F, size: (usize, usize)) -> Matrix
    where
        F: Fn(usize, usize) -> G + Copy + Send + Sync,
        G: Into<f64>,
    {
        let row = size.0;
        let col = size.1;

        let data = (0..row)
            .into_par_iter()
            .flat_map(|i| {
                (0..col)
                    .into_par_iter()
                    .map(|j| f(i, j).into())
                    .collect::<Vec<f64>>()
            })
            .collect::<Vec<f64>>();
        matrix(data, row, col, Row)
    }
}

// =============================================================================
// Mathematics for Matrix
// =============================================================================

/// Applies `f(x, y)` in place, where `x` runs over `out` and `y` over the elements of `rhs`
/// in the same storage order as `out`.
///
/// `out` is stored in `rhs.shape` when `same_layout` holds, and in the opposite layout
/// otherwise. The opposite layout is read with strides instead of copying `rhs`, in the
/// element order of `rhs.change_shape().data`.
fn zip_assign(out: &mut [f64], rhs: &Matrix, same_layout: bool, f: impl Fn(f64, f64) -> f64) {
    if same_layout {
        for (x, &y) in out.iter_mut().zip(&rhs.data) {
            *x = f(*x, y);
        }
        return;
    }
    let (outer, inner) = storage_dims(rhs);
    if out.is_empty() || outer == 0 {
        return;
    }
    for (j, line) in out.chunks_exact_mut(outer).enumerate() {
        for (x, &y) in line.iter_mut().zip(rhs.data[j..].iter().step_by(inner)) {
            *x = f(*x, y);
        }
    }
}

/// New buffer holding `f(x, y)`, with `x` from `lhs` and `y` paired as in [`zip_assign`].
fn zip_new(lhs: &[f64], rhs: &Matrix, same_layout: bool, f: impl Fn(f64, f64) -> f64) -> Vec<f64> {
    if same_layout {
        return lhs.iter().zip(&rhs.data).map(|(&x, &y)| f(x, y)).collect();
    }
    let (outer, inner) = storage_dims(rhs);
    let mut out = Vec::with_capacity(lhs.len());
    if lhs.is_empty() || outer == 0 {
        return out;
    }
    for (j, line) in lhs.chunks_exact(outer).enumerate() {
        out.extend(
            line.iter()
                .zip(rhs.data[j..].iter().step_by(inner))
                .map(|(&x, &y)| f(x, y)),
        );
    }
    out
}

/// Number of contiguous lines and their length in the storage of `m`
fn storage_dims(m: &Matrix) -> (usize, usize) {
    match m.shape {
        Row => (m.row, m.col),
        Col => (m.col, m.row),
    }
}

/// Elementwise `f(lhs, rhs)` of two matrices with equal dimensions, reusing the buffer of `lhs`
fn zip_owned(lhs: Matrix, rhs: &Matrix, f: impl Fn(f64, f64) -> f64) -> Matrix {
    assert_eq!(lhs.row, rhs.row);
    assert_eq!(lhs.col, rhs.col);
    let mut lhs = lhs;
    let same_layout = lhs.shape == rhs.shape;
    zip_assign(&mut lhs.data, rhs, same_layout, f);
    lhs
}

/// Elementwise `f(lhs, rhs)` of two matrices with equal dimensions, in the layout of `lhs`
fn zip_ref(lhs: &Matrix, rhs: &Matrix, f: impl Fn(f64, f64) -> f64) -> Matrix {
    assert_eq!(lhs.row, rhs.row);
    assert_eq!(lhs.col, rhs.col);
    let data = zip_new(&lhs.data, rhs, lhs.shape == rhs.shape, f);
    matrix(data, lhs.row, lhs.col, lhs.shape)
}

/// Elementwise `f(x)` reusing the buffer of `m`
fn map_owned(mut m: Matrix, f: impl Fn(f64) -> f64) -> Matrix {
    for x in m.data.iter_mut() {
        *x = f(*x);
    }
    m
}

impl Vector for Matrix {
    type Scalar = f64;

    fn add_vec(&self, other: &Self) -> Self {
        zip_ref(self, other, |x, y| x + y)
    }

    fn sub_vec(&self, other: &Self) -> Self {
        zip_ref(self, other, |x, y| x - y)
    }

    fn mul_scalar(&self, other: Self::Scalar) -> Self {
        self.fmap(|x| x * other)
    }
}

/// Largest sum of absolute values among the `count` rows or columns of a matrix
///
/// `contiguous` tells whether the elements of one row or column are adjacent in `data`.
pub(crate) fn max_abs_sum<T: Copy>(
    data: &[T],
    count: usize,
    contiguous: bool,
    abs: impl Fn(T) -> f64,
) -> f64 {
    if data.is_empty() {
        return 0f64;
    }
    let mut sums = vec![0f64; count];
    if contiguous {
        for (s, line) in sums.iter_mut().zip(data.chunks_exact(data.len() / count)) {
            *s = line.iter().map(|&x| abs(x)).sum();
        }
    } else {
        for line in data.chunks_exact(count) {
            for (s, &x) in sums.iter_mut().zip(line) {
                *s += abs(x);
            }
        }
    }
    max_or_nan(sums.into_iter())
}

/// Maximum of non-negative numbers. Unlike `f64::max`, this keeps NaN.
fn max_or_nan(xs: impl Iterator<Item = f64>) -> f64 {
    xs.fold(0f64, |m, x| if x > m || x.is_nan() { x } else { m })
}

impl Normed for Matrix {
    type UnsignedScalar = f64;

    /// Norm of Matrix
    ///
    /// * `F`: Frobenius norm
    /// * `L1`: Largest absolute column sum
    /// * `LInf`: Largest absolute row sum
    /// * `L2`: Largest singular value
    /// * `Lpq(p, q)`: `p`-norm of each column, then `q`-norm of the results
    ///
    /// # Example
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = ml_matrix("1 2;3 4");
    /// assert_eq!(a.norm(Norm::F), (1f64 + 4f64 + 9f64 + 16f64).sqrt());
    /// ```
    fn norm(&self, kind: Norm) -> f64 {
        match kind {
            Norm::F => crate::structure::vector::euclidean_norm(&self.data),
            Norm::Lpq(p, q) => {
                let mut s = 0f64;
                for j in 0..self.col {
                    let mut s_row = 0f64;
                    for i in 0..self.row {
                        s_row += self[(i, j)].abs().powf(p);
                    }
                    s += s_row.powf(q / p);
                }
                s.powf(1f64 / q)
            }
            Norm::L1 => max_abs_sum(&self.data, self.col, self.shape == Col, f64::abs),
            Norm::LInf => max_abs_sum(&self.data, self.row, self.shape == Row, f64::abs),
            Norm::L2 => {
                // Scaled, since the elements of A^T A can overflow or underflow
                let scale = max_or_nan(self.data.iter().map(|x| x.abs()));
                if scale == 0f64 || !scale.is_finite() {
                    return scale;
                }
                let a = self.fmap(|x| x / scale);
                // A A^T and A^T A have the same nonzero eigenvalues. Keep
                // the Jacobi problem and its workspace on the smaller axis.
                let gram = if a.row < a.col {
                    &a * &a.t()
                } else {
                    &a.t() * &a
                };
                // Only the largest eigenvalue is needed: skip eigenvectors and sorting.
                let eig = jacobi_eigenvalues(gram);
                scale * eig.norm(Norm::LInf).sqrt()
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

#[cfg(feature = "parallel")]
impl ParallelNormed for Matrix {
    type UnsignedScalar = f64;

    /// Parallel version of norm
    ///
    /// # Example
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = ml_matrix("1 2;3 4");
    /// assert_eq!(a.par_norm(Norm::F), (1f64 + 4f64 + 9f64 + 16f64).sqrt());
    /// ```
    ///
    fn par_norm(&self, kind: Norm) -> f64 {
        match kind {
            Norm::F => crate::structure::vector::euclidean_norm(&self.data),
            Norm::Lpq(p, q) => {
                let column_term = |j| {
                    // Same per-column summation order as indexing `self[(i, j)]`.
                    let s_row = match self.shape {
                        Col => self.data[j * self.row..(j + 1) * self.row]
                            .iter()
                            .map(|x| x.abs().powf(p))
                            .sum::<f64>(),
                        Row => self
                            .data
                            .iter()
                            .skip(j)
                            .step_by(self.col)
                            .map(|x| x.abs().powf(p))
                            .sum::<f64>(),
                    };
                    s_row.powf(q / p)
                };
                // Zero or one column cannot split. Multiple columns keep Rayon's
                // reduction tree even in a one-worker pool.
                let s = if self.col <= 1 {
                    (0..self.col).map(column_term).sum::<f64>()
                } else {
                    (0..self.col).into_par_iter().map(column_term).sum::<f64>()
                };
                s.powf(1f64 / q)
            }
            Norm::L1 | Norm::LInf | Norm::L2 => self.norm(kind),
            Norm::Lp(_) => unimplemented!(),
        }
    }
}

/// Frobenius inner product
impl InnerProduct for Matrix {
    fn dot(&self, rhs: &Self) -> f64 {
        if self.shape == rhs.shape {
            self.data.dot(&rhs.data)
        } else {
            #[cfg(feature = "O3")]
            {
                self.data.dot(&rhs.change_shape().data)
            }
            #[cfg(not(feature = "O3"))]
            {
                dot_transposed_layout(&self.data, rhs)
            }
        }
    }
}

/// `xs.dot(&rhs.change_shape().data)` without materializing the reshaped copy.
///
/// Reads `rhs` in the opposite storage order and accumulates exactly as
/// `dot_f64_unrolled`: eight interleaved partial sums over full chunks of eight,
/// a sequential tail, and the same final reduction tree.
#[cfg(not(feature = "O3"))]
fn dot_transposed_layout(xs: &[f64], rhs: &Matrix) -> f64 {
    let (outer, inner) = match rhs.shape {
        Row => (rhs.row, rhs.col),
        Col => (rhs.col, rhs.row),
    };
    let n = xs.len().min(rhs.data.len());
    let full = n - n % 8;
    let mut s = [0f64; 8];
    let mut tail = 0f64;
    let ys = (0..inner).flat_map(|j| (0..outer).map(move |i| rhs.data[i * inner + j]));
    for (k, (&x, y)) in xs[..n].iter().zip(ys).enumerate() {
        if k < full {
            s[k % 8] += x * y;
        } else {
            tail += x * y;
        }
    }
    (((s[0] + s[1]) + (s[2] + s[3])) + ((s[4] + s[5]) + (s[6] + s[7]))) + tail
}

/// Frobenius inner product in parallel
#[cfg(feature = "parallel")]
impl ParallelInnerProduct for Matrix {
    fn par_dot(&self, rhs: &Self) -> f64 {
        if self.shape == rhs.shape {
            self.data.par_dot(&rhs.data)
        } else {
            self.data.par_dot(&rhs.change_shape().data)
        }
    }
}

/// Matrix as Linear operator for Vector
impl LinearOp<Vec<f64>, Vec<f64>> for Matrix {
    fn apply(&self, other: &Vec<f64>) -> Vec<f64> {
        assert_eq!(self.col, other.len(), "gemv: b.len() must equal a.col");
        let mut c = vec![0f64; self.row];
        matvec::<true>(&self.data, self.shape == Row, 1., other, 0., &mut c);
        c
    }
}

// Preserve the layout previously produced by successive column and row binds.
pub(crate) fn kron_data<M, T>(a: &M, b: &M, layout: Shape) -> (Vec<T>, usize, usize, Shape)
where
    M: MatrixTrait<Scalar = T>,
    T: Copy + Mul<Output = T>,
{
    let (m, n) = a.shape();
    let (p, q) = b.shape();
    let rows = m.checked_mul(p).expect("Kronecker row count overflow");
    let cols = n.checked_mul(q).expect("Kronecker column count overflow");
    let size = rows.checked_mul(cols).expect("Kronecker size overflow");
    let mut data = Vec::with_capacity(size);
    let shape = if m == 1 && n == 1 {
        layout
    } else if m == 1 {
        Col
    } else {
        Row
    };
    if size != 0 {
        if shape == Col {
            for j in 0..n {
                let x = a[(0, j)];
                for l in 0..q {
                    data.extend((0..p).map(|k| x * b[(k, l)]));
                }
            }
        } else {
            for i in 0..m {
                for k in 0..p {
                    for j in 0..n {
                        let x = a[(i, j)];
                        if layout == Row {
                            data.extend(b.as_slice()[k * q..(k + 1) * q].iter().map(|&y| x * y));
                        } else {
                            data.extend((0..q).map(|l| x * b[(k, l)]));
                        }
                    }
                }
            }
        }
    }
    (data, rows, cols, shape)
}

// Keep mixed-layout traversal out of the same-layout hot path.
#[inline(never)]
fn hadamard_mixed(lhs: &Matrix, rhs: &Matrix) -> Matrix {
    let data = if lhs.row <= 1 || lhs.col <= 1 {
        zip_new(&lhs.data, rhs, true, |x, y| x * y)
    } else {
        hadamard_mixed_data(lhs, rhs)
    };
    Matrix {
        data,
        row: lhs.row,
        col: lhs.col,
        shape: lhs.shape,
    }
}

fn hadamard_mixed_data(lhs: &Matrix, rhs: &Matrix) -> Vec<f64> {
    let (outer, inner) = storage_dims(rhs);
    // Small operands or a short output stride favor reading RHS sequentially.
    if lhs.data.len() < 256 || outer < 4 {
        let mut out = vec![0.0; lhs.data.len()];
        for (i, src) in rhs.data.chunks_exact(inner).enumerate() {
            for (j, &y) in src.iter().enumerate() {
                let k = j * outer + i;
                out[k] = lhs.data[k] * y;
            }
        }
        return out;
    }

    // For inputs larger than L1, strides of four 64-byte cache lines or
    // multiples of that stride can concentrate reads in fewer sets. Reuse
    // adjacent RHS values on the same visit in that case.
    const WIDTH: usize = 4;
    if lhs.data.len() >= 8192 && inner % (WIDTH * 8) == 0 {
        return hadamard_grouped::<WIDTH>(&lhs.data, &rhs.data, outer, inner);
    }
    zip_new(&lhs.data, rhs, false, |x, y| x * y)
}

fn hadamard_grouped<const WIDTH: usize>(
    lhs: &[f64],
    rhs: &[f64],
    outer: usize,
    inner: usize,
) -> Vec<f64> {
    let mut out = vec![0.0; lhs.len()];
    let group = WIDTH * outer;
    for (block, (dst, lhs)) in out
        .chunks_exact_mut(group)
        .zip(lhs.chunks_exact(group))
        .enumerate()
    {
        let first = block * WIDTH;
        for (i, src) in rhs.chunks_exact(inner).enumerate() {
            for (j, &y) in src[first..][..WIDTH].iter().enumerate() {
                let k = j * outer + i;
                dst[k] = lhs[k] * y;
            }
        }
    }
    out
}

impl MatrixProduct for Matrix {
    fn kronecker(&self, other: &Self) -> Self {
        let (data, row, col, shape) = kron_data(self, other, other.shape);
        Self {
            data,
            row,
            col,
            shape,
        }
    }

    fn hadamard(&self, other: &Self) -> Matrix {
        assert_eq!(self.row, other.row);
        assert_eq!(self.col, other.col);
        if self.shape != other.shape {
            return hadamard_mixed(self, other);
        }
        let data = zip_new(&self.data, other, true, |x, y| x * y);
        matrix(data, self.row, self.col, self.shape)
    }
}

// =============================================================================
// Common Properties of Matrix & Vec<f64>
// =============================================================================
/// `Matrix` to `Vec<f64>`
impl From<Matrix> for Vec<f64> {
    fn from(val: Matrix) -> Self {
        val.data
    }
}

/// `&Matrix` to `&Vec<f64>`
impl<'a> From<&'a Matrix> for &'a Vec<f64> {
    fn from(val: &'a Matrix) -> Self {
        &val.data
    }
}

/// `Vec<f64>` to `Matrix`
impl From<Vec<f64>> for Matrix {
    fn from(val: Vec<f64>) -> Self {
        let l = val.len();
        matrix(val, l, 1, Col)
    }
}

impl From<&Vec<f64>> for Matrix {
    fn from(val: &Vec<f64>) -> Self {
        let l = val.len();
        matrix(val.clone(), l, 1, Col)
    }
}

// =============================================================================
// Standard Operation for Matrix (ADD)
// =============================================================================

/// Element-wise addition of Matrix
///
/// # Caution
/// > You should remember ownership.
/// > If you use Matrix `a,b` then you can't use them after.
impl Add<Matrix> for Matrix {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        zip_owned(self, &other, |x, y| x + y)
    }
}

impl<'b> Add<&'b Matrix> for &Matrix {
    type Output = Matrix;

    fn add(self, rhs: &'b Matrix) -> Self::Output {
        self.add_vec(rhs)
    }
}

/// Element-wise addition between Matrix & f64
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix!(1;4;1, 2, 2, Row);
///     assert_eq!(a + 1, matrix!(2;5;1, 2, 2, Row));
/// }
/// ```
impl<T> Add<T> for Matrix
where
    T: Into<f64> + Copy,
{
    type Output = Self;
    fn add(self, other: T) -> Self {
        let s = other.into();
        map_owned(self, |x| x + s)
    }
}

/// Element-wise addition between &Matrix & f64
impl<T> Add<T> for &Matrix
where
    T: Into<f64> + Copy,
{
    type Output = Matrix;
    fn add(self, other: T) -> Self::Output {
        let s = other.into();
        self.fmap(|x| x + s)
    }
}

/// Element-wise addition between f64 & matrix
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix!(1;4;1, 2, 2, Row);
///     assert_eq!(1f64 + a, matrix!(2;5;1, 2, 2, Row));
/// }
/// ```
impl Add<Matrix> for f64 {
    type Output = Matrix;

    fn add(self, other: Matrix) -> Matrix {
        other.add(self)
    }
}

/// Element-wise addition between f64 & &Matrix
impl<'a> Add<&'a Matrix> for f64 {
    type Output = Matrix;

    fn add(self, other: &'a Matrix) -> Self::Output {
        other.add(self)
    }
}

/// Element-wise addition between i32 & Matrix
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix!(1;4;1, 2, 2, Row);
///     assert_eq!(1 + a, matrix!(2;5;1, 2, 2, Row));
/// }
/// ```
impl Add<Matrix> for i32 {
    type Output = Matrix;

    fn add(self, other: Matrix) -> Matrix {
        other.add(self)
    }
}

/// Element-wise addition between i32 & &Matrix
impl<'a> Add<&'a Matrix> for i32 {
    type Output = Matrix;

    fn add(self, other: &'a Matrix) -> Self::Output {
        other.add(self)
    }
}

/// Element-wise addition between usize & matrix
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix!(1;4;1, 2, 2, Row);
///     assert_eq!(1usize + a, matrix!(2;5;1, 2, 2, Row));
/// }
/// ```
impl Add<Matrix> for usize {
    type Output = Matrix;

    fn add(self, other: Matrix) -> Matrix {
        other.add(self as f64)
    }
}

/// Element-wise addition between usize & &Matrix
impl<'a> Add<&'a Matrix> for usize {
    type Output = Matrix;

    fn add(self, other: &'a Matrix) -> Self::Output {
        other.add(self as f64)
    }
}

// =============================================================================
// Standard Operation for Matrix (Neg)
// =============================================================================
/// Negation of Matrix
///
/// # Examples
/// ```
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// let a = matrix(vec![1,2,3,4],2,2,Row);
/// println!("{}", -a); // [[-1,-2],[-3,-4]]
/// ```
impl Neg for Matrix {
    type Output = Self;

    fn neg(self) -> Self {
        map_owned(self, |x| -x)
    }
}

/// Negation of &'a Matrix
impl Neg for &Matrix {
    type Output = Matrix;

    fn neg(self) -> Self::Output {
        self.fmap(|x| -x)
    }
}

// =============================================================================
// Standard Operation for Matrix (Sub)
// =============================================================================
/// Subtraction between Matrix
///
/// # Examples
/// ```
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// let a = matrix(vec![1,2,3,4],2,2,Row);
/// let b = matrix(vec![1,2,3,4],2,2,Col);
/// println!("{}", a - b); // [[0, -1], [1, 0]]
/// ```
impl Sub<Matrix> for Matrix {
    type Output = Self;

    fn sub(self, other: Self) -> Self {
        zip_owned(self, &other, |x, y| x - y)
    }
}

impl<'b> Sub<&'b Matrix> for &Matrix {
    type Output = Matrix;

    fn sub(self, rhs: &'b Matrix) -> Matrix {
        self.sub_vec(rhs)
    }
}

/// Subtraction between Matrix & f64
impl<T> Sub<T> for Matrix
where
    T: Into<f64> + Copy,
{
    type Output = Self;

    fn sub(self, other: T) -> Self {
        let s = other.into();
        map_owned(self, |x| x - s)
    }
}

/// Subtraction between &Matrix & f64
impl<T> Sub<T> for &Matrix
where
    T: Into<f64> + Copy,
{
    type Output = Matrix;

    fn sub(self, other: T) -> Self::Output {
        let s = other.into();
        self.fmap(|x| x - s)
    }
}

/// Subtraction Matrix with f64
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix(vec![1,2,3,4],2,2,Row);
///     assert_eq!(a - 1f64, matrix!(0;3;1, 2, 2, Row));
/// }
/// ```
impl Sub<Matrix> for f64 {
    type Output = Matrix;

    fn sub(self, other: Matrix) -> Matrix {
        // `-(x - s)` rather than `s - x` keeps the historical sign of zero results.
        map_owned(other, |x| -(x - self))
    }
}

impl<'a> Sub<&'a Matrix> for f64 {
    type Output = Matrix;

    fn sub(self, other: &'a Matrix) -> Self::Output {
        other.fmap(|x| -(x - self))
    }
}

impl Sub<Matrix> for i32 {
    type Output = Matrix;

    fn sub(self, other: Matrix) -> Matrix {
        f64::from(self) - other
    }
}

impl<'a> Sub<&'a Matrix> for i32 {
    type Output = Matrix;

    fn sub(self, other: &'a Matrix) -> Self::Output {
        f64::from(self) - other
    }
}

impl Sub<Matrix> for usize {
    type Output = Matrix;

    fn sub(self, other: Matrix) -> Matrix {
        self as f64 - other
    }
}

impl<'a> Sub<&'a Matrix> for usize {
    type Output = Matrix;

    fn sub(self, other: &'a Matrix) -> Self::Output {
        self as f64 - other
    }
}

// =============================================================================
// Multiplication for Matrix
// =============================================================================
/// Element-wise multiplication between Matrix vs f64
impl Mul<f64> for Matrix {
    type Output = Self;

    fn mul(self, other: f64) -> Self {
        map_owned(self, |x| x * other)
    }
}

impl Mul<i64> for Matrix {
    type Output = Self;

    fn mul(self, other: i64) -> Self {
        self.mul(other as f64)
    }
}

impl Mul<i32> for Matrix {
    type Output = Self;

    fn mul(self, other: i32) -> Self {
        self.mul(other as f64)
    }
}

impl Mul<usize> for Matrix {
    type Output = Self;

    fn mul(self, other: usize) -> Self {
        self.mul(other as f64)
    }
}

// impl<'a> Mul<i64> for &'a Matrix {
//     type Output = Matrix;
//
//     fn mul(self, other: i64) -> Self::Output {
//         self.mul(other as f64)
//     }
// }
//
// impl<'a> Mul<i32> for &'a Matrix {
//     type Output = Matrix;
//
//     fn mul(self, other: i32) -> Self::Output {
//         self.mul(other as f64)
//     }
// }
//
// impl<'a> Mul<usize> for &'a Matrix {
//     type Output = Matrix;
//
//     fn mul(self, other: usize) -> Self::Output {
//         self.mul(other as f64)
//     }
// }

impl Mul<Matrix> for f64 {
    type Output = Matrix;

    fn mul(self, other: Matrix) -> Matrix {
        other.mul(self)
    }
}

impl Mul<Matrix> for i64 {
    type Output = Matrix;

    fn mul(self, other: Matrix) -> Matrix {
        other.mul(self as f64)
    }
}

impl Mul<Matrix> for i32 {
    type Output = Matrix;

    fn mul(self, other: Matrix) -> Matrix {
        other.mul(self)
    }
}

impl Mul<Matrix> for usize {
    type Output = Matrix;

    fn mul(self, other: Matrix) -> Matrix {
        other.mul(self as f64)
    }
}

impl<'a> Mul<&'a Matrix> for f64 {
    type Output = Matrix;

    fn mul(self, other: &'a Matrix) -> Matrix {
        other.mul_scalar(self)
    }
}

impl<'a> Mul<&'a Matrix> for i64 {
    type Output = Matrix;

    fn mul(self, other: &'a Matrix) -> Matrix {
        other.mul_scalar(self as f64)
    }
}

impl<'a> Mul<&'a Matrix> for i32 {
    type Output = Matrix;

    fn mul(self, other: &'a Matrix) -> Matrix {
        other.mul_scalar(self as f64)
    }
}

impl<'a> Mul<&'a Matrix> for usize {
    type Output = Matrix;

    fn mul(self, other: &'a Matrix) -> Matrix {
        other.mul_scalar(self as f64)
    }
}

/// Matrix Multiplication
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix!(1;4;1, 2, 2, Row);
///     let b = matrix!(1;4;1, 2, 2, Col);
///     assert_eq!(a * b, matrix(c!(5, 11, 11, 25), 2, 2, Row));
/// }
/// ```
impl Mul<Matrix> for Matrix {
    type Output = Self;

    fn mul(self, other: Self) -> Self {
        match () {
            #[cfg(feature = "O3")]
            () => blas_mul(&self, &other),
            _ => matmul(&self, &other),
        }
    }
}

impl<'b> Mul<&'b Matrix> for &Matrix {
    type Output = Matrix;

    fn mul(self, other: &'b Matrix) -> Self::Output {
        match () {
            #[cfg(feature = "O3")]
            () => blas_mul(self, other),
            _ => matmul(self, other),
        }
    }
}

#[allow(non_snake_case)]
impl Mul<Vec<f64>> for Matrix {
    type Output = Vec<f64>;

    fn mul(self, other: Vec<f64>) -> Self::Output {
        self.apply(&other)
    }
}

#[allow(non_snake_case)]
impl<'b> Mul<&'b Vec<f64>> for &Matrix {
    type Output = Vec<f64>;

    fn mul(self, other: &'b Vec<f64>) -> Self::Output {
        self.apply(other)
    }
}

/// Matrix multiplication for `Vec<f64>` vs `Matrix`
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix!(1;4;1, 2, 2, Row);
///     let v = c!(1,2);
///     assert_eq!(v * a, c!(7, 10));
/// }
/// ```
impl Mul<Matrix> for Vec<f64> {
    type Output = Vec<f64>;

    fn mul(self, other: Matrix) -> Self::Output {
        assert_eq!(self.len(), other.row);
        let mut c = vec![0f64; other.col];
        matvec::<true>(&other.data, other.shape == Col, 1., &self, 0., &mut c);
        c
    }
}

impl<'b> Mul<&'b Matrix> for &Vec<f64> {
    type Output = Vec<f64>;

    fn mul(self, other: &'b Matrix) -> Self::Output {
        assert_eq!(self.len(), other.row);
        let mut c = vec![0f64; other.col];
        matvec::<true>(&other.data, other.shape == Col, 1., self, 0., &mut c);
        c
    }
}

// =============================================================================
// Standard Operation for Matrix (DIV)
// =============================================================================
/// Element-wise division between Matrix vs f64
impl Div<f64> for Matrix {
    type Output = Self;

    fn div(self, other: f64) -> Self {
        map_owned(self, |x| x / other)
    }
}

impl Div<i64> for Matrix {
    type Output = Self;

    fn div(self, other: i64) -> Self {
        self.div(other as f64)
    }
}

impl Div<i32> for Matrix {
    type Output = Self;

    fn div(self, other: i32) -> Self {
        self.div(other as f64)
    }
}

impl Div<usize> for Matrix {
    type Output = Self;

    fn div(self, other: usize) -> Self {
        self.div(other as f64)
    }
}

impl Div<f64> for &Matrix {
    type Output = Matrix;

    fn div(self, other: f64) -> Self::Output {
        self.fmap(|x| x / other)
    }
}

impl Div<i64> for &Matrix {
    type Output = Matrix;

    fn div(self, other: i64) -> Self::Output {
        self.div(other as f64)
    }
}

impl Div<i32> for &Matrix {
    type Output = Matrix;

    fn div(self, other: i32) -> Self::Output {
        self.div(other as f64)
    }
}

impl Div<usize> for &Matrix {
    type Output = Matrix;

    fn div(self, other: usize) -> Self::Output {
        self.div(other as f64)
    }
}

/// Index for Matrix
///
/// `(usize, usize) -> f64`
///
/// # Examples
/// ```
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// let a = matrix(vec![1,2,3,4],2,2,Row);
/// assert_eq!(a[(0,1)], 2f64);
/// ```
impl Index<(usize, usize)> for Matrix {
    type Output = f64;

    fn index(&self, pair: (usize, usize)) -> &f64 {
        let p = self.ptr();
        let i = pair.0;
        let j = pair.1;
        assert!(i < self.row && j < self.col, "Index out of range");
        match self.shape {
            Row => unsafe { &*p.add(i * self.col + j) },
            Col => unsafe { &*p.add(i + j * self.row) },
        }
    }
}

/// IndexMut for Matrix (Assign)
///
/// `(usize, usize) -> f64`
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let mut a = matrix!(1;4;1, 2, 2, Row);
///     a[(1,1)] = 10.0;
///     assert_eq!(a, matrix(c!(1,2,3,10), 2, 2, Row));
/// }
/// ```
impl IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, pair: (usize, usize)) -> &mut f64 {
        let i = pair.0;
        let j = pair.1;
        let r = self.row;
        let c = self.col;
        assert!(i < self.row && j < self.col, "Index out of range");
        let p = self.mut_ptr();
        match self.shape {
            Row => {
                let idx = i * c + j;
                unsafe { &mut *p.add(idx) }
            }
            Col => {
                let idx = i + j * r;
                unsafe { &mut *p.add(idx) }
            }
        }
    }
}

// =============================================================================
// Functional Programming Tools (Hand-written)
// =============================================================================

impl FPMatrix for Matrix {
    type Scalar = f64;

    fn take_row(&self, n: usize) -> Self {
        if n >= self.row {
            return self.clone();
        }
        match self.shape {
            Row => {
                let new_data = self.data[..n * self.col].to_vec();
                matrix(new_data, n, self.col, Row)
            }
            Col => {
                let mut temp_data: Vec<f64> = Vec::new();
                for i in 0..n {
                    temp_data.extend(self.row(i));
                }
                matrix(temp_data, n, self.col, Row)
            }
        }
    }

    fn take_col(&self, n: usize) -> Self {
        if n >= self.col {
            return self.clone();
        }
        match self.shape {
            Col => {
                let new_data = self.data[..n * self.row].to_vec();
                matrix(new_data, self.row, n, Col)
            }
            Row => {
                let mut temp_data: Vec<f64> = Vec::new();
                for i in 0..n {
                    temp_data.extend(self.col(i));
                }
                matrix(temp_data, self.row, n, Col)
            }
        }
    }

    fn skip_row(&self, n: usize) -> Self {
        assert!(n < self.row, "Skip range is larger than row of matrix");

        let mut temp_data: Vec<f64> = Vec::new();
        for i in n..self.row {
            temp_data.extend(self.row(i));
        }
        matrix(temp_data, self.row - n, self.col, Row)
    }

    fn skip_col(&self, n: usize) -> Self {
        assert!(n < self.col, "Skip range is larger than col of matrix");

        let mut temp_data: Vec<f64> = Vec::new();
        for i in n..self.col {
            temp_data.extend(self.col(i));
        }
        matrix(temp_data, self.row, self.col - n, Col)
    }

    fn fmap<F>(&self, f: F) -> Matrix
    where
        F: Fn(f64) -> f64,
    {
        let result = self.data.iter().map(|x| f(*x)).collect::<Vec<f64>>();
        matrix(result, self.row, self.col, self.shape)
    }

    /// Column map
    ///
    /// # Example
    /// ```rust
    /// use peroxide::fuga::*;
    ///
    /// let x = ml_matrix("1 2;3 4;5 6");
    /// let y = x.col_map(|c| c.fmap(|t| t - c.mean()));
    ///
    /// assert_eq!(y, ml_matrix("-2 -2;0 0;2 2"));
    /// ```
    fn col_map<F>(&self, f: F) -> Matrix
    where
        F: Fn(Vec<f64>) -> Vec<f64>,
    {
        let mut result = matrix(vec![0f64; self.row * self.col], self.row, self.col, Col);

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
    ///
    /// let x = ml_matrix("1 2 3;4 5 6");
    /// let y = x.row_map(|r| r.fmap(|t| t - r.mean()));
    ///
    /// assert_eq!(y, ml_matrix("-1 0 1;-1 0 1"));
    /// ```
    fn row_map<F>(&self, f: F) -> Matrix
    where
        F: Fn(Vec<f64>) -> Vec<f64>,
    {
        let mut result = matrix(vec![0f64; self.row * self.col], self.row, self.col, Row);

        for i in 0..self.row {
            result.subs_row(i, &f(self.row(i)));
        }

        result
    }

    fn col_mut_map<F>(&mut self, f: F)
    where
        F: Fn(Vec<f64>) -> Vec<f64>,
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
        F: Fn(Vec<f64>) -> Vec<f64>,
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

    fn reduce<F, T>(&self, init: T, f: F) -> f64
    where
        F: Fn(f64, f64) -> f64,
        T: Into<f64>,
    {
        self.data.iter().fold(init.into(), |x, y| f(x, *y))
    }

    fn zip_with<F>(&self, f: F, other: &Matrix) -> Self
    where
        F: Fn(f64, f64) -> f64,
    {
        assert_eq!(self.data.len(), other.data.len());
        let result = zip_new(&self.data, other, self.shape == other.shape, f);
        matrix(result, self.row, self.col, self.shape)
    }

    fn col_reduce<F>(&self, f: F) -> Vec<f64>
    where
        F: Fn(Vec<f64>) -> f64,
    {
        let mut v = vec![0f64; self.col];
        for (i, slot) in v.iter_mut().enumerate().take(self.col) {
            *slot = f(self.col(i));
        }
        v
    }

    fn row_reduce<F>(&self, f: F) -> Vec<f64>
    where
        F: Fn(Vec<f64>) -> f64,
    {
        let mut v = vec![0f64; self.row];
        for (i, slot) in v.iter_mut().enumerate().take(self.row) {
            *slot = f(self.row(i));
        }
        v
    }
}

// =============================================================================
// Linear Algebra
// =============================================================================
pub fn diag(n: usize) -> Matrix {
    let mut v: Vec<f64> = vec![0f64; n * n];
    for i in 0..n {
        let idx = i * (n + 1);
        v[idx] = 1f64;
    }
    matrix(v, n, n, Row)
}

impl PQLU<Matrix> {
    pub fn extract(&self) -> (Vec<usize>, Vec<usize>, Matrix, Matrix) {
        (
            self.p.clone(),
            self.q.clone(),
            self.l.clone(),
            self.u.clone(),
        )
    }

    pub fn det(&self) -> f64 {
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

        self.u.diag().reduce(1f64, |x, y| x * y) * sgn_p * sgn_q
    }

    pub fn inv(&self) -> Matrix {
        let (p, q, l, u) = self.extract();
        let mut m = inv_u(u) * inv_l(l);
        // Q = Q1 Q2 Q3 ..
        for (idx1, idx2) in q.into_iter().enumerate().rev() {
            unsafe {
                m.swap(idx1, idx2, Row);
            }
        }
        // P = Pn-1 .. P3 P2 P1
        for (idx1, idx2) in p.into_iter().enumerate().rev() {
            unsafe {
                m.swap(idx1, idx2, Col);
            }
        }
        m
    }
}

impl Matrix {
    /// Thin (economy) Singular Value Decomposition
    ///
    /// # Description
    /// For an `$m \times n$` matrix and `$k = \min(m, n)$`, `u` is `$m \times k$` and `vt` is
    /// `$k \times n$`, while they are square in [`svd`](LinearAlgebra::svd). It needs much less
    /// time and memory if `$m$` and `$n$` are very different. Everything else is the same as in
    /// `svd`, including the panics.
    ///
    /// Unlike [`SVD::truncated`], it keeps the singular values that are zero.
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = ml_matrix("3 2;2 3;2 -2");
    /// let svd = a.thin_svd();
    /// svd.u().print();        // 3 x 2 matrix
    /// svd.s_mat().print();    // 2 x 2 matrix
    /// svd.vt().print();       // 2 x 2 matrix
    ///
    /// assert!(eq_vec(&vec![5f64, 3f64], &svd.s, 1e-7));
    /// assert_eq!(svd.u() * &svd.s_mat() * svd.vt().clone(), a); // Nearly equal
    /// ```
    pub fn thin_svd(&self) -> SVD<Matrix> {
        match () {
            #[cfg(feature = "O3")]
            () => unwrap_dgesvd(lapack_dgesvd_job(self, b'S')),
            _ => golub_reinsch_svd(self, true),
        }
    }
}

impl SVD<Matrix> {
    pub fn u(&self) -> &Matrix {
        &self.u
    }

    pub fn vt(&self) -> &Matrix {
        &self.vt
    }

    pub fn s_mat(&self) -> Matrix {
        let mut mat = zeros(self.u.col, self.vt.row);
        for i in 0..mat.row.min(mat.col) {
            mat[(i, i)] = self.s[i];
        }
        mat
    }

    /// Generated Truncated SVD
    ///
    /// ```rust
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let x = ml_matrix("1 2 3;4 5 6");
    ///     // Full SVD
    ///     let svd = x.svd();
    ///     svd.u().print();        // m x m matrix
    ///     svd.s_mat().print();    // m x n matrix
    ///     svd.vt().print();       // n x n matrix
    ///
    ///     // Truncated SVD
    ///     let svd2 = svd.truncated();
    ///     svd2.u().print();       // m x p matrix
    ///     svd2.s_mat().print();   // p x p matrix
    ///     svd2.vt().print();      // p x n matrix
    /// }
    /// ```
    pub fn truncated(&self) -> Self {
        let mut s: Vec<f64> = vec![];
        let mut u = matrix::<f64>(vec![], self.u.row, 0, Col);
        let mut vt = matrix::<f64>(vec![], 0, self.vt.col, Row);
        for (i, sig) in self.s.iter().enumerate() {
            if *sig == 0f64 {
                continue;
            } else {
                s.push(*sig);
                u.add_col_mut(&self.u.col(i));
                vt.add_row_mut(&self.vt.row(i));
            }
        }

        SVD { s, u, vt }
    }
}

impl LinearAlgebra<Matrix> for Matrix {
    /// Backward Substitution for Upper Triangular
    fn back_subs(&self, b: &[f64]) -> Vec<f64> {
        let n = self.col;
        assert!(n <= self.row, "Index out of range");
        let (sr, sc) = match self.shape {
            Row => (self.col, 1),
            Col => (1, self.row),
        };
        let a = &self.data;
        let mut y = vec![0f64; n];
        y[n - 1] = b[n - 1] / a[(n - 1) * (sr + sc)];
        for i in (0..n - 1).rev() {
            let s = if sc == 1 {
                a[i * sr + i + 1..i * sr + n]
                    .iter()
                    .zip(&y[i + 1..])
                    .fold(0f64, |s, (&u, &y)| s + u * y)
            } else {
                (i + 1..n).fold(0f64, |s, j| s + a[i + j * sc] * y[j])
            };
            y[i] = 1f64 / a[i * (sr + sc)] * (b[i] - s);
        }
        y
    }

    /// Forward substitution for Lower Triangular
    fn forward_subs(&self, b: &[f64]) -> Vec<f64> {
        let n = self.col;
        assert!(n <= self.row, "Index out of range");
        let (sr, sc) = match self.shape {
            Row => (self.col, 1),
            Col => (1, self.row),
        };
        let a = &self.data;
        let mut y = vec![0f64; n];
        y[0] = b[0] / a[0];
        for i in 1..n {
            let (done, rest) = y.split_at_mut(i);
            let s = if sc == 1 {
                a[i * sr..i * sr + i]
                    .iter()
                    .zip(done.iter())
                    .fold(0f64, |s, (&l, &y)| s + l * y)
            } else {
                done.iter()
                    .enumerate()
                    .fold(0f64, |s, (j, &y)| s + a[i + j * sc] * y)
            };
            rest[0] = 1f64 / a[i * (sr + sc)] * (b[i] - s);
        }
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
    /// - `PQLU` has four field - `p`, `q`, `l`, `u`.
    ///   - `p`, `q` are permutations.
    ///   - `l`, `u` are matrices.
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = matrix(vec![1,2,3,4], 2, 2, Row);
    /// let pqlu = a.lu();
    /// let (p,q,l,u) = (pqlu.p, pqlu.q, pqlu.l, pqlu.u);
    /// assert_eq!(p, vec![1]); // swap 0 & 1 (Row)
    /// assert_eq!(q, vec![1]); // swap 0 & 1 (Col)
    /// assert_eq!(l, matrix(vec![1.0,0.0,0.5,1.0],2,2,Row));
    /// assert_eq!(u, matrix(vec![4.0,3.0,0.0,-0.5],2,2,Row));
    /// ```
    fn lu(&self) -> PQLU<Matrix> {
        let (p, q, mut u) = lu_packed(self);
        let n = u.row;
        let l = matrix(full_l(&u, &p), n, n, Row);
        // U reuses the packed storage
        let (sr, sc) = match u.shape {
            Row => (n, 1),
            Col => (1, n),
        };
        for i in 1..n {
            for j in 0..i {
                u.data[i * sr + j * sc] = 0f64;
            }
        }
        PQLU { p, q, l, u }
    }

    fn waz(&self, d_form: Form) -> Option<WAZD<Matrix>> {
        match d_form {
            Form::Diagonal => {
                let n = self.row;
                let mut w = eye(n);
                let mut z = eye(n);
                let mut d = eye(n);
                let mut q = vec![0f64; n];
                let mut p = vec![0f64; n];

                for i in 0..n {
                    let m_i = self.col(i);
                    let pq = w.col(i).dot(&m_i);
                    d[(i, i)] = pq;
                    if pq == 0f64 {
                        return None;
                    }
                    let row = if i + 1 < n { self.row(i) } else { Vec::new() };
                    for j in i + 1..n {
                        q[j] = w.col(j).dot(&m_i) / pq;
                        p[j] = z.col(j).dot(&row) / pq;
                    }
                    for j in i + 1..n {
                        for k in 0..i + 1 {
                            w[(k, j)] -= q[j] * w[(k, i)];
                            z[(k, j)] -= p[j] * z[(k, i)];
                        }
                    }
                }
                Some(WAZD { w, z, d })
            }
            Form::Identity => {
                let n = self.row;
                let mut w = eye(n);
                let mut z = eye(n);
                let mut p = zeros(n, n);
                let mut q = zeros(n, n);

                for i in 0..n {
                    let m_i = self.col(i);
                    let p_ii = w.col(i).dot(&m_i);
                    p[(i, i)] = p_ii;
                    if p_ii == 0f64 {
                        return None;
                    }
                    let row = if i + 1 < n { self.row(i) } else { Vec::new() };
                    for j in i + 1..n {
                        q[(i, j)] = w.col(j).dot(&m_i) / p_ii;
                        p[(i, j)] = z.col(j).dot(&row) / p_ii;
                        for k in 0..j {
                            w[(k, j)] -= q[(i, j)] * w[(k, i)];
                            z[(k, j)] -= p[(i, j)] * z[(k, i)];
                        }
                    }
                    for k in 0..n {
                        z[(k, i)] /= p_ii;
                    }
                }
                Some(WAZD { w, z, d: eye(n) })
            }
        }
    }

    /// QR Decomposition
    ///
    /// Native QR applies Householder reflectors to the evolving trailing matrix.
    ///
    /// # Example
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = ml_matrix("12 -51 4;6 167 -68; -4 24 -41");
    /// let qr = a.qr();
    /// let r = ml_matrix("-14 -21 14; 0 -175 70; 0 0 -35");
    /// #[cfg(feature="O3")]
    /// {
    ///     assert_eq!(r, qr.r);
    /// }
    /// assert!((&qr.q * &qr.r - a).as_slice().iter().all(|x| x.abs() < 1e-12));
    /// qr.r.print();
    /// ```
    fn qr(&self) -> QR<Matrix> {
        match () {
            #[cfg(feature = "O3")]
            () => {
                let opt_dgeqrf = lapack_dgeqrf(self);
                match opt_dgeqrf {
                    None => panic!("Serious problem in QR decomposition"),
                    Some(dgeqrf) => {
                        let q = dgeqrf.get_Q();
                        let r = dgeqrf.get_R();
                        QR { q, r }
                    }
                }
            }
            _ => {
                let (m, n) = (self.row, self.col);
                // A reflection of a single element would only flip its sign
                let k = min(m.saturating_sub(1), n);
                if k == 0 {
                    return QR {
                        q: eye(m),
                        r: self.clone(),
                    };
                }

                // Column-major R, reduced in place by Householder reflectors H_0, ..., H_{k-1}.
                // The essential part of v_i is kept below the diagonal of column i.
                let mut a = match self.shape {
                    Col => self.data.clone(),
                    Row => self.change_shape().data,
                };
                let mut betas = Vec::with_capacity(k);
                let mut taus = Vec::with_capacity(k);
                for i in 0..k {
                    let (head, tail) = a.split_at_mut((i + 1) * m);
                    let v = &mut head[i * m + i..];
                    let (beta, tau) = householder(v);
                    for col in tail.chunks_exact_mut(m) {
                        reflect_scaled(v, tau, &mut col[i..]);
                    }
                    betas.push(beta);
                    taus.push(tau);
                }

                // Q = H_0 ... H_{k-1}, accumulated backward: H_i only touches rows and columns i..m
                // The diagonal of `a` still holds v_i[0] = 1 here
                let mut q = vec![0f64; m.checked_mul(m).expect("QR: m * m overflows usize")];
                q.iter_mut().step_by(m + 1).for_each(|t| *t = 1f64);
                for i in (0..k).rev() {
                    let v = &a[i * m + i..(i + 1) * m];
                    for col in q[i * m..].chunks_exact_mut(m) {
                        reflect(v, taus[i], &mut col[i..]);
                    }
                }

                for (j, col) in a.chunks_exact_mut(m).enumerate().take(k) {
                    col[j] = betas[j];
                    col[j + 1..].fill(0f64);
                }

                QR {
                    q: matrix(q, m, m, Col).change_shape(),
                    r: matrix(a, m, n, Col).change_shape(),
                }
            }
        }
    }

    /// Singular Value Decomposition
    ///
    /// # Description
    /// Full SVD `$A = U \Sigma V^T$` with the singular values in descending order.
    /// It uses `dgesvd` of LAPACK with the `O3` feature, and the Golub-Reinsch algorithm without it.
    /// The signs of the singular vectors can differ between the two.
    ///
    /// The algorithm targets a small reconstruction error relative to the largest singular value.
    /// It doesn't guarantee relative accuracy for much smaller singular values, which can be
    /// inaccurate or zero. Singular values near the upper limit of `f64` can overflow to infinity.
    ///
    /// # Panics
    /// Panics if the matrix is empty or the iteration does not converge. Without `O3`, it also
    /// panics if the matrix contains NaN or infinity.
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = ml_matrix("3 2 2;2 3 -2");
    /// let svd = a.svd();
    /// assert!(eq_vec(&vec![5f64, 3f64], &svd.s, 1e-7));
    /// ```
    fn svd(&self) -> SVD<Matrix> {
        match () {
            #[cfg(feature = "O3")]
            () => unwrap_dgesvd(lapack_dgesvd(self)),
            _ => golub_reinsch_svd(self, false),
        }
    }

    /// Cholesky Decomposition
    ///
    /// # Examples
    /// ```
    /// use peroxide::fuga::*;
    ///
    /// let a = ml_matrix("1 2;2 5");
    /// #[cfg(feature = "O3")]
    /// {
    ///     let u = a.cholesky(Upper);
    ///     let l = a.cholesky(Lower);
    ///
    ///     assert_eq!(u, ml_matrix("1 2;0 1"));
    ///     assert_eq!(l, ml_matrix("1 0;2 1"));
    /// }
    /// a.print();
    /// ```
    #[cfg(feature = "O3")]
    fn cholesky(&self, uplo: UPLO) -> Matrix {
        match () {
            #[cfg(feature = "O3")]
            () => {
                if !self.is_symmetric() {
                    panic!("Cholesky Error: Matrix is not symmetric!");
                }
                let dpotrf = lapack_dpotrf(self, uplo);
                match dpotrf {
                    None => panic!("Cholesky Error: Not symmetric or not positive definite."),
                    Some(x) => {
                        match x.status {
                            POSITIVE_STATUS::Failed(i) => panic!("Cholesky Error: the leading minor of order {} is not positive definite", i),
                            POSITIVE_STATUS::Success => {
                                match uplo {
                                    UPLO::Upper => x.get_U().unwrap(),
                                    UPLO::Lower => x.get_L().unwrap()
                                }
                            }
                        }
                    }
                }
            }
            _ => {
                unimplemented!()
            }
        }
    }

    /// Reduced Row Echelon Form
    ///
    /// Implementation of [RosettaCode](https://rosettacode.org/wiki/Reduced_row_echelon_form)
    fn rref(&self) -> Matrix {
        let max_abs = self.data.iter().fold(0f64, |acc, &x| acc.max(x.abs()));
        let epsilon = (max_abs * 1e-12).max(1e-15);
        let (sr, sc) = match self.shape {
            Row => (self.col, 1),
            Col => (1, self.row),
        };

        let mut lead = 0usize;
        let mut result = self.clone();
        'outer: for r in 0..self.row {
            if self.col <= lead {
                break;
            }
            let mut i = r;
            while result[(i, lead)].abs() < epsilon {
                i += 1;
                if self.row == i {
                    i = r;
                    lead += 1;
                    if self.col == lead {
                        break 'outer;
                    }
                }
            }
            let pivot = r * sr;
            if i != r {
                let other = i * sr;
                for c in 0..result.col {
                    let offset = c * sc;
                    result.data.swap(other + offset, pivot + offset);
                }
            }
            let tmp = result[(r, lead)];
            if tmp.abs() > epsilon {
                for c in 0..result.col {
                    result.data[pivot + c * sc] /= tmp;
                }
            }
            for j in 0..result.row {
                if j != r {
                    // Read the multiplier before overwriting its lead entry.
                    // Even a zero multiplier must propagate nonfinite products.
                    let scale = result[(j, lead)];
                    let row = j * sr;
                    for c in 0..result.col {
                        let offset = c * sc;
                        let product = result.data[pivot + offset] * scale;
                        result.data[row + offset] -= product;
                    }
                }
            }
            lead += 1;
        }
        result
    }

    /// Determinant
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = matrix!(1;4;1, 2, 2, Row);
    ///     assert_eq!(a.det(), -2f64);
    /// }
    /// ```
    fn det(&self) -> f64 {
        assert_eq!(self.row, self.col);
        match () {
            #[cfg(feature = "O3")]
            () => {
                let opt_dgrf = lapack_dgetrf(self);
                match opt_dgrf {
                    None => f64::NAN,
                    Some(dgrf) => match dgrf.status {
                        LAPACK_STATUS::Singular => 0f64,
                        LAPACK_STATUS::NonSingular => {
                            let mat = &dgrf.fact_mat;
                            let ipiv = &dgrf.ipiv;
                            let n = mat.col;
                            let mut sgn = 1i32;
                            let mut d = 1f64;
                            for i in 0..n {
                                d *= mat[(i, i)];
                            }
                            for (i, &p) in ipiv.iter().enumerate() {
                                if p - 1 != i as i32 {
                                    sgn *= -1;
                                }
                            }
                            (sgn as f64) * d
                        }
                    },
                }
            }
            _ => self.lu().det(),
        }
    }

    /// Block Partition
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = matrix!(1;16;1, 4, 4, Row);
    ///     let (m1, m2, m3, m4) = a.block();
    ///     assert_eq!(m1, matrix(c!(1,2,5,6), 2, 2, Row));
    ///     assert_eq!(m2, matrix(c!(3,4,7,8), 2, 2, Row));
    ///     assert_eq!(m3, matrix(c!(9,10,13,14), 2, 2, Row));
    ///     assert_eq!(m4, matrix(c!(11,12,15,16), 2, 2, Row));
    ///
    ///     let b = matrix!(1;16;1, 4, 4, Col);
    ///     let (m1, m2, m3, m4) = b.block();
    ///     assert_eq!(m1, matrix(c!(1,2,5,6), 2, 2, Col));
    ///     assert_eq!(m3, matrix(c!(3,4,7,8), 2, 2, Col));
    ///     assert_eq!(m2, matrix(c!(9,10,13,14), 2, 2, Col));
    ///     assert_eq!(m4, matrix(c!(11,12,15,16), 2, 2, Col));
    /// }
    /// ```
    fn block(&self) -> (Self, Self, Self, Self) {
        let r = self.row;
        let c = self.col;
        let l_r = self.row / 2;
        let l_c = self.col / 2;
        let r_l = r - l_r;
        let c_l = c - l_c;

        let mut m1 = matrix(vec![0f64; l_r * l_c], l_r, l_c, self.shape);
        let mut m2 = matrix(vec![0f64; l_r * c_l], l_r, c_l, self.shape);
        let mut m3 = matrix(vec![0f64; r_l * l_c], r_l, l_c, self.shape);
        let mut m4 = matrix(vec![0f64; r_l * c_l], r_l, c_l, self.shape);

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
    ///
    /// fn main() {
    ///     // Non-singular
    ///     let a = matrix!(1;4;1, 2, 2, Row);
    ///     assert_eq!(a.inv(), matrix(c!(-2,1,1.5,-0.5),2,2,Row));
    ///
    ///     // Singular
    ///     //let b = matrix!(1;9;1, 3, 3, Row);
    ///     //let c = b.inv(); // Can compile but..
    ///     //let d = b.det();
    ///     //assert_eq!(d, 0f64);
    /// }
    /// ```
    fn inv(&self) -> Self {
        match () {
            #[cfg(feature = "O3")]
            () => {
                let opt_dgrf = lapack_dgetrf(self);
                match opt_dgrf {
                    None => panic!("Singular matrix (opt_dgrf)"),
                    Some(dgrf) => match dgrf.status {
                        LAPACK_STATUS::NonSingular => lapack_dgetri(&dgrf).unwrap(),
                        LAPACK_STATUS::Singular => {
                            panic!("Singular matrix (LAPACK_STATUS Singular)")
                        }
                    },
                }
            }
            _ => self.lu().inv(),
            // _ => {
            //     match self.lu() {
            //         None => None,
            //         Some(lu) => Some(lu.inv())
            //     }
            // }
        }
    }

    /// Moore-Penrose Pseudo inverse
    ///
    /// # Description
    /// `$X^\dagger = (X^T X)^{-1} X^T$`
    ///
    /// # Examples
    /// ```
    /// #[macro_use]
    /// extern crate peroxide;
    /// use peroxide::fuga::*;
    ///
    /// fn main() {
    ///     let a = matrix!(1;4;1, 2, 2, Row);
    ///     let inv_a = a.inv();
    ///     let pse_a = a.pseudo_inv();
    ///
    ///     assert_eq!(inv_a, pse_a); // Nearly equal
    /// }
    /// ```
    fn pseudo_inv(&self) -> Self {
        match () {
            #[cfg(feature = "O3")]
            () => {
                let svd = self.svd();
                let row = svd.vt.row;
                let col = svd.u.row;
                let mut sp = zeros(row, col);
                for i in 0..row.min(col) {
                    sp[(i, i)] = 1f64 / svd.s[i];
                }
                svd.vt.t() * sp * svd.u.t()
            }
            _ => {
                let xt = self.t();
                let xtx = &xt * self;
                xtx.inv() * xt
            }
        }
    }

    /// Solve with Vector
    ///
    /// # Solve options
    ///
    /// * LU: Gaussian elimination with Complete pivoting LU (GECP)
    /// * WAZ: Solve with WAZ decomposition
    ///
    /// # Reference
    ///
    /// * Biswa Nath Datta, *Numerical Linear Algebra and Applications, Second Edition*
    /// * Ke Chen, *Matrix Preconditioning Techniques and Applications*, Cambridge Monographs on Applied and Computational Mathematics
    fn solve(&self, b: &[f64], sk: SolveKind) -> Vec<f64> {
        match sk {
            #[cfg(feature = "O3")]
            SolveKind::LU => {
                let opt_dgrf = lapack_dgetrf(self);
                match opt_dgrf {
                    None => panic!("Try solve for Singluar matrix"),
                    Some(dgrf) => match dgrf.status {
                        LAPACK_STATUS::Singular => panic!("Try solve for Singluar matrix"),
                        LAPACK_STATUS::NonSingular => {
                            let b = b.to_vec();
                            lapack_dgetrs(&dgrf, &(b.into())).unwrap().into()
                        }
                    },
                }
            }
            #[cfg(not(feature = "O3"))]
            SolveKind::LU => {
                let n = self.col;
                assert!(b.len() >= n, "index out of bounds");
                let mut y = b[..n].to_vec();
                lu_solve_in_place(self, &mut y, 1);
                y
            }
            SolveKind::WAZ => {
                let wazd = match self.waz(Form::Identity) {
                    None => panic!("Can't solve by WAZ with Singular matrix!"),
                    Some(obj) => obj,
                };
                let x = &wazd.w.t() * &b.to_vec();

                &wazd.z * &x
            }
        }
    }

    fn solve_mat(&self, m: &Matrix, sk: SolveKind) -> Matrix {
        match sk {
            #[cfg(feature = "O3")]
            SolveKind::LU => {
                let opt_dgrf = lapack_dgetrf(self);
                match opt_dgrf {
                    None => panic!("Try solve for Singluar matrix"),
                    Some(dgrf) => match dgrf.status {
                        LAPACK_STATUS::Singular => panic!("Try solve for Singluar matrix"),
                        LAPACK_STATUS::NonSingular => lapack_dgetrs(&dgrf, m).unwrap(),
                    },
                }
            }
            #[cfg(not(feature = "O3"))]
            SolveKind::LU => {
                let n = self.col;
                let k = m.col;
                if k == 0 {
                    // Keep the factorization panics (non-square, NaN pivots) of a real solve.
                    let _ = lu_packed(self);
                    return matrix(Vec::<f64>::new(), n, 0, Col);
                }
                assert_eq!(self.col, self.row);
                assert!(m.row >= n, "Index out of range");
                // Right-hand sides as an n x k row-major block, so every substitution step
                // streams one factor row against contiguous rows of all right-hand sides.
                let mut w = vec![0f64; n * k];
                match m.shape {
                    Row => {
                        w.copy_from_slice(&m.data[..n * k]);
                    }
                    Col => {
                        for (c, col) in m.data.chunks_exact(m.row).enumerate() {
                            for (i, &x) in col[..n].iter().enumerate() {
                                w[i * k + c] = x;
                            }
                        }
                    }
                }
                lu_solve_in_place(self, &mut w, k);
                let mut data = vec![0f64; n * k];
                for (i, row) in w.chunks_exact(k).enumerate() {
                    for (c, &x) in row.iter().enumerate() {
                        data[c * n + i] = x;
                    }
                }
                matrix(data, n, k, Col)
            }
            SolveKind::WAZ => {
                let wazd = match self.waz(Form::Identity) {
                    None => panic!("Try solve for Singular matrix"),
                    Some(obj) => obj,
                };
                let x = &wazd.w.t() * m;

                &wazd.z * &x
            }
        }
    }

    fn is_symmetric(&self) -> bool {
        if self.row != self.col {
            return false;
        }

        for i in 0..self.row {
            for j in i..self.col {
                if !nearly_eq(self[(i, j)], self[(j, i)]) {
                    return false;
                }
            }
        }
        true
    }
}

impl MutMatrix for Matrix {
    type Scalar = f64;

    unsafe fn col_mut(&mut self, idx: usize) -> Vec<*mut f64> {
        assert!(idx < self.col, "Index out of range");
        match self.shape {
            Col => {
                let mut v: Vec<*mut f64> = vec![&mut 0f64; self.row];
                let start_idx = idx * self.row;
                let p = self.mut_ptr();
                for (i, j) in (start_idx..start_idx + v.len()).enumerate() {
                    v[i] = p.add(j);
                }
                v
            }
            Row => {
                let mut v: Vec<*mut f64> = vec![&mut 0f64; self.row];
                let p = self.mut_ptr();
                for (i, slot) in v.iter_mut().enumerate() {
                    *slot = p.add(idx + i * self.col);
                }
                v
            }
        }
    }

    unsafe fn row_mut(&mut self, idx: usize) -> Vec<*mut f64> {
        assert!(idx < self.row, "Index out of range");
        match self.shape {
            Row => {
                let mut v: Vec<*mut f64> = vec![&mut 0f64; self.col];
                let start_idx = idx * self.col;
                let p = self.mut_ptr();
                for (i, j) in (start_idx..start_idx + v.len()).enumerate() {
                    v[i] = p.add(j);
                }
                v
            }
            Col => {
                let mut v: Vec<*mut f64> = vec![&mut 0f64; self.col];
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
            Col => swap_vec_ptr(&mut self.col_mut(idx1), &mut self.col_mut(idx2)),
            Row => swap_vec_ptr(&mut self.row_mut(idx1), &mut self.row_mut(idx2)),
        }
    }

    unsafe fn swap_with_perm(&mut self, p: &[(usize, usize)], shape: Shape) {
        for (i, j) in p.iter() {
            self.swap(*i, *j, shape)
        }
    }
}

// =============================================================================
// Matrix as Numeric<f64>
// =============================================================================
impl Div<Matrix> for f64 {
    type Output = Matrix;
    fn div(self, m: Matrix) -> Matrix {
        map_owned(m, |x| self / x)
    }
}

impl Div<Matrix> for f32 {
    type Output = Matrix;
    fn div(self, m: Matrix) -> Matrix {
        let s = self as f64;
        map_owned(m, |x| s / x)
    }
}

impl Div<Matrix> for Matrix {
    type Output = Matrix;

    fn div(self, m: Matrix) -> Matrix {
        self.mul(m.inv())
    }
}

impl ExpLogOps for Matrix {
    type Float = f64;
    fn exp(&self) -> Self {
        self.fmap(|x| x.exp())
    }
    fn ln(&self) -> Self {
        self.fmap(|x| x.ln())
    }
    fn log(&self, base: Self::Float) -> Self {
        self.fmap(|x| x.log(base))
    }
    fn log2(&self) -> Self {
        self.fmap(|x| x.log2())
    }
    fn log10(&self) -> Self {
        self.fmap(|x| x.log10())
    }
}

impl PowOps for Matrix {
    type Float = f64;

    fn powi(&self, n: i32) -> Self {
        self.fmap(|x| x.powi(n))
    }

    fn powf(&self, f: Self::Float) -> Self {
        self.fmap(|x| x.powf(f))
    }

    fn pow(&self, _f: Self) -> Self {
        unimplemented!()
    }

    fn sqrt(&self) -> Self {
        self.fmap(|x| x.sqrt())
    }
}

impl TrigOps for Matrix {
    fn sin_cos(&self) -> (Self, Self) {
        let (sin, cos) = self.data.iter().map(|x| x.sin_cos()).unzip();
        (
            matrix(sin, self.row, self.col, self.shape),
            matrix(cos, self.row, self.col, self.shape),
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

impl Numeric<f64> for Matrix {}

// =============================================================================
// Back-end Utils
// =============================================================================

/// Combine separated matrix to one matrix
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix!(1;16;1, 4, 4, Row);
///     let (m1, m2, m3, m4) = a.block();
///     let m = combine(m1,m2,m3,m4);
///     assert_eq!(m, a);
///
///     let b = matrix!(1;16;1, 4, 4, Col);
///     let (n1, n2, n3, n4) = b.block();
///     let n = combine(n1,n2,n3,n4);
///     assert_eq!(n, b);
/// }
/// ```
pub fn combine(m1: Matrix, m2: Matrix, m3: Matrix, m4: Matrix) -> Matrix {
    let l_r = m1.row;
    let l_c = m1.col;
    let c_l = m2.col;
    let r_l = m3.row;

    let r = l_r + r_l;
    let c = l_c + c_l;

    let mut m = matrix(vec![0f64; r * c], r, c, m1.shape);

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
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = matrix(c!(1,0,2,1), 2, 2, Row);
///     assert_eq!(inv_l(a), matrix(c!(1,0,-2,1), 2, 2, Row));
///
///     let b = matrix(c!(1,0,0,2,1,0,4,3,1), 3, 3, Row);
///     assert_eq!(inv_l(b), matrix(c!(1,0,0,-2,1,0,2,-3,1), 3, 3, Row));
/// }
/// ```
pub fn inv_l(l: Matrix) -> Matrix {
    let mut m = l.clone();

    match l.row {
        1 => l,
        2 => {
            m[(1, 0)] = -m[(1, 0)];
            m
        }
        _ => {
            let (l1, l2, l3, l4) = l.block();

            let m1 = inv_l(l1);
            let m2 = l2;
            let m4 = inv_l(l4);
            let m3 = -(&(&m4 * &l3) * &m1);

            combine(m1, m2, m3, m4)
        }
    }
}

/// Inverse of upper triangular matrix
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let u = matrix(c!(2,2,0,1), 2, 2, Row);
///     assert_eq!(inv_u(u), matrix(c!(0.5,-1,0,1), 2, 2, Row));
/// }
/// ```
pub fn inv_u(u: Matrix) -> Matrix {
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
            let m1 = inv_u(u1);
            let m3 = u3;
            let m4 = inv_u(u4);
            let m2 = -(m1.clone() * u2 * m4.clone());

            combine(m1, m2, m3, m4)
        }
    }
}

/// Matrix multiply back-ends
fn matmul(a: &Matrix, b: &Matrix) -> Matrix {
    assert_eq!(a.col, b.row);
    let mut c = matrix(vec![0f64; a.row * b.col], a.row, b.col, a.shape);
    gemm(1f64, a, b, 0f64, &mut c);
    c
}

/// GEMM wrapper for Matrixmultiply
///
/// # Panics
/// Panics if `a.col != b.row` or `c` is not an `a.row` x `b.col` matrix.
///
/// # Examples
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::prelude::*;
///
/// fn main() {
///     let a = ml_matrix("1 2 3;4 5 6");
///     let b = ml_matrix("1 2;3 4;5 6");
///     let mut c1 = zeros(2, 2);
///     let mut c2 = matrix(vec![1f64; 9], 3, 3, Col);
///
///     gemm(1f64, &a, &b, 0f64, &mut c1);
///     gemm(1f64, &b, &a, 2f64, &mut c2);
///
///     assert_eq!(c1, ml_matrix("22 28; 49 64"));
///     assert_eq!(c2, ml_matrix("11 14 17;21 28 35;31 42 53"));
/// }
/// ```
pub fn gemm(alpha: f64, a: &Matrix, b: &Matrix, beta: f64, c: &mut Matrix) {
    assert_eq!(a.col, b.row, "gemm: a.col must equal b.row");
    assert_eq!(
        (c.row, c.col),
        (a.row, b.col),
        "gemm: c must be an a.row x b.col matrix"
    );
    let m = a.row;
    let k = a.col;
    let n = b.col;
    let (rsa, csa) = match a.shape {
        Row => (a.col as isize, 1isize),
        Col => (1isize, a.row as isize),
    };
    let (rsb, csb) = match b.shape {
        Row => (b.col as isize, 1isize),
        Col => (1isize, b.row as isize),
    };
    let (rsc, csc) = match c.shape {
        Row => (c.col as isize, 1isize),
        Col => (1isize, c.row as isize),
    };

    unsafe {
        matrixmultiply::dgemm(
            m,
            k,
            n,
            alpha,
            a.ptr(),
            rsa,
            csa,
            b.ptr(),
            rsb,
            csb,
            beta,
            c.mut_ptr(),
            rsc,
            csc,
        )
    }
}

/// `c <- beta * c`, overwriting `c` when `beta` is zero as BLAS does
fn scale_by_beta(beta: f64, c: &mut [f64]) {
    if beta == 0f64 {
        c.fill(0f64);
    } else if beta != 1f64 {
        c.iter_mut().for_each(|c_i| *c_i *= beta);
    }
}

// Both directions are the same product once the effective layout is known.
// Compute the dot before multiplying by alpha: alpha*x can overflow even
// when A*x and the final result are both finite.
#[inline]
fn matvec<const ZEROED: bool>(
    data: &[f64],
    rows_contiguous: bool,
    alpha: f64,
    x: &[f64],
    beta: f64,
    y: &mut [f64],
) {
    let (m, k) = (y.len(), x.len());
    assert_eq!(m.checked_mul(k), Some(data.len()));
    if m == 0 {
        return;
    }
    if k == 0 || alpha == 0. {
        scale_by_beta(beta, y);
        return;
    }
    let product = |out: &mut [f64]| {
        #[cfg(feature = "O3")]
        if let (Ok(m), Ok(k)) = (i32::try_from(m), i32::try_from(k)) {
            let (op, rows, cols) = if rows_contiguous {
                (b'T', k, m)
            } else {
                (b'N', m, k)
            };
            // SAFETY: the public entry points check the two vector lengths;
            // both matrix layouts contain exactly rows * cols elements.
            // Operators and the temporary product already own a zeroed
            // buffer. Only explicit overwrite calls need BLAS to clear it.
            let accumulate = if ZEROED || beta != 0. { 1. } else { 0. };
            unsafe {
                dgemv(op, rows, cols, 1., data, rows, x, 1, accumulate, out, 1);
            }
            return;
        }
        if rows_contiguous {
            for (v, row) in out.iter_mut().zip(data.chunks_exact(k)) {
                *v = dot_f64_unrolled(row, x);
            }
        } else {
            if !ZEROED && beta == 0. {
                out.fill(0.);
            }
            for (&factor, col) in x.iter().zip(data.chunks_exact(m)) {
                axpy(factor, col, out);
            }
        }
    };
    // Separate dot lanes (including those inside BLAS) can overflow when
    // adjacent products would cancel. Retry only affected outputs in order.
    let checked_product = |out: &mut [f64]| {
        product(out);
        // A branchless reduction lets the compiler vectorize the common
        // all-finite case. Only locate individual lanes on the retry path.
        if out.iter().fold(true, |ok, v| ok & v.is_finite()) {
            return;
        }
        for (i, v) in out.iter_mut().enumerate() {
            if !v.is_finite() {
                *v = x
                    .iter()
                    .enumerate()
                    .map(|(j, xj)| {
                        let offset = if rows_contiguous {
                            i * k + j
                        } else {
                            j * m + i
                        };
                        data[offset] * xj
                    })
                    .sum();
            }
        }
    };
    if beta == 0. {
        checked_product(y);
        if alpha != 1. {
            for v in y {
                *v *= alpha;
            }
        }
    } else {
        let mut tmp = vec![0.; m];
        checked_product(&mut tmp);
        for (v, p) in y.iter_mut().zip(tmp) {
            *v = alpha * p + beta * *v;
        }
    }
}

/// General Matrix-Vector multiplication: `c <- alpha * a * b + beta * c`
///
/// A zero `beta` ignores previous output values. A zero `alpha` ignores the inputs.
/// For an empty inner dimension, Peroxide returns `beta * c`.
///
/// # Panics
/// Panics if `b.len() != a.col` or `c.len() != a.row`.
///
/// # Example
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = ml_matrix("1 2 3; 4 5 6");
///     let b = c!(1, 2, 3);
///     let mut c = vec![0f64; 2];
///     gemv(1f64, &a, &b, 0f64, &mut c);
///     assert_eq!(c, c!(14, 32));
/// }
/// ```
#[inline]
pub fn gemv(alpha: f64, a: &Matrix, b: &[f64], beta: f64, c: &mut [f64]) {
    assert_eq!(a.col, b.len(), "gemv: b.len() must equal a.col");
    assert_eq!(a.row, c.len(), "gemv: c.len() must equal a.row");
    matvec::<false>(&a.data, a.shape == Row, alpha, b, beta, c);
}

/// General Vector-Matrix multiplication: `c <- alpha * a * b + beta * c`
///
/// A zero `beta` ignores previous output values. A zero `alpha` ignores the inputs.
/// For an empty inner dimension, Peroxide returns `beta * c`.
///
/// # Panics
/// Panics if `a.len() != b.row` or `c.len() != b.col`.
///
/// # Example
/// ```
/// #[macro_use]
/// extern crate peroxide;
/// use peroxide::fuga::*;
///
/// fn main() {
///     let a = c!(1, 2);
///     let b = ml_matrix("1 2 3; 4 5 6");
///     let mut c = vec![0f64; 3];
///     gevm(1f64, &a, &b, 0f64, &mut c);
///     assert_eq!(c, c!(9, 12, 15));
/// }
/// ```
#[inline]
pub fn gevm(alpha: f64, a: &[f64], b: &Matrix, beta: f64, c: &mut [f64]) {
    assert_eq!(a.len(), b.row, "gevm: a.len() must equal b.row");
    assert_eq!(b.col, c.len(), "gevm: c.len() must equal b.col");
    matvec::<false>(&b.data, b.shape == Col, alpha, a, beta, c);
}

//fn matmul(a: &Matrix, b: &Matrix) -> Matrix {
//    match (a.row, a.col) {
//        (p, q) if p <= 100 && q <= 100 => {
//            let r_self = a.row;
//            let c_self = a.col;
//            let new_other = b;
//            let r_other = new_other.row;
//            let c_other = new_other.col;
//
//            assert_eq!(c_self, r_other);
//
//            let r_new = r_self;
//            let c_new = c_other;
//
//            let mut result = matrix(vec![0f64; r_new * c_new], r_new, c_new, a.shape);
//
//            for i in 0..r_new {
//                for j in 0..c_new {
//                    let mut s = 0f64;
//                    for k in 0..c_self {
//                        s += a[(i, k)] * new_other[(k, j)];
//                    }
//                    result[(i, j)] = s;
//                }
//            }
//            result
//        }
//        _ => {
//            let (a1, a2, a3, a4) = a.block();
//            let (b1, b2, b3, b4) = b.block();
//
//            let m1 = matmul(&a1, &b1) + matmul(&a2, &b3);
//            let m2 = matmul(&a1, &b2) + matmul(&a2, &b4);
//            let m3 = matmul(&a3, &b1) + matmul(&a4, &b3);
//            let m4 = matmul(&a3, &b2) + matmul(&a4, &b4);
//
//            combine(m1, m2, m3, m4)
//        }
//    }
//}

// =============================================================================
// BLAS & LAPACK Area
// =============================================================================

#[cfg(feature = "O3")]
fn blas_dimensions(m: usize, n: usize, k: usize) -> Option<(i32, i32, i32)> {
    Some((
        i32::try_from(m).ok()?,
        i32::try_from(n).ok()?,
        i32::try_from(k).ok()?,
    ))
}

#[cfg(all(test, feature = "O3"))]
#[test]
fn blas_dimension_boundary() {
    let limit = i32::MAX as usize;
    assert_eq!(blas_dimensions(1, 1, limit), Some((1, 1, i32::MAX)));
    assert_eq!(blas_dimensions(1, 1, limit + 1), None);
    #[cfg(target_pointer_width = "64")]
    assert_eq!(blas_dimensions(1, 1, (1usize << 32) + 1), None);
}

/// Matrix multiplication with BLAS
///
/// * m1: m x k matrix
/// * m2: k x n matrix
/// * result: m x n matrix
#[cfg(feature = "O3")]
pub fn blas_mul(m1: &Matrix, m2: &Matrix) -> Matrix {
    let m = m1.row;
    let k = m1.col;
    assert_eq!(k, m2.row);
    let n = m2.col;

    let Some((m_i32, n_i32, k_i32)) = blas_dimensions(m, n, k) else {
        return matmul(m1, m2);
    };

    let a = &m1.data;
    let b = &m2.data;
    let mut c = vec![0f64; m * n];

    match (m1.shape, m2.shape) {
        (Row, Row) => {
            unsafe {
                dgemm(
                    b'N', b'N', n_i32, m_i32, k_i32, 1f64, b, n_i32, a, k_i32, 0f64, &mut c, n_i32,
                );
            }
            matrix(c, m, n, Row)
        }
        (Row, Col) => {
            unsafe {
                dgemm(
                    b'T', b'N', n_i32, m_i32, k_i32, 1f64, b, k_i32, a, k_i32, 0f64, &mut c, n_i32,
                );
            }
            matrix(c, m, n, Row)
        }
        (Col, Col) => {
            unsafe {
                // (nxk) x (kxm) = n x m
                dgemm(
                    b'N', b'N', m_i32, n_i32, k_i32, 1f64, a, m_i32, b, k_i32, 0f64, &mut c, m_i32,
                );
            }
            matrix(c, m, n, Col)
        }
        (Col, Row) => {
            unsafe {
                dgemm(
                    b'N', b'T', m_i32, n_i32, k_i32, 1f64, a, m_i32, b, n_i32, 0f64, &mut c, m_i32,
                );
            }
            matrix(c, m, n, Col)
        }
    }
}

#[allow(non_camel_case_types)]
#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum LAPACK_STATUS {
    Singular,
    NonSingular,
}

#[allow(non_camel_case_types)]
#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum SVD_STATUS {
    Success,
    Diverge(i32),
}

#[allow(non_camel_case_types)]
#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum POSITIVE_STATUS {
    Success,
    Failed(i32),
}

/// Temporary data structure from `dgetrf`
#[derive(Debug, Clone)]
pub struct DGETRF {
    pub fact_mat: Matrix,
    pub ipiv: Vec<i32>,
    pub status: LAPACK_STATUS,
}

/// Temporary data structure from `dgeqrf`
#[derive(Debug, Clone)]
pub struct DGEQRF {
    pub fact_mat: Matrix,
    pub tau: Vec<f64>,
    pub status: LAPACK_STATUS,
}

#[derive(Debug, Clone)]
pub struct DGESVD {
    pub s: Vec<f64>,
    pub u: Matrix,
    pub vt: Matrix,
    pub status: SVD_STATUS,
}

#[derive(Debug, Clone)]
pub struct DPOTRF {
    pub fact_mat: Matrix,
    pub uplo: UPLO,
    pub status: POSITIVE_STATUS,
}

///// Temporary data structure from `dgeev`
//#[derive(Debug, Clone)]
//pub struct DGEEV {
//    pub fact_mat: Matrix,
//    pub tau: Vec<f64>,
//    pub status: LAPACK_STATUS,
//}

/// Peroxide version of `dgetrf`
#[cfg(feature = "O3")]
pub fn lapack_dgetrf(mat: &Matrix) -> Option<DGETRF> {
    let m = mat.row;
    let n = mat.col;
    let m_i32 = m as i32;
    let n_i32 = n as i32;
    // Should column major
    let mut a = match mat.shape {
        Row => mat.change_shape().data.clone(),
        Col => mat.data.clone(),
    };

    let mut info = 0i32;
    let mut ipiv: Vec<i32> = vec![0i32; min(m, n)];

    unsafe {
        dgetrf(m_i32, n_i32, &mut a, m_i32, &mut ipiv, &mut info);
    }

    if info < 0 {
        None
    } else if info == 0 {
        Some(DGETRF {
            fact_mat: matrix(a, m, n, Col),
            ipiv,
            status: LAPACK_STATUS::NonSingular,
        })
    } else {
        Some(DGETRF {
            fact_mat: matrix(a, m, n, Col),
            ipiv,
            status: LAPACK_STATUS::Singular,
        })
    }
}

/// Peroxide version of `dgetri`
#[cfg(feature = "O3")]
pub fn lapack_dgetri(dgrf: &DGETRF) -> Option<Matrix> {
    dgrf.assert_valid();
    let mut result = dgrf.fact_mat.clone();
    let ipiv = &dgrf.ipiv;
    let (n, lda) = (result.col as i32, result.row as i32);
    let mut info = 0i32;
    let mut work = vec![0f64; result.col];

    // Workspace Query
    unsafe {
        dgetri(n, &mut result.data, lda, ipiv, &mut work, -1, &mut info);
    }

    let optimal_lwork = work[0] as usize;
    let mut optimal_work = vec![0f64; optimal_lwork];

    // Real dgetri
    unsafe {
        dgetri(
            n,
            &mut result.data,
            lda,
            ipiv,
            &mut optimal_work,
            optimal_lwork as i32,
            &mut info,
        );
    }

    if info == 0 {
        Some(result)
    } else {
        None
    }
}

/// Peroxide version of `dgetrs`
#[allow(non_snake_case)]
#[cfg(feature = "O3")]
pub fn lapack_dgetrs(dgrf: &DGETRF, b: &Matrix) -> Option<Matrix> {
    dgrf.assert_valid();
    assert_eq!(
        dgrf.fact_mat.col, b.row,
        "lapack_dgetrs: b.row must equal the order of the factorized matrix"
    );
    match b.shape {
        Row => lapack_dgetrs(dgrf, &b.change_shape()),
        Col => {
            let A = &dgrf.fact_mat;
            let mut b_vec = b.data.clone();
            let ipiv = &dgrf.ipiv;
            let n = A.col as i32;
            let nrhs = b.col as i32;
            let lda = A.row as i32;
            let ldb = b.row as i32;
            let mut info = 0i32;

            unsafe {
                dgetrs(
                    b'N', n, nrhs, &A.data, lda, ipiv, &mut b_vec, ldb, &mut info,
                );
            }

            if info == 0 {
                Some(matrix(b_vec, A.col, b.col, Col))
            } else {
                None
            }
        }
    }
}

/// Peroxide version of `dgeqrf`
#[allow(non_snake_case)]
#[cfg(feature = "O3")]
pub fn lapack_dgeqrf(mat: &Matrix) -> Option<DGEQRF> {
    match mat.shape {
        Row => lapack_dgeqrf(&mat.change_shape()),
        Col => {
            let m = mat.row as i32;
            let n = mat.col as i32;
            let mut A = mat.clone();
            let mut tau = vec![0f64; min(mat.row, mat.col)];
            let mut work = vec![0f64; mat.col];
            let mut info = 0i32;

            // Workspace query
            unsafe {
                dgeqrf(m, n, &mut A.data, m, &mut tau, &mut work, -1, &mut info);
            }

            let optimal_lwork = work[0] as usize;
            let mut optimal_work = vec![0f64; optimal_lwork];

            // Real dgeqrf
            unsafe {
                dgeqrf(
                    m,
                    n,
                    &mut A.data,
                    m,
                    &mut tau,
                    &mut optimal_work,
                    optimal_lwork as i32,
                    &mut info,
                );
            }

            if info == 0 {
                Some(DGEQRF {
                    fact_mat: A,
                    tau,
                    status: LAPACK_STATUS::NonSingular,
                })
            } else if info > 0 {
                Some(DGEQRF {
                    fact_mat: A,
                    tau,
                    status: LAPACK_STATUS::Singular,
                })
            } else {
                None
            }
        }
    }
}

#[allow(non_snake_case)]
#[cfg(feature = "O3")]
pub fn lapack_dgesvd(mat: &Matrix) -> Option<DGESVD> {
    lapack_dgesvd_job(mat, b'A')
}

#[cfg(feature = "O3")]
fn unwrap_dgesvd(opt_dgesvd: Option<DGESVD>) -> SVD<Matrix> {
    match opt_dgesvd {
        None => panic!("Illegal value in LAPACK SVD"),
        Some(dgesvd) => match dgesvd.status {
            SVD_STATUS::Diverge(i) => {
                panic!("Divergent occurs in SVD - {} iterations", i)
            }
            SVD_STATUS::Success => SVD {
                s: dgesvd.s,
                u: dgesvd.u,
                vt: dgesvd.vt,
            },
        },
    }
}

/// `job` is `b'A'` for the full SVD and `b'S'` for the thin SVD
#[allow(non_snake_case)]
#[cfg(feature = "O3")]
fn lapack_dgesvd_job(mat: &Matrix, job: u8) -> Option<DGESVD> {
    if mat.data.is_empty() {
        return None;
    }
    match mat.shape {
        Row => lapack_dgesvd_job(&mat.change_shape(), job),
        Col => {
            let jobu = job;
            let jobvt = job;
            let m = i32::try_from(mat.row).ok()?;
            let n = i32::try_from(mat.col).ok()?;
            let (u_col, vt_row) = if job == b'A' {
                (m, n)
            } else {
                (m.min(n), m.min(n))
            };
            let mut A = mat.clone();
            let lda = m;
            let mut s = vec![0f64; m.min(n) as usize];
            let ldu = m;
            // The lengths can overflow even if the dimensions don't
            let mut u = vec![0f64; (ldu as usize).checked_mul(u_col as usize)?];
            let ldvt = vt_row;
            let mut vt = vec![0f64; (ldvt as usize).checked_mul(n as usize)?];
            let mut work = vec![0f64; mat.col];
            let lwork = -1i32;
            let mut info = 0i32;

            // Workspace query
            unsafe {
                dgesvd(
                    jobu,
                    jobvt,
                    m,
                    n,
                    &mut A.data,
                    lda,
                    &mut s,
                    &mut u,
                    ldu,
                    &mut vt,
                    ldvt,
                    &mut work,
                    lwork,
                    &mut info,
                );
            }

            let optimal_lwork = work[0] as usize;
            let mut optimal_work = vec![0f64; optimal_lwork];

            // Real dgesvd
            unsafe {
                dgesvd(
                    jobu,
                    jobvt,
                    m,
                    n,
                    &mut A.data,
                    lda,
                    &mut s,
                    &mut u,
                    ldu,
                    &mut vt,
                    ldvt,
                    &mut optimal_work,
                    optimal_lwork as i32,
                    &mut info,
                )
            }

            if info == 0 {
                Some(DGESVD {
                    s,
                    u: matrix(u, m as usize, u_col as usize, Col),
                    vt: matrix(vt, vt_row as usize, n as usize, Col),
                    status: SVD_STATUS::Success,
                })
            } else if info < 0 {
                None
            } else {
                Some(DGESVD {
                    s,
                    u: matrix(u, m as usize, u_col as usize, Col),
                    vt: matrix(vt, vt_row as usize, n as usize, Col),
                    status: SVD_STATUS::Diverge(info),
                })
            }
        }
    }
}

#[allow(non_snake_case)]
#[cfg(feature = "O3")]
pub fn lapack_dpotrf(mat: &Matrix, UPLO: UPLO) -> Option<DPOTRF> {
    match mat.shape {
        Row => lapack_dpotrf(&mat.change_shape(), UPLO),
        Col => {
            let lda = mat.row as i32;
            let N = mat.col as i32;
            let mut A = mat.clone();
            let mut info = 0i32;
            let uplo = match UPLO {
                UPLO::Upper => b'U',
                UPLO::Lower => b'L',
            };

            unsafe { dpotrf(uplo, N, &mut A.data, lda, &mut info) }

            if info == 0 {
                Some(DPOTRF {
                    fact_mat: matrix(A.data, mat.row, mat.col, Col),
                    uplo: UPLO,
                    status: POSITIVE_STATUS::Success,
                })
            } else if info > 0 {
                Some(DPOTRF {
                    fact_mat: matrix(A.data, mat.row, mat.col, Col),
                    uplo: UPLO,
                    status: POSITIVE_STATUS::Failed(info),
                })
            } else {
                None
            }
        }
    }
}

#[allow(non_snake_case)]
#[cfg(feature = "O3")]
impl DGETRF {
    /// LAPACK uses `ipiv` as indices without checking them.
    fn assert_valid(&self) {
        let n = self.fact_mat.col;
        assert_eq!(self.fact_mat.row, n, "DGETRF: matrix must be square");
        assert!(
            self.ipiv.len() >= n && self.ipiv[..n].iter().all(|&p| p >= 1 && p as usize <= n),
            "DGETRF: ipiv must have {} elements between 1 and {}",
            n,
            n
        );
    }

    pub fn get_P(&self) -> Vec<i32> {
        self.ipiv.clone()
    }

    pub fn get_L(&self) -> Matrix {
        let mut l = self.fact_mat.clone();
        for i in 0..l.row {
            l[(i, i)] = 1f64;
            for j in i + 1..l.col {
                l[(i, j)] = 0f64;
            }
        }
        l
    }

    pub fn get_U(&self) -> Matrix {
        let mut u = self.fact_mat.clone();
        for i in 0..u.row {
            for j in 0..i {
                u[(i, j)] = 0f64;
            }
        }
        u
    }

    /// Reciprocal condition number in the L1 norm
    ///
    /// Returns `None` if the matrix is not square.
    pub fn get_cond(&self) -> Option<f64> {
        let A = &self.fact_mat;
        if A.row != A.col {
            return None;
        }
        let lda = A.row as i32;
        let n = A.col as i32;
        // Norm of the original matrix. A = PLU, and P doesn't change the L1 norm.
        let anorm = (self.get_L() * self.get_U()).norm(Norm::L1);
        let mut work = vec![0f64; 4 * A.col];
        let mut iwork = vec![0i32; A.col];
        let mut info = 0i32;
        let mut rcond = 0f64;

        unsafe {
            dgecon(
                b'1', n, &A.data, lda, anorm, &mut rcond, &mut work, &mut iwork, &mut info,
            );
        }

        if info == 0 {
            Some(rcond)
        } else {
            None
        }
    }
}

#[allow(non_snake_case)]
#[cfg(feature = "O3")]
impl DGEQRF {
    pub fn get_Q(&self) -> Matrix {
        let mut A = self.fact_mat.clone();
        let m = A.row as i32;
        let n = A.col as i32;
        let k = min(m, n);
        let lda = m;
        let tau = &self.tau;
        assert!(
            tau.len() >= k as usize,
            "get_Q: tau must have at least min(row, col) elements"
        );
        let mut lwork = -1i32;
        let mut work = vec![0f64; 1];
        let mut info = 0i32;

        // Optimize
        unsafe {
            dorgqr(m, n, k, &mut A.data, lda, tau, &mut work, lwork, &mut info);
        }

        lwork = work[0] as i32;
        work = vec![0f64; lwork as usize];

        // Real dorgqr
        unsafe {
            dorgqr(m, n, k, &mut A.data, lda, tau, &mut work, lwork, &mut info);
        }

        A
    }

    pub fn get_R(&self) -> Matrix {
        let qr = &self.fact_mat;
        let row = min(qr.row, qr.col);
        let col = qr.col;
        let mut result = matrix(vec![0f64; row * col], row, col, qr.shape);
        for i in 0..row {
            for j in i..col {
                result[(i, j)] = qr[(i, j)];
            }
        }
        result
    }
}

#[allow(non_snake_case)]
impl DPOTRF {
    pub fn get_U(&self) -> Option<Matrix> {
        if self.uplo == UPLO::Lower {
            return None;
        }

        let mat = &self.fact_mat;
        let n = mat.col;
        let mut result = matrix(vec![0f64; n.pow(2)], n, n, mat.shape);
        for i in 0..n {
            for j in i..n {
                result[(i, j)] = mat[(i, j)];
            }
        }
        Some(result)
    }

    pub fn get_L(&self) -> Option<Matrix> {
        if self.uplo == UPLO::Upper {
            return None;
        }

        let mat = &self.fact_mat;
        let n = mat.col;
        let mut result = matrix(vec![0f64; n.pow(2)], n, n, mat.shape);

        for i in 0..n {
            for j in 0..i + 1 {
                result[(i, j)] = mat[(i, j)];
            }
        }
        Some(result)
    }
}

#[allow(non_snake_case)]
pub fn gen_householder(a: &Vec<f64>) -> Matrix {
    let mut v = a.fmap(|t| t / (a[0] + a.norm(Norm::L2) * a[0].signum()));
    v[0] = 1f64;
    let mut H = eye(a.len());
    let vt: Matrix = v.clone().into();
    H = H - 2f64 / v.dot(&v) * (&vt * &vt.t());
    H
}

/// Full or thin SVD via the Golub-Reinsch algorithm
///
/// The result has the same layout as the one of LAPACK.
fn golub_reinsch_svd(mat: &Matrix, is_thin: bool) -> SVD<Matrix> {
    assert!(!mat.data.is_empty(), "SVD: matrix must not be empty");

    // Column-major data of an m x n matrix with m >= n: `mat`, or its transpose if `mat` is wide
    let is_wide = mat.row < mat.col;
    let (m, n) = (max(mat.row, mat.col), min(mat.row, mat.col));
    let shape = if is_wide { Row } else { Col };
    let mut a = if mat.shape == shape {
        mat.data.clone()
    } else {
        mat.change_shape().data
    };

    // Squares of the scaled elements can't overflow. `max` ignores NaN, so check it separately.
    let (scale, is_finite) = a.iter().fold((0f64, true), |(acc, fin), x| {
        (acc.max(x.abs()), fin & x.is_finite())
    });
    assert!(is_finite, "SVD: matrix must not contain NaN or infinity");
    if scale > 0f64 {
        a.iter_mut().for_each(|x| *x /= scale);
    }

    let u_col = if is_thin { n } else { m };
    let (mut s, mut e, mut u, mut v) = bidiagonalize(&mut a, m, n, u_col);
    diagonalize(&mut s, &mut e, &mut u, &mut v, m);

    for (s_i, v_i) in s.iter_mut().zip(v.chunks_exact_mut(n)) {
        if s_i.is_sign_negative() {
            *s_i = -*s_i;
            v_i.iter_mut().for_each(|x| *x = -*x);
        }
        *s_i *= scale;
    }
    for i in 0..n {
        let largest = (i + 1..n).fold(i, |k, j| if s[j] > s[k] { j } else { k });
        if largest != i {
            s.swap(i, largest);
            let (u_i, u_k) = two_cols(&mut u, m, i, largest);
            u_i.swap_with_slice(u_k);
            let (v_i, v_k) = two_cols(&mut v, n, i, largest);
            v_i.swap_with_slice(v_k);
        }
    }

    // Column-major data of a matrix is row-major data of its transpose
    let (u, mut vt) = if is_wide {
        (matrix(v, n, n, Col), matrix(u, u_col, m, Row))
    } else {
        (matrix(u, m, u_col, Col), matrix(v, n, n, Row))
    };
    vt.change_shape_mut();
    SVD { s, u, vt }
}

/// Returns d, e, U, V such that A = U·B·V^t, where B is upper bidiagonal with the
/// diagonal d and the superdiagonal e, and U (m x m) and V (n x n) are orthogonal
///
/// Only the first `u_col` (at least n) columns of U are returned. The others don't contribute to A.
///
/// `a`, U and V are column-major. `a` must be m x n with m >= n, and is overwritten with the
/// reflectors: the left ones below the diagonal and the right ones right of the superdiagonal.
fn bidiagonalize(
    a: &mut [f64],
    m: usize,
    n: usize,
    u_col: usize,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let mut d = vec![0f64; n];
    let mut e = vec![0f64; n - 1];
    let mut left_tau = vec![0f64; n];
    let mut right_tau = vec![0f64; n - 1];
    let mut w = vec![0f64; m];
    // The current right reflector, stored in the row k of `a` while it isn't used
    let mut y_buf = vec![0f64; n - 1];

    for k in 0..n {
        // Zero the elements below the diagonal
        let (head, tail) = a.split_at_mut((k + 1) * m);
        let x = &mut head[k * m + k..];
        let (beta, tau) = householder(x);
        d[k] = beta;
        left_tau[k] = tau;
        for col in tail.chunks_exact_mut(m) {
            reflect(x, tau, &mut col[k..]);
        }

        // Zero the elements right of the superdiagonal
        if k + 1 < n {
            let y = &mut y_buf[k..];
            for (y_j, col) in y.iter_mut().zip(tail.chunks_exact(m)) {
                *y_j = col[k];
            }
            let (beta, tau) = householder(y);
            e[k] = beta;
            right_tau[k] = tau;
            if tau != 0f64 {
                let w = &mut w[k + 1..];
                w.fill(0f64);
                for (col, &y_j) in tail.chunks_exact(m).zip(y.iter()) {
                    axpy(y_j, &col[k + 1..], w);
                }
                for (col, &y_j) in tail.chunks_exact_mut(m).zip(y.iter()) {
                    axpy(-tau * y_j, w, &mut col[k + 1..]);
                    col[k] = y_j;
                }
            } else {
                for (col, &y_j) in tail.chunks_exact_mut(m).zip(y.iter()) {
                    col[k] = y_j;
                }
            }
        }
    }

    // Apply the reflections in reverse, so that the leading columns stay trivial
    let mut u = vec![0f64; m * u_col];
    u.iter_mut().step_by(m + 1).for_each(|x| *x = 1f64);
    for k in (0..n).rev() {
        for col in u[k * m..].chunks_exact_mut(m) {
            reflect(&a[k * m + k..(k + 1) * m], left_tau[k], &mut col[k..]);
        }
    }
    let mut v = vec![0f64; n * n];
    v.iter_mut().step_by(n + 1).for_each(|x| *x = 1f64);
    for (k, &tau) in right_tau.iter().enumerate().rev() {
        if tau == 0f64 {
            continue;
        }
        let y = &mut y_buf[k..];
        for (y_j, col) in y.iter_mut().zip(a[(k + 1) * m..].chunks_exact(m)) {
            *y_j = col[k];
        }
        for col in v[(k + 1) * n..].chunks_exact_mut(n) {
            reflect(y, tau, &mut col[k + 1..]);
        }
    }

    (d, e, u, v)
}

/// Diagonalizes the upper bidiagonal matrix from `bidiagonalize` with implicit-shift QR steps
///
/// `d` becomes the singular values, unsorted and with arbitrary signs. U has m rows.
fn diagonalize(d: &mut [f64], e: &mut [f64], u: &mut [f64], v: &mut [f64], m: usize) {
    let n = d.len();
    let max_iter = 60 * n;
    let mut iter = 0;

    let mut hi = n - 1;
    while hi > 0 {
        for i in 0..hi {
            // The absolute floor avoids stagnation when the relative tolerance underflows, at the
            // cost of relative accuracy for blocks near the smallest normal number
            let tol = f64::EPSILON * (d[i].abs() + d[i + 1].abs());
            if e[i].abs() <= tol.max(f64::MIN_POSITIVE) {
                e[i] = 0f64;
            }
        }
        if e[hi - 1] == 0f64 {
            hi -= 1;
            continue;
        }
        // Largest unreduced block lo..=hi
        let lo = (0..hi).rev().find(|&i| e[i] == 0f64).map_or(0, |i| i + 1);

        iter += 1;
        assert!(iter <= max_iter, "SVD did not converge");

        // Test for zeros relative to this block rather than to the entire matrix
        let norm = d[lo..=hi]
            .iter()
            .chain(&e[lo..hi])
            .fold(0f64, |acc, x| acc.max(x.abs()));
        if let Some(i) = (lo..=hi).find(|&i| d[i].abs() <= f64::EPSILON * norm) {
            d[i] = 0f64;
            if i < hi {
                // Rotate e[i] out of the matrix to the right
                let mut f = e[i];
                e[i] = 0f64;
                for j in i + 1..=hi {
                    let (c, s, r) = givens(d[j], f);
                    d[j] = r;
                    rotate(u, m, (j, i), (c, s));
                    if j < hi {
                        f = -s * e[j];
                        e[j] *= c;
                    }
                }
            } else {
                // Rotate e[hi - 1] out of the matrix to the top
                let mut f = e[hi - 1];
                e[hi - 1] = 0f64;
                for j in (lo..hi).rev() {
                    let (c, s, r) = givens(d[j], f);
                    d[j] = r;
                    rotate(v, n, (j, hi), (c, s));
                    if j > lo {
                        f = -s * e[j - 1];
                        e[j - 1] *= c;
                    }
                }
            }
            continue;
        }

        // Golub-Kahan step: create a bulge with the shift and chase it down
        let d_lo = d[lo] / norm;
        let mut y = d_lo * d_lo - wilkinson_shift(&d[lo..=hi], &e[lo..hi], norm);
        let mut z = d_lo * (e[lo] / norm);
        for k in lo..hi {
            let (c, s, r) = givens(y, z);
            if k > lo {
                e[k - 1] = r;
            }
            y = c * d[k] + s * e[k];
            e[k] = c * e[k] - s * d[k];
            z = s * d[k + 1];
            d[k + 1] *= c;
            rotate(v, n, (k, k + 1), (c, s));

            let (c, s, r) = givens(y, z);
            d[k] = r;
            y = c * e[k] + s * d[k + 1];
            d[k + 1] = c * d[k + 1] - s * e[k];
            e[k] = y;
            if k + 1 < hi {
                z = s * e[k + 1];
                e[k + 1] *= c;
            }
            rotate(u, m, (k, k + 1), (c, s));
        }
    }
}

/// Returns beta, tau and overwrites x with v such that (I - tau·v·v^t)·x = [beta 0 ... 0]
fn householder(x: &mut [f64]) -> (f64, f64) {
    if x[1..].iter().all(|&t| t == 0f64) {
        let alpha = x[0];
        x[0] = 1f64;
        return (alpha, 0f64);
    }

    // Without scaling, squares of tiny elements underflow and the reflection isn't orthogonal
    let scale = x.iter().fold(0f64, |acc, t| acc.max(t.abs()));
    x.iter_mut().for_each(|t| *t /= scale);
    let alpha = x[0];
    let beta = -dot_f64_unrolled(x, x).sqrt().copysign(alpha);
    let v_0 = alpha - beta;
    x.iter_mut().for_each(|t| *t /= v_0);
    x[0] = 1f64;
    (beta * scale, -v_0 / beta)
}

/// x <- (I - tau·v·v^t)·x
fn reflect(v: &[f64], tau: f64, x: &mut [f64]) {
    if tau != 0f64 {
        axpy(-tau * dot_f64_unrolled(v, x), v, x);
    }
}

/// x <- (I - tau·v·v^t)·x for v from `householder`, without intermediate overflow
///
/// Since |v_j| <= 1 and tau <= 2, the update is bounded by 2·len(x)·max|x_j|.
/// If it overflows, x is scaled by a power of 2 so that max|x_j| <= 1, which is exact
/// up to underflow of elements negligible against the largest one.
fn reflect_scaled(v: &[f64], tau: f64, x: &mut [f64]) {
    if tau == 0f64 {
        return;
    }
    let s = tau * dot_f64_unrolled(v, x);
    if s.is_finite() {
        axpy(-s, v, x);
        return;
    }
    let max = x.iter().fold(0f64, |acc, t| acc.max(t.abs()));
    if !max.is_finite() {
        axpy(-s, v, x);
        return;
    }
    // max >= 1 here, so 0 < e <= 1024; 2^±e itself may not be representable, hence two factors
    let e = max.log2().ceil() as i32;
    let (e_1, e_2) = (e / 2, e - e / 2);
    let (down_1, down_2) = (2f64.powi(-e_1), 2f64.powi(-e_2));
    x.iter_mut().for_each(|t| *t = *t * down_1 * down_2);
    axpy(-tau * dot_f64_unrolled(v, x), v, x);
    let (up_1, up_2) = (2f64.powi(e_1), 2f64.powi(e_2));
    x.iter_mut().for_each(|t| *t = *t * up_1 * up_2);
}

/// y <- a·x + y
fn axpy(a: f64, x: &[f64], y: &mut [f64]) {
    for (y_i, x_i) in y.iter_mut().zip(x) {
        *y_i += a * x_i;
    }
}

/// Returns c, s, r such that [c s; -s c]·[a b] = [r 0]
fn givens(a: f64, b: f64) -> (f64, f64, f64) {
    let r = a.hypot(b);
    if r == 0f64 {
        (1f64, 0f64, 0f64)
    } else if r < f64::MIN_POSITIVE / f64::EPSILON {
        // r is inexact near underflow, and the rotation wouldn't be orthogonal.
        // Scaling by a power of 2 is exact.
        let scale = 2f64.powi(200);
        let (c, s, r) = givens(a * scale, b * scale);
        (c, s, r / scale)
    } else {
        (a / r, b / r, r)
    }
}

/// Applies a Givens rotation to the columns i and j of a column-major matrix with `row` rows
fn rotate(mat: &mut [f64], row: usize, (i, j): (usize, usize), (c, s): (f64, f64)) {
    let (x, y) = two_cols(mat, row, i, j);
    for (x_k, y_k) in x.iter_mut().zip(y) {
        let t = c * *x_k + s * *y_k;
        *y_k = c * *y_k - s * *x_k;
        *x_k = t;
    }
}

/// Columns i and j (i != j) of a column-major matrix with `row` rows
fn two_cols(mat: &mut [f64], row: usize, i: usize, j: usize) -> (&mut [f64], &mut [f64]) {
    let (head, tail) = mat.split_at_mut(max(i, j) * row);
    let first = &mut head[min(i, j) * row..][..row];
    let second = &mut tail[..row];
    if i < j {
        (first, second)
    } else {
        (second, first)
    }
}

/// Returns the Wilkinson shift, i.e., the eigenvalue of the 2x2 bottom right sub-matrix of B^t·B
/// that is closer to the last element of it
///
/// B is upper bidiagonal with the diagonal `d / scale` (at least 2 elements) and the
/// superdiagonal `e / scale`.
fn wilkinson_shift(d: &[f64], e: &[f64], scale: f64) -> f64 {
    let n = d.len();
    let (d_1, d_2) = (d[n - 2] / scale, d[n - 1] / scale);
    let e_1 = if n > 2 { e[n - 3] / scale } else { 0f64 };
    let e_2 = e[n - 2] / scale;

    // Bottom right 2x2 sub-matrix [a b; b c]
    let a = d_1 * d_1 + e_1 * e_1;
    let b = d_1 * e_2;
    let c = d_2 * d_2 + e_2 * e_2;

    if b == 0f64 {
        return c; // Already diagonal
    }

    let sigma = (a - c) / 2f64;
    c - b * (b / (sigma + sigma.hypot(b).copysign(sigma)))
}

/// LU via Gaussian Elimination with Partial Pivoting
#[allow(dead_code)]
fn gepp(m: &mut Matrix) -> Vec<usize> {
    let mut r = vec![0usize; m.col - 1];
    for k in 0..(m.col - 1) {
        // Find the pivot row
        let r_k = m
            .col(k)
            .into_iter()
            .skip(k)
            .enumerate()
            .max_by(|x1, x2| x1.1.abs().partial_cmp(&x2.1.abs()).unwrap())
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
                m[(i, j)] += m[(i, k)] * m[(k, j)];
            }
        }
    }
    r
}

/// Index of the last maximum of `|x|` in a non-empty slice (ties pick the last one, NaN panics),
/// with the same semantics as `Iterator::max_by` over `partial_cmp(..).unwrap()`.
#[inline]
fn last_abs_max(v: &[f64]) -> (usize, f64) {
    v.iter()
        .map(|x| x.abs())
        .enumerate()
        .max_by(|x1, x2| x1.1.partial_cmp(&x2.1).unwrap())
        .unwrap()
}

/// Swap rows `a` and `b` (`a < b`) of a row-major square buffer over columns `from..n`.
#[inline]
fn swap_row_tail(data: &mut [f64], n: usize, a: usize, b: usize, from: usize) {
    let (top, bottom) = data.split_at_mut(b * n);
    top[a * n + from..a * n + n].swap_with_slice(&mut bottom[from..n]);
}

/// LU via Gauss Elimination with Complete Pivoting
///
/// Works in place on the native storage order of `m`, so every inner loop is contiguous.
/// On return the strict lower part holds the negated multipliers and the upper part holds `U`.
fn gecp(m: &mut Matrix, r: &mut [usize], s: &mut [usize]) {
    let n = m.col;
    let shape = m.shape;
    let a = &mut m.data[..n * n];
    for k in 0..n - 1 {
        // Find pivot: the first line (column for Col, row for Row) whose maximum strictly beats
        // the previous ones, and the last maximum inside that line.
        let mut row_ics = 0usize;
        let mut col_ics = 0usize;
        let mut max_val = 0f64;
        for i in k..n {
            let (c_ics, c_val) = last_abs_max(&a[i * n + k..i * n + n]);
            if c_val > max_val {
                match shape {
                    Col => {
                        row_ics = c_ics + k;
                        col_ics = i;
                    }
                    Row => {
                        row_ics = i;
                        col_ics = c_ics + k;
                    }
                }
                max_val = c_val;
            }
        }
        let (r_k, s_k) = (row_ics, col_ics);
        r[k] = r_k;
        s[k] = s_k;

        match shape {
            Row => {
                // Interchange rows (columns k..n only)
                if r_k > k {
                    swap_row_tail(a, n, k, r_k, k);
                } else if r_k < k {
                    swap_row_tail(a, n, r_k, k, k);
                }
                // Interchange cols (all rows)
                if s_k != k {
                    for row in a.chunks_exact_mut(n) {
                        row.swap(k, s_k);
                    }
                }
                // Form the multipliers and update the trailing block
                let (top, bottom) = a.split_at_mut((k + 1) * n);
                let pivot_row = &top[k * n..];
                let pivot = pivot_row[k];
                let u_k = &pivot_row[k + 1..n];
                for row in bottom.chunks_exact_mut(n) {
                    let l_ik = -row[k] / pivot;
                    row[k] = l_ik;
                    for (x, &u) in row[k + 1..].iter_mut().zip(u_k) {
                        *x += l_ik * u;
                    }
                }
            }
            Col => {
                // Interchange rows (columns k..n only)
                if r_k != k {
                    for col in a[k * n..].chunks_exact_mut(n) {
                        col.swap(k, r_k);
                    }
                }
                // Interchange cols (all rows)
                if s_k > k {
                    swap_row_tail(a, n, k, s_k, 0);
                } else if s_k < k {
                    swap_row_tail(a, n, s_k, k, 0);
                }
                // Form the multipliers and update the trailing block
                let (left, right) = a.split_at_mut((k + 1) * n);
                let col_k = &mut left[k * n..];
                let pivot = col_k[k];
                for x in col_k[k + 1..].iter_mut() {
                    *x = -*x / pivot;
                }
                let l_k = &col_k[k + 1..];
                for col in right.chunks_exact_mut(n) {
                    let u_kj = col[k];
                    for (x, &l) in col[k + 1..].iter_mut().zip(l_k) {
                        *x += l * u_kj;
                    }
                }
            }
        }
    }
}

/// Packed complete-pivoting LU of a square matrix, in the storage order of `m`.
///
/// The strict lower part holds the negated multipliers (`L` before its row pivoting, see
/// [`pivot_l`]; its unit diagonal is implicit) and the upper part holds `U`.
fn lu_packed(m: &Matrix) -> (Vec<usize>, Vec<usize>, Matrix) {
    assert_eq!(m.col, m.row);
    let n = m.row;
    let mut a = m.clone();
    let mut p = vec![0; n - 1];
    let mut q = vec![0; n - 1];
    gecp(&mut a, &mut p, &mut q);
    let (sr, sc) = match a.shape {
        Row => (n, 1),
        Col => (1, n),
    };
    let data = &mut a.data[..n * n];
    for i in 1..n {
        for j in 0..i {
            let x = &mut data[i * sr + j * sc];
            *x = -*x;
        }
    }
    (p, q, a)
}

/// Row-pivot the columns of `L` (`for i, for j in i+1..n-1: swap L[j][i], L[p[j]][i]`).
fn pivot_l(data: &mut [f64], n: usize, sr: usize, sc: usize, p: &[usize]) {
    for i in 0..n.saturating_sub(1) {
        for j in i + 1..n - 1 {
            data.swap(j * sr + i * sc, p[j] * sr + i * sc);
        }
    }
}

/// Full row-major `L` (unit diagonal, pivoted) from the packed lower part of [`lu_packed`].
fn full_l(packed: &Matrix, p: &[usize]) -> Vec<f64> {
    let n = packed.row;
    let (sr, sc) = match packed.shape {
        Row => (n, 1),
        Col => (1, n),
    };
    let mut l = vec![0f64; n * n];
    for i in 0..n {
        l[i * n + i] = 1f64;
        for j in 0..i {
            l[i * n + j] = packed.data[i * sr + j * sc];
        }
    }
    // Pivots from a zero trailing block (p[j] < j) move entries onto or above the diagonal,
    // so the swaps run on the full matrix.
    pivot_l(&mut l, n, n, 1, p);
    l
}

/// Reuse the damped normal matrix and both pivot buffers across LM trials.
/// `a` is row-major and is overwritten with the packed factors.
pub(crate) fn solve_normal_step(
    a: &mut Matrix,
    p: &mut [usize],
    q: &mut [usize],
    step: &mut [f64],
) -> bool {
    let n = step.len();
    assert_eq!((a.row, a.col, a.shape), (n, n, Row));
    gecp(a, p, q);
    if (0..n).any(|i| a.data[i * n + i] == 0. || !a.data[i * n + i].is_finite())
        || p.iter().enumerate().any(|(i, &r)| r < i)
    {
        return false;
    }
    for (i, row) in a.data.chunks_exact_mut(n).enumerate() {
        for v in &mut row[..i] {
            *v = -*v;
        }
    }
    pivot_l(&mut a.data, n, n, 1, p);
    lu_solve_rows(&a.data, None, n, p, q, step, 1);
    true
}

/// Complete-pivoting solve of `self * X = W` in place, `W` being `n x k` row-major.
#[cfg(not(feature = "O3"))]
fn lu_solve_in_place(m: &Matrix, w: &mut [f64], k: usize) {
    let (p, q, lu) = lu_packed(m);
    let mut lu = match lu.shape {
        Row => lu,
        Col => lu.change_shape(),
    };
    let n = lu.row;
    if p.iter().enumerate().all(|(j, &r)| r >= j) {
        // Every swap stays in the strict lower part: keep L packed with an implicit unit diagonal.
        pivot_l(&mut lu.data, n, n, 1, &p);
        lu_solve_rows(&lu.data, None, n, &p, &q, w, k);
    } else {
        let l = full_l(&lu, &p);
        lu_solve_rows(&lu.data, Some(&l), n, &p, &q, w, k);
    }
}

/// Solve `A X = B` in place for `k` right-hand sides stored row-major in `w` (`n x k`),
/// given the row-major packed LU of [`lu_packed`] with `L` pivoted, or a separate full `L`.
///
/// Each column of `X` is bitwise identical to permuting the column, applying
/// `forward_subs` on `L`, `back_subs` on `U` and the reverse column permutation.
fn lu_solve_rows(
    lu: &[f64],
    full_l: Option<&[f64]>,
    n: usize,
    p: &[usize],
    q: &[usize],
    w: &mut [f64],
    k: usize,
) {
    for (r, &s) in p.iter().enumerate() {
        if r != s {
            let (a, b) = (r.min(s), r.max(s));
            let (top, bottom) = w.split_at_mut(b * k);
            top[a * k..(a + 1) * k].swap_with_slice(&mut bottom[..k]);
        }
    }
    let mut scalar = [0.];
    let mut scratch;
    let acc: &mut [f64] = if k == 1 {
        &mut scalar
    } else {
        scratch = vec![0.; k];
        &mut scratch
    };
    // Forward substitution with L (a unit diagonal gives `1 / 1 * x == x` exactly)
    let l_mat = full_l.unwrap_or(lu);
    if let Some(l) = full_l {
        let d = l[0];
        for x in w[..k].iter_mut() {
            *x /= d;
        }
    }
    for i in 1..n {
        acc.fill(0f64);
        let (done, rest) = w.split_at_mut(i * k);
        for (&l, y) in l_mat[i * n..i * n + i].iter().zip(done.chunks_exact(k)) {
            for (s, &y) in acc.iter_mut().zip(y) {
                *s += l * y;
            }
        }
        match full_l {
            None => {
                for (x, &s) in rest[..k].iter_mut().zip(acc.iter()) {
                    *x -= s;
                }
            }
            Some(l) => {
                let inv = 1f64 / l[i * n + i];
                for (x, &s) in rest[..k].iter_mut().zip(acc.iter()) {
                    *x = inv * (*x - s);
                }
            }
        }
    }
    // Backward substitution with U
    if n > 0 {
        let d = lu[n * n - 1];
        for x in w[(n - 1) * k..n * k].iter_mut() {
            *x /= d;
        }
    }
    for i in (0..n.saturating_sub(1)).rev() {
        acc.fill(0f64);
        let (head, done) = w.split_at_mut((i + 1) * k);
        for (&u, y) in lu[i * n + i + 1..(i + 1) * n]
            .iter()
            .zip(done.chunks_exact(k))
        {
            for (s, &y) in acc.iter_mut().zip(y) {
                *s += u * y;
            }
        }
        let inv = 1f64 / lu[i * n + i];
        for (x, &s) in head[i * k..].iter_mut().zip(acc.iter()) {
            *x = inv * (*x - s);
        }
    }
    for (r, &s) in q.iter().enumerate().rev() {
        if r != s {
            let (a, b) = (r.min(s), r.max(s));
            let (top, bottom) = w.split_at_mut(b * k);
            top[a * k..(a + 1) * k].swap_with_slice(&mut bottom[..k]);
        }
    }
}
