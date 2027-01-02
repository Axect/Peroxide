//! Linear convolution and discrete Fourier transforms.

use crate::structure::matrix::{matrix, Matrix, Shape};
use crate::traits::matrix::MatrixTrait;

mod fourier;
#[cfg(feature = "num-complex")]
pub use fourier::{fft, ifft};
#[cfg(feature = "complex")]
pub use fourier::{fft2, ifft2};

/// Which part of the zero-padded linear convolution to return, applied per axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConvMode {
    /// All `m + n - 1` samples.
    Full,
    /// `m` samples starting at `(n - 1) / 2`, where `m` is the first input length.
    Same,
    /// Only complete overlaps, regardless of which input is longer.
    Valid,
}

impl ConvMode {
    fn window(self, m: usize, n: usize) -> (usize, usize) {
        assert!(m > 0 && n > 0, "convolution requires nonempty inputs");
        match self {
            Self::Full => (0, m + (n - 1)),
            Self::Same => ((n - 1) / 2, m),
            Self::Valid => (m.min(n) - 1, m.abs_diff(n) + 1),
        }
    }
}

/// Linear convolution of two nonempty real sequences. Large dense products may
/// use an FFT, so coefficients can differ from direct summation by roundoff.
///
/// ```
/// use peroxide::fuga::*;
/// assert_eq!(conv(&[1., 2., 3.], &[1., -1.], ConvMode::Full), [1., 1., 1., -3.]);
/// ```
///
/// # Panics
/// Panics if either input is empty.
pub fn conv(a: &[f64], b: &[f64], mode: ConvMode) -> Vec<f64> {
    let (start, len) = mode.window(a.len(), b.len());
    if let Some(result) = fourier::convolve(a, b, start, len) {
        return result;
    }
    let mut out = vec![0.; len];
    if a.len() > b.len() {
        // Descending b indices keep each sum in ascending a order.
        // All three windows end at or beyond b.len() when a is longer.
        for (j, &y) in b.iter().enumerate().rev() {
            add_shifted(a, y, j, start, &mut out);
        }
    } else {
        accumulate(a, b, start, &mut out);
    }
    out
}

// Only form products whose output index is in the requested window.
fn accumulate(a: &[f64], b: &[f64], start: usize, out: &mut [f64]) {
    for (i, &x) in a.iter().take(start + out.len()).enumerate() {
        add_shifted(b, x, i, start, out);
    }
}

#[inline]
fn add_shifted(b: &[f64], x: f64, i: usize, start: usize, out: &mut [f64]) {
    let first = start.saturating_sub(i);
    let offset = i.saturating_sub(start);
    for (sum, &y) in out[offset..].iter_mut().zip(b.iter().skip(first)) {
        *sum += x * y;
    }
}

/// Two-dimensional linear convolution, without conjugation or wraparound.
/// `Same` preserves the first matrix's dimensions. The result is row-major.
/// Large dense inputs can use a zero-padded 2D FFT and incur roundoff.
///
/// # Panics
/// Panics for empty inputs, or for `Valid` if neither matrix fits inside the other.
pub fn conv2(a: &Matrix, b: &Matrix, mode: ConvMode) -> Matrix {
    let (top, rows) = mode.window(a.nrow(), b.nrow());
    let (left, cols) = mode.window(a.ncol(), b.ncol());
    if mode == ConvMode::Valid {
        assert!(
            (a.nrow() >= b.nrow() && a.ncol() >= b.ncol())
                || (b.nrow() >= a.nrow() && b.ncol() >= a.ncol()),
            "Valid requires one matrix to fit inside the other"
        );
    }
    let size = rows.checked_mul(cols).expect("convolution size overflow");
    let row_major = |m: &Matrix| {
        (m.layout() == Shape::Col && m.nrow() > 1 && m.ncol() > 1).then(|| m.change_shape())
    };
    let ar = row_major(a);
    let br = row_major(b);
    let a = ar.as_ref().unwrap_or(a);
    let b = br.as_ref().unwrap_or(b);
    if let Some(data) = fourier::packed(
        a.as_slice(),
        a.ncol(),
        b.as_slice(),
        b.ncol(),
        (top, left),
        (rows, cols),
    ) {
        return matrix(data, rows, cols, Shape::Row);
    }
    // Keep the longer row in the contiguous inner loop. Cropping is already
    // fixed relative to the original first input, including for Same.
    let (a, b) = if a.ncol() > b.ncol() { (b, a) } else { (a, b) };
    let mut data = vec![0.; size];
    // Walk overlapping rows in opposite directions, preserving the order
    // of contributions while avoiding two row-offset products per pair.
    for (r, out) in data.chunks_exact_mut(cols).enumerate() {
        let k = top + r;
        let first = k.saturating_sub(b.nrow() - 1);
        let last = k.min(a.nrow() - 1);
        let xs = &a.as_slice()[first * a.ncol()..(last + 1) * a.ncol()];
        let ys = &b.as_slice()[(k - last) * b.ncol()..(k - first + 1) * b.ncol()];
        for (x, y) in xs.chunks_exact(a.ncol()).zip(ys.rchunks_exact(b.ncol())) {
            accumulate(x, y, left, out);
        }
    }
    matrix(data, rows, cols, Shape::Row)
}
