//! Matrix exponential, shared by `Matrix` and `ComplexMatrix`

use crate::traits::matrix::MatrixTrait;
use std::ops::{AddAssign, Div, Mul, SubAssign};

/// Numerators of the diagonal Padé approximants to exp, from the constant term
const PADE_3: [f64; 4] = [120f64, 60f64, 12f64, 1f64];
const PADE_5: [f64; 6] = [30240f64, 15120f64, 3360f64, 420f64, 30f64, 1f64];
const PADE_7: [f64; 8] = [
    17297280f64,
    8648640f64,
    1995840f64,
    277200f64,
    25200f64,
    1512f64,
    56f64,
    1f64,
];
const PADE_9: [f64; 10] = [
    17643225600f64,
    8821612800f64,
    2075673600f64,
    302702400f64,
    30270240f64,
    2162160f64,
    110880f64,
    3960f64,
    90f64,
    1f64,
];
const PADE_13: [f64; 14] = [
    64764752532480000f64,
    32382376266240000f64,
    7771770303897600f64,
    1187353796428800f64,
    129060195264000f64,
    10559470521600f64,
    670442572800f64,
    33522128640f64,
    1323241920f64,
    40840800f64,
    960960f64,
    16380f64,
    182f64,
    1f64,
];

/// Scaling and squaring with Padé approximants
///
/// `abs` and `exp` are the functions of a scalar, and `mul` is the product of matrices, which isn't
/// a bound `&M: Mul<&M>`, since the compiler then overflows with the `parquet` feature.
///
/// # Reference
/// * A. H. Al-Mohy and N. J. Higham, *A New Scaling and Squaring Algorithm for the Matrix
///   Exponential*, SIAM J. Matrix Anal. Appl. 31, 970 (2009)
#[allow(non_snake_case)]
pub(crate) fn expm<M>(
    A: &M,
    abs: fn(M::Scalar) -> f64,
    exp: fn(M::Scalar) -> M::Scalar,
    mul: fn(&M, &M) -> M,
) -> M
where
    M: MatrixTrait + Clone,
    M::Scalar: Copy
        + From<f64>
        + AddAssign
        + SubAssign
        + Mul<Output = M::Scalar>
        + Div<Output = M::Scalar>,
{
    let (n, col) = A.shape();
    assert_eq!(n, col, "expm: matrix must be square");
    assert!(
        A.as_slice().iter().all(|&x| abs(x).is_finite()),
        "expm: matrix must not contain NaN or infinity"
    );
    if n == 0 {
        return A.clone();
    }

    // The powers up to A^8 can't overflow if the norm is at most 2^120. The norm itself can.
    let c: M::Scalar = power_of_2(-64);
    let excess = norm_1(A, |x| abs(c * x)).log2().ceil() + 64f64 - 120f64;
    let pre_scale = if excess > 0f64 && !are_powers_finite(A, abs, mul) {
        excess as i32
    } else {
        0
    };
    let original = A;
    let mut A = original.clone();
    scale(&mut A, pre_scale);

    let A2 = mul(&A, &A);
    let A4 = mul(&A2, &A2);
    let A6 = mul(&A2, &A4);
    let d6 = norm_1(&A6, abs).powf(1f64 / 6f64);
    let eta = norm_1(&A4, abs).powf(0.25).max(d6);
    // The products keep the layout of A, so that they can be added up by their buffers
    let low_order = |pade: &[f64], powers: &[&M]| {
        let (U, V) = pade_terms(&normalized(pade), powers);
        (mul(&A, &U), V)
    };
    // |A| is shared by the tests of the orders up to 9
    let mut abs_A = None;
    let mut extra = |order| {
        let abs_A = abs_A.get_or_insert_with(|| abs_matrix(&A, abs));
        extra_scaling(abs_A, n, order)
    };

    let (U, V, squarings) = if eta <= 0.01495585217958292 && extra(3) == 0 {
        let (U, V) = low_order(&PADE_3, &[&A2]);
        (U, V, 0)
    } else if eta <= 0.253939833006323 && extra(5) == 0 {
        let (U, V) = low_order(&PADE_5, &[&A2, &A4]);
        (U, V, 0)
    } else {
        let A8 = mul(&A4, &A4);
        let eta = d6.max(norm_1(&A8, abs).powf(0.125));
        if eta <= 9.504178996162932e-1 && extra(7) == 0 {
            let (U, V) = low_order(&PADE_7, &[&A2, &A4, &A6]);
            (U, V, 0)
        } else if eta <= 2.097847961257068 && extra(9) == 0 {
            let (U, V) = low_order(&PADE_9, &[&A2, &A4, &A6, &A8]);
            (U, V, 0)
        } else {
            drop(A8);
            let s = ((eta / 4.25).log2().ceil() as i32).max(0);
            let c: M::Scalar = power_of_2(-s);
            let s = s + extra_scaling(&abs_matrix(&A, |x| abs(c * x)), n, 13);
            // A and its powers aren't needed unscaled any more
            let (mut A, mut A2, mut A4, mut A6) = (A, A2, A4, A6);
            scale(&mut A, s);
            scale(&mut A2, 2 * s);
            scale(&mut A4, 4 * s);
            scale(&mut A6, 6 * s);
            let powers = [&A2, &A4, &A6];
            let pade = normalized(&PADE_13);
            let (mut U, mut V) = pade_terms(&pade[..8], &powers);
            // The terms above A^7 have the common factor A^6
            let mut high = [0f64; 8];
            high[2..].copy_from_slice(&pade[8..]);
            let (U_high, V_high) = pade_terms(&high, &powers);
            add_scaled(&mut U, 1f64, &mul(&A6, &U_high));
            add_scaled(&mut V, 1f64, &mul(&A6, &V_high));
            (mul(&A, &U), V, s)
        }
    };

    // exp(A) = (V - U)^-1 (V + U), with V + U in the buffer of U and V - U in that of V
    let (mut P, mut Q) = (U, V);
    let (one, minus_one) = (M::Scalar::from(1f64), M::Scalar::from(-1f64));
    for (u, v) in P.as_mut_slice().iter_mut().zip(Q.as_mut_slice()) {
        let mut p = *v;
        p += one * *u;
        *v += minus_one * *u;
        *u = p;
    }
    let mut E = solve(&Q, P, abs);

    // The diagonal of a triangular matrix is known. Without this, small elements are lost if
    // another one needs many squarings.
    let is_zero = |i, j| abs(original[(i, j)]) == 0f64;
    let is_triangular = (0..n).all(|i| (0..i).all(|j| is_zero(i, j)))
        || (0..n).all(|i| (0..i).all(|j| is_zero(j, i)));
    let set_diagonal = |E: &mut M, s: i32| {
        if is_triangular {
            let c: M::Scalar = power_of_2(-s);
            for i in 0..n {
                E[(i, i)] = exp(c * original[(i, i)]);
            }
        }
    };
    let squarings = squarings + pre_scale;
    set_diagonal(&mut E, squarings);
    for s in (0..squarings).rev() {
        E = mul(&E, &E);
        set_diagonal(&mut E, s);
    }
    E
}

/// 2^s as a scalar
fn power_of_2<T: From<f64>>(s: i32) -> T {
    T::from(2f64.powi(s))
}

/// Divides the coefficients by a power of 2, so that U and V don't overflow for a huge A
///
/// This is exact, and doesn't change the approximant.
fn normalized(pade: &[f64]) -> Vec<f64> {
    let c = 2f64.powi(-pade[0].log2().ceil() as i32);
    pade.iter().map(|x| c * x).collect()
}

/// Solves Q X = P by Gaussian elimination with partial pivoting, and returns X in the buffer of P
///
/// `solve_mat` uses complete pivoting without `O3`, which is slower.
#[allow(non_snake_case)]
fn solve<M>(Q: &M, mut P: M, abs: fn(M::Scalar) -> f64) -> M
where
    M: MatrixTrait,
    M::Scalar: Copy + SubAssign + Mul<Output = M::Scalar> + Div<Output = M::Scalar>,
{
    let n = Q.shape().0;
    let w = 2 * n;
    // Augmented matrix [Q P], row by row
    let mut a = Vec::with_capacity(n * w);
    for i in 0..n {
        a.extend((0..n).map(|j| Q[(i, j)]));
        a.extend((0..n).map(|j| P[(i, j)]));
    }

    for k in 0..n {
        let mut pivot = k;
        let mut largest = abs(a[k * w + k]);
        for i in k + 1..n {
            let x = abs(a[i * w + k]);
            if x > largest {
                pivot = i;
                largest = x;
            }
        }
        // The columns left of k aren't read any more
        if pivot != k {
            let (upper, lower) = a.split_at_mut(pivot * w);
            upper[k * w + k..(k + 1) * w].swap_with_slice(&mut lower[k..w]);
        }
        let (upper, lower) = a.split_at_mut((k + 1) * w);
        let row_k = &upper[k * w..];
        for row in lower.chunks_exact_mut(w) {
            let c = row[k] / row_k[k];
            subtract_scaled(&mut row[k + 1..], c, &row_k[k + 1..]);
        }
    }
    for k in (0..n).rev() {
        let (upper, lower) = a.split_at_mut(k * w);
        let row_k = &mut lower[..w];
        let pivot = row_k[k];
        row_k[n..].iter_mut().for_each(|x| *x = *x / pivot);
        for row in upper.chunks_exact_mut(w) {
            let c = row[k];
            subtract_scaled(&mut row[n..], c, &row_k[n..]);
        }
    }

    for (i, row) in a.chunks_exact(w).enumerate() {
        for (j, &x) in row[n..].iter().enumerate() {
            P[(i, j)] = x;
        }
    }
    P
}

/// x -= c * y
fn subtract_scaled<T>(x: &mut [T], c: T, y: &[T])
where
    T: Copy + SubAssign + Mul<Output = T>,
{
    for (x, &y) in x.iter_mut().zip(y) {
        *x -= c * y;
    }
}

/// Returns the sums of `pade[2k + 1] * A^(2k)` and of `pade[2k] * A^(2k)`
///
/// `powers` are A^2, A^4, ..
fn pade_terms<M>(pade: &[f64], powers: &[&M]) -> (M, M)
where
    M: MatrixTrait + Clone,
    M::Scalar: Copy + From<f64> + AddAssign + Mul<Output = M::Scalar>,
{
    let zero = M::Scalar::from(0f64);
    let mut odd = powers[0].clone();
    let mut even = powers[0].clone();
    // Both sums in one pass over each power
    for (k, power) in powers.iter().enumerate() {
        let (c_odd, c_even) = (
            M::Scalar::from(pade[2 * k + 3]),
            M::Scalar::from(pade[2 * k + 2]),
        );
        let sums = odd.as_mut_slice().iter_mut().zip(even.as_mut_slice());
        for ((u, v), &y) in sums.zip(power.as_slice()) {
            if k == 0 {
                *u = zero;
                *v = zero;
            }
            *u += c_odd * y;
            *v += c_even * y;
        }
    }
    for i in 0..odd.shape().0 {
        odd[(i, i)] += M::Scalar::from(pade[1]);
        even[(i, i)] += M::Scalar::from(pade[0]);
    }
    (odd, even)
}

/// m += c * other, for the same layout
fn add_scaled<M>(m: &mut M, c: f64, other: &M)
where
    M: MatrixTrait,
    M::Scalar: Copy + From<f64> + AddAssign + Mul<Output = M::Scalar>,
{
    let c = M::Scalar::from(c);
    for (x, &y) in m.as_mut_slice().iter_mut().zip(other.as_slice()) {
        *x += c * y;
    }
}

/// Checks the powers up to A^8, and their norms
#[allow(non_snake_case)]
fn are_powers_finite<M>(A: &M, abs: fn(M::Scalar) -> f64, mul: fn(&M, &M) -> M) -> bool
where
    M: MatrixTrait,
    M::Scalar: Copy,
{
    let A2 = mul(A, A);
    let A4 = mul(&A2, &A2);
    let A6 = mul(&A2, &A4);
    let A8 = mul(&A4, &A4);
    [A2, A4, A6, A8]
        .iter()
        .all(|m| m.as_slice().iter().all(|&x| abs(x).is_finite()) && norm_1(m, abs).is_finite())
}

/// m = 2^(-s) * m
fn scale<M>(m: &mut M, s: i32)
where
    M: MatrixTrait,
    M::Scalar: Copy + From<f64> + Mul<Output = M::Scalar>,
{
    let c: M::Scalar = power_of_2(-s);
    m.as_mut_slice().iter_mut().for_each(|x| *x = c * *x);
}

/// Maximum column sum of `abs` of the elements
fn norm_1<M>(m: &M, abs: impl Fn(M::Scalar) -> f64) -> f64
where
    M: MatrixTrait,
    M::Scalar: Copy,
{
    let (row, col) = m.shape();
    (0..col)
        .map(|j| (0..row).map(|i| abs(m[(i, j)])).sum())
        .fold(0f64, f64::max)
}

/// `abs` of the elements, column by column
fn abs_matrix<M>(m: &M, abs: impl Fn(M::Scalar) -> f64) -> Vec<f64>
where
    M: MatrixTrait,
    M::Scalar: Copy,
{
    let n = m.shape().0;
    (0..n * n).map(|k| abs(m[(k % n, k / n)])).collect()
}

/// Number of additional scalings that keeps the backward error of the approximant of the given
/// order below the unit roundoff, if the elements of |A| are much larger than its eigenvalues
///
/// `abs_A` is |A| of size n, column by column.
#[allow(non_snake_case)]
fn extra_scaling(abs_A: &[f64], n: usize, order: i32) -> i32 {
    let norm = abs_A.chunks(n).map(|c| c.iter().sum()).fold(0f64, f64::max);

    // log2 of the 1-norm of |A|^(2 * order + 1). It is normalized at each step against overflow.
    let mut log_norm = 0f64;
    let mut v = vec![1f64; n];
    let mut next = vec![0f64; n];
    for _ in 0..2 * order + 1 {
        for (x, c) in next.iter_mut().zip(abs_A.chunks(n)) {
            *x = c.iter().zip(&v).map(|(x, y)| x * y).sum();
        }
        std::mem::swap(&mut v, &mut next);
        let largest = v.iter().cloned().fold(0f64, f64::max);
        if largest == 0f64 {
            return 0;
        }
        log_norm += largest.log2();
        v.iter_mut().for_each(|x| *x /= largest);
    }

    // Leading coefficient of the backward error: 1 / (binom(2m, m) * (2m + 1)!)
    let log_coef: f64 = (1..=order)
        .map(|k| (f64::from(order + k) / f64::from(k)).log2())
        .chain((1..=2 * order + 1).map(|k| f64::from(k).log2()))
        .sum();
    let log_error = log_norm - norm.log2() - log_coef;
    ((log_error + 53f64) / f64::from(2 * order))
        .ceil()
        .max(0f64) as i32
}
