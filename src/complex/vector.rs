use crate::fuga::Algorithm;
use crate::traits::fp::FPVector;
use crate::traits::math::{InnerProduct, Norm, Normed, Vector};
use crate::traits::sugar::VecOps;
use num_complex::Complex;

impl Vector for Complex<f64> {
    type Scalar = Self;

    fn add_vec(&self, rhs: &Self) -> Self {
        self + rhs
    }

    fn sub_vec(&self, rhs: &Self) -> Self {
        self - rhs
    }

    fn mul_scalar(&self, rhs: Self::Scalar) -> Self {
        self * rhs
    }
}

impl Normed for Complex<f64> {
    type UnsignedScalar = f64;
    fn norm(&self, kind: Norm) -> Self::UnsignedScalar {
        match kind {
            Norm::L1 => self.l1_norm(),
            Norm::L2 => Complex::<f64>::norm(*self),
            _ => unimplemented!(),
        }
    }

    fn normalize(&self, kind: Norm) -> Self
    where
        Self: Sized,
    {
        let n = self.norm(kind);
        self / n
    }
}

impl InnerProduct for Complex<f64> {
    fn dot(&self, rhs: &Self) -> Self::Scalar {
        self.conj() * rhs
    }
}

impl FPVector for Vec<Complex<f64>> {
    type Scalar = Complex<f64>;

    fn fmap<F>(&self, f: F) -> Self
    where
        F: Fn(Self::Scalar) -> Self::Scalar,
    {
        self.iter().map(|&x| f(x)).collect()
    }

    fn zip_with<F>(&self, f: F, other: &Self) -> Self
    where
        F: Fn(Self::Scalar, Self::Scalar) -> Self::Scalar,
    {
        self.iter()
            .zip(other.iter())
            .map(|(&x, &y)| f(x, y))
            .collect()
    }

    fn reduce<F, T>(&self, init: T, f: F) -> Self::Scalar
    where
        F: Fn(Self::Scalar, Self::Scalar) -> Self::Scalar,
        T: Into<Self::Scalar>,
    {
        self.iter().fold(init.into(), |x, &y| f(x, y))
    }

    fn filter<F>(&self, f: F) -> Self
    where
        F: Fn(Self::Scalar) -> bool,
    {
        self.iter().filter(|&x| f(*x)).cloned().collect()
    }

    fn take(&self, n: usize) -> Self {
        self.iter().take(n).cloned().collect()
    }

    fn skip(&self, n: usize) -> Self {
        self.iter().skip(n).cloned().collect()
    }

    fn sum(&self) -> Self::Scalar {
        self.iter().sum()
    }

    fn prod(&self) -> Self::Scalar {
        self.iter().product()
    }
}

impl Vector for Vec<Complex<f64>> {
    type Scalar = Complex<f64>;

    fn add_vec(&self, rhs: &Self) -> Self {
        self.zip_with(|x, y| x + y, rhs)
    }

    fn sub_vec(&self, rhs: &Self) -> Self {
        self.zip_with(|x, y| x - y, rhs)
    }

    fn mul_scalar(&self, rhs: Self::Scalar) -> Self {
        self.fmap(|x| x * rhs)
    }
}

impl Normed for Vec<Complex<f64>> {
    type UnsignedScalar = f64;

    fn norm(&self, kind: Norm) -> Self::UnsignedScalar {
        match kind {
            Norm::L1 => self.iter().map(|x| Complex::<f64>::norm(*x).abs()).sum(),
            Norm::L2 => l2_norm(self),
            _ => unimplemented!(),
        }
    }

    fn normalize(&self, _kind: Norm) -> Self
    where
        Self: Sized,
    {
        unimplemented!()
    }
}

impl InnerProduct for Vec<Complex<f64>> {
    fn dot(&self, rhs: &Self) -> Self::Scalar {
        self.iter().zip(rhs).map(|(x, y)| x.conj() * y).sum()
    }
}

/// Euclidean norm of complex entries, free of spurious overflow and underflow
///
/// NaN in any component gives NaN; otherwise an infinite component gives infinity.
pub(crate) fn l2_norm(v: &[Complex<f64>]) -> f64 {
    // Fast path: the plain sum of squares is exact enough unless it overflowed or
    // fell into the range where squares of small components lose precision.
    let mut acc = [0f64; 4];
    let chunks = v.chunks_exact(4);
    let tail = chunks.remainder();
    for c in chunks {
        for (a, z) in acc.iter_mut().zip(c) {
            *a += z.norm_sqr();
        }
    }
    let mut s = (acc[0] + acc[1]) + (acc[2] + acc[3]);
    for z in tail {
        s += z.norm_sqr();
    }
    if s.is_finite() && s >= f64::MIN_POSITIVE / f64::EPSILON {
        return s.sqrt();
    }

    // Rescale by the largest component, whose square can neither overflow nor underflow.
    let mut scale = 0f64;
    for z in v {
        for x in [z.re.abs(), z.im.abs()] {
            if x.is_nan() {
                return f64::NAN;
            }
            scale = scale.max(x);
        }
    }
    if scale == 0f64 || scale.is_infinite() {
        return scale;
    }
    let s: f64 = v
        .iter()
        .map(|z| {
            let (re, im) = (z.re / scale, z.im / scale);
            re * re + im * im
        })
        .sum();
    scale * s.sqrt()
}

impl VecOps for Vec<Complex<f64>> {}

impl Algorithm for Vec<Complex<f64>> {
    type Scalar = Complex<f64>;

    fn rank(&self) -> Vec<usize> {
        unimplemented!()
    }

    fn sign(&self) -> Complex<f64> {
        unimplemented!()
    }

    fn arg_max(&self) -> usize {
        unimplemented!()
    }

    fn arg_min(&self) -> usize {
        unimplemented!()
    }

    fn max(&self) -> Complex<f64> {
        unimplemented!()
    }

    fn min(&self) -> Complex<f64> {
        unimplemented!()
    }

    fn swap_with_perm(&mut self, p: &[(usize, usize)]) {
        for (i, j) in p.iter() {
            self.swap(*i, *j);
        }
    }
}
