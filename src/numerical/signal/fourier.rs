#[cfg(feature = "complex")]
use crate::complex::matrix::ComplexMatrix;
use num_complex::Complex64 as C;

// Both backends implement the unnormalized forward transform. Reuse plans and
// scratch space across the two operands, inverse and all lines of a matrix.
#[cfg(feature = "rustfft")]
struct Plan {
    fft: std::sync::Arc<dyn rustfft::Fft<f64>>,
    scratch: Vec<C>,
}

#[cfg(feature = "rustfft")]
impl Plan {
    fn new(n: usize) -> Self {
        let fft = rustfft::FftPlanner::new().plan_fft_forward(n);
        let scratch = vec![C::default(); fft.get_inplace_scratch_len()];
        Self { fft, scratch }
    }

    fn forward(&mut self, data: &mut [C]) {
        self.fft.process_with_scratch(data, &mut self.scratch);
    }
}

#[cfg(not(feature = "rustfft"))]
struct Plan {
    roots: Vec<C>,
    #[cfg(feature = "num-complex")]
    chirp: Option<Chirp>,
}

#[cfg(all(not(feature = "rustfft"), feature = "num-complex"))]
struct Chirp {
    factors: Vec<C>,
    kernel: Vec<C>,
    work: Vec<C>,
}

#[cfg(not(feature = "rustfft"))]
fn phase(angle: f64) -> C {
    let (sin, cos) = angle.sin_cos();
    C::new(cos, sin)
}

#[cfg(not(feature = "rustfft"))]
impl Plan {
    fn new(n: usize) -> Self {
        let size = if n.is_power_of_two() {
            n
        } else {
            (2 * n - 1).next_power_of_two()
        };
        let roots: Vec<_> = (0..size / 2)
            .map(|k| phase(-std::f64::consts::TAU * k as f64 / size as f64))
            .collect();
        // Bluestein: exp(-2πijk/n) = c[j] c[k] conj(c[j-k]). Reduce
        // squares modulo 2n before converting to floating point.
        #[cfg(feature = "num-complex")]
        let chirp = (size != n).then(|| {
            let factors: Vec<_> = (0..n)
                .map(|k| {
                    let square = (k as u128 * k as u128) % (2 * n) as u128;
                    phase(-std::f64::consts::PI * square as f64 / n as f64)
                })
                .collect();
            let mut kernel = vec![C::default(); size];
            kernel[0] = factors[0];
            for k in 1..n {
                kernel[k] = factors[k].conj();
                kernel[size - k] = kernel[k];
            }
            radix2(&mut kernel, &roots);
            Chirp {
                factors,
                kernel,
                work: vec![C::default(); size],
            }
        });
        Self {
            roots,
            #[cfg(feature = "num-complex")]
            chirp,
        }
    }

    fn forward(&mut self, data: &mut [C]) {
        #[cfg(feature = "num-complex")]
        if let Some(Chirp {
            factors,
            kernel,
            work,
        }) = &mut self.chirp
        {
            for i in 0..data.len() {
                work[i] = data[i] * factors[i];
            }
            work[data.len()..].fill(C::default());
            radix2(work, &self.roots);
            for (x, y) in work.iter_mut().zip(kernel) {
                *x = (*x * *y).conj();
            }
            radix2(work, &self.roots);
            for i in 0..data.len() {
                data[i] = factors[i] * work[i].conj() / work.len() as f64;
            }
            return;
        }
        radix2(data, &self.roots);
    }
}

#[cfg(not(feature = "rustfft"))]
fn radix2(data: &mut [C], roots: &[C]) {
    let n = data.len();
    debug_assert!(n.is_power_of_two());
    for i in 1..n {
        let j = i.reverse_bits() >> (usize::BITS - n.trailing_zeros());
        if i < j {
            data.swap(i, j);
        }
    }
    for level in 1..=n.trailing_zeros() {
        let width = 1 << level;
        for block in data.chunks_exact_mut(width) {
            let (left, right) = block.split_at_mut(width / 2);
            for (k, (x, y)) in left.iter_mut().zip(right).enumerate() {
                let t = *y * roots[k * (n / width)];
                *y = *x - t;
                *x += t;
            }
        }
    }
}

impl Plan {
    fn inverse(&mut self, data: &mut [C]) {
        // Bound intermediate growth before the final normalization. Bluestein
        // also transforms a padded kernel and takes an unnormalized inverse.
        let mut peak = 0f64;
        for z in data.iter_mut() {
            peak = peak.max(z.re.abs()).max(z.im.abs());
            z.im = -z.im;
        }
        let n = data.len();
        let mut growth = 2. * n as f64;
        if !n.is_power_of_two() {
            let padded = (2 * n - 1).next_power_of_two() as f64;
            growth *= padded * padded;
        }
        let mut factor = 1.;
        if peak.is_finite() {
            while peak > f64::MAX / growth {
                peak *= 0.5;
                factor *= 0.5;
            }
            if peak > 0. && peak < f64::MIN_POSITIVE {
                factor = 2f64.powi(53);
            }
        }
        // If scaling down would round a tiny component, transform that
        // component separately by linearity. Only allocate in this rare case.
        let mut residual = None;
        if factor != 1. {
            for (i, z) in data.iter_mut().enumerate() {
                let scaled = *z * factor;
                if factor < 1. && z.is_finite() && scaled / factor != *z {
                    let tail = residual.get_or_insert_with(|| vec![C::default(); n]);
                    tail[i] = (*z - scaled / factor) * 2f64.powi(53);
                }
                *z = scaled;
            }
        }
        self.forward(data);
        let scale = 1. / (n as f64 * factor);
        for z in data.iter_mut() {
            *z = z.conj() * scale;
        }
        if let Some(mut tail) = residual {
            self.forward(&mut tail);
            let scale = 2f64.powi(-53) / n as f64;
            for (z, delta) in data.iter_mut().zip(tail) {
                *z += delta.conj() * scale;
            }
        }
    }
}

#[cfg(feature = "num-complex")]
/// Unnormalized forward DFT of real or complex samples, with negative exponent.
/// Arbitrary lengths are supported. Empty input returns an empty vector.
pub fn fft<T: Copy + Into<C>>(samples: &[T]) -> Vec<C> {
    let mut out: Vec<_> = samples.iter().copied().map(Into::into).collect();
    if out.len() > 1 {
        Plan::new(out.len()).forward(&mut out);
    }
    out
}

#[cfg(feature = "num-complex")]
/// Inverse DFT with positive exponent, normalized by the number of samples.
pub fn ifft(spectrum: &[C]) -> Vec<C> {
    let mut out = spectrum.to_vec();
    if out.len() > 1 {
        Plan::new(out.len()).inverse(&mut out);
    }
    out
}

#[cfg(feature = "complex")]
/// Unnormalized forward DFT along both axes. Preserves the storage order.
pub fn fft2(input: &ComplexMatrix) -> ComplexMatrix {
    transform2(input, Plan::forward)
}

#[cfg(feature = "complex")]
/// Inverse 2D DFT normalized by the total number of entries.
pub fn ifft2(input: &ComplexMatrix) -> ComplexMatrix {
    transform2(input, Plan::inverse)
}

#[cfg(feature = "complex")]
fn transform2(input: &ComplexMatrix, transform: fn(&mut Plan, &mut [C])) -> ComplexMatrix {
    let mut out = input.clone();
    if out.data.is_empty() {
        return out;
    }
    let (rows, cols) = match input.shape {
        crate::structure::matrix::Shape::Row => (input.row, input.col),
        crate::structure::matrix::Shape::Col => (input.col, input.row),
    };
    if cols > 1 {
        let mut plan = Plan::new(cols);
        for row in out.data.chunks_exact_mut(cols) {
            transform(&mut plan, row);
        }
    }
    if rows > 1 {
        let mut plan = Plan::new(rows);
        let mut line = vec![C::default(); rows];
        for j in 0..cols {
            for (i, z) in line.iter_mut().enumerate() {
                *z = out.data[i * cols + j];
            }
            transform(&mut plan, &mut line);
            for (i, &z) in line.iter().enumerate() {
                out.data[i * cols + j] = z;
            }
        }
    }
    out
}

pub(super) fn convolve(a: &[f64], b: &[f64], start: usize, len: usize) -> Option<Vec<f64>> {
    let shorter = a.len().min(b.len());
    if shorter < 256 || len < 256 {
        return None;
    }
    let n = (a.len() + b.len() - 1).checked_next_power_of_two()?;
    // Allow for padding, setup and three transforms. A narrow Valid window
    // can be cheaper to evaluate directly even for two long inputs.
    let fft_cost = n.checked_mul(48 * n.trailing_zeros() as usize)?;
    if shorter.saturating_mul(len.min(a.len().max(b.len()))) < fft_cost {
        return None;
    }
    // Keep non-finite values local. Avoid spreading FFT noise into sparse
    // products or losing small coefficients across extreme dynamic ranges.
    let mut noise = f64::EPSILON * n as f64 * n.trailing_zeros() as f64;
    for input in [a, b] {
        let mut largest = 0f64;
        let mut smallest = f64::INFINITY;
        let mut nonzero = 0;
        for &x in input {
            if !x.is_finite() {
                return None;
            }
            if x != 0. {
                largest = largest.max(x.abs());
                smallest = smallest.min(x.abs());
                nonzero += 1;
            }
        }
        if nonzero <= input.len() / 4 || largest > 1e120 || smallest < 1e-120 {
            return None;
        }
        noise *= largest / smallest;
    }
    // Estimate transform roundoff relative to the smallest nonzero product.
    // This heuristic cannot guarantee relative accuracy under cancellation.
    if noise > 1e-3 {
        return None;
    }
    let mut plan = Plan::new(n);
    let pad = |x: &[f64]| {
        let mut buf = Vec::with_capacity(n);
        buf.extend(x.iter().copied().map(C::from));
        buf.resize(n, C::default());
        buf
    };
    let mut x = pad(a);
    let mut y = pad(b);
    plan.forward(&mut x);
    plan.forward(&mut y);
    for (u, v) in x.iter_mut().zip(y) {
        *u *= v;
    }
    plan.inverse(&mut x);
    let mut result: Vec<_> = x[start..start + len].iter().map(|z| z.re).collect();
    // Preserve the degree and powers of x dividing a polynomial, including
    // exact zeros outside the product's support. Both inputs are nonzero.
    let first = |x: &[f64]| x.iter().position(|&v| v != 0.).unwrap();
    let last = |x: &[f64]| x.iter().rposition(|&v| v != 0.).unwrap();
    let (a0, b0) = (first(a), first(b));
    let (a1, b1) = (last(a), last(b));
    let lo = a0 + b0;
    let hi = a1 + b1;
    result[..lo.saturating_sub(start).min(len)].fill(0.);
    result[(hi + 1).saturating_sub(start).min(len)..].fill(0.);
    if (start..start + len).contains(&lo) {
        result[lo - start] = a[a0] * b[b0];
    }
    if (start..start + len).contains(&hi) {
        result[hi - start] = a[a1] * b[b1];
    }
    Some(result)
}
