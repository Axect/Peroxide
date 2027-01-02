#[cfg(feature = "complex")]
use crate::complex::matrix::ComplexMatrix;
use num_complex::Complex64 as C;

// Keep the last two axis lengths per thread so rectangular transforms reuse
// both plans. Don't retain large work buffers after an occasional long FFT.
const CACHE_LIMIT: usize = 16384;

struct Workspace {
    n: usize,
    plan: Plan,
    // Shared by column gathers and packed 1D products, never both at once.
    buffer: Vec<C>,
}

impl Workspace {
    fn new(n: usize) -> Self {
        Self {
            n,
            plan: Plan::new(n),
            buffer: Vec::new(),
        }
    }
}

fn with_plan<R>(n: usize, run: impl FnOnce(&mut Workspace) -> R) -> R {
    thread_local! {
        static PLANS: std::cell::RefCell<Vec<Workspace>> = const {
            std::cell::RefCell::new(Vec::new())
        };
    }
    if n > CACHE_LIMIT {
        return run(&mut Workspace::new(n));
    }
    PLANS.with(|cache| {
        let mut plans = cache.borrow_mut();
        if let Some(i) = plans.iter().position(|w| w.n == n) {
            plans.swap(0, i);
            #[cfg(not(feature = "rustfft"))]
            plans[0].plan.cache_swaps();
        } else {
            plans.truncate(1);
            plans.insert(0, Workspace::new(n));
        }
        run(&mut plans[0])
    })
}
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
    swaps: Option<Vec<(u16, u16)>>,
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
#[inline]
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
            radix2(&mut kernel, &roots, None);
            Chirp {
                factors,
                kernel,
                work: vec![C::default(); size],
            }
        });
        Self {
            roots,
            swaps: None,
            #[cfg(feature = "num-complex")]
            chirp,
        }
    }

    // Build the permutation only on a cache hit: cycling through more
    // lengths than fit in the cache should not allocate unused tables.
    fn cache_swaps(&mut self) {
        let size = self.roots.len() * 2;
        if self.swaps.is_none() && size <= u16::MAX as usize {
            let mut pairs = Vec::with_capacity(size / 2);
            for_each_swap(size, |i, j| pairs.push((i as u16, j as u16)));
            self.swaps = Some(pairs);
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
            radix2(work, &self.roots, self.swaps.as_deref());
            for (x, y) in work.iter_mut().zip(kernel) {
                *x = (*x * *y).conj();
            }
            radix2(work, &self.roots, self.swaps.as_deref());
            for i in 0..data.len() {
                data[i] = factors[i] * work[i].conj() / work.len() as f64;
            }
            return;
        }
        radix2(data, &self.roots, self.swaps.as_deref());
    }
}

#[cfg(not(feature = "rustfft"))]
#[inline]
fn for_each_swap(n: usize, mut swap: impl FnMut(usize, usize)) {
    for i in 1..n {
        let j = i.reverse_bits() >> (usize::BITS - n.trailing_zeros());
        if i < j {
            swap(i, j);
        }
    }
}

#[cfg(not(feature = "rustfft"))]
fn radix2(data: &mut [C], roots: &[C], swaps: Option<&[(u16, u16)]>) {
    let n = data.len();
    debug_assert!(n.is_power_of_two());
    if let Some(pairs) = swaps {
        for &(i, j) in pairs {
            data.swap(i as usize, j as usize);
        }
    } else {
        for_each_swap(n, |i, j| data.swap(i, j));
    }
    for pair in data.chunks_exact_mut(2) {
        let t = pair[1] * roots[0];
        pair[1] = pair[0] - t;
        pair[0] += t;
    }
    for level in 2..=n.trailing_zeros() {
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

#[cfg(feature = "num-complex")]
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
        with_plan(out.len(), |w| w.plan.forward(&mut out));
    }
    out
}

#[cfg(feature = "num-complex")]
/// Inverse DFT with positive exponent, normalized by the number of samples.
pub fn ifft(spectrum: &[C]) -> Vec<C> {
    let mut out = spectrum.to_vec();
    if out.len() > 1 {
        with_plan(out.len(), |w| w.plan.inverse(&mut out));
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
    axes(&mut out.data, rows, cols, rows, transform);
    out
}

fn axes(
    data: &mut [C],
    rows: usize,
    cols: usize,
    active_rows: usize,
    transform: fn(&mut Plan, &mut [C]),
) {
    if cols > 1 {
        with_plan(cols, |w| {
            for row in data[..active_rows * cols].chunks_exact_mut(cols) {
                transform(&mut w.plan, row);
            }
        });
    }
    if rows > 1 {
        with_plan(rows, |w| {
            if cols == 1 {
                return transform(&mut w.plan, data);
            }
            let line = &mut w.buffer;
            line.resize(rows, C::default());
            for j in 0..cols {
                for (i, z) in line.iter_mut().enumerate() {
                    *z = data[i * cols + j];
                }
                transform(&mut w.plan, line);
                for (i, &z) in line.iter().enumerate() {
                    data[i * cols + j] = z;
                }
            }
        });
    }
}

// Number of products retained along one axis. The overlap grows linearly,
// stays constant, then decreases. Subtract the two discarded tails.
fn products(m: usize, n: usize, start: usize, len: usize) -> f64 {
    let short = m.min(n);
    let tail = |k: usize| {
        let ramp = k.min(short) as f64;
        ramp * ((k + 1) as f64 - (ramp + 1.) * 0.5)
    };
    (m as f64 * n as f64) - tail(start) - tail(m + n - 1 - start - len)
}

// Balance the energies before packing, not just the largest samples. If one
// channel dwarfs the other, unpacking them loses the smaller spectrum.
fn scale(input: &[f64]) -> Option<(f64, f64)> {
    let mut smallest = f64::INFINITY;
    let mut energy = 0.;
    let mut count = 0;
    for &v in input {
        if v != 0. {
            if !(1e-120..=1e120).contains(&v.abs()) {
                return None;
            }
            smallest = smallest.min(v.abs());
            energy += v * v;
            count += 1;
        }
    }
    if count <= input.len() / 4 {
        return None;
    }
    let norm = energy.sqrt();
    // Round down to a power of two for exact rescaling.
    let unit = f64::from_bits(norm.to_bits() & (0x7ff << 52));
    Some((unit, norm / smallest))
}

// Z = FFT(a + i b). Recover A and B from Z[k] and conj(Z[-k]), then store
// conj(A B) so a second forward transform supplies the real inverse.
fn multiply_spectra(z: &mut [C], rows: usize, cols: usize) {
    for r in 0..=rows / 2 {
        let opposite = (rows - r) % rows;
        let end = if r == opposite { cols / 2 + 1 } else { cols };
        for c in 0..end {
            let i = r * cols + c;
            let j = opposite * cols + ((cols - c) & (cols - 1));
            let x = z[i];
            let y = z[j].conj();
            let product = (x + y) * (x - y);
            let value = C::new(product.im, product.re) * 0.25;
            z[i] = value;
            z[j] = value.conj();
        }
    }
}

// Inputs are contiguous row-major rectangles. A 1D convolution is one row.
pub(super) fn packed(
    a: &[f64],
    ac: usize,
    b: &[f64],
    bc: usize,
    (top, left): (usize, usize),
    (height, width): (usize, usize),
) -> Option<Vec<f64>> {
    let (ar, br) = (a.len() / ac, b.len() / bc);
    let rows = (ar + br - 1).checked_next_power_of_two()?;
    let cols = (ac + bc - 1).checked_next_power_of_two()?;
    let size = rows.checked_mul(cols)?;
    let levels = size.trailing_zeros() as f64;
    let direct = products(ar, br, top, height) * products(ac, bc, left, width);
    // Compare requested multiply-adds with two padded transforms, including
    // packing and column gathers. RustFFT has cheaper vectorized butterflies.
    let cost = match (rows > 1, cfg!(feature = "rustfft")) {
        (false, true) => 10.,
        (false, false) => 18.,
        (true, true) => 14.,
        (true, false) => 20.,
    };
    if size < 512 || direct < cost * size as f64 * levels {
        return None;
    }
    let (sa, ra) = scale(a)?;
    let (sb, rb) = scale(b)?;
    // Heuristic noise relative to the smallest nonzero product, using the
    // actual L2 norms instead of the padded length times two peak values.
    if f64::EPSILON * levels * ra * rb > 1e-3 {
        return None;
    }
    let restore = sa * sb / size as f64;
    let pack = |z: &mut Vec<C>| {
        z.clear();
        z.try_reserve_exact(size).ok()?;
        z.resize(size, C::default());
        for (row, input) in z.chunks_exact_mut(cols).zip(a.chunks_exact(ac)) {
            for (v, &x) in row.iter_mut().zip(input) {
                v.re = x * sa.recip();
            }
        }
        for (row, input) in z.chunks_exact_mut(cols).zip(b.chunks_exact(bc)) {
            for (v, &x) in row.iter_mut().zip(input) {
                v.im = x * sb.recip();
            }
        }
        Some(())
    };
    let mut z = Vec::new();
    if rows == 1 {
        // Reserve oversized buffers before constructing an uncached plan.
        if cols > CACHE_LIMIT {
            z.try_reserve_exact(size).ok()?;
        }
        return with_plan(cols, |w| {
            let z = if cols > CACHE_LIMIT {
                &mut z
            } else {
                &mut w.buffer
            };
            pack(z)?;
            w.plan.forward(z);
            multiply_spectra(z, rows, cols);
            w.plan.forward(z);
            Some(
                z[left..left + width]
                    .iter()
                    .map(|v| v.re * restore)
                    .collect(),
            )
        });
    }
    pack(&mut z)?;
    // Padded rows are zero only before the first transform.
    axes(&mut z, rows, cols, ar.max(br), Plan::forward);
    multiply_spectra(&mut z, rows, cols);
    axes(&mut z, rows, cols, rows, Plan::forward);
    let mut result = Vec::with_capacity(height * width);
    for row in z.chunks_exact(cols).skip(top).take(height) {
        result.extend(row[left..left + width].iter().map(|v| v.re * restore));
    }
    Some(result)
}

pub(super) fn convolve(a: &[f64], b: &[f64], start: usize, len: usize) -> Option<Vec<f64>> {
    if a.len().min(b.len()).min(len) < 128 {
        return None;
    }
    let mut result = packed(a, a.len(), b, b.len(), (0, start), (1, len))?;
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
