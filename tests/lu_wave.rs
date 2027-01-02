extern crate peroxide;
use peroxide::fuga::*;

// Reference copies of the previous (index-based) complete-pivoting LU, substitutions and
// LU solves. The optimized kernels must reproduce them bit for bit, in both storage orders.

fn ref_gecp(m: &mut Matrix) -> (Vec<usize>, Vec<usize>) {
    let n = m.ncol();
    let mut r = vec![0usize; n - 1];
    let mut s = vec![0usize; n - 1];
    for k in 0..n - 1 {
        let mut row_ics = 0usize;
        let mut col_ics = 0usize;
        let mut max_val = 0f64;
        for i in k..n {
            let line = match m.layout() {
                Shape::Col => m.col(i),
                Shape::Row => m.row(i),
            };
            let c = line
                .into_iter()
                .skip(k)
                .enumerate()
                .max_by(|x1, x2| x1.1.abs().partial_cmp(&x2.1.abs()).unwrap())
                .unwrap();
            let c_ics = c.0 + k;
            let c_val = c.1.abs();
            if c_val > max_val {
                match m.layout() {
                    Shape::Col => {
                        row_ics = c_ics;
                        col_ics = i;
                    }
                    Shape::Row => {
                        col_ics = c_ics;
                        row_ics = i;
                    }
                }
                max_val = c_val;
            }
        }
        let (r_k, s_k) = (row_ics, col_ics);
        r[k] = r_k;
        s[k] = s_k;
        for j in k..n {
            let tmp = m[(k, j)];
            m[(k, j)] = m[(r_k, j)];
            m[(r_k, j)] = tmp;
        }
        for i in 0..n {
            let tmp = m[(i, k)];
            m[(i, k)] = m[(i, s_k)];
            m[(i, s_k)] = tmp;
        }
        for i in k + 1..n {
            m[(i, k)] = -m[(i, k)] / m[(k, k)];
            for j in k + 1..n {
                m[(i, j)] += m[(i, k)] * m[(k, j)];
            }
        }
    }
    (r, s)
}

fn ref_lu(a: &Matrix) -> (Vec<usize>, Vec<usize>, Matrix, Matrix) {
    let n = a.nrow();
    let mut l = eye(n);
    let mut u = matrix(vec![0f64; n * n], n, n, a.layout());
    let mut temp = a.clone();
    let (p, q) = ref_gecp(&mut temp);
    for i in 0..n {
        for j in 0..i {
            l[(i, j)] = -temp[(i, j)];
        }
        for j in i..n {
            u[(i, j)] = temp[(i, j)];
        }
    }
    for i in 0..n - 1 {
        for j in i + 1..n - 1 {
            let dst = p[j];
            let tmp = l[(j, i)];
            l[(j, i)] = l[(dst, i)];
            l[(dst, i)] = tmp;
        }
    }
    (p, q, l, u)
}

fn ref_forward(a: &Matrix, b: &[f64]) -> Vec<f64> {
    let n = a.ncol();
    let mut y = vec![0f64; n];
    y[0] = b[0] / a[(0, 0)];
    for i in 1..n {
        let mut s = 0f64;
        for j in 0..i {
            s += a[(i, j)] * y[j];
        }
        y[i] = 1f64 / a[(i, i)] * (b[i] - s);
    }
    y
}

fn ref_back(a: &Matrix, b: &[f64]) -> Vec<f64> {
    let n = a.ncol();
    let mut y = vec![0f64; n];
    y[n - 1] = b[n - 1] / a[(n - 1, n - 1)];
    for i in (0..n - 1).rev() {
        let mut s = 0f64;
        for j in i + 1..n {
            s += a[(i, j)] * y[j];
        }
        y[i] = 1f64 / a[(i, i)] * (b[i] - s);
    }
    y
}

#[cfg(not(feature = "O3"))]
fn ref_solve(a: &Matrix, b: &[f64]) -> Vec<f64> {
    let (p, q, l, u) = ref_lu(a);
    let mut v = b.to_vec();
    for (r, &s) in p.iter().enumerate() {
        v.swap(r, s);
    }
    let z = ref_forward(&l, &v);
    let mut y = ref_back(&u, &z);
    for (r, &s) in q.iter().enumerate().rev() {
        y.swap(r, s);
    }
    y
}

struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0
    }
    fn small_int(&mut self) -> f64 {
        (self.next() * 3.0).round()
    }
}

/// Bitwise equality (so `0.0` and `-0.0` differ); any NaN matches any NaN because Rust does
/// not specify NaN sign or payload bits.
fn same_bits(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()))
}

/// `Some(value)` or `None` if it panics: degenerate inputs (NaN pivots after a zero block)
/// must panic in the optimized path exactly when they panicked before.
fn outcome<T>(f: impl FnOnce() -> T) -> Option<T> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).ok()
}

fn assert_same_matrix(a: &Matrix, b: &Matrix) {
    assert_eq!(
        (a.nrow(), a.ncol(), a.layout()),
        (b.nrow(), b.ncol(), b.layout())
    );
    assert!(
        same_bits(a.as_slice(), b.as_slice()),
        "{:?} != {:?}",
        a.as_slice(),
        b.as_slice()
    );
}

/// Dense random, tie-heavy integer (equal |pivots|), rank-deficient and all-zero inputs.
fn cases() -> Vec<Matrix> {
    let mut rng = Lcg(0x5eed);
    let mut out = Vec::new();
    for n in 1..=9 {
        for shape in [Shape::Row, Shape::Col] {
            let dense: Vec<f64> = (0..n * n).map(|_| rng.next()).collect();
            out.push(matrix(dense, n, n, shape));
            let ties: Vec<f64> = (0..n * n).map(|_| rng.small_int()).collect();
            out.push(matrix(ties, n, n, shape));
            let mut rank1 = vec![0f64; n * n];
            let x: Vec<f64> = (0..n).map(|_| rng.small_int()).collect();
            for i in 0..n {
                for j in 0..n {
                    rank1[i * n + j] = x[i] * (j as f64 - 1.0);
                }
            }
            out.push(matrix(rank1, n, n, shape));
            out.push(matrix(vec![0f64; n * n], n, n, shape));
        }
    }
    out
}

#[test]
fn lu_wave_lu_matches_reference_bitwise() {
    for a in cases() {
        let got = outcome(|| a.lu());
        let want = outcome(|| ref_lu(&a));
        assert_eq!(got.is_some(), want.is_some());
        let (Some(pqlu), Some((p, q, l, u))) = (got, want) else {
            continue;
        };
        assert_eq!(pqlu.p, p);
        assert_eq!(pqlu.q, q);
        assert_same_matrix(&pqlu.l, &l);
        assert_same_matrix(&pqlu.u, &u);
    }
}

#[test]
fn lu_wave_lu_reconstructs_permuted_matrix() {
    let mut rng = Lcg(7);
    for n in 2..=12 {
        for shape in [Shape::Row, Shape::Col] {
            let a = matrix((0..n * n).map(|_| rng.next()).collect(), n, n, shape);
            let pqlu = a.lu();
            let mut pa = a.clone();
            for (i, &r) in pqlu.p.iter().enumerate() {
                for j in 0..n {
                    let tmp = pa[(i, j)];
                    pa[(i, j)] = pa[(r, j)];
                    pa[(r, j)] = tmp;
                }
            }
            for (k, &s) in pqlu.q.iter().enumerate() {
                for i in 0..n {
                    let tmp = pa[(i, k)];
                    pa[(i, k)] = pa[(i, s)];
                    pa[(i, s)] = tmp;
                }
            }
            let lu = &pqlu.l * &pqlu.u;
            for i in 0..n {
                for j in 0..n {
                    assert!((lu[(i, j)] - pa[(i, j)]).abs() < 1e-12);
                }
            }
        }
    }
}

#[test]
fn lu_wave_substitutions_match_reference_bitwise() {
    let mut rng = Lcg(11);
    for n in 1..=9 {
        for shape in [Shape::Row, Shape::Col] {
            let mut lower = matrix(vec![0f64; n * n], n, n, shape);
            let mut upper = matrix(vec![0f64; n * n], n, n, shape);
            for i in 0..n {
                for j in 0..n {
                    let v = rng.next();
                    if j <= i {
                        lower[(i, j)] = if i == j { 2.0 + v } else { v };
                    }
                    if j >= i {
                        upper[(i, j)] = if i == j { -2.0 + v } else { v };
                    }
                }
            }
            let b: Vec<f64> = (0..n).map(|_| rng.next()).collect();
            assert!(same_bits(&lower.forward_subs(&b), &ref_forward(&lower, &b)));
            assert!(same_bits(&upper.back_subs(&b), &ref_back(&upper, &b)));
        }
    }
}

#[cfg(not(feature = "O3"))]
#[test]
fn lu_wave_solve_matches_reference_bitwise() {
    let mut rng = Lcg(23);
    for a in cases() {
        let n = a.nrow();
        let b: Vec<f64> = (0..n).map(|_| rng.next()).collect();
        let got = outcome(|| a.solve(&b, LU));
        let want = outcome(|| ref_solve(&a, &b));
        assert_eq!(got.is_some(), want.is_some());
        if let (Some(got), Some(want)) = (got, want) {
            assert!(same_bits(&got, &want));
        }
    }
}

#[cfg(not(feature = "O3"))]
#[test]
fn lu_wave_solve_mat_matches_reference_bitwise() {
    let mut rng = Lcg(31);
    for a in cases() {
        let n = a.nrow();
        for k in [1usize, 3, 8] {
            for shape in [Shape::Row, Shape::Col] {
                let rhs = matrix((0..n * k).map(|_| rng.next()).collect(), n, k, shape);
                let Some(x) = outcome(|| a.solve_mat(&rhs, LU)) else {
                    assert!(outcome(|| ref_lu(&a)).is_none());
                    continue;
                };
                assert_eq!((x.nrow(), x.ncol(), x.layout()), (n, k, Shape::Col));
                for c in 0..k {
                    let expect = ref_solve(&a, &rhs.col(c));
                    assert!(same_bits(&x.col(c), &expect));
                }
            }
        }
        let empty = matrix(Vec::<f64>::new(), n, 0, Shape::Col);
        let result = outcome(|| a.solve_mat(&empty, LU));
        assert_eq!(result.is_some(), outcome(|| ref_lu(&a)).is_some());
        if let Some(empty) = result {
            assert_eq!((empty.nrow(), empty.ncol()), (n, 0));
        }
    }
}

#[cfg(not(feature = "O3"))]
#[test]
fn lu_wave_solve_mat_solves_system() {
    let mut rng = Lcg(43);
    let n = 24;
    let k = 5;
    let a = matrix((0..n * n).map(|_| rng.next()).collect(), n, n, Shape::Col);
    let x_true = matrix((0..n * k).map(|_| rng.next()).collect(), n, k, Shape::Row);
    let b = &a * &x_true;
    let x = a.solve_mat(&b, LU);
    for i in 0..n {
        for c in 0..k {
            assert!((x[(i, c)] - x_true[(i, c)]).abs() < 1e-9);
        }
    }
}
