#![cfg(feature = "parallel")]

use peroxide::fuga::*;

/// Lengths around the parallel reduction chunk (8192 elements).
const LENS: [usize; 9] = [0, 1, 7, 8191, 8192, 8193, 16384, 16385, 3 * 8192 + 5];

fn ints(n: usize, m: i64, shift: i64) -> Vec<f64> {
    (0..n)
        .map(|i| ((i as i64 * 7 + 3) % m - shift) as f64)
        .collect()
}

fn wavy(n: usize, phase: f64) -> Vec<f64> {
    (0..n)
        .map(|i| (i as f64 * 0.37 + phase).sin() * 1.3)
        .collect()
}

fn assert_close(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol * y.abs(), "{:e} != {:e}", x, y);
}

#[test]
fn par_dot_exact_across_chunks_and_truncation() {
    for &n in &LENS {
        for &m in &[n, n / 2 + 1, n + 9] {
            let a = ints(n, 11, 5);
            let b = ints(m, 13, 6);
            let k = n.min(m);
            let expected: i64 = (0..k).map(|i| a[i] as i64 * b[i] as i64).sum();
            assert_eq!(a.par_dot(&b), expected as f64, "n={n} m={m}");
            assert_eq!(b.par_dot(&a), expected as f64, "n={n} m={m}");
        }
    }
}

#[cfg(not(feature = "O3"))]
#[test]
fn par_dot_matches_sequential_at_or_below_chunk() {
    for &n in &[1usize, 9, 1000, 8191, 8192] {
        let a = wavy(n, 0.1);
        let b = wavy(n + 3, 2.0);
        assert_eq!(a.par_dot(&b).to_bits(), a.dot(&b).to_bits(), "n={n}");
    }
}

#[test]
fn free_map_reads_inputs() {
    assert_eq!(par_map(|x| x * 3, &[2, -3, 5]), [6, -9, 15]);
}

#[cfg(not(feature = "O3"))]
#[test]
fn retry_overflow_in_partial_sums() {
    for repeat in [8, 8200] {
        let a = [1e308, -1e308].repeat(repeat);
        assert_eq!(a.par_dot(&vec![1.; a.len()]), 0.);
    }
}

#[cfg(not(feature = "O3"))]
#[test]
fn par_dot_is_deterministic() {
    let a = wavy(200_003, 0.4);
    let b = wavy(200_003, 1.7);
    let first = a.par_dot(&b);
    let seq = a.dot(&b);
    assert_close(first, seq, 1e-10);
    for _ in 0..20 {
        assert_eq!(a.par_dot(&b).to_bits(), first.to_bits());
    }
    let mut c = a.clone();
    c.push(1.0);
    assert_eq!(c.par_dot(&b).to_bits(), first.to_bits());
}

#[test]
fn fixed_reductions_preserve_chunk_rounding_across_worker_counts() {
    const CHUNK: usize = 8192;
    let pools: Vec<_> = [1, 2, 4, 8]
        .iter()
        .map(|&workers| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap()
        })
        .collect();
    for n in [CHUNK, CHUNK + 1, 2 * CHUNK, 2 * CHUNK + 1, 5 * CHUNK + 3] {
        let mut a = vec![1.; n];
        a[0] = 1e16;
        let l1 = a
            .chunks(CHUNK)
            .map(|c| c.iter().map(|x| f64::abs(*x)).sum::<f64>())
            .sum::<f64>();
        let lp = a
            .chunks(CHUNK)
            .map(|c| c.iter().map(|x| f64::abs(*x).powf(1.5)).sum::<f64>())
            .sum::<f64>()
            .powf(1. / 1.5);
        let mut special = vec![-0.; n];
        special[n - 1] = f64::NAN;

        #[cfg(not(feature = "O3"))]
        let (dot_input, dot_other, dot, l2) = {
            let mut lhs = vec![1.; n + 3];
            lhs[0] = 1e8;
            lhs[n..].fill(f64::NAN);
            let mut rhs = vec![1.; n];
            rhs[0] = 1e8;
            let dot = lhs[..n]
                .chunks(CHUNK)
                .zip(rhs.chunks(CHUNK))
                .map(|(x, y)| x.to_vec().dot(&y.to_vec()))
                .sum::<f64>();
            (lhs, rhs, dot, dot.sqrt())
        };
        for pool in &pools {
            pool.install(|| {
                assert_eq!(a.par_norm(Norm::L1).to_bits(), l1.to_bits(), "n={n}");
                assert_eq!(a.par_norm(Norm::Lp(1.5)).to_bits(), lp.to_bits(), "n={n}");
                assert_eq!(special.par_norm(Norm::LInf).to_bits(), 0, "n={n}");
                assert!(special.par_norm(Norm::L1).is_nan(), "n={}", n);
                #[cfg(not(feature = "O3"))]
                {
                    assert_eq!(
                        dot_input.par_dot(&dot_other).to_bits(),
                        dot.to_bits(),
                        "n={n}"
                    );
                    assert_eq!(
                        dot_other.par_norm(Norm::L2).to_bits(),
                        l2.to_bits(),
                        "n={n}"
                    );
                }
            });
        }
    }
}

#[test]
fn extreme_vector_norms_in_one_and_four_worker_pools() {
    let n = 2 * 8192 + 5;
    let mut linf = vec![-0.; n];
    linf[1] = f64::NAN;
    linf[n - 1] = -1e300;
    for workers in [1, 4] {
        rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap()
            .install(|| {
                for scale in [1e200f64, -1e200, 1e-200, -1e-170] {
                    let v = vec![scale; n];
                    let expected = scale.abs() * (n as f64).sqrt();
                    assert_close(v.par_norm(Norm::L2), expected, 1e-12);
                }

                let mut nonfinite = vec![1.; n];
                nonfinite[n - 1] = f64::INFINITY;
                assert_eq!(nonfinite.par_norm(Norm::L2), f64::INFINITY);
                nonfinite[n - 1] = f64::NAN;
                assert!(nonfinite.par_norm(Norm::L2).is_nan());
                assert!(nonfinite.par_norm(Norm::Lp(2.5)).is_nan());
                assert_eq!(linf.par_norm(Norm::LInf), 1e300);
            });
    }
}

#[cfg(not(feature = "O3"))]
#[test]
fn dot_retries_lane_overflow_and_truncates_in_one_and_four_worker_pools() {
    let mut a = [1e308, -1e308].repeat(8200);
    let b = vec![1.; a.len()];
    a.push(f64::NAN);
    for workers in [1, 4] {
        rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap()
            .install(|| {
                assert_eq!(a.par_dot(&b).to_bits(), 0f64.to_bits());
                assert_eq!(b.par_dot(&a).to_bits(), 0f64.to_bits());
            });
    }
}

#[test]
#[should_panic(expected = "assertion `left == right` failed")]
fn par_cross_rejects_mismatched_lengths() {
    vec![1., 2.].par_cross(&vec![1., 2., 3.]);
}

#[test]
#[should_panic(expected = "Cross product can be defined only in 2 or 3 dimension")]
fn par_cross_rejects_four_dimensions() {
    vec![0.; 4].par_cross(&vec![0.; 4]);
}

#[test]
fn par_cross_preserves_component_order_and_signed_zero() {
    for (a, b) in [
        (vec![2., 3.], vec![7., 11.]),
        (vec![2., 3., 5.], vec![7., 11., 13.]),
        (vec![-0., 0., -0.], vec![1., 1., 1.]),
    ] {
        let expected = a.cross(&b);
        let got = a.par_cross(&b);
        assert_eq!(
            got.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            expected.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }
    let nonfinite = vec![0., 1., f64::INFINITY].par_cross(&vec![0., 1., 1.]);
    assert_eq!(nonfinite[0], f64::NEG_INFINITY);
    assert!(nonfinite[1].is_nan());
    assert_eq!(nonfinite[2].to_bits(), 0);
}

#[test]
#[should_panic(expected = "Cross product can be defined only in 2 or 3 dimension")]
fn par_cross_rejects_empty_inputs() {
    Vec::new().par_cross(&Vec::new());
}

#[test]
fn par_norm_l1_lp_linf_exact_across_chunks() {
    for &n in &LENS {
        let v = ints(n, 17, 8);
        let l1: i64 = v.iter().map(|x| (*x as i64).abs()).sum();
        assert_eq!(v.par_norm(Norm::L1), l1 as f64, "n={n}");
        let sq: i64 = v.iter().map(|x| (*x as i64).pow(2)).sum();
        assert_eq!(v.par_norm(Norm::Lp(2.)), (sq as f64).powf(0.5), "n={n}");
        let cube: i64 = v.iter().map(|x| (*x as i64).abs().pow(3)).sum();
        assert_eq!(
            v.par_norm(Norm::Lp(3.)),
            (cube as f64).powf(1. / 3.),
            "n={n}"
        );
        assert_eq!(v.par_norm(Norm::LInf), v.norm(Norm::LInf), "n={n}");
    }
}

#[test]
fn par_norm_matches_sequential_at_or_below_chunk() {
    for &n in &[0usize, 1, 13, 8192] {
        let v = wavy(n, 0.9);
        for kind in [Norm::L1, Norm::Lp(2.5), Norm::LInf] {
            assert_eq!(v.par_norm(kind).to_bits(), v.norm(kind).to_bits(), "n={n}");
        }
        #[cfg(not(feature = "O3"))]
        assert_eq!(
            v.par_norm(Norm::L2).to_bits(),
            v.norm(Norm::L2).to_bits(),
            "n={n}"
        );
    }
}

#[test]
fn par_norm_linf_finds_negative_peak_in_late_chunk_and_skips_nan() {
    let mut v = ints(3 * 8192 + 5, 9, 4);
    v[2 * 8192 + 17] = -1e3;
    v[5] = f64::NAN;
    assert_eq!(v.par_norm(Norm::LInf), 1e3);
    assert_eq!(v.par_norm(Norm::LInf), v.norm(Norm::LInf));
}

#[test]
fn par_norm_l2_keeps_scaling_fallback_across_chunks() {
    let n = 30_000usize;
    for scale in [1e200f64, -1e200, 1e-200, -1e-170] {
        let v = vec![scale; n];
        let expected = scale.abs() * (n as f64).sqrt();
        let got = v.par_norm(Norm::L2);
        assert!(
            got.is_finite() && got > 0.,
            "scale={:e} got={:e}",
            scale,
            got
        );
        assert_close(got, expected, 1e-12);
    }
    let mut v = wavy(20_000, 0.0);
    v[15_000] = f64::INFINITY;
    assert_eq!(v.par_norm(Norm::L2), f64::INFINITY);
    v[15_000] = f64::NAN;
    assert!(v.par_norm(Norm::L2).is_nan());
}

#[test]
fn par_maps_and_filter_preserve_order() {
    let v = wavy(50_001, 0.2);
    assert_eq!(v.par_fmap(|x| 2. * x - 1.), v.fmap(|x| 2. * x - 1.));
    assert_eq!(
        v.par_filter(|x| x > 0.5),
        v.iter().copied().filter(|&x| x > 0.5).collect::<Vec<f64>>()
    );
    let w = wavy(40_000, 1.1);
    assert_eq!(
        v.par_zip_with(|x, y| x - y, &w),
        v.zip_with(|x, y| x - y, &w)
    );
    assert_eq!(v.par_reduce(0, |x, _| x), v[0]);
    assert_eq!(v.par_reduce(0, |_, y| y), v[v.len() - 1]);
}

#[test]
fn par_matrix_lpq_matches_indexing_in_both_layouts() {
    let (r, c) = (37usize, 41usize);
    let m = matrix(wavy(r * c, 0.3), r, c, Row);
    let t = m.change_shape();
    for (p, q) in [(1., 1.), (2., 3.), (3., 1.5)] {
        let s: f64 = (0..c)
            .map(|j| {
                (0..r)
                    .map(|i| m[(i, j)].abs().powf(p))
                    .sum::<f64>()
                    .powf(q / p)
            })
            .sum();
        let expected = s.powf(1. / q);
        assert_close(m.par_norm(Norm::Lpq(p, q)), expected, 1e-14);
        assert_close(t.par_norm(Norm::Lpq(p, q)), expected, 1e-14);
    }
    for shape in [Row, Col] {
        let e = matrix(Vec::<f64>::new(), 0, 3, shape);
        assert_eq!(e.par_norm(Norm::Lpq(2., 2.)), 0.);
    }
}
