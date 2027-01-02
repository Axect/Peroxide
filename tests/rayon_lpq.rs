#![cfg(feature = "parallel")]

use peroxide::fuga::*;

#[test]
fn lpq_unsplittable_columns_preserve_parallel_sum_arithmetic() {
    let pools: Vec<_> = [1, 4]
        .iter()
        .map(|&workers| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap()
        })
        .collect();
    let sets = [
        &[][..],
        &[-0.0, 0.0],
        &[-1e-150, 2e-150, 3e-150],
        &[-1e150, 2e150, 3e150],
        &[-1e300, 2e300, 3e300],
        &[f64::INFINITY, -1.0],
        &[f64::NAN, f64::INFINITY],
    ];
    for (p, q) in [(1., 1.), (2., 2.), (2.5, 1.5), (1., -1.), (0., 1.)] {
        let kind = Norm::Lpq(p, q);
        for layout in [Row, Col] {
            let empty = matrix(Vec::<f64>::new(), 3, 0, layout);
            let no_terms = std::iter::empty::<f64>().sum::<f64>();
            for pool in &pools {
                let got = pool.install(|| empty.par_norm(kind));
                assert_eq!(got.to_bits(), no_terms.powf(1. / q).to_bits());
            }
            for xs in sets {
                let a = matrix(xs.to_vec(), xs.len(), 1, layout);
                let column = xs.iter().map(|x| x.abs().powf(p)).sum::<f64>();
                let expected = std::iter::once(column.powf(q / p))
                    .sum::<f64>()
                    .powf(1. / q);
                for pool in &pools {
                    let got = pool.install(|| a.par_norm(kind));
                    if expected.is_nan() {
                        assert!(
                            got.is_nan(),
                            "layout={:?} p={} q={} xs={:?}",
                            layout,
                            p,
                            q,
                            xs
                        );
                    } else {
                        assert_eq!(
                            got.to_bits(),
                            expected.to_bits(),
                            "layout={:?} p={} q={} xs={:?}",
                            layout,
                            p,
                            q,
                            xs
                        );
                    }
                }
            }
        }
    }
}
