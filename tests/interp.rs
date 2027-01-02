use peroxide::numerical::interp::chebyshev_nodes;

#[test]
fn chebyshev_symmetry_and_order() {
    assert!(chebyshev_nodes(0, -1., 1.).is_empty());
    assert_eq!(chebyshev_nodes(1, -1e308, 1e308), [0.]);
    for n in [2, 3, 8, 11] {
        let x = chebyshev_nodes(n, -1., 1.);
        assert_eq!(x.len(), n);
        assert!(x.windows(2).all(|p| p[0] > p[1]));
        for (i, &v) in x.iter().enumerate() {
            assert_eq!(v, -x[n - i - 1]);
            assert!((n as f64 * v.acos()).cos().abs() < 2e-14);
        }
        assert_eq!(
            x,
            chebyshev_nodes(n, 1., -1.)
                .into_iter()
                .rev()
                .collect::<Vec<_>>()
        );
    }
}

#[test]
fn finite_endpoints_do_not_overflow() {
    let tiny = f64::from_bits(3);
    for (a, b) in [(0., tiny), (tiny, 0.)] {
        assert!(chebyshev_nodes(3, a, b)
            .iter()
            .all(|v| (0.0..=tiny).contains(v)));
    }
    assert!(chebyshev_nodes(3, f64::NAN, 0.).iter().all(|v| v.is_nan()));
    for (a, b) in [
        (-f64::MAX, f64::MAX),
        (1.2e308, f64::MAX),
        (-f64::MAX, -1.2e308),
    ] {
        let x = chebyshev_nodes(7, a, b);
        assert!(x.iter().all(|v| v.is_finite() && (a..=b).contains(v)));
        assert!(x.windows(2).all(|p| p[0] > p[1]));
        assert_eq!(x[3], a.midpoint(b));
    }
}
