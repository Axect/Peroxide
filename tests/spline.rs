use peroxide::fuga::*;

fn assert_close(a: f64, b: f64, tol: f64) {
    assert!(
        (a - b).abs() <= tol * (1.0 + b.abs()),
        "{} vs {} (tol {})",
        a,
        b,
        tol
    );
}

// =============================================================================
// Node validation
// =============================================================================
#[test]
fn cubic_constructors_reject_bad_nodes() {
    let y = [1.0, 2.0, 0.5, 3.0];
    let bad_x: [&[f64]; 5] = [
        &[0.0, 1.0, 1.0, 2.0],
        &[0.0, 2.0, 1.0, 3.0],
        &[3.0, 2.0, 1.0, 0.0],
        &[0.0, f64::NAN, 2.0, 3.0],
        &[0.0, 1.0, 2.0, f64::INFINITY],
    ];
    for x in bad_x {
        assert!(cubic_spline(x, &y).is_err(), "{:?}", x);
        assert!(
            CubicHermiteSpline::from_nodes(x, &y, Akima).is_err(),
            "{:?}",
            x
        );
        assert!(
            CubicHermiteSpline::from_nodes(x, &y, Quadratic).is_err(),
            "{:?}",
            x
        );
        assert!(CubicHermiteSpline::from_nodes_with_slopes(x, &y, &y).is_err());
    }

    let x = [0.0, 1.0, 2.0, 3.0];
    for (nx, ny) in [(0usize, 0usize), (2, 2), (4, 0), (4, 3), (0, 4)] {
        assert!(cubic_spline(&x[..nx], &y[..ny]).is_err(), "{} {}", nx, ny);
        assert!(CubicHermiteSpline::from_nodes(&x[..nx], &y[..ny], Akima).is_err());
        assert!(CubicHermiteSpline::from_nodes(&x[..nx], &y[..ny], Quadratic).is_err());
    }
    assert!(CubicHermiteSpline::from_nodes_with_slopes(&x, &y, &y[..3]).is_err());

    let mut cs = cubic_spline(&x, &y).unwrap();
    assert!(cs
        .extend_with_nodes(vec![3.0, 4.0], vec![1.0, 2.0])
        .is_err());
    assert!(cs.extend_with_nodes(vec![], vec![]).is_err());
}

// =============================================================================
// Natural cubic spline solution
// =============================================================================
#[test]
fn natural_cubic_spline_interpolates_with_c2_joints() {
    let x = [-2.0, -1.3, 0.1, 0.4, 1.9, 3.0, 3.2, 5.5];
    let y: Vec<f64> = x.iter().map(|t: &f64| t.sin() + 0.1 * t * t).collect();
    let cs = cubic_spline(&x, &y).unwrap();
    let d1 = cs.derivative();
    let d2 = d1.derivative();

    for (i, (&xi, &yi)) in x.iter().zip(&y).enumerate() {
        assert_close(cs.eval(xi), yi, 1e-13);
        if i > 0 && i + 1 < x.len() {
            let (l, r) = (&cs[i - 1].1, &cs[i].1);
            assert_close(l.eval(xi), r.eval(xi), 1e-12);
            assert_close(l.derivative().eval(xi), r.derivative().eval(xi), 1e-11);
            assert_close(
                l.derivative().derivative().eval(xi),
                r.derivative().derivative().eval(xi),
                1e-10,
            );
        }
    }
    // natural boundary conditions
    assert!(d2.eval(x[0]).abs() < 1e-10);
    assert!(d2.polynomial_at(x[7]).eval(x[7]).abs() < 1e-10);

    // three nodes: one interior unknown, z_1 = 6 (b_1 - b_0) / (2 (h_0 + h_1))
    let cs = cubic_spline(&[0.0, 1.0, 3.0], &[0.0, 1.0, 0.0]).unwrap();
    let z1 = 6.0 * (-0.5 - 1.0) / (2.0 * 3.0);
    assert_close(cs.derivative().derivative().eval(1.0), z1, 1e-13);
}

#[test]
fn cubic_spline_reproduces_linear_data() {
    let x: Vec<f64> = (0..200)
        .map(|i| i as f64 * 0.37 + (i as f64 * 0.1).sin())
        .collect();
    let y: Vec<f64> = x.iter().map(|t| 2.0 * t - 1.0).collect();
    let cs = cubic_spline(&x, &y).unwrap();
    for t in [0.05, 3.3, 17.0, 60.0, x[199]] {
        assert_close(cs.eval(t), 2.0 * t - 1.0, 1e-10);
    }
}

// =============================================================================
// Integration
// =============================================================================
#[test]
fn piecewise_integrate_is_antisymmetric_across_pieces() {
    let x = seq(0, 6, 1);
    let y = x.fmap(|t| t.cos());
    let cs = cubic_spline(&x, &y).unwrap();
    let ch = cubic_hermite_spline(&x, &y, Akima).unwrap();

    for (a, b) in [(0.5, 4.5), (1.0, 2.0), (1.2, 1.7), (0.0, 6.0)] {
        let fwd = cs.integrate((a, b));
        assert!(fwd != 0.0);
        assert_eq!(cs.integrate((b, a)), -fwd);
        let fwd = ch.integrate((a, b));
        assert_eq!(ch.integrate((b, a)), -fwd);
    }
    let split = cs.integrate((0.5, 2.0)) + cs.integrate((2.0, 4.5));
    assert_close(cs.integrate((0.5, 4.5)), split, 1e-14);
}

// =============================================================================
// B-Spline
// =============================================================================
#[test]
fn open_bspline_end_knot_is_not_double_counted() {
    // degree 1, knots [0, 1, 2, 3], valid domain [1, 2]
    let s = BSpline::open(
        1,
        vec![0.0, 1.0, 2.0, 3.0],
        vec![vec![1.0, 1.0], vec![3.0, 5.0]],
    )
    .unwrap();
    assert_eq!(s.eval(1.5), (2.0, 3.0));
    assert_eq!(s.eval(2.0), (3.0, 5.0));

    // cubic, uniform open knots: the end value is the left limit
    let cps: Vec<Vec<f64>> = (0..6).map(|i| vec![i as f64, (i * i) as f64]).collect();
    let knots: Vec<f64> = (0..10).map(|i| i as f64).collect();
    let s = BSpline::open(3, knots, cps).unwrap();
    let end = s.eval(6.0);
    let left = s.eval(6.0 - 1e-9);
    assert_close(end.0, left.0, 1e-7);
    assert_close(end.1, left.1, 1e-7);
    let basis_sum: f64 = (0..6).map(|i| s.cox_de_boor(6.0, i)).sum();
    assert_close(basis_sum, 1.0, 1e-15);

    // repeated end knot without full clamping
    let cps: Vec<Vec<f64>> = (0..5).map(|i| vec![i as f64, 1.0]).collect();
    let s = BSpline::open(2, vec![0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 5.0, 6.0], cps).unwrap();
    let basis_sum: f64 = (0..5).map(|i| s.cox_de_boor(4.0, i)).sum();
    assert_close(basis_sum, 1.0, 1e-15);
    assert_close(s.eval(4.0).1, 1.0, 1e-15);
}

#[test]
fn clamped_bspline_hits_end_control_points() {
    let cps = vec![
        vec![0.0, 2.0],
        vec![0.2, -1.0],
        vec![0.4, 1.0],
        vec![0.6, -1.0],
        vec![0.8, 1.0],
        vec![1.0, 2.0],
    ];
    let s = BSpline::clamped(3, vec![0.0, 1.0, 2.0, 3.0], cps).unwrap();
    assert_eq!(s.eval(0.0), (0.0, 2.0));
    assert_eq!(s.eval(3.0), (1.0, 2.0));
    assert_eq!(s.eval(-0.1), (0.0, 0.0));
    assert_eq!(s.eval(3.1), (0.0, 0.0));
}

#[test]
fn bspline_derivative_and_integral_match_numerics() {
    let cps = vec![
        vec![0.0, 0.0],
        vec![1.0, 2.0],
        vec![2.0, -1.0],
        vec![3.0, 1.0],
        vec![4.0, -1.0],
        vec![5.0, 2.0],
        vec![6.0, 0.0],
    ];
    let s = BSpline::clamped(3, vec![0.0, 1.0, 2.5, 3.0, 4.0], cps).unwrap();
    let d = s.derivative().unwrap();
    let ig = s.integral().unwrap();
    let h = 1e-6;
    for t in [0.3, 1.0, 1.7, 2.9, 3.5] {
        let (xp, yp) = s.eval(t + h);
        let (xm, ym) = s.eval(t - h);
        let (dx, dy) = d.eval(t);
        assert_close(dx, (xp - xm) / (2.0 * h), 1e-6);
        assert_close(dy, (yp - ym) / (2.0 * h), 1e-6);

        let (ixp, iyp) = ig.eval(t + h);
        let (ixm, iym) = ig.eval(t - h);
        let (x, y) = s.eval(t);
        assert_close((ixp - ixm) / (2.0 * h), x, 1e-6);
        assert_close((iyp - iym) / (2.0 * h), y, 1e-6);
    }
    assert_eq!(ig.eval(0.0), (0.0, 0.0));
    // Simpson on [0, 4] against the integral spline's end value
    let n = 2000;
    let hh = 4.0 / n as f64;
    let mut acc = s.eval(0.0).1 + s.eval(4.0).1;
    for k in 1..n {
        acc += if k % 2 == 1 { 4.0 } else { 2.0 } * s.eval(k as f64 * hh).1;
    }
    assert_close(ig.eval(4.0).1, acc * hh / 3.0, 1e-9);
}
