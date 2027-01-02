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

fn reference_piece_integral(pieces: &[(std::ops::Range<f64>, Polynomial)], a: f64, b: f64) -> f64 {
    if a > b {
        return -reference_piece_integral(pieces, b, a);
    }
    let mut sum = 0.0;
    for (r, p) in pieces {
        if r.start > b {
            break;
        }
        if !(r.end < a) {
            sum += p.integrate((r.start.max(a), r.end.min(b)));
        }
    }
    sum
}

fn assert_piece_integrals(s: &(impl PolynomialSpline + Calculus)) {
    let pieces = s.get_ranged_polynomials();
    for (a, b) in [
        (124.25, 126.5),  // narrow suffix
        (126.5, 124.25),  // reversed suffix
        (-1.0, 130.0),    // full span
        (123.25, 123.75), // gap
        (124.0, 125.0),   // touching pieces
        (124.0, 124.0),   // zero width at a join
        (200.0, 201.0),
        (201.0, 200.0), // signed zero on a reversed miss
        (f64::NEG_INFINITY, f64::INFINITY),
        (124.0, f64::INFINITY),
        (f64::INFINITY, f64::INFINITY),
        (f64::NAN, 126.5),
        (124.25, f64::NAN),
        (f64::NAN, f64::NAN),
    ] {
        let expected = reference_piece_integral(pieces, a, b);
        let got = s.integrate((a, b));
        assert!(
            got.to_bits() == expected.to_bits() || (got.is_nan() && expected.is_nan()),
            "{:?}..{:?}: got {:?}, expected {:?}",
            a,
            b,
            got,
            expected
        );
    }
}

#[test]
fn cubic_piece_lookup_matches_legacy_for_raw_ranges() {
    let p = |i| Polynomial::new(vec![0.25, i as f64]);
    let mut pieces: Vec<_> = (0..128)
        .map(|i| (i as f64..i as f64 + 0.25, p(i)))
        .collect();
    pieces[0].0.start = f64::NEG_INFINITY;
    pieces[122].0 = 122.0..122.0;
    pieces[123] = (123.0..124.0, Polynomial::new(vec![f64::INFINITY]));
    pieces[127].0.end = f64::INFINITY;

    let mut nonordered = pieces.clone();
    nonordered[1].0 = 129.0..130.0; // historical early break before the suffix
    let mut overlapping = pieces.clone();
    overlapping[120].0.end = 126.0;
    let mut reversed = pieces.clone();
    reversed[121].0 = 121.5..121.0;
    let mut nonfinite = pieces.clone();
    nonfinite[0].0.start = f64::NAN;
    nonfinite[119].0.end = f64::NAN;

    let mut q: Vec<_> = (0..512).map(|i| i as f64 * 0.25).collect();
    q.extend([
        124.0,
        0.0,
        126.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ]);
    for ranges in [
        pieces,
        nonordered,
        overlapping,
        reversed,
        nonfinite,
        vec![(0.0..1.0, p(1))],
    ] {
        let cs = CubicSpline::from(ranges.clone());
        let ch = CubicHermiteSpline::from(ranges);
        assert_batch_matches_pointwise(&cs, &[124.0]); // short, before cache initialization
        assert_batch_matches_pointwise(&ch, &[f64::NAN]);
        assert_piece_integrals(&cs);
        assert_piece_integrals(&ch);
        assert_batch_matches_pointwise(&cs, &q);
        assert_batch_matches_pointwise(&ch, &q);
    }

    let cs = CubicSpline::default();
    let ch = CubicHermiteSpline::default();
    assert_piece_integrals(&cs);
    assert_piece_integrals(&ch);
    assert!(cs.eval_vec(&[]).is_empty() && ch.eval_vec(&[]).is_empty());
    assert!(std::panic::catch_unwind(|| cs.eval_vec(&[1.0])).is_err());
    assert!(std::panic::catch_unwind(|| ch.eval_vec(&[1.0])).is_err());
}

#[test]
fn cubic_piece_lookup_matches_legacy_after_extension_and_calculus() {
    let x = seq(0, 124, 1);
    let y: Vec<_> = x.iter().map(|t| t.sin()).collect();
    let mut cs = cubic_spline(&x, &y).unwrap();
    // Read the original range order before extending it.
    assert_piece_integrals(&cs);
    cs.extend_with_nodes(vec![125.0, 126.0, 128.0], vec![1.0, 0.0, -1.0])
        .unwrap();
    let ch = cubic_hermite_spline(&x, &y, Quadratic).unwrap();
    let q = query_grid(120.0, 129.0, &[124.0, 125.0, 126.0, 128.0]);
    for s in [&cs, &cs.clone(), &cs.derivative(), &cs.integral()] {
        assert_piece_integrals(s);
        assert_batch_matches_pointwise(s, &q);
    }
    for s in [&ch, &ch.clone(), &ch.derivative(), &ch.integral()] {
        assert_piece_integrals(s);
        assert_batch_matches_pointwise(s, &q);
    }
}

#[test]
fn cubic_integral_matches_integrate_across_nodes() {
    let x = seq(1, 5, 1);
    let y: Vec<_> = x.iter().map(|t| t.sin()).collect();
    let cs = cubic_spline(&x, &y).unwrap();
    let ch = cubic_hermite_spline(&x, &y, Quadratic).unwrap();
    let (cs_int, ch_int) = (cs.integral(), ch.integral());
    for b in [1.5, 2.0, 2.5, 4.0, 4.7] {
        assert!((cs_int.eval(b) - cs_int.eval(1.2) - cs.integrate((1.2, b))).abs() < 1e-12);
        assert!((ch_int.eval(b) - ch_int.eval(1.2) - ch.integrate((1.2, b))).abs() < 1e-12);
    }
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

// =============================================================================
// Batch and local evaluation parity
// =============================================================================
fn query_grid(lo: f64, hi: f64, extra: &[f64]) -> Vec<f64> {
    let mut q: Vec<f64> = (0..=97)
        .map(|i| lo - 0.7 + (hi - lo + 1.4) * i as f64 / 97.0)
        .collect();
    q.extend_from_slice(extra);
    q.push(f64::NAN);
    q.push(f64::INFINITY);
    q.push(f64::NEG_INFINITY);
    q
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

fn assert_batch_matches_pointwise<S: PolynomialSpline>(s: &S, q: &[f64]) {
    let point: Vec<f64> = q.iter().map(|&t| s.polynomial_at(t).eval(t)).collect();
    assert_eq!(bits(&s.eval_vec(q)), bits(&point));
    let mut sorted = q.to_vec();
    sorted.retain(|t| !t.is_nan());
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let point: Vec<f64> = sorted.iter().map(|&t| s.polynomial_at(t).eval(t)).collect();
    assert_eq!(bits(&s.eval_vec(&sorted)), bits(&point));
    let rev: Vec<f64> = sorted.iter().rev().copied().collect();
    let point: Vec<f64> = rev.iter().map(|&t| s.polynomial_at(t).eval(t)).collect();
    assert_eq!(bits(&s.eval_vec(&rev)), bits(&point));
    let cond = |y: f64| y.max(0.0);
    let point: Vec<f64> = rev.iter().map(|&t| cond(s.eval(t))).collect();
    assert_eq!(bits(&s.eval_vec_with_cond(&rev, cond)), bits(&point));
}

#[test]
fn polynomial_spline_batch_matches_pointwise() {
    let x = [-1.0, -0.2, 0.5, 0.55, 2.0, 3.5, 4.0];
    let y = [0.3, -1.0, 2.0, 2.2, 0.0, 1.5, -0.5];
    let mut extra = x.to_vec();
    extra.extend([0.5, 0.5, 4.0, -1.0]);
    let q = query_grid(-1.0, 4.0, &extra);

    let mut cs = cubic_spline(&x, &y).unwrap();
    assert_batch_matches_pointwise(&cs, &q);
    assert_batch_matches_pointwise(&cubic_hermite_spline(&x, &y, Akima).unwrap(), &q);
    assert_batch_matches_pointwise(&cubic_hermite_spline(&x, &y, Quadratic).unwrap(), &q);
    assert_batch_matches_pointwise(&cs.derivative(), &q);
    assert_batch_matches_pointwise(&cs.integral(), &q);

    cs.extend_with_nodes(vec![5.0, 6.5, 7.0], vec![1.0, 0.0, 2.0])
        .unwrap();
    assert_batch_matches_pointwise(&cs, &query_grid(-1.0, 7.0, &[4.0, 5.0, 7.0]));

    // hand-built pieces: gap, empty piece, and unordered pieces
    let p = |c: f64| Polynomial::new(vec![1.0, c]);
    let gap = CubicSpline::from(vec![
        (0.0..1.0, p(1.0)),
        (2.0..3.0, p(2.0)),
        (3.0..3.0, p(3.0)),
        (3.0..4.0, p(4.0)),
    ]);
    assert_batch_matches_pointwise(&gap, &query_grid(0.0, 4.0, &[1.0, 1.5, 2.0, 3.0]));
    let unordered = CubicSpline::from(vec![
        (2.0..3.0, p(2.0)),
        (0.0..1.0, p(1.0)),
        (1.0..2.0, p(3.0)),
    ]);
    assert_batch_matches_pointwise(&unordered, &query_grid(0.0, 3.0, &[1.0, 2.0]));
}

struct FirstPiece(Vec<(std::ops::Range<f64>, Polynomial)>);

impl PolynomialSpline for FirstPiece {
    fn polynomial_at<T: Into<f64> + Copy>(&self, _x: T) -> &Polynomial {
        &self.0[0].1
    }
    fn get_ranged_polynomials(&self) -> &Vec<(std::ops::Range<f64>, Polynomial)> {
        &self.0
    }
}

#[test]
fn polynomial_spline_batch_respects_custom_polynomial_at() {
    let cs = cubic_spline(&[0.0, 1.0, 2.0, 3.0], &[0.0, 1.0, -1.0, 2.0]).unwrap();
    let custom = FirstPiece(cs.get_ranged_polynomials().clone());
    let q = [0.5, 1.5, 2.5];
    let first = &cs[0].1;
    let expect: Vec<f64> = q.iter().map(|&t| first.eval(t)).collect();
    assert_eq!(bits(&custom.eval_vec(&q)), bits(&expect));
    assert_ne!(cs.eval(2.5), first.eval(2.5));
}

#[allow(non_snake_case)]
fn bspline_all_bases(s: &BSpline, t: f64) -> (f64, f64) {
    let (mut x, mut y) = (0f64, 0f64);
    for (i, p) in s.control_points.iter().enumerate() {
        let B = s.cox_de_boor(t, i);
        x += B * p[0];
        y += B * p[1];
    }
    (x, y)
}

fn assert_bspline_parity(s: &BSpline) {
    let lo = s.knots[0];
    let hi = s.knots[s.knots.len() - 1];
    let q = query_grid(lo, hi, &s.knots.clone());
    let batch = s.eval_vec(&q);
    for (&t, &(bx, by)) in q.iter().zip(&batch) {
        let (rx, ry) = bspline_all_bases(s, t);
        let (ex, ey) = s.eval(t);
        assert_eq!(
            (ex.to_bits(), ey.to_bits()),
            (rx.to_bits(), ry.to_bits()),
            "deg {} t {}",
            s.degree,
            t
        );
        assert_eq!(
            (bx.to_bits(), by.to_bits()),
            (rx.to_bits(), ry.to_bits()),
            "deg {} t {}",
            s.degree,
            t
        );
    }
}

#[test]
fn inactive_tiny_knot_interval_has_zero_contribution() {
    let cp = (0..4).map(|i| vec![i as f64, 1.]).collect();
    let s = BSpline::open(1, vec![0., 1e-310, 1., 2., 3., 4.], cp).unwrap();
    assert_eq!(s.cox_de_boor(2.5, 0), 0.);
    assert_eq!(s.eval(2.5), (2.5, 1.));
    assert_eq!(s.eval_vec(&[2.5]), [(2.5, 1.)]);
    assert!(BSpline::clamped(3, vec![], vec![vec![0., 0.]; 2]).is_err());
    assert!(BSpline::clamped(usize::MAX, vec![1.], vec![]).is_err());
    assert!(BSpline::open(usize::MAX, vec![1.], vec![]).is_err());
}

#[test]
fn bspline_local_eval_matches_all_bases() {
    let cp = |n: usize| -> Vec<Vec<f64>> {
        (0..n)
            .map(|i| vec![i as f64 * 0.7 - 1.0, ((i * 5) as f64).sin()])
            .collect()
    };
    for degree in 0..=5 {
        // clamped with a repeated interior knot
        let knots = vec![0.0, 0.4, 1.0, 1.0, 2.5, 3.0, 4.2];
        let c = knots.len() + degree - 1;
        assert_bspline_parity(&BSpline::clamped(degree, knots, cp(c)).unwrap());

        // open, uniform and nonuniform with repeats
        let c = 9;
        let knots: Vec<f64> = (0..c + degree + 1).map(|i| i as f64 * 0.5).collect();
        assert_bspline_parity(&BSpline::open(degree, knots, cp(c)).unwrap());
        let mut knots: Vec<f64> = (0..c + degree + 1).map(|i| (i as f64).powf(1.3)).collect();
        knots[3] = knots[2];
        let last = knots.len() - 1;
        knots[last] = knots[last - 1];
        assert_bspline_parity(&BSpline::open(degree, knots, cp(c)).unwrap());
    }
    // degenerate and unsupported knot vectors keep the all-bases path
    let s = BSpline::open(2, vec![1.0; 6], cp(3)).unwrap();
    assert_bspline_parity(&s);
    assert_eq!(s.eval(1.0), (0.0, 0.0));
    let s = BSpline::open(1, vec![0.0, 2.0, 1.0, 3.0, 4.0], cp(3)).unwrap();
    assert_bspline_parity(&s);
    let s = BSpline::open(1, vec![0.0, 1.0], vec![]).unwrap();
    assert_eq!(s.eval(0.5), (0.0, 0.0));
    assert!(s.eval_vec(&[0.5]) == vec![(0.0, 0.0)]);
}

struct CountingSpline {
    pieces: Vec<(std::ops::Range<f64>, Polynomial)>,
    calls: std::cell::Cell<usize>,
}

impl PolynomialSpline for CountingSpline {
    fn polynomial_at<T: Into<f64> + Copy>(&self, _x: T) -> &Polynomial {
        self.calls.set(self.calls.get() + 1);
        &self.pieces[0].1
    }
    fn get_ranged_polynomials(&self) -> &Vec<(std::ops::Range<f64>, Polynomial)> {
        &self.pieces
    }
}

#[test]
fn eval_vec_with_cond_interleaves_lookup_and_cond() {
    let s = CountingSpline {
        pieces: vec![(0.0..1.0, Polynomial::new(vec![0.0]))],
        calls: std::cell::Cell::new(0),
    };
    let y = s.eval_vec_with_cond(&[0.1, 0.2, 0.3], |y| y + s.calls.get() as f64);
    assert_eq!(y, vec![1.0, 2.0, 3.0]);
}

#[test]
fn bspline_nonfinite_control_points_match_all_bases() {
    let knots = vec![0.0, 1.0, 2.0, 3.0];
    let mut cps: Vec<Vec<f64>> = (0..6).map(|i| vec![i as f64, 1.0]).collect();
    cps[5][1] = f64::INFINITY;
    cps[0][0] = f64::NAN;
    let s = BSpline::clamped(3, knots, cps).unwrap();
    assert_bspline_parity(&s);
    assert!(s.eval(1.5).0.is_nan() && s.eval(1.5).1.is_nan());
}

#[test]
#[should_panic]
fn bspline_short_control_point_still_panics() {
    let cps = vec![vec![0.0, 1.0], vec![1.0], vec![2.0, 0.0]];
    let s = BSpline::open(1, vec![0.0, 1.0, 2.0, 3.0, 4.0], cps).unwrap();
    s.eval(1.5);
}

#[test]
fn natural_cubic_spline_large_finite_data_does_not_overflow() {
    // interior system [[4, 1], [1, 4]] z = [1.5e308, -1.5e308], z = [5e307, -5e307]
    let x = [-1.5, -0.5, 0.5, 1.5];
    let y = [0.0, 0.0, 2.5e307, 2.5e307];
    let cs = cubic_spline(&x, &y).unwrap();
    for (_, p) in cs.get_ranged_polynomials() {
        assert!(p.coef.iter().all(|c| c.is_finite()), "{:?}", p.coef);
    }
    let d2 = cs.derivative().derivative();
    assert!((d2.eval(-0.5) / 5e307 - 1.0).abs() < 1e-12);
    assert!((d2.eval(0.5) / 5e307 + 1.0).abs() < 1e-12);
    for (&xi, &yi) in x.iter().zip(&y) {
        assert!((cs.eval(xi) - yi).abs() <= 1e-12 * 2.5e307);
    }
}
