use anyhow::Result;
use peroxide::fuga::*;

struct Growth;
impl ODEProblem for Growth {
    fn rhs(&self, _: f64, y: &[f64], dy: &mut [f64]) -> Result<()> {
        dy[0] = y[0];
        Ok(())
    }
}

#[test]
fn accepted_step_is_not_the_next_proposal() -> Result<()> {
    let rk = RKF45::new(1e-8, 0.9, 1e-10, 1., 100);
    let mut y = [1.];
    let (h, next) = rk.step_with_size(&Growth, 0., &mut y, 1.)?;
    assert!(0. < h && h < 1. && h != next);
    let mut via_step = [1.];
    assert_eq!(rk.step(&Growth, 0., &mut via_step, 1.)?, next);
    assert_eq!(via_step, y);
    let (ts, ys) = BasicODESolver::new(rk).solve(&Growth, (0., 1.), 1., &[1.])?;
    assert_eq!(ts[1], h);
    assert_eq!(ys[1], y);
    assert_eq!(ts.last(), Some(&1.));
    assert!(ts.windows(2).all(|p| p[0] < p[1]));
    for (&t, y) in ts.iter().zip(ys) {
        assert!((y[0] - t.exp()).abs() < 1e-7);
    }
    Ok(())
}

struct Clock(f64);
impl ODEProblem for Clock {
    fn rhs(&self, t: f64, _: &[f64], dy: &mut [f64]) -> Result<()> {
        assert!(t <= self.0, "stage beyond endpoint: {} > {}", t, self.0);
        dy[0] = 1.;
        Ok(())
    }
}

#[test]
fn clip_fixed_and_adaptive_trials() -> Result<()> {
    fn check<I: ODEIntegrator>(i: I, start: f64, end: f64, dt: f64) -> Result<()> {
        let (t, y) = BasicODESolver::new(i).solve(&Clock(end), (start, end), dt, &[0.])?;
        assert_eq!(t.last(), Some(&end));
        for (&x, v) in t.iter().zip(y) {
            assert!((v[0] - (x - start)).abs() < 1e-13);
        }
        Ok(())
    }
    check(RK4, 0., 1., 0.3)?;
    check(RK4, -1., 0.1, 2.)?;
    check(RK4, 1., 1., 0.)?;
    check(GL4::default(), 0., 1., 0.3)?;
    check(DP45::new(1e-6, 0.9, 0.2, 0.3, 100), 0., 1., 1.)?;
    Ok(())
}

#[test]
fn rejected_short_final_trial_cannot_grow() {
    let rk = RKF45::new(1e-20, 0.9, 0.5, 1., 100);
    let mut y = [1.];
    assert!(rk.step_with_size(&Growth, 0., &mut y, 0.1).is_err());
    assert_eq!(y, [1.]);
    let (h, _) = DP45::default()
        .step_with_size(&Clock(0.1), 0., &mut y, 1.)
        .unwrap();
    assert_eq!(h, 0.1);
}

#[test]
fn reject_distorted_clock_and_invalid_accepted_steps() {
    struct Short(f64);
    impl ODEIntegrator for Short {
        fn step<P: ODEProblem>(&self, _: &P, _: f64, _: &mut [f64], _: f64) -> Result<f64> {
            unreachable!()
        }
        fn step_with_size<P: ODEProblem>(
            &self,
            _: &P,
            _: f64,
            _: &mut [f64],
            _: f64,
        ) -> Result<(f64, f64)> {
            Ok((self.0, 4.))
        }
    }
    let start = 2f64.powi(53);
    let span = (start, start + 4.);
    assert!(BasicODESolver::new(RK4)
        .solve(&Clock(span.1), span, 1.5, &[0.])
        .is_err());
    for h in [0., -1., f64::NAN, 1.5, 5.] {
        assert!(BasicODESolver::new(Short(h))
            .solve(&Growth, span, 4., &[1.])
            .is_err());
    }
}

#[test]
fn bad_controller_fails_before_mutating_state() {
    for rk in [
        BS23::new(1e-3, f64::from_bits(1), 0., 1., 100),
        BS23::new(0., 0.9, 0., 1., 100),
        BS23::new(f64::NAN, 0.9, 0., 1., 100),
        BS23::new(f64::INFINITY, 0.9, 0., 1., 100),
        BS23::new(1e-3, 0.9, 2., 1., 100),
        BS23::new(1e-3, 0., 0., 1., 100),
    ] {
        let mut y = [1.];
        assert!(rk.step_with_size(&Growth, 0., &mut y, 0.25).is_err());
        assert_eq!(y, [1.]);
        assert!(rk.step(&Growth, 0., &mut y, 0.25).is_err());
        assert_eq!(y, [1.]);
    }
}

struct Custom(f64);
impl ODEIntegrator for Custom {
    fn step<P: ODEProblem>(&self, _: &P, _: f64, y: &mut [f64], h: f64) -> Result<f64> {
        y[0] += h;
        Ok(self.0)
    }
}

#[test]
fn legacy_integrator_and_invalid_progress() -> Result<()> {
    let (t, y) = BasicODESolver::new(Custom(0.5)).solve(&Growth, (0., 1.), 0.25, &[0.])?;
    assert_eq!(t, [0., 0.25, 0.75, 1.]);
    assert_eq!(y.last().unwrap(), &[1.]);
    for dt in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(BasicODESolver::new(RK4)
            .solve(&Growth, (0., 1.), dt, &[1.])
            .is_err());
        assert!(BasicODESolver::new(Custom(dt))
            .solve(&Growth, (0., 1.), 0.2, &[1.])
            .is_err());
    }
    for span in [
        (1., 0.),
        (0., f64::INFINITY),
        (f64::NAN, 0.),
        (1e16, 1e16 + 4.),
    ] {
        assert!(BasicODESolver::new(RK4)
            .solve(&Growth, span, 0.1, &[1.])
            .is_err());
    }
    Ok(())
}
