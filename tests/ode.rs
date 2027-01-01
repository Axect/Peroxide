use anyhow::Result;
use peroxide::fuga::*;

struct Growth;

impl ODEProblem for Growth {
    fn rhs(&self, _t: f64, y: &[f64], dy: &mut [f64]) -> Result<()> {
        dy[0] = y[0];
        Ok(())
    }
}

#[test]
fn test_rals4_is_fourth_order() -> Result<()> {
    // y' = y, y(0) = 1, so y(1) = e
    let mut y = [1f64];
    let h = 0.01;
    for i in 0..100 {
        RALS4.step(&Growth, i as f64 * h, &mut y, h)?;
    }
    assert!((y[0] - std::f64::consts::E).abs() < 1e-8);
    Ok(())
}

/// Largest error of the solution of y' = -2ty, y(0) = 1 on [0, 3]
fn gaussian_error<I: ODEIntegrator>(integrator: I, dt: f64) -> Result<(f64, usize)> {
    let solver = BasicODESolver::new(integrator);
    let (t, y) = solver.solve(&Gaussian, (0f64, 3f64), dt, &[1f64])?;
    let error = t
        .iter()
        .zip(&y)
        .map(|(t, y)| (y[0] - (-t * t).exp()).abs())
        .fold(0f64, f64::max);
    Ok((error, t.len()))
}

struct Gaussian;

impl ODEProblem for Gaussian {
    fn rhs(&self, t: f64, y: &[f64], dy: &mut [f64]) -> Result<()> {
        dy[0] = -2f64 * t * y[0];
        Ok(())
    }
}

#[test]
fn test_time_after_rejected_step() -> Result<()> {
    // The first step is too large, so it is rejected and retried with a smaller step size
    let (tol, dt) = (1e-6, 0.8);
    for (error, _) in [
        gaussian_error(BS23::new(tol, 0.9, 1e-8, 1f64, 100), dt)?,
        gaussian_error(RKF45::new(tol, 0.9, 1e-8, 1f64, 100), dt)?,
        gaussian_error(DP45::new(tol, 0.9, 1e-8, 1f64, 100), dt)?,
        gaussian_error(TSIT45::new(tol, 0.9, 1e-8, 1f64, 100), dt)?,
        gaussian_error(RKF78::new(tol, 0.9, 1e-8, 1f64, 100), dt)?,
    ] {
        assert!(error < 1e-3, "error = {}", error);
    }
    Ok(())
}

#[test]
fn test_tsit45_step_size() -> Result<()> {
    // DP45 has the same order, so it needs a similar number of steps
    let (_, n_dp) = gaussian_error(DP45::new(1e-6, 0.9, 1e-8, 1f64, 100), 0.01)?;
    let (_, n_tsit) = gaussian_error(TSIT45::new(1e-6, 0.9, 1e-8, 1f64, 100), 0.01)?;
    assert!(n_tsit < 2 * n_dp, "{} and {} steps", n_tsit, n_dp);
    Ok(())
}

#[test]
fn test_rk5_and_gl4_order() -> Result<()> {
    // Halving the step size divides the error by 2^order
    let order = |coarse: f64, fine: f64| (coarse / fine).log2();

    let (coarse, _) = gaussian_error(RK5, 0.0625)?;
    let (fine, _) = gaussian_error(RK5, 0.03125)?;
    assert!(order(coarse, fine) > 4.7);

    for solver in [ImplicitSolver::FixedPoint, ImplicitSolver::Broyden] {
        let (coarse, _) = gaussian_error(GL4::new(solver, 1e-13, 100), 0.0625)?;
        let (fine, _) = gaussian_error(GL4::new(solver, 1e-13, 100), 0.03125)?;
        assert!(order(coarse, fine) > 3.7);
    }
    Ok(())
}
