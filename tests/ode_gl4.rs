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
fn gl4_checks_residual_not_absolute_secant_size() -> Result<()> {
    // GL4 stability function at h*lambda=1: (1+1/2+1/12)/(1-1/2+1/12).
    for solver in [ImplicitSolver::FixedPoint, ImplicitSolver::Broyden] {
        for scale in [1., 1e-8, 1e-180] {
            let mut y = [scale];
            GL4::new(solver, scale * 1e-12, 100).step(&Growth, 0., &mut y, 1.)?;
            assert!((y[0] / scale - 19. / 7.).abs() < 1e-11);
        }
    }
    Ok(())
}

#[test]
fn gl4_failure_does_not_commit_state() {
    for solver in [ImplicitSolver::FixedPoint, ImplicitSolver::Broyden] {
        for budget in [0, 1] {
            let mut y = [1e-8];
            assert!(GL4::new(solver, 1e-13, budget)
                .step(&Growth, 0., &mut y, 1.)
                .is_err());
            assert_eq!(y, [1e-8]);
        }
    }
}

#[test]
fn small_time_dependent_derivatives_still_update_both_stages() -> Result<()> {
    struct Ramp;
    impl ODEProblem for Ramp {
        fn rhs(&self, t: f64, _: &[f64], dy: &mut [f64]) -> Result<()> {
            dy[0] = 1e-18 * t;
            Ok(())
        }
    }
    for solver in [ImplicitSolver::FixedPoint, ImplicitSolver::Broyden] {
        let mut y = [0.];
        GL4::new(solver, 1e-8, 1).step(&Ramp, 0., &mut y, 1e9)?;
        assert!((y[0] - 0.5).abs() < 1e-14);
    }
    Ok(())
}

#[test]
fn nan_is_not_convergence() {
    struct Invalid;
    impl ODEProblem for Invalid {
        fn rhs(&self, _: f64, _: &[f64], dy: &mut [f64]) -> Result<()> {
            dy[0] = f64::NAN;
            Ok(())
        }
    }
    for solver in [ImplicitSolver::FixedPoint, ImplicitSolver::Broyden] {
        let mut y = [2.];
        assert!(GL4::new(solver, 1e-8, 5)
            .step(&Invalid, 0., &mut y, 1.)
            .is_err());
        assert_eq!(y, [2.]);
    }
}
