use anyhow::Result;
use peroxide::fuga::*;

struct Scalar<F>(f64, f64, F);
impl<F: Fn(f64) -> f64> RootFindingProblem<1, 1, Intv<1>> for Scalar<F> {
    fn initial_guess(&self) -> Intv<1> {
        ([self.0], [self.1])
    }
    fn function(&self, [x]: Pt<1>) -> Result<Pt<1>> {
        Ok([(self.2)(x)])
    }
}
fn method(max_iter: usize) -> BroydenMethod {
    BroydenMethod {
        tol: 1e-12,
        rtol: 0.,
        max_iter,
    }
}

#[test]
fn starting_points_and_last_update_are_checked() -> Result<()> {
    assert_eq!(method(0).find(&Scalar(1., 2., |x| x - 1.))?, [1.]);
    assert_eq!(method(0).find(&Scalar(1., 2., |x| x - 2.))?, [2.]);
    assert!(method(0).find(&Scalar(1., 2., |x| x - 3.)).is_err());
    assert_eq!(method(1).find(&Scalar(1., 2., |x| x - 3.))?, [3.]);
    Ok(())
}

#[test]
fn a_small_step_is_not_a_root() {
    let mut solver = method(5);
    solver.rtol = 1e-6;
    for dx in [0., 1e-9] {
        let err = solver.find(&Scalar(0., dx, |x| x + 1.)).unwrap_err();
        assert!(matches!(
            err.downcast_ref::<RootError<1>>(),
            Some(RootError::NotConverge(_))
        ));
    }
    let err = solver.find(&Scalar(0., 1., |_| 2.)).unwrap_err();
    assert!(matches!(
        err.downcast_ref::<RootError<1>>(),
        Some(RootError::ZeroSecant(..))
    ));
    for v in [f64::NAN, f64::INFINITY] {
        assert!(solver.find(&Scalar(0., 1., |_| v)).is_err());
    }
}

#[test]
fn secant_update_survives_extreme_units() -> Result<()> {
    let mut solver = method(1);
    solver.tol = 0.;
    for e in [-600, 600] {
        let s = 2f64.powi(e);
        assert_eq!(solver.find(&Scalar(0., s, |x| x - 2. * s))?, [2. * s]);
        assert_eq!(solver.find(&Scalar(0., 1., |x| s * (x - 2.)))?, [2.]);
    }
    Ok(())
}

#[test]
fn subnormal_denominator_can_yield_a_finite_correction() -> Result<()> {
    struct Small;
    impl RootFindingProblem<1, 2, Intv<1>> for Small {
        fn initial_guess(&self) -> Intv<1> {
            ([0.], [2f64.powi(-515)])
        }
        fn function(&self, [x]: Pt<1>) -> Result<Pt<2>> {
            let s = 2f64.powi(-515);
            Ok([x - 2. * s, 2f64.powi(600) * (x / s - 2.)])
        }
    }
    assert_eq!(method(2).find(&Small)?, [2f64.powi(-514)]);
    Ok(())
}

#[test]
fn cancelling_secant_terms_do_not_erase_the_inverse() -> Result<()> {
    struct Cancellation;
    impl RootFindingProblem<3, 3, Intv<3>> for Cancellation {
        fn initial_guess(&self) -> Intv<3> {
            let k = 2f64.powi(28);
            ([-k, -k, 0.], [0., 0., 1.])
        }
        fn function(&self, [x, y, z]: Pt<3>) -> Result<Pt<3>> {
            Ok([1. - x, y, 1. - 2f64.powi(28) - z])
        }
    }
    assert_eq!(method(2).find(&Cancellation)?, [1., 0., 1. - 2f64.powi(28)]);
    Ok(())
}

#[test]
fn coupled_and_rectangular_residuals() -> Result<()> {
    struct Coupled;
    impl RootFindingProblem<2, 2, Intv<2>> for Coupled {
        fn initial_guess(&self) -> Intv<2> {
            ([0., 0.], [1., 0.])
        }
        fn function(&self, [x, y]: Pt<2>) -> Result<Pt<2>> {
            Ok([2. * x + y - 4., x - 2. * y + 3.])
        }
    }
    let root = method(30).find(&Coupled)?;
    assert!((root[0] - 1.).abs() < 1e-12 && (root[1] - 2.).abs() < 1e-12);
    struct Rect;
    impl RootFindingProblem<1, 2, Intv<1>> for Rect {
        fn initial_guess(&self) -> Intv<1> {
            ([0.], [1.])
        }
        fn function(&self, [x]: Pt<1>) -> Result<Pt<2>> {
            Ok([x - 3., 2. * (x - 3.)])
        }
    }
    assert_eq!(method(1).find(&Rect)?, [3.]);
    struct MixedScale;
    impl RootFindingProblem<1, 2, Intv<1>> for MixedScale {
        fn initial_guess(&self) -> Intv<1> {
            ([0.], [1.])
        }
        fn function(&self, [x]: Pt<1>) -> Result<Pt<2>> {
            Ok([2f64.powi(-600) * (x - 2.), 2f64.powi(600) * (x - 2.)])
        }
    }
    assert_eq!(method(1).find(&MixedScale)?, [2.]);
    struct MixedDirections;
    impl RootFindingProblem<2, 3, Intv<2>> for MixedDirections {
        fn initial_guess(&self) -> Intv<2> {
            ([0., 0.], [2f64.powi(500), 1.])
        }
        fn function(&self, [x, y]: Pt<2>) -> Result<Pt<3>> {
            Ok([x - 2f64.powi(500) * y, y - 2., 2f64.powi(600) * (y - 2.)])
        }
    }
    assert_eq!(method(2).find(&MixedDirections)?, [2f64.powi(501), 2.]);
    Ok(())
}
