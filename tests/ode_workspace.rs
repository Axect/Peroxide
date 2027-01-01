use anyhow::Result;
use peroxide::fuga::*;
use std::cell::Cell;

struct Counted(Cell<usize>);
impl ODEProblem for Counted {
    fn rhs(&self, t: f64, y: &[f64], d: &mut [f64]) -> Result<()> {
        self.0.set(self.0.get() + 1);
        assert!(d.iter().all(|v| *v == 0.));
        for (out, &v) in d.iter_mut().zip(y) {
            *out = -(1. + t) * v;
        }
        Ok(())
    }
}

#[test]
fn single_stage_without_a_row() -> Result<()> {
    struct Euler;
    impl ButcherTableau for Euler {
        const C: &'static [f64] = &[0.];
        const A: &'static [&'static [f64]] = &[];
        const BU: &'static [f64] = &[1.];
        const BE: &'static [f64] = &[];
    }
    let p = Counted(Cell::new(0));
    let mut y = [1.];
    assert_eq!(Euler.step(&p, 0., &mut y, 0.25)?, 0.25);
    assert_eq!(y, [0.75]);
    let mut y = [1.];
    assert_eq!(Euler.step_with_size(&p, 0., &mut y, 0.25)?, (0.25, 0.25));
    assert_eq!(y, [0.75]);
    let mut y = [1.];
    Euler.stepper(&p)(0., &mut y, 0.25)?;
    assert_eq!(y, [0.75]);
    let (_, ys) = BasicODESolver::new(Euler).solve(&p, (0., 0.25), 0.25, &[1.])?;
    assert_eq!(ys[1], [0.75]);
    Ok(())
}

#[test]
fn rk5_fsal_matches_fixed_steps() -> Result<()> {
    let solver = BasicODESolver::new(RK5);
    let p = Counted(Cell::new(0));
    let expected = solver.solve(&p, (0., 1.), 0.25, &[1.])?;
    assert_eq!(p.0.replace(0), 28);
    assert_eq!(solver.solve_with_fsal(&p, (0., 1.), 0.25, &[1.])?, expected);
    assert_eq!(p.0.get(), 25);
    Ok(())
}

fn compare<B: ButcherTableau>(method: B) -> Result<()> {
    let solver = BasicODESolver::new(method);
    let p = Counted(Cell::new(0));
    let y = [1., -2., 3.];
    let reference = solver.solve(&p, (0., 1.), 1., &y)?;
    let calls = p.0.replace(0);
    let tries = calls / B::C.len();
    assert!(tries > reference.0.len() - 1);
    assert_eq!(calls, tries * B::C.len());
    let cached = solver.solve_with_fsal(&p, (0., 1.), 1., &y)?;
    assert_eq!(cached, reference);
    assert_eq!(p.0.get(), 1 + tries * (B::C.len() - 1));
    for (&t, v) in cached.0.iter().zip(&cached.1) {
        assert!((v[0] - (-t - t * t / 2.).exp()).abs() < 1e-6);
    }
    Ok(())
}

#[test]
fn reuse_matches_every_sample_after_rejections() -> Result<()> {
    compare(BS23::new(1e-8, 0.9, 1e-10, 1., 100))?;
    compare(DP45::new(1e-8, 0.9, 1e-10, 1., 100))?;
    compare(TSIT45::new(1e-8, 0.9, 1e-10, 1., 100))
}

#[test]
fn non_fsal_is_rejected_without_rhs_calls() {
    let p = Counted(Cell::new(0));
    assert!(BasicODESolver::new(RKF45::default())
        .solve_with_fsal(&p, (0., 1.), 0.1, &[1.])
        .is_err());
    assert!(BasicODESolver::new(RK4)
        .solve_with_fsal(&p, (0., 1.), 0.1, &[1.])
        .is_err());
    assert_eq!(p.0.get(), 0);
}

#[test]
fn stepper_resizes_and_clears_scratch() -> Result<()> {
    let p = Counted(Cell::new(0));
    let mut step = RK4.stepper(&p);
    for n in [2, 0, 9, 1, 1] {
        let mut y = vec![1.; n];
        let mut expected = y.clone();
        assert_eq!(
            step(0., &mut y, 0.1)?,
            RK4.step_with_size(&p, 0., &mut expected, 0.1)?
        );
        assert_eq!(y, expected);
    }
    Ok(())
}
