use anyhow::Result;
use peroxide::fuga::*;

struct Bracket<F: Fn(f64) -> f64> {
    f: F,
    a: f64,
    b: f64,
}

impl<F: Fn(f64) -> f64> RootFindingProblem<1, 1, (f64, f64)> for Bracket<F> {
    fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
        Ok([(self.f)(x[0])])
    }
    fn initial_guess(&self) -> (f64, f64) {
        (self.a, self.b)
    }
}

struct Start<F: Fn(f64) -> f64, D: Fn(f64) -> f64> {
    f: F,
    df: D,
    x0: f64,
}

impl<F: Fn(f64) -> f64, D: Fn(f64) -> f64> RootFindingProblem<1, 1, f64> for Start<F, D> {
    fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
        Ok([(self.f)(x[0])])
    }
    fn initial_guess(&self) -> f64 {
        self.x0
    }
    fn derivative(&self, x: [f64; 1]) -> Result<Jaco<1, 1>> {
        Ok([[(self.df)(x[0])]])
    }
}

fn bisect(max_iter: usize, tol: f64) -> BisectionMethod {
    BisectionMethod { max_iter, tol }
}

fn falsepos(max_iter: usize, tol: f64) -> FalsePositionMethod {
    FalsePositionMethod { max_iter, tol }
}

#[test]
fn signed_zero_is_a_distinct_trial() -> Result<()> {
    let p = Bracket {
        a: -0.,
        b: f64::from_bits(1),
        f: |x: f64| {
            if x.is_sign_negative() {
                -1.
            } else if x == 0. {
                0.
            } else {
                3.
            }
        },
    };
    for tol in [0.0, f64::from_bits(1), 1e-12] {
        assert_eq!(bisect(1, tol).find(&p)?[0].to_bits(), 0);
    }
    assert_eq!(falsepos(1, 0.).find(&p)?[0].to_bits(), 0);
    Ok(())
}

#[test]
fn bisection_can_replace_an_unordered_endpoint() -> Result<()> {
    for (a, b) in [(0.0, 2.0), (2.0, 0.0)] {
        let trials = std::cell::RefCell::new(Vec::new());
        let p = Bracket {
            a,
            b,
            f: |x| {
                trials.borrow_mut().push(x);
                match x {
                    0.0 => f64::NAN,
                    2.0 => f64::INFINITY,
                    1.0 => -f64::from_bits(1),
                    1.5 => -0.0,
                    _ => panic!("unexpected trial {}", x),
                }
            },
        };

        assert_eq!(bisect(2, 0.0).find(&p)?, [1.5]);
        assert_eq!(*trials.borrow(), [a, b, 1.0, 1.5]);
    }
    Ok(())
}

#[test]
fn bisection_treats_infinite_trials_as_ordered_with_an_unordered_endpoint() -> Result<()> {
    for fc in [f64::NEG_INFINITY, f64::INFINITY] {
        let trials = std::cell::RefCell::new(Vec::new());
        let p = Bracket {
            a: 0.0,
            b: 2.0,
            f: |x| {
                trials.borrow_mut().push(x);
                match x {
                    0.0 => f64::NAN,
                    2.0 => 1.0,
                    1.0 => fc,
                    1.5 => 0.0,
                    _ => panic!("unexpected trial {}", x),
                }
            },
        };

        if fc.is_sign_negative() {
            assert_eq!(bisect(2, 1e-12).find(&p)?, [1.5]);
            assert_eq!(*trials.borrow(), [0.0, 2.0, 1.0, 1.5]);
        } else {
            let err = bisect(2, 1e-12).find(&p).unwrap_err();
            assert!(matches!(
                err.downcast_ref::<RootError<1>>(),
                Some(RootError::NoRoot)
            ));
            assert_eq!(*trials.borrow(), [0.0, 2.0, 1.0]);
        }
    }
    Ok(())
}

#[test]
fn bisection_rejects_an_unordered_midpoint_residual() {
    let p = Bracket {
        a: 0.0,
        b: 2.0,
        f: |x| match x {
            0.0 => f64::NEG_INFINITY,
            2.0 => f64::INFINITY,
            1.0 => -f64::NAN,
            _ => panic!("unexpected trial {}", x),
        },
    };

    let err = bisect(2, f64::INFINITY).find(&p).unwrap_err();
    assert!(matches!(
        err.downcast_ref::<RootError<1>>(),
        Some(RootError::NoRoot)
    ));
}

#[test]
fn bisection_evaluates_both_endpoints_before_accepting_the_first() {
    struct FallibleEndpoint(std::cell::RefCell<Vec<u64>>);
    impl RootFindingProblem<1, 1, (f64, f64)> for FallibleEndpoint {
        fn function(&self, [x]: [f64; 1]) -> Result<[f64; 1]> {
            self.0.borrow_mut().push(x.to_bits());
            if x.is_sign_positive() {
                return Err(std::io::Error::other("second endpoint failed").into());
            }
            Ok([0.0])
        }

        fn initial_guess(&self) -> (f64, f64) {
            (-0.0, 0.0)
        }
    }

    let p = FallibleEndpoint(std::cell::RefCell::new(Vec::new()));
    let err = bisect(0, 0.0).find(&p).unwrap_err();
    assert_eq!(
        err.downcast_ref::<std::io::Error>().unwrap().to_string(),
        "second endpoint failed"
    );
    assert_eq!(*p.0.borrow(), [(-0.0f64).to_bits(), 0]);
}

#[test]
fn stalled_brackets_stop_without_repeating_calls() {
    let calls = std::cell::Cell::new(0);
    let p = Bracket {
        a: 1.,
        b: 1f64.next_up(),
        f: |x| {
            calls.set(calls.get() + 1);
            if x == 1. {
                -1.
            } else {
                1.
            }
        },
    };
    assert!(bisect(1000, 0.).find(&p).is_err());
    assert_eq!(calls.replace(0), 2);
    assert!(falsepos(1000, 0.).find(&p).is_err());
    assert_eq!(calls.get(), 2);
}

// Products fa * fc of tiny residuals underflow to zero and used to report NoRoot.
#[test]
fn bracketing_survives_underflowing_sign_products() -> Result<()> {
    let p = Bracket {
        f: |x: f64| 1e-200 * (x.exp() - 2.0),
        a: 0.0,
        b: 1.0,
    };
    let tol = 1e-214;
    let x = bisect(200, tol).find(&p)?[0];
    assert!((x - 2f64.ln()).abs() < 1e-12, "bisection: {}", x);
    let x = falsepos(200, tol).find(&p)?[0];
    assert!((x - 2f64.ln()).abs() < 1e-12, "false position: {}", x);
    Ok(())
}

#[test]
fn bracketing_rejects_same_sign_tiny_residuals() {
    let p = Bracket {
        f: |x: f64| 1e-200 * (x + 1.0),
        a: 0.0,
        b: 1.0,
    };
    for err in [
        bisect(100, 1e-320).find(&p).unwrap_err(),
        falsepos(100, 1e-320).find(&p).unwrap_err(),
    ] {
        assert!(matches!(
            err.downcast_ref::<RootError<1>>(),
            Some(RootError::NoRoot)
        ));
    }
}

// (a + b) / 2 overflowed to inf for huge finite endpoints.
#[test]
fn bisection_midpoint_does_not_overflow() -> Result<()> {
    let root = 1.5e308;
    let p = Bracket {
        f: move |x: f64| x - root,
        a: 1e308,
        b: 1.7e308,
    };
    let x = bisect(200, 1e294).find(&p)?[0];
    assert!(x.is_finite() && ((x - root) / root).abs() < 1e-13, "{}", x);
    Ok(())
}

// a * fb - b * fa overflowed to inf - inf = NaN and used to report NoRoot.
#[test]
fn false_position_point_does_not_overflow() -> Result<()> {
    let root = 1.5e308;
    let p = Bracket {
        f: move |x: f64| (x - root) * 0.5,
        a: 1e308,
        b: 1.7e308,
    };
    let x = falsepos(200, 1e294).find(&p)?[0];
    assert!(x.is_finite() && ((x - root) / root).abs() < 1e-13, "{}", x);
    // fb - fa and b - a both overflow
    let q = Bracket {
        f: |x: f64| x - 1.0,
        a: -1.7e308,
        b: 1e308,
    };
    let x = falsepos(200, 1e-9).find(&q)?[0];
    assert!((x - 1.0).abs() < 1e-9, "{}", x);
    Ok(())
}

// A tiny residual at one endpoint and a huge one at the other: the small
// weight on the far endpoint must not be rounded away.
#[test]
fn false_position_keeps_small_weight_on_far_endpoint() -> Result<()> {
    let p = Bracket {
        f: |x: f64| x - 1.0,
        a: 0.0,
        b: 1e100,
    };
    let x = falsepos(100, 1e-9).find(&p)?[0];
    assert!((x - 1.0).abs() < 1e-9, "{}", x);
    let q = Bracket {
        f: |x: f64| x - 1.0,
        a: 1e100,
        b: 0.0,
    };
    let x = falsepos(100, 1e-9).find(&q)?[0];
    assert!((x - 1.0).abs() < 1e-9, "{}", x);
    Ok(())
}

// f1 * (x1 - x0) and x1 - x0 overflowed for a start pair spanning the f64 range.
#[test]
fn secant_step_does_not_overflow() -> Result<()> {
    let p = Bracket {
        f: |x: f64| x - 1.0,
        a: -1e308,
        b: 1e308,
    };
    let x = SecantMethod {
        max_iter: 100,
        tol: 1e-9,
    }
    .find(&p)?[0];
    assert!((x - 1.0).abs() < 1e-9, "{}", x);
    Ok(())
}

// Exact review counterexample: the first interpolation point is the root 1.
#[test]
fn false_position_first_point_exact_for_linear() -> Result<()> {
    let f = |x: f64| x - 1.0;
    let big = 2f64.powi(60);
    for (a, b) in [(0.0, big), (big, 0.0)] {
        assert_eq!(falsepos(1, 1e-12).find(&Bracket { f, a, b })?, [1.0]);
    }
    Ok(())
}

// The weight 2^-1200 underflows, but the displacement 2^-600 is representable.
#[test]
fn interpolation_displacement_does_not_underflow() -> Result<()> {
    let root = 2f64.powi(-600);
    let f = move |x: f64| x - root;
    let big = 2f64.powi(600);
    let tol = 2f64.powi(-650);
    for (a, b) in [(0.0, big), (big, 0.0)] {
        assert_eq!(falsepos(1, tol).find(&Bracket { f, a, b })?, [root]);
    }
    let s = SecantMethod { max_iter: 1, tol };
    assert_eq!(s.find(&Bracket { f, a: big, b: 0.0 })?, [root]);
    Ok(())
}

// A non-finite initial guess or endpoint is never accepted as a root.
#[test]
fn nonfinite_starting_points_are_not_roots() {
    let recip = |x: f64| 1.0 / x;
    for max_iter in [0, 1, 10] {
        let q = Start {
            f: recip,
            df: |_| 0.0,
            x0: f64::INFINITY,
        };
        assert!(NewtonMethod { max_iter, tol: 0.0 }.find(&q).is_err());
        let s = SecantMethod { max_iter, tol: 0.0 };
        for (a, b) in [(f64::INFINITY, 1.0), (1.0, f64::INFINITY)] {
            let p = Bracket { f: recip, a, b };
            assert!(s.find(&p).is_err());
            assert!(bisect(max_iter, 0.0).find(&p).is_err());
            assert!(falsepos(max_iter, 0.0).find(&p).is_err());
        }
    }
}

fn is_not_converge(r: Result<[f64; 1]>) -> bool {
    matches!(
        r.unwrap_err().downcast_ref::<RootError<1>>(),
        Some(RootError::NotConverge(_))
    )
}

// f(inf) = 0, but an infinite iterate must never be returned as a root.
#[test]
fn open_methods_reject_infinite_iterates() {
    let recip = |x: f64| 1.0 / x;
    for max_iter in [1, 10] {
        let secant = SecantMethod { max_iter, tol: 0.0 };
        let p = Bracket {
            f: |x: f64| 2.0 / (1.0 + x / 1e308),
            a: 1e308,
            b: 0.0,
        };
        assert!(is_not_converge(secant.find(&p)));
        let p = Bracket {
            f: recip,
            a: 2f64.powi(600),
            b: 2f64.powi(-600),
        };
        assert!(secant.find(&p).is_err());
        let q = Start {
            f: |x: f64| 2.0 / (1.0 + x / 1e308),
            df: |_| -1e-308,
            x0: 0.0,
        };
        assert!(is_not_converge(
            NewtonMethod { max_iter, tol: 0.0 }.find(&q)
        ));
    }
}

// The derivative is not needed (and may fail) at a point that already is a root.
#[test]
fn newton_skips_derivative_at_root() -> Result<()> {
    struct AtRoot;
    impl RootFindingProblem<1, 1, f64> for AtRoot {
        fn function(&self, x: [f64; 1]) -> Result<[f64; 1]> {
            Ok([x[0] - 0.5])
        }
        fn initial_guess(&self) -> f64 {
            0.5
        }
        fn derivative(&self, _x: [f64; 1]) -> Result<Jaco<1, 1>> {
            anyhow::bail!("derivative unavailable")
        }
    }
    for max_iter in [0, 1, 100] {
        assert_eq!(
            NewtonMethod {
                max_iter,
                tol: 1e-12
            }
            .find(&AtRoot)?,
            [0.5]
        );
    }
    Ok(())
}

// With tol = 0 an exact zero of f must be accepted, not reported as NoRoot/ZeroSecant/NotConverge.
#[test]
fn exact_root_accepted_with_zero_tolerance() -> Result<()> {
    let f = |x: f64| x - 0.5;
    let p = Bracket { f, a: 0.0, b: 1.0 };
    assert_eq!(bisect(100, 0.0).find(&p)?, [0.5]);
    assert_eq!(falsepos(100, 0.0).find(&p)?, [0.5]);
    assert_eq!(
        SecantMethod {
            max_iter: 100,
            tol: 0.0
        }
        .find(&p)?,
        [0.5]
    );
    let q = Start {
        f,
        df: |_| 1.0,
        x0: 2.0,
    };
    assert_eq!(
        NewtonMethod {
            max_iter: 100,
            tol: 0.0
        }
        .find(&q)?,
        [0.5]
    );
    let endpoint = Bracket { f, a: 0.5, b: 1.0 };
    assert_eq!(bisect(100, 0.0).find(&endpoint)?, [0.5]);
    Ok(())
}

// The iterate produced by the last allowed update was never tested.
#[test]
fn open_methods_test_final_iterate() -> Result<()> {
    let f = |x: f64| x - 0.5;
    let q = Start {
        f,
        df: |_| 1.0,
        x0: 2.0,
    };
    assert_eq!(
        NewtonMethod {
            max_iter: 1,
            tol: 1e-12
        }
        .find(&q)?,
        [0.5]
    );
    let p = Bracket { f, a: 0.0, b: 1.0 };
    assert_eq!(
        SecantMethod {
            max_iter: 1,
            tol: 1e-12
        }
        .find(&p)?,
        [0.5]
    );
    Ok(())
}

#[test]
fn open_methods_still_report_not_converge() {
    // x^2 + 1 has no real root; Newton oscillates
    let q = Start {
        f: |x: f64| x * x + 1.0,
        df: |x: f64| 2.0 * x,
        x0: 0.5,
    };
    let err = NewtonMethod {
        max_iter: 20,
        tol: 1e-12,
    }
    .find(&q)
    .unwrap_err();
    assert!(matches!(
        err.downcast_ref::<RootError<1>>(),
        Some(RootError::NotConverge(_))
    ));
}

#[test]
fn bisection_not_converge_returns_bracket_midpoint() {
    // |f| >= 1 away from the jump, so tol is never met; the bracket shrinks onto 1/3
    let p = Bracket {
        f: |x: f64| if x < 1.0 / 3.0 { -1.0 } else { 1.0 },
        a: 0.0,
        b: 1.0,
    };
    let err = bisect(100, 1e-3).find(&p).unwrap_err();
    match err.downcast_ref::<RootError<1>>() {
        Some(RootError::NotConverge([x])) => assert!((x - 1.0 / 3.0).abs() < 1e-15),
        e => panic!("{:?}", e),
    }
}
