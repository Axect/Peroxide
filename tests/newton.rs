use peroxide::numerical::newton::newton;
use peroxide::structure::ad::AD1;
use std::cell::{Cell, RefCell};

#[test]
fn tall_system_preserves_callback_order_and_stopping_at_equality() {
    let trace = RefCell::new(Vec::new());
    let result = newton(
        vec![1., 0.],
        |xs| {
            let mut trace = trace.borrow_mut();
            assert!(trace.len() < 6);
            trace.push((xs[0].x(), xs[1].x(), xs[0].dx(), xs[1].dx()));
            vec![xs[0], xs[1], AD1(0., 0.)]
        },
        1.,
    );
    assert_eq!(result, vec![0., 0.]);
    assert_eq!(
        trace.into_inner(),
        vec![
            (1., 0., 1., 0.),
            (1., 0., 0., 1.),
            (1., 0., 0., 0.),
            (0., 0., 1., 0.),
            (0., 0., 0., 1.),
            (0., 0., 0., 0.),
        ]
    );
}

#[test]
fn stopping_uses_the_rounded_iterate_difference() {
    let calls = Cell::new(0);
    let result = newton(
        vec![1.],
        |xs| {
            assert!(calls.get() < 2);
            calls.set(calls.get() + 1);
            vec![AD1(1e-17, xs[0].dx())]
        },
        1e-18,
    );
    assert_eq!(result, vec![1.]);
    assert_eq!(calls.get(), 2);
}

#[test]
fn stopping_preserves_norm_scaling_and_nan_comparisons() {
    for (initial, rtol, expected_calls) in
        [(1e-200, 5e-201, 4), (1e200, 2e200, 2), (1., f64::NAN, 2)]
    {
        let calls = Cell::new(0);
        let result = newton(
            vec![initial],
            |xs| {
                assert!(calls.get() < expected_calls);
                calls.set(calls.get() + 1);
                vec![xs[0]]
            },
            rtol,
        );
        assert_eq!(result, vec![0.]);
        assert_eq!(calls.get(), expected_calls);
    }

    let calls = Cell::new(0);
    let result = newton(
        vec![0.],
        |xs| {
            assert!(calls.get() < 2);
            calls.set(calls.get() + 1);
            vec![AD1(f64::NAN, xs[0].dx())]
        },
        1e-12,
    );
    assert!(result[0].is_nan());
    assert_eq!(calls.get(), 2);
}

#[test]
#[should_panic(expected = "gemv: b.len() must equal a.col")]
fn inconsistent_primal_output_is_rejected() {
    newton(
        vec![1.],
        |xs| {
            if xs[0].dx() == 0. {
                vec![]
            } else {
                vec![xs[0]]
            }
        },
        1e-12,
    );
}
