extern crate peroxide;
use peroxide::{fuga::*, hstack};

const P_TRUE: [f64; 3] = [1.0, 2.0, 3.0];

#[test]
fn rmse_and_damped_steps_survive_squared_residual_range_loss() {
    for y in [1e-200, 1e200] {
        let mut opt = Optimizer::new(matrix(vec![0., y], 1, 2, Row), |_, p| Some(vec![p[0]]));
        opt.set_init_param(vec![0.])
            .set_lambda_init(1.)
            .set_max_iter(0)
            .optimize();
        assert_eq!(opt.get_error(), y);
        let p = opt.set_max_iter(1).optimize();
        assert_eq!(p, [y / 2.]);
        assert_eq!(opt.get_error(), y / 2.);
        let p = opt.set_max_iter(2).optimize();
        assert!((p[0] / y - 0.875).abs() < 1e-14);
        assert!((opt.get_error() / y - 0.125).abs() < 1e-14);
    }
}

#[test]
fn predicted_reduction_survives_overflow_in_gradient_sum() {
    let a = 1.375 * 2f64.powi(511);
    let y = 1.96875 * 2f64.powi(511);
    let mut opt = Optimizer::new(matrix(vec![0., y], 1, 2, Row), move |_, p| {
        Some(vec![p[0] * a])
    });
    let p = opt
        .set_init_param(vec![0.])
        .set_lambda_init(1. / (a * a))
        .set_max_iter(1)
        .optimize();
    assert!((p[0] / (y / (2. * a)) - 1.).abs() < 1e-14);
    assert!((opt.get_error() / y - 0.5).abs() < 1e-14);
}

#[test]
fn overflowing_step_does_not_reach_the_model() {
    let mut opt = Optimizer::new(matrix(vec![0., 2.], 1, 2, Row), |_, p| {
        assert!(p[0].x().is_finite());
        Some(vec![p[0]])
    });
    let p = opt
        .set_method(GradientDescent)
        .set_init_param(vec![0.])
        .set_lr(f64::MAX)
        .set_max_iter(1)
        .optimize();
    assert_eq!(p, [0.]);
    assert_eq!(opt.get_error(), 2.);
}

#[test]
fn nonfinite_trials_leave_the_last_finite_fit_intact() {
    for method in [GradientDescent, LevenbergMarquardt] {
        let mut opt = Optimizer::new(matrix(vec![0., 2.], 1, 2, Row), |_, p| {
            Some(vec![if p[0].x() > 1. { AD0(f64::NAN) } else { p[0] }])
        });
        let p = opt
            .set_method(method)
            .set_lr(1.)
            .set_init_param(vec![0.])
            .set_max_iter(1)
            .optimize();
        assert_eq!(p, [0.]);
        assert_eq!(opt.get_error(), 2.);
        let retry = opt.set_lambda_init(0.5).set_max_iter(2).optimize();
        match method {
            LevenbergMarquardt => assert_eq!(retry, [1.]),
            GradientDescent => assert_eq!(retry, [0.]),
            GaussNewton => unreachable!(),
        }
    }
}

#[test]
fn lm_uses_the_accepted_point_for_the_next_jacobian() {
    // Undamped steps for p² = 4: 1 -> 2.5 -> 2.05.
    let mut opt = Optimizer::new(matrix(vec![0., 4.], 1, 2, Row), |_, p| {
        Some(vec![p[0] * p[0]])
    });
    let p = opt
        .set_init_param(vec![1.])
        .set_max_iter(2)
        .set_lambda_init(0.)
        .optimize();
    assert!((p[0] - 2.05).abs() < 1e-14);
    assert!((opt.get_error() - (2.05f64.powi(2) - 4.)).abs() < 1e-14);
}

#[test]
fn invalid_trials_never_replace_the_accepted_parameters() {
    let mut opt = Optimizer::new(matrix(vec![0., 2.], 1, 2, Row), |_, p| {
        (p[0].x() <= 1.1).then(|| vec![p[0]])
    });
    opt.set_init_param(vec![0.]).set_max_iter(2);
    // h = 2/1.5 is invalid. With doubled damping h = 2/2 is valid.
    let p = opt.set_lambda_init(0.5).optimize();
    assert_eq!(p, [1.]);
    assert_eq!(opt.get_error(), 1.);
    assert_eq!(opt.set_lambda_init(0.).optimize(), [1.]);
    let p = opt.set_method(GradientDescent).set_lr(1.).optimize();
    assert_eq!(p, [0.]);
    assert_eq!(opt.get_error(), 2.);
}

#[test]
fn rejected_undamped_step_can_recover() {
    // At p=1 the undamped trial p=5 overshoots p²=9. Unit damping gives p=3.
    let mut opt = Optimizer::new(matrix(vec![0., 9.], 1, 2, Row), |_, p| {
        Some(vec![p[0] * p[0]])
    });
    let p = opt
        .set_init_param(vec![1.])
        .set_lambda_init(0.)
        .set_max_iter(2)
        .optimize();
    assert_eq!(p, [3.]);
    assert_eq!(opt.get_error(), 0.);
}

#[test]
fn gd_scales_before_contracting_the_residual() {
    let a = 2f64.powi(511);
    let mut opt = Optimizer::new(matrix(vec![0., 2f64.powi(513)], 1, 2, Row), move |_, p| {
        Some(vec![p[0] * a])
    });
    let p = opt
        .set_method(GradientDescent)
        .set_init_param(vec![0.])
        .set_lr(2f64.powi(-1022))
        .set_max_iter(1)
        .optimize();
    assert_eq!(p, [4.]);
    assert_eq!(opt.get_error(), 0.);
}

#[test]
fn lm_refreshes_pivots_after_a_rejected_step_and_a_new_jacobian() {
    // At p0 = 1 the largest derivative is 4 (last column). Reject the
    // undamped p0 = 7; unit damping gives p0 = 4, now the first column
    // has derivative 8. The next damping is 1/3.
    let mut opt = Optimizer::new(
        matrix(vec![0., 1., 2., 13., 3., 8.], 3, 2, Col),
        |_, p| (p[0].x() <= 5.).then(|| vec![p[0] * p[0], 3. * p[1], 4. * p[2]]),
    );
    let p = opt
        .set_init_param(vec![1., 0., 0.])
        .set_lambda_init(0.)
        .set_max_iter(3)
        .optimize();
    for (&actual, expected) in p.iter().zip([4. - 9. / 32., 0.875, 1.75]) {
        assert!((actual - expected).abs() < 1e-14);
    }
}

#[test]
fn lm_permutations_preserve_parameter_order() {
    let mut opt = Optimizer::new(
        matrix(vec![0., 1., 2., 3., 20., -6., 1., 12.], 4, 2, Col),
        |_, p| Some(vec![10. * p[1], 3. * p[2], p[0], p[1] - 5. * p[2]]),
    );
    let p = opt
        .set_init_param(vec![0.; 3])
        .set_lambda_init(0.)
        .set_max_iter(1)
        .optimize();
    for (&actual, expected) in p.iter().zip([1., 2., -2.]) {
        assert!((actual - expected).abs() < 1e-12);
    }
    assert!(opt.get_error() < 1e-12);
}

// y = p[0] * t^2 + p[1] * t + p[2]
#[allow(clippy::ptr_arg)]
fn quadratic(x: &Vec<f64>, p: Vec<AD>) -> Option<Vec<AD>> {
    Some(
        x.iter()
            .map(|t| AD1(*t, 0f64))
            .map(|t| p[0] * t.powi(2) + p[1] * t + p[2])
            .collect(),
    )
}

// y = p[0] * exp(p[1] * t)
#[allow(clippy::ptr_arg)]
fn exp_decay(x: &Vec<f64>, p: Vec<AD>) -> Option<Vec<AD>> {
    Some(
        x.iter()
            .map(|t| AD1(*t, 0f64))
            .map(|t| p[0] * (p[1] * t).exp())
            .collect(),
    )
}

#[test]
#[allow(non_snake_case)]
fn test_LM_quadratic_recovers_parameters() {
    let x = seq(0, 10, 0.1);
    let y = x.fmap(|t| P_TRUE[0] * t.powi(2) + P_TRUE[1] * t + P_TRUE[2]);
    let data = hstack!(x, y);

    let mut opt = Optimizer::new(data, quadratic);
    let p = opt
        .set_init_param(vec![1f64, 1f64, 1f64])
        .set_max_iter(50)
        .set_method(LevenbergMarquardt)
        .set_lambda_init(1e-3)
        .set_lambda_max(1e+3)
        .optimize();

    for i in 0..3 {
        assert!((p[i] - P_TRUE[i]).abs() < 1e-9);
    }
}

#[test]
#[allow(non_snake_case)]
fn test_GD_quadratic_makes_progress() {
    let x = seq(0, 10, 0.1);
    let y = x.fmap(|t| P_TRUE[0] * t.powi(2) + P_TRUE[1] * t + P_TRUE[2]);
    let data = hstack!(x, y);
    let p_init = [1f64, 1f64, 1f64];

    let mut opt = Optimizer::new(data, quadratic);
    let p = opt
        .set_init_param(p_init.to_vec())
        .set_max_iter(1000)
        .set_method(GradientDescent)
        .set_lr(1e-6)
        .optimize();

    let init_total: f64 = (0..3).map(|i| (p_init[i] - P_TRUE[i]).abs()).sum();
    let final_total: f64 = (0..3).map(|i| (p[i] - P_TRUE[i]).abs()).sum();
    assert!(final_total < init_total);
    for i in [1usize, 2] {
        assert!((p[i] - P_TRUE[i]).abs() < (p_init[i] - P_TRUE[i]).abs());
    }
}

#[test]
#[allow(non_snake_case)]
fn test_LM_exponential_recovers_parameters() {
    let amp = 2.0_f64;
    let rate = -0.5_f64;
    let x = seq(0, 5, 0.05);
    let y = x.fmap(|t| amp * (rate * t).exp());
    let data = hstack!(x, y);

    let mut opt = Optimizer::new(data, exp_decay);
    let p = opt
        .set_init_param(vec![1.0_f64, -0.1_f64])
        .set_max_iter(100)
        .set_method(LevenbergMarquardt)
        .set_lambda_init(1e-3)
        .set_lambda_max(1e+3)
        .optimize();

    assert!((p[0] - amp).abs() < 1e-6);
    assert!((p[1] - rate).abs() < 1e-6);
}
