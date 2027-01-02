use crate::numerical::utils::jacobian;
use crate::structure::ad::*;
use crate::traits::{
    math::{Norm, Normed},
    matrix::LinearAlgebra,
};

/// Newton-Raphson Method
pub fn newton<F: Fn(&Vec<AD>) -> Vec<AD> + Copy>(init_cond: Vec<f64>, f: F, rtol: f64) -> Vec<f64> {
    let mut xs = init_cond;
    let mut xs_ad = Vec::new();

    loop {
        let pinv_j = jacobian(f, &xs).pseudo_inv();
        xs_ad.clear();
        xs_ad.extend(xs.iter().copied().map(AD::from));
        let fx: Vec<f64> = f(&xs_ad).into_iter().map(f64::from).collect();
        let mut delta = pinv_j * fx;

        // Measure the change in the rounded iterates, not the correction.
        for (x, d) in xs.iter_mut().zip(&mut delta) {
            let prev = *x;
            *x = prev - *d;
            *d = *x - prev;
        }

        if delta.norm(Norm::L2) >= rtol {
            continue;
        }
        return xs;
    }
}
