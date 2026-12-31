//! Numerical algorithms: ODE solvers, quadrature, interpolation, splines, root finding, optimization, and eigenvalue computation

pub mod eigen;
pub(crate) mod expm;
pub mod integral;
pub mod interp;
pub mod newton;
pub mod ode;
pub mod optimize;
mod qags;
pub mod root;
pub mod signal;
pub mod spline;
pub mod utils;
