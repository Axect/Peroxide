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
