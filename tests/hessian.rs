extern crate peroxide;
use peroxide::fuga::*;

fn assert_close(h: &Matrix, expected: &[Vec<f64>], tol: f64) {
    for (i, row) in expected.iter().enumerate() {
        for (j, e) in row.iter().enumerate() {
            let diff = (h[(i, j)] - e).abs();
            assert!(diff <= tol, "({}, {}): {} != {}", i, j, h[(i, j)], e);
        }
    }
}

#[test]
fn test_hessian_rosenbrock() {
    let (x, y) = (-1.2, 1f64);
    let h = hessian(
        |v: &Vec<AD>| (1f64 - v[0]).powi(2) + 100f64 * (v[1] - v[0].powi(2)).powi(2),
        &[x, y],
    );
    let expected = [
        vec![2f64 - 400f64 * (y - 3f64 * x * x), -400f64 * x],
        vec![-400f64 * x, 200f64],
    ];
    assert_close(&h, &expected, 1e-11);
}

/// f = exp(x y) + sin(x) z^2 + x / z, with every cross term different from the others
#[test]
fn test_hessian_transcendental() {
    let (x, y, z) = (0.7, -0.4, 1.3);
    let h = hessian(
        |v: &Vec<AD>| (v[0] * v[1]).exp() + v[0].sin() * v[2].powi(2) + v[0] / v[2],
        &[x, y, z],
    );
    let exy = (x * y).exp();
    let xy = (1f64 + x * y) * exy;
    let xz = 2f64 * z * x.cos() - 1f64 / (z * z);
    let expected = [
        vec![y * y * exy - x.sin() * z * z, xy, xz],
        vec![xy, x * x * exy, 0f64],
        vec![xz, 0f64, 2f64 * x.sin() + 2f64 * x / z.powi(3)],
    ];
    assert_close(&h, &expected, 1e-14);
}

#[test]
fn test_hessian_quadratic_form() {
    // The Hessian of x^T A x is A + A^T
    let n = 6;
    let a = |i: usize, j: usize| ((3 * i + 5 * j) % 7) as f64 - 3f64;
    let h = hessian(
        |v: &Vec<AD>| {
            let mut s = AD0(0f64);
            for i in 0..n {
                for j in 0..n {
                    s = s + a(i, j) * v[i] * v[j];
                }
            }
            s
        },
        &[1f64, -2f64, 0f64, 0.5, 3f64, -1f64],
    );
    let expected: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| a(i, j) + a(j, i)).collect())
        .collect();
    assert_close(&h, &expected, 1e-13);
}

#[test]
fn test_hessian_large_cross_term() {
    // The second derivative along e_0 + e_1 is 2e308, which overflows
    let h = hessian(|v: &Vec<AD>| v[0] * v[1] * 1e308, &[0f64, 0f64]);
    assert_close(&h, &[vec![0f64, 1e308], vec![1e308, 0f64]], 0f64);
}

#[test]
fn overflowing_diagonal_does_not_contaminate_mixed_derivatives() {
    let h = hessian(|v| v[0] * v[0] * 1e308 + v[1] * v[1], &[0., 0.]);
    assert_eq!(h[(0, 0)], f64::INFINITY);
    assert_eq!(h[(1, 1)], 2.);
    assert_eq!(h[(0, 1)], 0.);
    assert_eq!(h[(1, 0)], 0.);
    let h = hessian(
        |v| (v[0] * v[0] - v[1] * v[1] + v[0] * v[1]) * 1e308,
        &[0., 0.],
    );
    assert_eq!(h[(1, 0)], 1e308);
    assert_eq!(h[(0, 1)], 1e308);
}

#[test]
fn negative_power_keeps_the_primal_independent_of_the_seed() {
    let a = 0.625;
    let seed = 2f64.powi(-600);
    let unseeded = AD0(a).powi(-3);
    let seeded = AD1(a, seed).powi(-3);
    assert_eq!(unseeded.value().to_bits(), seeded.value().to_bits());
    let h = hessian(
        |v| ((a + v[0] * seed).powi(-3) - 4.096) * v[1].powi(2) * 2f64.powi(50),
        &[0., 0.],
    );
    assert_eq!(h[(0, 1)], 0.);
    assert_eq!(h[(1, 0)], 0.);
}

#[test]
fn test_hessian_degenerate() {
    let one = hessian(|v: &Vec<AD>| v[0].powi(3), &[2f64]);
    assert_close(&one, &[vec![12f64]], 0f64);

    let linear = hessian(|v: &Vec<AD>| 2f64 * v[0] - v[1], &[1f64, 5f64]);
    assert_close(&linear, &[vec![0f64; 2], vec![0f64; 2]], 0f64);

    let constant = hessian(|_: &Vec<AD>| AD0(3f64), &[1f64, 5f64]);
    assert_close(&constant, &[vec![0f64; 2], vec![0f64; 2]], 0f64);
}
