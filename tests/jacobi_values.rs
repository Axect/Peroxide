use peroxide::fuga::*;

/// Spectral norm through the full public Jacobi path (eigenvectors + sort),
/// i.e. the computation `Norm::L2` performed before the values-only path.
fn l2_via_eigen(m: &Matrix) -> f64 {
    let scale = m.as_slice().iter().fold(0f64, |s, x| s.max(x.abs()));
    let a = m.fmap(|x| x / scale);
    let gram = if a.nrow() < a.ncol() {
        &a * &a.t()
    } else {
        &a.t() * &a
    };
    let eig = eigen(&gram, Jacobi);
    scale * eig.eigenvalue.norm(Norm::LInf).sqrt()
}

/// Values-only path must agree exactly with the eigenvector path, and with
/// the analytic spectral norm, in both layouts.
fn check(m: &Matrix, expected: f64, tol: f64) {
    for a in [m.clone(), m.change_shape()] {
        let got = a.norm(Norm::L2);
        assert_eq!(got, l2_via_eigen(&a));
        let err = (got - expected).abs();
        assert!(err <= tol * expected, "{:e} != {:e}", got, expected);
    }
}

#[test]
fn jacobi_values_repeated_singular_values() {
    // Identity times 3: every singular value is 3
    check(&(eye(4) * 3f64), 3f64, 1e-15);
    // Rotation scaled by 2: orthogonal, singular values (2, 2)
    let (c, s) = (0.6, 0.8);
    let r = matrix(vec![2. * c, -2. * s, 2. * s, 2. * c], 2, 2, Row);
    check(&r, 2f64, 1e-14);
    // diag(5, -5, 1): repeated largest magnitude with opposite signs
    let d = matrix(vec![5., 0., 0., 0., -5., 0., 0., 0., 1.], 3, 3, Row);
    check(&d, 5f64, 1e-15);
}

#[test]
fn jacobi_values_non_diagonal() {
    // Symmetric [[2, 1], [1, 2]]: eigenvalues 3 and 1
    check(&ml_matrix("2 1;1 2"), 3f64, 1e-14);
    // Rectangular 2x3 with A A^T = [[14, 32], [32, 77]]
    let a = ml_matrix("1 2 3;4 5 6");
    let expected = ((91f64 + (91f64 * 91f64 - 4f64 * 54f64).sqrt()) / 2f64).sqrt();
    check(&a, expected, 1e-14);
    check(&a.t(), expected, 1e-14);
}

#[test]
fn jacobi_values_rank_deficient() {
    // Outer product u v^T has a single nonzero singular value |u| |v|
    let u = [1., -2., 2.];
    let v = [3., 0., -4., 0.];
    let data: Vec<f64> = u
        .iter()
        .flat_map(|x| v.iter().map(move |y| x * y))
        .collect();
    let m = matrix(data, 3, 4, Row);
    check(&m, 15f64, 1e-14);
    // Rank-one 5x5 of ones: singular value 5, others exactly zero
    check(&matrix(vec![1f64; 25], 5, 5, Col), 5f64, 1e-14);
}

#[test]
fn jacobi_values_extreme_scales() {
    let base = ml_matrix("1 -5;-3 2");
    let expected = ((39f64 + 845f64.sqrt()) / 2f64).sqrt();
    for scale in [1e300, 1e200, 1e-200, 1e-300] {
        let m = base.clone() * scale;
        check(&m, expected * scale, 1e-14);
    }
}

#[test]
fn jacobi_eigen_vectors_still_sorted_and_consistent() {
    let a = ml_matrix("4 1 -2;1 3 0;-2 0 1");
    let (values, vectors) = eigen(&a, Jacobi).extract();
    for w in values.windows(2) {
        assert!(w[0] >= w[1], "not descending: {:?}", values);
    }
    for (k, &lambda) in values.iter().enumerate() {
        let x = vectors.col(k);
        let ax = &a * &x;
        for i in 0..3 {
            assert!((ax[i] - lambda * x[i]).abs() <= 1e-12, "A v != lambda v");
        }
    }
}
