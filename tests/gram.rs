use peroxide::fuga::*;

#[test]
fn rank_one_spectral_norm_in_both_orientations() {
    for s in [1., 1e200, 1e-200] {
        // Outer product of [3,-4] and a length-64 sign vector.
        let data = (0..128)
            .map(|i| s * if i < 64 { 3. } else { -4. } * if i % 2 == 0 { 1. } else { -1. })
            .collect::<Vec<_>>();
        let a = matrix(data, 2, 64, Row);
        for m in [&a, &a.change_shape(), &a.t(), &a.t().change_shape()] {
            assert!((m.norm(Norm::L2) / s - 40.).abs() < 1e-11);
        }
    }
}

#[test]
fn non_diagonal_gram() {
    let a = ml_matrix("1 2 3 4;4 3 2 1");
    assert!((a.norm(Norm::L2) - 50f64.sqrt()).abs() < 1e-13);
}

#[test]
fn repeated_largest_singular_value() {
    let a = ml_matrix("3 4 0 0 0;0 0 4 3 0;0 0 0 0 1");
    assert!((a.norm(Norm::L2) - 5.).abs() < 1e-13);
    assert_eq!(zeros(0, 4).norm(Norm::L2), 0.);
}
