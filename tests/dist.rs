#![cfg(feature = "rand")]

use peroxide::c;
use peroxide::fuga::*;

#[test]
fn test_binomial() {
    let b = Binomial(100, 0.8);
    b.sample(10).print();
    assert!(nearly_eq(b.mean(), 80f64));
    assert!(nearly_eq(b.var(), 16f64));
}

// Reference values below cross-checked against scipy 1.17.1

#[test]
fn test_bernoulli_pdf_support() {
    let b = Bernoulli(0.3);
    assert!(nearly_eq(b.pdf(1.0), 0.3));
    assert!(nearly_eq(b.pdf(0.0), 0.7));
    // off-support values returned 1 - p before
    assert_eq!(b.pdf(-1.0), 0f64);
    assert_eq!(b.pdf(0.5), 0f64);
    assert_eq!(b.pdf(2.0), 0f64);
}

#[test]
fn test_studentt_cdf_negative_half() {
    let t3 = StudentT(3f64);
    // negative branch used cdf(-x) - 0.5 instead of 1 - cdf(-x)
    assert!(nearly_eq(t3.cdf(-5.0), 0.007696219036651147));
    assert!(nearly_eq(t3.cdf(-2.0), 0.06966298427942152));
    assert!(nearly_eq(t3.cdf(-1.0), 0.19550110947788524));
    assert!(nearly_eq(t3.cdf(-0.001), 0.49963244748473046));
    assert!(nearly_eq(t3.cdf(0.0), 0.5));
    assert!(nearly_eq(t3.cdf(1.0), 1.0 - t3.cdf(-1.0)));
    // StudentT(1) is Cauchy: cdf(-1) = 1/4 exactly
    assert!(nearly_eq(StudentT(1f64).cdf(-1.0), 0.25));
}

#[test]
fn test_binomial_pdf() {
    let b = Binomial(10, 0.3);
    assert!(nearly_eq(b.pdf(0.0), 0.0282475249));
    assert!(nearly_eq(b.pdf(3.0), 0.2668279320));
    assert!(nearly_eq(b.pdf(10.0), 5.9049e-6));
    // pdf(x) for x > n looped forever (C(n, n - r) usize underflow)
    assert_eq!(b.pdf(12.0), 0f64);
    assert_eq!(b.pdf(-1.0), 0f64);
    assert_eq!(b.pdf(5.5), 0f64);
    // C(30, 15) overflowed u64: pdf was 0.0131 in release, panic in debug
    assert!(nearly_eq(Binomial(30, 0.5).pdf(15.0), 0.14446444809436781));
    // far past u64 range
    assert!(nearly_eq(Binomial(100, 0.5).pdf(50.0), 0.07958923738717871));
    // degenerate p
    assert!(nearly_eq(Binomial(5, 0.0).pdf(0.0), 1.0));
    assert!(nearly_eq(Binomial(5, 1.0).pdf(5.0), 1.0));
}

#[test]
fn test_binomial_cdf_domain() {
    let b = Binomial(10, 0.3);
    assert!(nearly_eq(b.cdf(3.0), 0.6496107184));
    // k = n, k > n, k < 0 panicked in inc_beta before
    assert!(nearly_eq(b.cdf(10.0), 1.0));
    assert!(nearly_eq(b.cdf(11.0), 1.0));
    assert_eq!(b.cdf(-1.0), 0f64);
    // fractional k floors (was interpolated)
    assert!(nearly_eq(b.cdf(5.5), 0.9526510126));
    assert!(nearly_eq(Binomial(100, 0.5).cdf(50.0), 0.5397946186935891));
}

#[test]
fn test_beta_gamma_lognormal_off_support() {
    let b = Beta(2.0, 5.0);
    let g = Gamma(2.0, 1.0);
    let l = LogNormal(0.0, 1.0);

    // pdf was negative or positive, cdf panicked
    for x in [-3.0, -1.0, -0.5] {
        assert_eq!(b.pdf(x), 0f64);
        assert_eq!(b.cdf(x), 0f64);
        assert_eq!(g.pdf(x), 0f64);
        assert_eq!(g.cdf(x), 0f64);
        assert_eq!(l.pdf(x), 0f64);
        assert_eq!(l.cdf(x), 0f64);
    }
    for x in [1.5, 3.0] {
        assert_eq!(b.pdf(x), 0f64);
        assert_eq!(b.cdf(x), 1f64);
    }

    // The ends of the support
    assert!(nearly_eq(Beta(1.0, 3.0).pdf(0.0), 3f64));
    assert!(nearly_eq(Beta(3.0, 1.0).pdf(1.0), 3f64));
    assert_eq!(Beta(0.5, 3.0).pdf(0.0), f64::INFINITY);
    assert!(nearly_eq(Gamma(1.0, 2.0).pdf(0.0), 2f64));
    assert_eq!(Gamma(0.5, 2.0).pdf(0.0), f64::INFINITY);
}

#[test]
fn gamma_cdf_preserves_deep_lower_tail() {
    let p = Gamma(1000., 0.5).cdf(500.);
    assert!((p / 7.699989995931592e-279 - 1.).abs() < 1e-12);
}

#[test]
fn test_beta_gamma_pdf_large_parameters() {
    // Reference values from scipy.stats. Gamma was inf or NaN, Beta was inf.
    assert!(nearly_eq(Gamma(150.0, 1.0).pdf(150.0), 0.03255540945683455));
    assert!(nearly_eq(Gamma(172.0, 1.0).pdf(160.0), 0.02106792794873016));
    assert!(nearly_eq(Gamma(100.0, 3.0).pdf(30.0), 0.07773608475047353));
    assert!(nearly_eq(
        Gamma(1000.0, 1.0).pdf(1000.0),
        0.012614611348719664
    ));
    assert!(nearly_eq(Beta(1000.0, 1000.0).pdf(0.5), 35.678022291708636));
    assert!(nearly_eq(Beta(600.0, 400.0).pdf(0.61), 21.06219818079109));
}

#[test]
fn test_dirichlet() {
    let dir = MVDist::Dirichlet(vec![1.0, 2.0, 3.0]);
    dir.sample(10).print();

    let m = dir.mean();
    assert!(nearly_eq(m[0], 1.0 / 6.0));
    assert!(nearly_eq(m[1], 1.0 / 3.0));
    assert!(nearly_eq(m[2], 0.5));

    let v = dir.var();
    assert!(nearly_eq(v[0], 5.0 / 252.0)); // 1 * 5 / (36 * 7)
    assert!(nearly_eq(v[1], 8.0 / 252.0)); // 2 * 4 / (36 * 7)
    assert!(nearly_eq(v[2], 9.0 / 252.0)); // 3 * 3 / (36 * 7)

    let pdf_val = dir.pdf(&[0.33333, 0.33333, 0.33333]);
    assert!(nearly_eq(pdf_val, 2.222155556222205));
}

#[test]
fn test_wishart() {
    #[cfg(feature = "O3")]
    {
        // Define Scale Matrix V:
        // [ 1.0  0.5 ]
        // [ 0.5  1.0 ]
        let scale = matrix(c!(1.0, 0.5, 0.5, 1.0), 2, 2, Row);

        // Wishart with 5 degrees of freedom
        let w = MatDist::Wishart(5.0, scale);

        // Test Sampling
        let samples = w.sample(10);
        samples.print();
        assert_eq!(samples.len(), 10);
        assert_eq!(samples[0].nrow(), 2);
        assert_eq!(samples[0].ncol(), 2);

        // Test Mean (E[X] = df * V)
        let m = w.mean();
        assert!(nearly_eq(m[(0, 0)], 5.0));
        assert!(nearly_eq(m[(0, 1)], 2.5));
        assert!(nearly_eq(m[(1, 0)], 2.5));
        assert!(nearly_eq(m[(1, 1)], 5.0));

        // Test Variance (Element-wise: Var(X_ij) = df * (V_ij^2 + V_ii * V_jj))
        let v = w.var();
        assert!(nearly_eq(v[(0, 0)], 10.0)); // 5 * (1^2 + 1*1)
        assert!(nearly_eq(v[(0, 1)], 6.25)); // 5 * (0.5^2 + 1*1) = 5 * 1.25
        assert!(nearly_eq(v[(1, 0)], 6.25));
        assert!(nearly_eq(v[(1, 1)], 10.0));

        // Test Covariance (Vectorized 4x4 matrix)
        // Cov(X_ij, X_kl) = df * (V_ik * V_jl + V_il * V_jk)
        let cov = w.cov();
        assert_eq!(cov.nrow(), 4);
        assert_eq!(cov.ncol(), 4);

        // Cov(X_00, X_00) -> mapped to index (0, 0)
        assert!(nearly_eq(cov[(0, 0)], 10.0));

        // Cov(X_00, X_11) -> mapped to index (0, 3)
        // 5 * (V_01 * V_01 + V_01 * V_01) = 5 * (0.25 + 0.25) = 2.5
        assert!(nearly_eq(cov[(0, 3)], 2.5));

        // Cov(X_01, X_01) -> mapped to index (1, 1)
        // 5 * (V_00 * V_11 + V_01 * V_10) = 5 * (1 + 0.25) = 6.25
        assert!(nearly_eq(cov[(1, 1)], 6.25));

        // Cov(X_01, X_10) -> mapped to index (1, 2)
        // 5 * (V_01 * V_10 + V_00 * V_11) = 5 * (0.25 + 1.0) = 6.25
        assert!(nearly_eq(cov[(1, 2)], 6.25));

        // 5. Test PDF against an exact closed-form calculation
        // Let test_x = [ 2.0  0.0 ]
        //              [ 0.0  2.0 ]
        let test_x = matrix(c!(2.0, 0.0, 0.0, 2.0), 2, 2, Row);
        let pdf_val = w.pdf(&test_x);

        // Exact closed-form math for this specific test case:
        // Numerator:   |X|^1 * exp(-0.5 * tr(V^-1 * X)) = 4 * exp(-8/3)
        // Denominator: 2^5 * |V|^2.5 * Gamma_2(2.5) = 32 * (0.75)^2.5 * (0.75 * pi)
        // Which simplifies cleanly to: 16 * exp(-8/3) / (27 * sqrt(3) * pi)
        let expected_pdf =
            16.0 * (-8.0f64 / 3.0).exp() / (27.0 * 3.0f64.sqrt() * std::f64::consts::PI);

        assert!(nearly_eq(pdf_val, expected_pdf));
    }
}

#[test]
fn test_wishart_1d_chi_square() {
    #[cfg(feature = "O3")]
    {
        let df = 5.0;
        let scale = matrix(c!(1.0), 1, 1, Row);
        let w = MatDist::Wishart(df, scale);

        // A Chi-Square(df) distribution has Mean = df, Variance = 2*df
        let m = w.mean();
        let v = w.var();

        assert!(nearly_eq(m[(0, 0)], df));
        assert!(nearly_eq(v[(0, 0)], 2.0 * df));

        // Check PDF Convergence
        let x_val = 3.0;
        let test_x = matrix(c!(x_val), 1, 1, Row);
        let wishart_pdf = w.pdf(&test_x);

        let chi_pdf = (x_val.powf(df / 2.0 - 1.0) * (-x_val / 2.0).exp())
            / (2.0f64.powf(df / 2.0) * gamma(df / 2.0));

        assert!(nearly_eq(wishart_pdf, chi_pdf));
    }
}

#[test]
fn test_wishart_support_and_invalid_inputs() {
    let scale = matrix(c!(1.0, 0.5, 0.5, 1.0), 2, 2, Row);
    let w = MatDist::Wishart(5.0, scale);

    // x = -I (Negative Definite) -> ln_pdf should be -inf, pdf should be 0
    let test_x_neg = matrix(c!(-1.0, 0.0, 0.0, -1.0), 2, 2, Row);
    assert_eq!(w.ln_pdf(&test_x_neg), std::f64::NEG_INFINITY);
    assert_eq!(w.pdf(&test_x_neg), 0.0);

    // x = Asymmetric -> ln_pdf should be -inf
    let test_x_asym = matrix(c!(1.0, 0.8, 0.2, 1.0), 2, 2, Row);
    assert_eq!(w.ln_pdf(&test_x_asym), std::f64::NEG_INFINITY);
}

#[test]
#[should_panic]
fn test_wishart_invalid_df_panic() {
    // df = 0.5, but p = 2. This is invalid and should panic
    let scale = matrix(c!(1.0, 0.0, 0.0, 1.0), 2, 2, Row);
    let w = MatDist::Wishart(0.5, scale);

    // We only need a valid SPD matrix to pass the bounds check and trigger the df panic
    let test_x = matrix(c!(1.0, 0.0, 0.0, 1.0), 2, 2, Row);
    w.ln_pdf(&test_x);
}

#[test]
fn test_wishart_reproducibility() {
    #[cfg(feature = "O3")]
    {
        let mut rng1 = smallrng_from_seed(42);
        let mut rng2 = smallrng_from_seed(42);

        let scale = matrix(c!(1.0, 0.5, 0.5, 1.0), 2, 2, Row);
        let w = MatDist::Wishart(5.0, scale);

        let s1 = w.sample_with_rng(&mut rng1, 1);
        let s2 = w.sample_with_rng(&mut rng2, 1);

        for i in 0..2 {
            for j in 0..2 {
                assert_eq!(s1[0][(i, j)], s2[0][(i, j)]);
            }
        }
    }
}

#[test]
fn test_wishart_empirical_convergence() {
    #[cfg(feature = "O3")]
    {
        let mut rng = smallrng_from_seed(42);
        let scale = matrix(c!(1.0, 0.5, 0.5, 1.0), 2, 2, Row);
        let w = MatDist::Wishart(5.0, scale);

        let n_samples = 20_000;
        let samples = w.sample_with_rng(&mut rng, n_samples);

        let p = 2;
        let p_sq = p * p;
        let n_f64 = n_samples as f64;

        let mut emp_mean = zeros(p, p);
        for s in &samples {
            emp_mean = &emp_mean + s;
        }

        for i in 0..p {
            for j in 0..p {
                emp_mean[(i, j)] /= n_f64;
            }
        }

        let mut emp_cov = zeros(p_sq, p_sq);
        for s in &samples {
            for i in 0..p {
                for j in 0..p {
                    for k in 0..p {
                        for l in 0..p {
                            let row_idx = i * p + j;
                            let col_idx = k * p + l;

                            let diff1 = s[(i, j)] - emp_mean[(i, j)];
                            let diff2 = s[(k, l)] - emp_mean[(k, l)];

                            emp_cov[(row_idx, col_idx)] += diff1 * diff2;
                        }
                    }
                }
            }
        }

        for i in 0..p_sq {
            for j in 0..p_sq {
                emp_cov[(i, j)] /= n_f64 - 1.0;
            }
        }

        let theo_mean = w.mean();
        let theo_cov = w.cov();

        // Ensure empirical mean is within a small epsilon of theoretical mean
        for i in 0..p {
            for j in 0..p {
                assert!(
                    (emp_mean[(i, j)] - theo_mean[(i, j)]).abs() < 0.1,
                    "Mean failed to converge at ({}, {})",
                    i,
                    j
                );
            }
        }

        // We have a slightly higher epsilon as covariance uses higher moments
        for i in 0..p_sq {
            for j in 0..p_sq {
                assert!(
                    (emp_cov[(i, j)] - theo_cov[(i, j)]).abs() < 0.5,
                    "Covariance failed to converge at ({}, {})",
                    i,
                    j
                );
            }
        }
    }
}

#[test]
fn student_t_lower_tail() {
    // Reference: scipy.stats.t.cdf
    for (nu, x, expected) in [
        (3f64, -1000f64, 1.102653821288296e-9),
        (10f64, -20f64, 1.0730311586021261e-9),
        (30f64, -20f64, 3.3745418328856447e-19),
        (30f64, -50f64, 9.357708829611355e-31),
        (1000f64, -20f64, 2.0311442497624087e-75),
    ] {
        let p = StudentT(nu).cdf(x);
        assert!((p / expected - 1f64).abs() < 1e-9, "nu={nu}, x={x}: {p}");
    }
    assert!(StudentT(3f64).cdf(f64::NAN).is_nan());
}

#[test]
fn student_t_centre_and_far_tail() {
    // Reference: mpmath at 50 digits
    let rel = |p: f64, e: f64| (p / e - 1f64).abs();
    // nu / (x^2 + nu) rounded to 1 near the centre: cdf(1e-10) was exactly 0.5
    let t3 = StudentT(3f64);
    assert!(t3.cdf(1e-10) > 0.5);
    assert!(rel(t3.cdf(1e-10) - 0.5, 3.675525969478613e-11) < 1e-6);
    // was 0.4996010622983, a relative error of 9e-9
    assert!(rel(StudentT(1e6).cdf(-1e-3), 0.49960105788582454) < 1e-9);
    // The centre branch must not swallow a small lower tail at large nu
    assert!(rel(StudentT(1e4).cdf(-10.0), 9.8164037143319145e-24) < 1e-9);
    // x^2 overflowed: the heavy tails were 0
    assert!(rel(StudentT(0.5).pdf(-1e200), 1.6035048770711146e-301) < 1e-9);
    assert!(rel(StudentT(0.5).cdf(-1e200), 3.2070097541422291e-101) < 1e-9);
    assert!(rel(StudentT(0.01).cdf(-1e200), 0.0048526328575587) < 1e-9);
    assert_eq!(t3.cdf(f64::INFINITY), 1f64);
    assert_eq!(t3.cdf(f64::NEG_INFINITY), 0f64);
    assert_eq!(t3.pdf(f64::INFINITY), 0f64);
}

#[test]
fn student_t_small_nu_and_branch_boundaries() {
    // For tiny nu, x^2 / (x^2 + nu) rounds to 1 even with |x| < 1, and the
    // centre branch collapsed the cdf to 0 or 1. |F(0.5) - 0.5| <= sqrt(nu) / 4
    let d = StudentT(2f64.powi(-60));
    for x in [-0.5, 0.5] {
        assert!((d.cdf(x) - 0.5).abs() < 1e-9, "x={x}: {}", d.cdf(x));
    }
    // Far tail with tiny nu, where beta(nu / 2, 1/2) overflows
    let d = StudentT(1e-310);
    for x in [-1e10, 1e10] {
        assert!((d.cdf(x) - 0.5).abs() < 1e-9, "x={x}: {}", d.cdf(x));
    }
    // inc_beta(a, 1/2, z) returned 0 for a below about 1e-17 and lost digits
    // for small a; pdf was inf * 0 = NaN. Reference: mpmath at 60 digits
    let rel = |p: f64, e: f64| (p / e - 1f64).abs();
    for (nu, x, cdf, pdf) in [
        (2f64.powi(-60), -2f64.powi(-29), 0.5, 2.08250058582033e-10),
        (
            2f64.powi(-60),
            -0.5,
            0.49999999999999999,
            8.6736173798840353e-19,
        ),
        (
            2f64.powi(-60),
            -1e100,
            0.49999999999999989,
            4.3368086899420167e-119,
        ),
        (1e-4, -0.5, 0.49976979155941638, 9.9933972516420009e-5),
        (1e-4, -3.0, 0.49968025771309742, 1.6655916053200248e-5),
        (1e-4, -1e30, 0.49629500373592288, 4.962950037359229e-35),
        (1e-3, -10.0, 0.49678577499236648, 4.9678328984079104e-5),
        (2e-3, -10.0, 0.49393486600394671, 9.8785984359014496e-5),
    ] {
        let d = StudentT(nu);
        assert!(rel(d.cdf(x), cdf) < 1e-10, "nu={nu}, x={x}: {}", d.cdf(x));
        assert!(rel(d.cdf(-x), 1f64 - cdf) < 1e-10, "nu={nu}, x={}", -x);
        assert!(rel(d.pdf(x), pdf) < 1e-9, "nu={nu}, x={x}: {}", d.pdf(x));
    }
    // The cdf stays continuous and increasing across the branch switches at
    // |x| = 1 and x^2 = nu, to the 1e-9 accuracy floor of inc_beta (which
    // itself jumps by 7e-12 at its own switch, nu = 1 and x = -1)
    for nu in [0.25, 1f64, 3.0, 1e4, 1e6] {
        let d = StudentT(nu);
        let mut points = vec![];
        for c in [1f64, nu.sqrt()] {
            for s in [-1f64, 1f64] {
                let x = s * c;
                points.extend([x.next_down(), x, x.next_up()]);
            }
        }
        points.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let cdfs: Vec<f64> = points.iter().map(|&x| d.cdf(x)).collect();
        for (i, w) in cdfs.windows(2).enumerate() {
            assert!(w[0] <= w[1] * (1f64 + 1e-9), "nu={nu}, x={}", points[i]);
            if w[0] > 0f64
                && points[i + 1] - points[i] <= 4f64 * f64::EPSILON * points[i].abs().max(1f64)
            {
                assert!(
                    (w[1] / w[0] - 1f64).abs() < 1e-9,
                    "nu={nu}, x={}",
                    points[i]
                );
            }
        }
    }
}

#[test]
fn student_t_pdf_large_nu() {
    // ln Γ(a) - ln Γ(a + 1/2) cancelled: pdf(0) fell like nu^(-1/2) from 2^53.
    // Reference: mpmath at 50 digits
    let rel = |p: f64, e: f64| (p / e - 1f64).abs();
    let phi0 = 1f64 / (2f64 * std::f64::consts::PI).sqrt();
    let d = StudentT(2f64.powi(56));
    assert!(rel(d.pdf(0.0), phi0) < 1e-12, "{}", d.pdf(0.0));
    assert!(
        rel(d.pdf(1.0), phi0 * (-0.5f64).exp()) < 1e-12,
        "{}",
        d.pdf(1.0)
    );
    for (nu, x, pdf) in [
        (40f64, 0.0, 0.3964569246993439),
        (40f64, 2.0, 0.05618830899970124),
        (1e3, -3.0, 0.0045006246101398956),
        (1e8, 1.0, 0.24197072330928973),
    ] {
        let p = StudentT(nu).pdf(x);
        assert!(rel(p, pdf) < 1e-12, "nu={}, x={}: {}", nu, x, p);
    }
}

#[test]
fn student_t_invalid_and_infinite_dof() {
    // nu < 0 sent NaN into the series tail, whose loop never ended
    for nu in [-1f64, 0f64, -1e-4, f64::NAN, f64::NEG_INFINITY] {
        let d = StudentT(nu);
        for x in [-2f64, -0.5, 0.0, 0.5, 2.0, 1e300] {
            assert!(d.cdf(x).is_nan(), "nu={nu}, x={x}: {}", d.cdf(x));
            assert!(d.pdf(x).is_nan(), "nu={nu}, x={x}: {}", d.pdf(x));
        }
    }
    // nu = inf is the standard normal limit for both pdf and cdf
    let d = StudentT(f64::INFINITY);
    for x in [-3f64, -0.5, 0.0, 1.0, 5.0] {
        assert_eq!(d.cdf(x), Normal(0.0, 1.0).cdf(x));
        assert_eq!(d.pdf(x), Normal(0.0, 1.0).pdf(x));
    }
}

#[test]
fn student_t_cdf_large_nu() {
    // inc_beta lost about 1e-15 nu; at nu = 2^56 cdf(1) was 0.5.
    // Reference: mpmath at 60 digits
    let rel = |p: f64, e: f64| (p / e - 1f64).abs();
    let d = StudentT(2f64.powi(56));
    assert!(
        rel(d.cdf(1.0), 0.8413447460685429) < 1e-14,
        "{}",
        d.cdf(1.0)
    );
    assert!(
        rel(d.cdf(-1.0), 0.15865525393145705) < 1e-14,
        "{}",
        d.cdf(-1.0)
    );
    for (nu, x, cdf) in [
        (1e6, -1.0, 0.15865537491678906),
        (1e8, -20.0, 2.7547312883288967e-89),
        (1e8, 3.0, 0.99865010163598125),
        (1e12, -5.0, 2.866515719275123e-7),
    ] {
        let p = StudentT(nu).cdf(x);
        assert!(rel(p, cdf) < 1e-11, "nu={}, x={}: {}", nu, x, p);
    }
    // Around the switch to the normal limit the cdf stays within 2e-9 of the
    // reference (3e6 is next to the switch for x = -30, 3e4 for |x| = 1)
    for (nu, x, cdf) in [
        (3e6, -30.0, 5.2500670839651124e-198),
        (3e6, -37.0, 6.6946114340796347e-300),
        (3e4, -1.0, 0.15865928674325847),
        (3e4, 1.0, 0.84134071325674153),
    ] {
        let p = StudentT(nu).cdf(x);
        assert!(rel(p, cdf) < 3e-9, "nu={}, x={}: {}", nu, x, p);
    }
}

#[test]
fn pdf_vec_cdf_vec_match_scalar() {
    // pdf_vec hoists the normalizing constants; the values must stay bit for bit
    // those of pdf, on and off the support and for non-finite points
    let xs = [
        f64::NEG_INFINITY,
        -1e300,
        -3.0,
        -1.0,
        -0.0,
        0.0,
        5e-324,
        0.25,
        1.0,
        2.0,
        7.0,
        1e300,
        f64::INFINITY,
        f64::NAN,
    ];
    let same = |a: &[f64], b: &[f64]| {
        a.len() == b.len()
            && a.iter()
                .zip(b)
                .all(|(p, q)| p.to_bits() == q.to_bits() || (p.is_nan() && q.is_nan()))
    };
    for d in [
        Uniform(0.0, 2.0),
        Binomial(10, 0.3),
        Binomial(5, 0.0),
        Normal(1.0, 2.0),
        Beta(0.5, 3.0),
        Beta(1.0, 1.0),
        Gamma(3.0, 0.5),
        Gamma(0.5, 2.0),
        LogNormal(0.0, 1.0),
    ] {
        let pdf: Vec<f64> = xs.iter().map(|&x| d.pdf(x)).collect();
        let cdf: Vec<f64> = xs.iter().map(|&x| d.cdf(x)).collect();
        assert!(same(&d.pdf_vec(&xs), &pdf), "{:?}", d);
        assert!(same(&d.cdf_vec(&xs), &cdf), "{:?}", d);
    }
    for d in [
        Bernoulli(0.3),
        StudentT(3.0),
        StudentT(1e-4),
        StudentT(2f64.powi(56)),
        StudentT(f64::INFINITY),
        StudentT(-1.0),
    ] {
        let pdf: Vec<f64> = xs.iter().map(|&x| d.pdf(x)).collect();
        let cdf: Vec<f64> = xs.iter().map(|&x| d.cdf(x)).collect();
        assert!(same(&d.pdf_vec(&xs), &pdf), "{:?}", d);
        assert!(same(&d.cdf_vec(&xs), &cdf), "{:?}", d);
    }
    assert!(Normal(0.0, 1.0).pdf_vec(&[]).is_empty());
}

#[test]
fn normal_lognormal_lower_tail() {
    // Reference: mpmath at 50 digits. 0.5 (1 + erf) rounded these to 0
    let rel = |p: f64, e: f64| (p / e - 1f64).abs();
    assert!(rel(Normal(0.0, 1.0).cdf(-10.0), 7.619853024160527e-24) < 1e-12);
    assert!(rel(Normal(3.0, 2.0).cdf(-40.0), 7.7843970771826338e-103) < 1e-12);
    assert!(rel(LogNormal(0.0, 1.0).cdf(1e-10), 1.2841756306435297e-117) < 1e-12);
    assert_eq!(Normal(0.0, 1.0).cdf(40.0), 1f64);
}

#[test]
fn lognormal_gamma_pdf_extreme_arguments() {
    // 1 / x overflowed to inf and gave inf * 0 = NaN
    assert_eq!(LogNormal(0.0, 1.0).pdf(5e-324), 0f64);
    // exp(-ln x) overflowed before the division by sigma
    let x = f64::from_bits(1);
    let p = LogNormal(x.ln(), 1e30).pdf(x);
    let expected = (-x.ln() - 1e30f64.ln() - 0.5 * (2f64 * std::f64::consts::PI).ln()).exp();
    assert!(
        p.is_finite() && (p / expected - 1f64).abs() < 1e-12,
        "{}",
        p
    );
    assert!(nearly_eq(LogNormal(0.0, 1.0).pdf(1.0), 0.3989422804014327));
    // x = inf gave inf - inf
    assert_eq!(Gamma(3.0, 2.0).pdf(f64::INFINITY), 0f64);
    assert_eq!(Gamma(0.5, 2.0).pdf(f64::INFINITY), 0f64);
}

#[test]
fn one_dim_dist_nan_propagates() {
    // Binomial, Beta and Gamma cdf panicked in inc_beta / inc_gamma;
    // Uniform and Bernoulli returned 0 or 1
    for d in [
        Uniform(0.0, 2.0),
        Binomial(10, 0.3),
        Normal(0.0, 1.0),
        Beta(2.0, 3.0),
        // x_ln_y ignores x for a = 1 or b = 1
        Beta(1.0, 1.0),
        Beta(1.0, 3.0),
        Gamma(2.0, 1.0),
        Gamma(1.0, 2.0),
        LogNormal(0.0, 1.0),
    ] {
        assert!(d.pdf(f64::NAN).is_nan(), "{:?}", d);
        assert!(d.cdf(f64::NAN).is_nan(), "{:?}", d);
    }
    for d in [Bernoulli(0.3), StudentT(3.0)] {
        assert!(d.pdf(f64::NAN).is_nan(), "{:?}", d);
        assert!(d.cdf(f64::NAN).is_nan(), "{:?}", d);
    }
}

#[test]
fn student_t_undefined_moments() {
    // The mean needs nu > 1, and the variance is infinite for 1 < nu <= 2
    assert!(StudentT(1f64).mean().is_nan());
    assert!(StudentT(1f64).var().is_nan());
    assert_eq!(StudentT(1.5).mean(), 0f64);
    assert_eq!(StudentT(1.5).var(), f64::INFINITY);
    assert_eq!(StudentT(2f64).sd(), f64::INFINITY);
    assert_eq!(StudentT(3f64).var(), 3f64);
}
