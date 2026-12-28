extern crate peroxide;
#[allow(unused_imports)]
use peroxide::fuga::*;

#[cfg(feature = "nc")]
#[test]
fn test_inverse() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "inv"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let b_vec: Vec<f64> = df["inv"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Matrix = matrix(b_vec, i, i, Col);
        let c = a.inv();
        assert_eq!(b, c);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_matmul() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "mm"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let b_vec: Vec<f64> = df["mm"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Matrix = matrix(b_vec, i, i, Col);
        let c = &a * &a;
        assert_eq!(b, c);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_matvecmul() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "v", "mv"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Vec<f64> = df["v"].to_vec();
        let c: Vec<f64> = df["mv"].to_vec();
        let d = &a * &b;
        assert!(eq_vec(&c, &d, 1e-8));
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_det() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "det"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: f64 = df["det"].at(0).unwrap();
        let c = a.det();
        assert!((b - c).abs() <= 1e-10);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_pinv() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["pm", "pinv"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["pm"].to_vec();
        let b_vec: Vec<f64> = df["pinv"].to_vec();
        let a: Matrix = matrix(a_vec, i + 1, i - 1, Col);
        let b: Matrix = matrix(b_vec, i - 1, i + 1, Col);
        let c = a.pseudo_inv();
        assert_eq!(b, c);
    }
}

#[cfg(feature = "nc")]
#[test]
fn test_solve() {
    for i in 5..21 {
        let df = DataFrame::read_nc_by_header(
            &format!("test_data/rand_mat/randmat_{}.nc", i),
            vec!["m", "v", "sol"],
        )
        .unwrap();
        let a_vec: Vec<f64> = df["m"].to_vec();
        let a: Matrix = matrix(a_vec, i, i, Col);
        let b: Vec<f64> = df["v"].to_vec();
        let x: Vec<f64> = df["sol"].to_vec();
        let c = a.solve(&b, LU);
        let d = a.solve(&b, WAZ);
        x.print();
        c.print();
        d.print();
        assert!(eq_vec(&x, &c, 1e-6));
        assert!(eq_vec(&x, &d, 1e-6));
    }
}

#[test]
fn test_solve_mat() {
    // Complete pivoting swaps the columns 0 and 1, and then 1 and 2
    let a = ml_matrix("1 9 2;3 1 8;4 2 1");
    let x = ml_matrix("1 -2;3 4;-5 6");
    let b = &a * &x;
    for a in [a.clone(), a.change_shape()] {
        for sk in [LU, WAZ] {
            assert_eq!(a.solve_mat(&b, sk), x);
        }
    }

    for n in 1..=10 {
        let a = svd_sample(n, n, Row);
        let x = svd_sample(n, 3, Col);
        let diff = a.solve_mat(&(&a * &x), LU) - x;
        assert!(diff.norm(Norm::F) < 1e-10, "n = {}", n);
    }
}

#[cfg(feature = "complex")]
#[test]
fn test_complex_solve_mat() {
    use peroxide::complex::matrix::cmatrix;

    let complex = |re: &str, im: &str| {
        let (re, im) = (ml_matrix(re), ml_matrix(im));
        let data = re.as_slice().iter().zip(im.as_slice());
        let data: Vec<C64> = data.map(|(&re, &im)| C64::new(re, im)).collect();
        cmatrix(data, re.nrow(), re.ncol(), re.layout())
    };
    let a = complex("1 9 2;3 1 8;4 2 1", "0 1 -1;2 0 1;1 -1 0");
    let x = complex("1 -2;3 4;-5 6", "2 0;-1 1;0 3");
    assert_eq!(a.solve_mat(&(&a * &x), LU), x);
}

fn svd_sample(m: usize, n: usize, shape: Shape) -> Matrix {
    let mut a = zeros_shape(m, n, shape);
    for i in 0..m {
        for j in 0..n {
            let (x, y) = (i as f64, j as f64);
            a[(i, j)] = (1.3 * x * x + 0.7 * y + 0.11 * x * y + 1f64).sin();
        }
    }
    a
}
