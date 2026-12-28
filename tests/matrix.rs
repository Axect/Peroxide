#[macro_use]
extern crate peroxide;
use peroxide::fuga::*;

#[test]
fn test_seq() {
    let v1 = c!(2, 4, 6, 8);
    let v2 = seq(2, 8, 2);
    assert_eq!(v1, v2);
}

#[test]
fn test_c() {
    let v1: Vec<f64> = vec![1f64, 2f64, 3f64, 4f64];
    let v2 = c!(1, 2, 3, 4);
    assert_eq!(v1, v2);
}

#[test]
fn test_zeros() {
    let v = zeros!(5);
    assert_eq!(v, vec![0f64; 5]);
}

#[test]
fn test_accumulation() {
    let v1 = c!(1, 2, 3, 4);
    let v2 = seq(5, 8, 1);
    assert_eq!(seq(1, 8, 1), c!(v1; v2));
}

#[test]
fn test_add_matrix() {
    let a = matrix!(1;100;1, 10, 10, Row);
    assert_eq!(&a + &a, 2f64 * a);
}

#[test]
fn test_add_f64() {
    let a = matrix(c!(1, 2, 3, 4), 2, 2, Row);
    let b = matrix(c!(2, 3, 4, 5), 2, 2, Row);
    assert_eq!(a + 1.0, b);
}

#[test]
fn test_col() {
    let a = matrix(seq(1, 4, 1), 2, 2, Row);
    assert_eq!(a.col(0), c!(1, 3));
}

#[test]
fn test_row() {
    let a = matrix!(1;4;1, 2, 2, Row);
    assert_eq!(a.row(0), c!(1, 2));
}

#[cfg(feature = "rand")]
#[test]
fn test_print() {
    let op = Bernoulli(0);
    op.print();
}

#[test]
fn test_row_map() {
    let m = ml_matrix("1 2;3 4");
    let n = m.row_map(|v| v.normalize(Norm::L2));
    let o = matrix(
        vec![
            1f64 / 5f64.sqrt(),
            2f64 / 5f64.sqrt(),
            3f64 / 5f64,
            4f64 / 5f64,
        ],
        2,
        2,
        Row,
    );
    assert_eq!(n, o);
}

#[test]
fn test_col_map() {
    let m = ml_matrix("1 3;2 4");
    let n = m.col_map(|v| v.normalize(Norm::L2));
    let o = matrix(
        vec![
            1f64 / 5f64.sqrt(),
            2f64 / 5f64.sqrt(),
            3f64 / 5f64,
            4f64 / 5f64,
        ],
        2,
        2,
        Col,
    );
    assert_eq!(n, o);
}

#[test]
fn test_outer() {
    let a = c!(1, 2, 3);
    let b = c!(4, 5, 6);
    let c = a.outer(&b);
    assert_eq!(c, ml_matrix("4 5 6;8 10 12;12 15 18"));
}

#[test]
fn test_kronecker() {
    let a1 = ml_matrix("1 2;3 4");
    let b1 = ml_matrix("0 5;6 7");
    let c1 = a1.kronecker(&b1);
    assert_eq!(c1, ml_matrix("0 5 0 10;6 7 12 14;0 15 0 20;18 21 24 28"));
}

#[test]
fn test_rref() {
    let a = ml_matrix(
        r#"
        -3 2 -1 -1;
        6 -6 7 -7;
        3 -4 4 -6"#,
    );
    let b = a.rref();

    assert_eq!(
        b,
        ml_matrix(
            r#"
    1 0 0 2;
    0 1 0 2;
    0 0 1 -1"#
        )
    );
}

#[test]
fn test_rref_unstable() {
    let epsilon = 1e-10;

    // this matrix used to become unstable during rref
    let a = ml_matrix(
        r#"
    1 1 0 0 0 1 0 1 31;
    1 1 1 1 0 0 1 1 185;
    0 0 1 0 0 1 1 1 165;
    1 0 1 0 1 1 0 1 32;
    1 0 1 0 0 0 1 1 174;
    0 0 1 0 1 1 1 1 171;
    0 1 1 0 1 1 0 1 27;
    1 0 0 1 0 1 0 0 20;
    1 0 1 1 0 1 0 0 23"#,
    );

    let b = a.rref();

    // creating a row like "0 0 0 0 0 0 0 0 1" will "prove" 0 == 1
    // which is a tell of numeric instability
    for row in 0..b.nrow() {
        let ends_in_1 = (b[(row, b.ncol() - 1)] - 1.0).abs() < epsilon;
        let rest_zeroes = (0..b.ncol() - 1).all(|col| b[(row, col)].abs() < epsilon);

        assert!(!(ends_in_1 && rest_zeroes));
    }
}

#[test]
#[should_panic(expected = "does not match row * col")]
fn test_matrix_rejects_length_mismatch() {
    // Regression test for #101: a Matrix whose buffer is shorter than
    // row * col must be impossible to construct from safe code.
    let _ = matrix(vec![1, 2, 3], 2, 2, Row);
}

#[test]
fn test_trace() {
    let a = ml_matrix("1 2; 3 4");
    assert_eq!(a.trace(), 5f64);
    // layout independence
    assert_eq!(a.change_shape().trace(), 5f64);
}

#[test]
fn test_iter_is_row_by_row() {
    let a = ml_matrix("1 2 3;4 5 6");
    let expected = [1f64, 2f64, 3f64, 4f64, 5f64, 6f64];
    for a in [a.clone(), a.change_shape()] {
        assert!(a.iter().eq(&expected));
        assert!((&a).into_iter().rev().eq(expected.iter().rev()));
        assert_eq!(a.iter().len(), 6);
        assert_eq!(a.iter().nth(4), Some(&5f64));

        let mut sum = 0f64;
        for x in &a {
            sum += x;
        }
        assert_eq!(sum, 21f64);
        assert_eq!(a.into_iter().collect::<Vec<f64>>(), expected);
    }

    let empty = matrix(Vec::<f64>::new(), 0, 3, Col);
    assert_eq!(empty.iter().next(), None);
    assert_eq!(empty.into_iter().next(), None);
}

#[cfg(feature = "complex")]
#[test]
fn test_complex_iter_is_row_by_row() {
    use peroxide::complex::matrix::cmatrix;

    let z = |x: f64| C64::new(x, -x);
    let a = cmatrix(vec![z(1f64), z(3f64), z(2f64), z(4f64)], 2, 2, Col);
    let expected = [z(1f64), z(2f64), z(3f64), z(4f64)];
    assert!(a.iter().eq(&expected));
    assert_eq!(a.into_iter().collect::<Vec<C64>>(), expected);
}
