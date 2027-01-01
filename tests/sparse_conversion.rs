use peroxide::fuga::{
    matrix, MatrixTrait,
    Shape::{Col, Row},
};
use peroxide::structure::sparse::SPMatrix;

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|value| value.to_bits()).collect()
}

#[test]
fn dense_layouts_produce_the_same_ordered_csc() {
    let nan = f64::from_bits(0xfff8_0000_0000_1234);
    let tiny = f64::from_bits(1);
    let row_values = vec![
        0.0,
        nan,
        0.0,
        -0.0,
        -0.0,
        f64::INFINITY,
        0.0,
        7.0,
        -3.0,
        f64::NEG_INFINITY,
        0.0,
        tiny,
    ];
    let col_values = vec![
        0.0,
        -0.0,
        -3.0,
        nan,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.0,
        0.0,
        0.0,
        -0.0,
        7.0,
        tiny,
    ];
    for dense in [matrix(row_values, 3, 4, Row), matrix(col_values, 3, 4, Col)] {
        let sparse = SPMatrix::from_dense(&dense);
        assert_eq!((sparse.row, sparse.col, sparse.nnz), (3, 4, 6));
        assert_eq!(sparse.col_ptr, [0, 1, 4, 4, 6]);
        assert_eq!(sparse.row_ics, [2, 0, 1, 2, 1, 2]);
        assert_eq!(
            bits(&sparse.data),
            bits(&[-3.0, nan, f64::INFINITY, f64::NEG_INFINITY, 7.0, tiny])
        );
        let recovered = sparse.to_dense();
        assert_eq!(recovered.layout(), Row);
        assert_eq!(
            bits(recovered.as_slice()),
            bits(&[
                0.0,
                nan,
                0.0,
                0.0,
                0.0,
                f64::INFINITY,
                0.0,
                7.0,
                -3.0,
                f64::NEG_INFINITY,
                0.0,
                tiny,
            ])
        );
    }
}

#[test]
fn large_row_input_builds_exact_column_boundaries_and_retains_nonfinite_bits() {
    let (row, col) = (256, 256);
    let mut values = vec![-0.0; row * col];
    let nan = f64::from_bits(0xfff8_0000_0000_1234);
    let tiny = f64::from_bits(1);
    values[2] = nan;
    values[2 * col + col - 1] = f64::INFINITY;
    values[(row - 1) * col] = f64::NEG_INFINITY;
    values[(row - 1) * col + 2] = tiny;
    let sparse = SPMatrix::from_dense(&matrix(values, row, col, Row));

    let mut expected_col_ptr = vec![3; col + 1];
    expected_col_ptr[..3].copy_from_slice(&[0, 1, 1]);
    expected_col_ptr[col] = 4;
    assert_eq!((sparse.row, sparse.col, sparse.nnz), (row, col, 4));
    assert_eq!(sparse.col_ptr, expected_col_ptr);
    assert_eq!(sparse.row_ics, [row - 1, 0, row - 1, 2]);
    assert_eq!(
        bits(&sparse.data),
        bits(&[f64::NEG_INFINITY, nan, tiny, f64::INFINITY])
    );
}

#[test]
fn fully_populated_row_input_matches_column_major_conversion() {
    let (row, col) = (129, 512);
    let mut values: Vec<_> = (1..=row * col).map(|i| i as f64).collect();
    values[row * col - 1] = f64::from_bits(0xfff8_0000_0000_5678);
    let dense = matrix(values, row, col, Row);
    let actual = SPMatrix::from_dense(&dense);
    let expected = SPMatrix::from_dense(&dense.change_shape());
    assert_eq!(actual.nnz, row * col);
    assert_eq!(actual.col_ptr, expected.col_ptr);
    assert_eq!(actual.row_ics, expected.row_ics);
    assert_eq!(bits(&actual.data), bits(&expected.data));
}

#[test]
fn conversions_preserve_empty_shapes_and_implicit_zeros() {
    for (row, col) in [(0, 0), (0, 7), (7, 0), (2, 5), (256, 256)] {
        for layout in [Row, Col] {
            let dense = matrix(vec![-0.0; row * col], row, col, layout);
            let sparse = SPMatrix::from_dense(&dense);
            assert_eq!((sparse.row, sparse.col, sparse.nnz), (row, col, 0));
            assert_eq!(sparse.col_ptr, vec![0; col + 1]);
            assert!(sparse.row_ics.is_empty());
            assert!(sparse.data.is_empty());
            let recovered = sparse.to_dense();
            assert_eq!(
                (recovered.nrow(), recovered.ncol(), recovered.layout()),
                (row, col, Row)
            );
            assert_eq!(bits(recovered.as_slice()), vec![0; row * col]);
        }
    }
}

#[test]
fn densification_keeps_explicit_bits_and_last_duplicate() {
    let nan = f64::from_bits(0x7ff8_0000_0000_5678);
    let sparse = SPMatrix {
        row: 3,
        col: 2,
        nnz: 4,
        col_ptr: vec![0, 0, 4],
        row_ics: vec![2, 0, 1, 2],
        data: vec![8.0, nan, -0.0, f64::INFINITY],
    };
    assert_eq!(
        bits(sparse.to_dense().as_slice()),
        bits(&[0.0, nan, 0.0, -0.0, 0.0, f64::INFINITY])
    );
}
