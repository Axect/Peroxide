use peroxide::structure::sparse::SPMatrix;

fn assert_csc_bits(actual: &SPMatrix, expected: &SPMatrix) {
    assert_eq!(
        (actual.row, actual.col, actual.nnz),
        (expected.row, expected.col, expected.nnz)
    );
    assert_eq!(actual.col_ptr, expected.col_ptr);
    assert_eq!(actual.row_ics, expected.row_ics);
    assert_eq!(actual.data.len(), expected.data.len());
    for (&actual, &expected) in actual.data.iter().zip(&expected.data) {
        assert_eq!(actual.to_bits(), expected.to_bits());
    }
}

// Enumerate output columns directly rather than histogramming or scattering.
fn gather_transpose(input: &SPMatrix) -> SPMatrix {
    let mut expected = SPMatrix::new(input.col, input.row, input.nnz);
    let mut next = 0;
    for row in 0..input.row {
        for col in 0..input.col {
            for i in input.col_ptr[col]..input.col_ptr[col + 1] {
                if input.row_ics[i] == row {
                    expected.row_ics[next] = col;
                    expected.data[next] = input.data[i];
                    next += 1;
                }
            }
        }
        expected.col_ptr[row + 1] = next;
    }
    expected
}

#[test]
fn transpose_handles_gaps_duplicates_and_ieee_bits() {
    let input = SPMatrix {
        row: 7,
        col: 5,
        nnz: 7,
        col_ptr: vec![0, 3, 3, 4, 6, 7],
        row_ics: vec![4, 1, 1, 6, 0, 4, 0],
        data: vec![
            f64::NEG_INFINITY,
            -0.0,
            f64::from_bits(0xfff8_0000_0000_5678),
            f64::INFINITY,
            f64::from_bits(1),
            0.0,
            2.0,
        ],
    };
    let expected = gather_transpose(&input);
    assert_csc_bits(&input.transpose(), &expected);
    assert_csc_bits(&input.t(), &expected);
}

#[test]
fn double_transpose_preserves_sorted_rectangular_csc() {
    let input = SPMatrix {
        row: 7,
        col: 4,
        nnz: 5,
        col_ptr: vec![0, 2, 2, 4, 5],
        row_ics: vec![1, 4, 0, 3, 1],
        data: vec![1.0, -0.0, f64::from_bits(0x7ff8_0000_0000_1234), 2.0, 0.0],
    };
    assert_csc_bits(&input.transpose().transpose(), &input);
}

#[test]
fn transpose_preserves_empty_shapes_and_unfilled_constructor_storage() {
    for (row, col, nnz) in [(0, 0, 0), (0, 5, 3), (5, 0, 0), (3, 7, 0), (7, 3, 9)] {
        let input = SPMatrix::new(row, col, nnz);
        assert_csc_bits(&input.transpose(), &SPMatrix::new(col, row, nnz));
        assert_csc_bits(&input.transpose().transpose(), &input);
    }
}

#[test]
fn transpose_does_not_read_unreferenced_storage() {
    let mut input = SPMatrix::new(4, 3, 6);
    input.col_ptr.copy_from_slice(&[0, 1, 1, 3]);
    input
        .row_ics
        .copy_from_slice(&[2, 0, 3, usize::MAX, usize::MAX, usize::MAX]);
    input
        .data
        .copy_from_slice(&[-0.0, f64::INFINITY, 2.0, f64::NAN, 9.0, -0.0]);
    assert_csc_bits(&input.transpose(), &gather_transpose(&input));
}
