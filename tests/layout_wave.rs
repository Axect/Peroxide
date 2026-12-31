use peroxide::fuga::*;

#[test]
fn layout_conversion_preserves_coordinates() {
    for (m, n) in [(0, 0), (0, 5), (1, 257), (65, 65), (128, 97), (129, 63)] {
        for layout in [Row, Col] {
            let a = matrix((0..m * n).map(|k| k as f64).collect(), m, n, layout);
            let mut b = a.clone();
            b.change_shape_mut();
            assert_ne!(a.layout(), b.layout());
            assert_eq!(a.change_shape().as_slice(), b.as_slice());
            let t = a.t();
            assert_eq!(t.shape(), (n, m));
            assert_eq!(t.as_slice(), a.as_slice());
            for i in 0..m {
                for j in 0..n {
                    assert_eq!(a[(i, j)], b[(i, j)]);
                    assert_eq!(a[(i, j)], t[(j, i)]);
                }
            }
            b.change_shape_mut();
            assert_eq!(a.as_slice(), b.as_slice());
        }
    }
}

#[cfg(feature = "complex")]
#[test]
fn complex_conversion_is_not_conjugation() {
    for (r, c) in [(65, 65), (93, 76)] {
        let a = cmatrix(
            (0..r * c).map(|k| C64::new(k as f64, -2.)).collect(),
            r,
            c,
            Col,
        );
        let mut b = a.clone();
        b.change_shape_mut();
        let t = a.t();
        for i in 0..r {
            for j in 0..c {
                assert_eq!(a[(i, j)], b[(i, j)]);
                assert_eq!(a[(i, j)], t[(j, i)]);
            }
        }
    }
}
