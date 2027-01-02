#![cfg(feature = "json")]
use peroxide::fuga::*;
use std::fs;

#[test]
fn layouts_and_schema() -> anyhow::Result<()> {
    let file = std::env::temp_dir().join(format!("peroxide-json-{}", std::process::id()));
    let mut df = DataFrame::new(vec![]);
    df.push(
        "z",
        Series::from_options(vec![Some(u64::MAX), None, Some(0)]),
    );
    df.push(
        "a\"",
        Series::from_options(vec![Some(String::new()), Some("a\nλ".to_owned()), None]),
    );
    df.push("flag", Series::new(vec![true, false, true]));
    df.push("char", Series::new(vec!['𝛼', 'a', '벚']));
    df.push("value", Series::new(vec![f64::MIN_POSITIVE, 1.1, -0.]));
    let schema = [("char", Char)];
    for layout in [JsonLayout::Rows, JsonLayout::Columns] {
        df.write_json_as(&file, layout)?;
        let copy = DataFrame::read_json_with_schema(&file, &schema)?;
        assert_eq!(copy, df);
    }
    df.write_jsonl(&file)?;
    assert_eq!(fs::read_to_string(&file)?.lines().count(), 3);
    assert_eq!(DataFrame::read_jsonl_with_schema(&file, &schema)?, df);
    fs::write(&file, "{\"b\":123}\n\n{\"a\":0.25,\"c\":null}\n")?;
    let df = DataFrame::read_jsonl(&file)?;
    assert_eq!(df.column_names(), ["b", "a", "c"]);
    assert_eq!(df[0], Series::from_options(vec![Some(123i64), None]));
    assert_eq!(df[1], Series::from_options(vec![None, Some(0.25)]));
    assert_eq!(df[2].null_count(), 2);
    fs::write(&file, r#"{"z":[2,1],"a":[]}"#)?;
    let ragged = DataFrame::read_json(&file)?;
    assert!(!ragged.is_rectangular());
    ragged.write_json_as(&file, JsonLayout::Columns)?;
    assert_eq!(DataFrame::read_json(&file)?, ragged);
    for input in [r#"{"a":[1,2,3]}"#, r#"[{"a":1},{"a":2},{"a":3}]"#] {
        fs::write(&file, input)?;
        let frame = DataFrame::read_json_with_schema(&file, &[("b", I64)])?;
        frame.validate()?;
        assert_eq!(frame["b"].to_options::<i64>(), [None, None, None]);
    }
    fs::remove_file(file)?;
    Ok(())
}

#[test]
fn sparse_schema_order_and_errors() -> anyhow::Result<()> {
    let file = std::env::temp_dir().join(format!("peroxide-json-sparse-{}", std::process::id()));
    let schema = [
        ("absent", U8),
        ("typed", I8),
        ("later", Char),
        ("empty", Bool),
    ];
    let rows = [
        r#"{"z":1,"typed":null,"typed":-7}"#,
        "{}",
        r#"{"later":"𝛼","typed":null}"#,
        r#"{"z":null,"typed":8}"#,
        "{}",
    ];
    fs::write(&file, format!("[{}]", rows.join(",")))?;
    let df = DataFrame::read_json_with_schema(&file, &schema)?;
    assert_eq!(
        df.column_names(),
        ["z", "typed", "later", "absent", "empty"]
    );
    assert_eq!(
        df["z"].to_options::<i64>(),
        [Some(1), None, None, None, None]
    );
    assert_eq!(
        df["typed"].to_options::<i8>(),
        [Some(-7), None, None, Some(8), None]
    );
    assert_eq!(
        df["later"].to_options::<char>(),
        [None, None, Some('𝛼'), None, None]
    );
    assert_eq!(df["absent"].to_options::<u8>(), [None; 5]);
    assert_eq!(df["empty"].to_options::<bool>(), [None; 5]);
    df.validate()?;
    fs::write(&file, rows.join("\r\n\r\n"))?;
    assert_eq!(DataFrame::read_jsonl_with_schema(&file, &schema)?, df);

    fs::write(&file, r#"{"x":[1,2],"x":[3],"y":[]}"#)?;
    let df = DataFrame::read_json_with_schema(&file, &[("x", U16)])?;
    assert_eq!(df.column_names(), ["x", "y"]);
    assert_eq!(df["x"].to_options::<u16>(), [Some(3)]);
    assert!(df["y"].is_empty());

    assert!(
        DataFrame::read_json_with_schema(&file, &[("x", U16), ("x", U8)])
            .unwrap_err()
            .to_string()
            .contains("duplicate schema field x")
    );
    for (input, message) in [
        ("{\"typed\":128}\n{}", "column typed, row 0"),
        ("{\"later\":\"xy\"}\n{}", "column later, row 0"),
        ("{\"typed\":128}\n[]", "line 2"),
        ("{}\n\n{\"typed\":", "line 3"),
    ] {
        fs::write(&file, input)?;
        assert_eq!(
            DataFrame::read_jsonl_with_schema(&file, &schema)
                .unwrap_err()
                .to_string(),
            message
        );
    }
    fs::write(&file, r#"[{"typed":1}] null"#)?;
    assert!(DataFrame::read_json_with_schema(&file, &schema).is_err());
    fs::remove_file(file)?;
    Ok(())
}

#[test]
fn json_writer_preserves_wire_values() -> anyhow::Result<()> {
    let file = std::env::temp_dir().join(format!("peroxide-json-wire-{}", std::process::id()));
    let mut df = DataFrame::new(vec![]);
    df.push("float", Series::new(vec![0.1f32, -0.0, f32::MIN_POSITIVE]));
    df.push(
        "double",
        Series::new(vec![f64::MIN_POSITIVE, f64::MAX, -0.0]),
    );
    df.push("string", Series::new(vec!["\0λ\"\\\r\n".to_owned()]));
    df.push("char", Series::new(vec!['\\', '\u{1}', '🦀']));
    df.push("uint", Series::from_options(vec![Some(u64::MAX), None]));
    for (layout, expected) in [
        (
            JsonLayout::Columns,
            r#"{"float":[0.10000000149011612,-0.0,1.1754943508222875e-38],"double":[2.2250738585072014e-308,1.7976931348623157e+308,-0.0],"string":["\u0000λ\"\\\r\n"],"char":["\\","\u0001","🦀"],"uint":[18446744073709551615,null]}"#,
        ),
        (
            JsonLayout::Rows,
            r#"[{"float":0.10000000149011612,"double":2.2250738585072014e-308,"string":"\u0000λ\"\\\r\n","char":"\\","uint":18446744073709551615},{"float":-0.0,"double":1.7976931348623157e+308,"string":null,"char":"\u0001","uint":null},{"float":1.1754943508222875e-38,"double":-0.0,"string":null,"char":"🦀","uint":null}]"#,
        ),
    ] {
        df.write_json_as(&file, layout)?;
        assert_eq!(fs::read_to_string(&file)?, expected);
        let back = DataFrame::read_json_with_schema(&file, &[("float", F32), ("char", Char)])?;
        let single: &[f32] = back["float"].as_slice();
        let double: &[f64] = back["double"].as_slice();
        assert_eq!(single[1].to_bits(), (-0.0f32).to_bits());
        assert_eq!(double[2].to_bits(), (-0.0f64).to_bits());
    }
    fs::remove_file(file)?;
    Ok(())
}

#[test]
fn reject_lossy_json() -> anyhow::Result<()> {
    let file = std::env::temp_dir().join(format!("peroxide-json-errors-{}", std::process::id()));
    for bad in [
        r#"{"x":[1,"2"]}"#,
        r#"{"x":[false,{}]}"#,
        r#"{"x":[9007199254740993,0.5]}"#,
        r#"{"x":[-1,18446744073709551615]}"#,
        "[null]",
        "[",
    ] {
        fs::write(&file, bad)?;
        assert!(DataFrame::read_json(&file).is_err());
    }
    fs::write(&file, r#"{"x":[256]}"#)?;
    assert!(DataFrame::read_json_with_schema(&file, &[("x", U8)]).is_err());
    let before = fs::read(&file)?;
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(DataFrame::new(vec![Series::new(vec![x])])
            .write_json(&file)
            .is_err());
        assert_eq!(before, fs::read(&file)?);
    }
    fs::remove_file(file)?;
    Ok(())
}
