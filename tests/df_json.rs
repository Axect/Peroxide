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
