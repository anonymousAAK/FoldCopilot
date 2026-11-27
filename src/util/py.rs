//! Helpers that reproduce Python semantics the original implementation relied on
//! (rounding, string slicing, `splitlines`, `str()`/`repr()` of values, truthiness).
//!
//! Keeping these in one place makes the tool outputs byte-for-byte comparable with the
//! previous implementation.

use serde_json::{Map, Value};

/// JSON object, the equivalent of a Python `dict` returned by a tool.
pub type Dict = Map<String, Value>;

/// Python `round(x, ndigits)` (correctly rounded, ties-to-even on the exact binary value).
pub fn round(x: f64, ndigits: usize) -> f64 {
    if !x.is_finite() {
        return x;
    }
    let s = format!("{:.*}", ndigits, x);
    let r: f64 = s.parse().unwrap_or(x);
    // Python never returns -0.0 for a value that was not negative zero to begin with,
    // but it does keep the sign (round(-0.04, 1) == -0.0). Same here.
    r
}

/// Python `f"{x:.Nf}"`.
pub fn fmt_fixed(x: f64, ndigits: usize) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    format!("{:.*}", ndigits, x)
}

/// Python `f"{x:.0%}"`.
pub fn fmt_pct0(x: f64) -> String {
    format!("{}%", fmt_fixed(x * 100.0, 0))
}

/// Python `repr(float)` (shortest round-trip representation).
pub fn float_repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0.0".into() } else { "0.0".into() };
    }
    // Shortest digits + exponent from Rust's formatter, then lay out like CPython.
    let e = format!("{:e}", x); // e.g. "-1.2345e-5"
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let neg = mant.starts_with('-');
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit()).collect();
    let sign = if neg { "-" } else { "" };
    if (-4..16).contains(&exp) {
        let n = digits.len() as i32;
        let point = exp + 1; // position of decimal point relative to digits
        let body = if point <= 0 {
            format!("0.{}{}", "0".repeat((-point) as usize), digits)
        } else if point >= n {
            format!("{}{}.0", digits, "0".repeat((point - n) as usize))
        } else {
            format!("{}.{}", &digits[..point as usize], &digits[point as usize..])
        };
        format!("{sign}{body}")
    } else {
        let m = if digits.len() > 1 {
            format!("{}.{}", &digits[..1], &digits[1..])
        } else {
            digits.clone()
        };
        let es = if exp < 0 { format!("-{:02}", -exp) } else { format!("+{:02}", exp) };
        format!("{sign}{m}e{es}")
    }
}

/// Python `str(value)` for a JSON value (None/True/False, ints, float repr, str, list/dict repr).
pub fn py_str(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        other => py_repr(other),
    }
}

/// Python `repr(value)` for a JSON value.
pub fn py_repr(v: &Value) -> String {
    match v {
        Value::Null => "None".into(),
        Value::Bool(true) => "True".into(),
        Value::Bool(false) => "False".into(),
        Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                i.to_string()
            } else if let Some(u) = n.as_u64() {
                u.to_string()
            } else {
                float_repr(n.as_f64().unwrap_or(f64::NAN))
            }
        }
        Value::String(s) => repr_str(s),
        Value::Array(a) => format!("[{}]", a.iter().map(py_repr).collect::<Vec<_>>().join(", ")),
        Value::Object(o) => format!(
            "{{{}}}",
            o.iter()
                .map(|(k, v)| format!("{}: {}", repr_str(k), py_repr(v)))
                .collect::<Vec<_>>()
                .join(", ")
        ),
    }
}

/// Python `repr(str)`.
pub fn repr_str(s: &str) -> String {
    let quote = if s.contains('\'') && !s.contains('"') { '"' } else { '\'' };
    let mut out = String::with_capacity(s.len() + 2);
    out.push(quote);
    for c in s.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c == quote => {
                out.push('\\');
                out.push(c);
            }
            c if (c as u32) < 0x20 || c as u32 == 0x7f => out.push_str(&format!("\\x{:02x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push(quote);
    out
}

/// Python `repr(list_of_str)`, e.g. `['boltz2', 'openfold3']`.
pub fn repr_str_list<S: AsRef<str>>(items: &[S]) -> String {
    format!(
        "[{}]",
        items.iter().map(|s| repr_str(s.as_ref())).collect::<Vec<_>>().join(", ")
    )
}

/// Python truthiness of a JSON value.
pub fn truthy(v: &Value) -> bool {
    match v {
        Value::Null => false,
        Value::Bool(b) => *b,
        Value::Number(n) => n.as_f64().map(|f| f != 0.0).unwrap_or(true),
        Value::String(s) => !s.is_empty(),
        Value::Array(a) => !a.is_empty(),
        Value::Object(o) => !o.is_empty(),
    }
}

/// `d.get(key)` treating a missing key and JSON null the same way (`None`).
pub fn get<'a>(d: &'a Value, key: &str) -> Option<&'a Value> {
    d.as_object().and_then(|o| o.get(key)).filter(|v| !v.is_null())
}

/// `d.get(key, "")` as a string (non-string values are rendered with `str()`).
pub fn get_str(d: &Value, key: &str) -> String {
    match get(d, key) {
        Some(Value::String(s)) => s.clone(),
        Some(v) => py_str(v),
        None => String::new(),
    }
}

/// Python string slice `s[a:b]` by characters, clamped like Python (never panics).
pub fn slice(s: &str, a: usize, b: usize) -> &str {
    if s.is_ascii() {
        let len = s.len();
        let a = a.min(len);
        let b = b.min(len).max(a);
        return &s[a..b];
    }
    let mut idx = s.char_indices().map(|(i, _)| i).chain(std::iter::once(s.len()));
    let start = idx.clone().nth(a).unwrap_or(s.len());
    let end = idx.nth(b).unwrap_or(s.len()).max(start);
    &s[start..end]
}

/// Python `s[:n]` by characters.
pub fn truncate_chars(s: &str, n: usize) -> &str {
    slice(s, 0, n)
}

fn is_line_break(c: char) -> bool {
    matches!(
        c,
        '\n' | '\r' | '\x0b' | '\x0c' | '\x1c' | '\x1d' | '\x1e' | '\u{85}' | '\u{2028}' | '\u{2029}'
    )
}

/// Python `str.splitlines()` (no line endings kept).
pub fn splitlines(s: &str) -> Vec<&str> {
    splitlines_impl(s, false)
}

/// Python `str.splitlines(keepends=True)`.
pub fn splitlines_keepends(s: &str) -> Vec<&str> {
    splitlines_impl(s, true)
}

fn splitlines_impl(s: &str, keepends: bool) -> Vec<&str> {
    let mut out = Vec::new();
    let bytes = s.as_bytes();
    let mut start = 0;
    let mut iter = s.char_indices().peekable();
    while let Some((i, c)) = iter.next() {
        if is_line_break(c) {
            let mut end_break = i + c.len_utf8();
            if c == '\r' && bytes.get(end_break) == Some(&b'\n') {
                iter.next();
                end_break += 1;
            }
            out.push(if keepends { &s[start..end_break] } else { &s[start..i] });
            start = end_break;
        }
    }
    if start < s.len() {
        out.push(&s[start..]);
    }
    out
}

/// Python `str.strip()`.
pub fn strip(s: &str) -> &str {
    s.trim_matches(|c: char| c.is_whitespace() || matches!(c, '\x1c'..='\x1f'))
}

/// Python `int(s.strip())` with the same error message on failure.
pub fn parse_int(s: &str) -> anyhow::Result<i64> {
    let t = strip(s);
    let cleaned: String = t.chars().filter(|c| *c != '_').collect();
    cleaned
        .parse::<i64>()
        .map_err(|_| anyhow::anyhow!("invalid literal for int() with base 10: {}", repr_str(s)))
}

/// Python `float(s.strip())` with the same error message on failure.
pub fn parse_float(s: &str) -> anyhow::Result<f64> {
    let t = strip(s);
    let cleaned: String = t.chars().filter(|c| *c != '_').collect();
    cleaned
        .parse::<f64>()
        .map_err(|_| anyhow::anyhow!("could not convert string to float: {}", repr_str(s)))
}

/// Python `str.isalnum()` (false for the empty string).
pub fn isalnum(s: &str) -> bool {
    !s.is_empty() && s.chars().all(char::is_alphanumeric)
}

/// Number of characters (Python `len(str)`).
pub fn char_len(s: &str) -> usize {
    s.chars().count()
}

/// Convert an f64 to JSON the way the old server serialised it: non-finite values become null.
pub fn num(x: f64) -> Value {
    Value::from(x)
}

/// Optional f64 to JSON (None -> null).
pub fn opt_num(x: Option<f64>) -> Value {
    x.map(num).unwrap_or(Value::Null)
}

/// Python `json.dumps(obj, indent=2)` (ensure_ascii=True, `", "`/`": "` separators).
pub fn json_dumps_indent2(v: &Value) -> String {
    let pretty = serde_json::to_string_pretty(v).unwrap_or_default();
    ascii_escape(&pretty)
}

/// Python `json.dumps(obj)` default formatting (`", "` and `": "` separators, ensure_ascii).
pub fn json_dumps(v: &Value) -> String {
    fn write(v: &Value, out: &mut String) {
        match v {
            Value::Array(a) => {
                out.push('[');
                for (i, x) in a.iter().enumerate() {
                    if i > 0 {
                        out.push_str(", ");
                    }
                    write(x, out);
                }
                out.push(']');
            }
            Value::Object(o) => {
                out.push('{');
                for (i, (k, x)) in o.iter().enumerate() {
                    if i > 0 {
                        out.push_str(", ");
                    }
                    out.push_str(&serde_json::to_string(k).unwrap());
                    out.push_str(": ");
                    write(x, out);
                }
                out.push('}');
            }
            other => out.push_str(&serde_json::to_string(other).unwrap()),
        }
    }
    let mut out = String::new();
    write(v, &mut out);
    ascii_escape(&out)
}

/// Escape non-ASCII characters as `\uXXXX` (surrogate pairs above the BMP), like
/// Python's `ensure_ascii=True`. Non-ASCII only ever appears inside JSON strings.
fn ascii_escape(s: &str) -> String {
    if s.is_ascii() {
        return s.to_string();
    }
    let mut out = String::with_capacity(s.len() + 16);
    for c in s.chars() {
        if c.is_ascii() {
            out.push(c);
        } else {
            let mut buf = [0u16; 2];
            for u in c.encode_utf16(&mut buf) {
                out.push_str(&format!("\\u{:04x}", u));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounding_matches_python() {
        assert_eq!(round(2.675, 2), 2.67);
        assert_eq!(round(0.125, 2), 0.12);
        assert_eq!(round(81.66666, 1), 81.7);
        assert_eq!(fmt_pct0(0.905), "90%");
    }

    #[test]
    fn float_repr_matches_python() {
        assert_eq!(float_repr(85.0), "85.0");
        assert_eq!(float_repr(1e16), "1e+16");
        assert_eq!(float_repr(1e-5), "1e-05");
        assert_eq!(float_repr(0.1 + 0.2), "0.30000000000000004");
        assert_eq!(float_repr(123456.789), "123456.789");
        assert_eq!(float_repr(0.0001), "0.0001");
    }

    #[test]
    fn splitlines_matches_python() {
        assert_eq!(splitlines("a\nb\r\nc\rd"), vec!["a", "b", "c", "d"]);
        assert_eq!(splitlines("a\n"), vec!["a"]);
        assert_eq!(splitlines_keepends("a\nb"), vec!["a\n", "b"]);
        assert!(splitlines("").is_empty());
    }

    #[test]
    fn slicing_is_clamped() {
        assert_eq!(slice("ATOM", 12, 16), "");
        assert_eq!(slice("ATOM      1  CA  ALA A   1", 12, 16), " CA ");
        assert_eq!(slice("é1234", 1, 3), "12");
    }

    #[test]
    fn repr_list() {
        assert_eq!(repr_str_list(&["a", "b"]), "['a', 'b']");
    }

    #[test]
    fn dumps_matches_python() {
        let v: Value = serde_json::json!({"a": [1, 2.5], "b": {}, "c": "é"});
        assert_eq!(json_dumps(&v), r#"{"a": [1, 2.5], "b": {}, "c": "\u00e9"}"#);
        assert_eq!(json_dumps_indent2(&serde_json::json!({"a": [1]})), "{\n  \"a\": [\n    1\n  ]\n}");
    }
}
