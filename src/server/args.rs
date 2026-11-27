//! Tool-argument extraction with the lenient coercions the previous server applied
//! (integers accepted for floats, numeric strings accepted for numbers, `null` meaning
//! "use the default" for optional parameters).

use anyhow::{Result, anyhow};
use serde_json::Value;

use crate::util::py::Dict;

/// Arguments of one tool call.
#[derive(Debug, Clone)]
pub struct Args {
    tool: String,
    map: Dict,
}

impl Args {
    pub fn new(tool: &str, map: Dict) -> Self {
        Self { tool: tool.to_string(), map }
    }

    fn invalid(&self, field: &str, msg: &str) -> anyhow::Error {
        anyhow!("1 validation error for call[{}]\n{field}\n  {msg}", self.tool)
    }

    fn present(&self, field: &str) -> Option<&Value> {
        self.map.get(field).filter(|v| !v.is_null())
    }

    fn required(&self, field: &str) -> Result<&Value> {
        self.map.get(field).ok_or_else(|| self.invalid(field, "Missing required argument"))
    }

    fn as_str(&self, field: &str, v: &Value) -> Result<String> {
        match v {
            Value::String(s) => Ok(s.clone()),
            _ => Err(self.invalid(field, "Input should be a valid string")),
        }
    }

    fn as_f64(&self, field: &str, v: &Value) -> Result<f64> {
        match v {
            Value::Number(n) => n.as_f64().ok_or_else(|| self.invalid(field, "Input should be a valid number")),
            Value::String(s) => s
                .trim()
                .parse::<f64>()
                .map_err(|_| self.invalid(field, "Input should be a valid number, unable to parse string as a number")),
            _ => Err(self.invalid(field, "Input should be a valid number")),
        }
    }

    fn as_i64(&self, field: &str, v: &Value) -> Result<i64> {
        let bad = || self.invalid(field, "Input should be a valid integer");
        match v {
            Value::Number(n) => {
                if let Some(i) = n.as_i64() {
                    Ok(i)
                } else {
                    let f = n.as_f64().ok_or_else(bad)?;
                    if f.fract() == 0.0 && f.is_finite() {
                        Ok(f as i64)
                    } else {
                        Err(self.invalid(field, "Input should be a valid integer, got a number with a fractional part"))
                    }
                }
            }
            Value::String(s) => s.trim().parse::<i64>().map_err(|_| bad()),
            _ => Err(bad()),
        }
    }

    fn as_bool(&self, field: &str, v: &Value) -> Result<bool> {
        match v {
            Value::Bool(b) => Ok(*b),
            Value::Number(n) if n.as_i64() == Some(0) => Ok(false),
            Value::Number(n) if n.as_i64() == Some(1) => Ok(true),
            Value::String(s) => match s.trim().to_lowercase().as_str() {
                "true" | "t" | "yes" | "y" | "on" | "1" => Ok(true),
                "false" | "f" | "no" | "n" | "off" | "0" => Ok(false),
                _ => Err(self.invalid(field, "Input should be a valid boolean")),
            },
            _ => Err(self.invalid(field, "Input should be a valid boolean")),
        }
    }

    fn as_str_list(&self, field: &str, v: &Value) -> Result<Vec<String>> {
        let arr = v.as_array().ok_or_else(|| self.invalid(field, "Input should be a valid list"))?;
        arr.iter().map(|x| self.as_str(field, x)).collect()
    }

    pub fn str(&self, field: &str) -> Result<String> {
        let v = self.required(field)?;
        self.as_str(field, v)
    }

    pub fn str_or(&self, field: &str, default: &str) -> Result<String> {
        match self.map.get(field) {
            None => Ok(default.to_string()),
            Some(v) => self.as_str(field, v),
        }
    }

    pub fn opt_str(&self, field: &str) -> Result<Option<String>> {
        self.present(field).map(|v| self.as_str(field, v)).transpose()
    }

    pub fn f64(&self, field: &str) -> Result<f64> {
        let v = self.required(field)?;
        self.as_f64(field, v)
    }

    pub fn f64_or(&self, field: &str, default: f64) -> Result<f64> {
        match self.map.get(field) {
            None => Ok(default),
            Some(v) => self.as_f64(field, v),
        }
    }

    pub fn i64_or(&self, field: &str, default: i64) -> Result<i64> {
        match self.map.get(field) {
            None => Ok(default),
            Some(v) => self.as_i64(field, v),
        }
    }

    /// Integer used as a count/slice bound: negatives clamp to 0.
    pub fn usize_or(&self, field: &str, default: usize) -> Result<usize> {
        Ok(self.i64_or(field, default as i64)?.max(0) as usize)
    }

    pub fn bool_or(&self, field: &str, default: bool) -> Result<bool> {
        match self.map.get(field) {
            None => Ok(default),
            Some(v) => self.as_bool(field, v),
        }
    }

    pub fn str_list(&self, field: &str) -> Result<Vec<String>> {
        let v = self.required(field)?;
        self.as_str_list(field, v)
    }

    pub fn opt_str_list(&self, field: &str) -> Result<Option<Vec<String>>> {
        self.present(field).map(|v| self.as_str_list(field, v)).transpose()
    }

    /// A required JSON object argument (returned as a `Value::Object`).
    pub fn object(&self, field: &str) -> Result<Value> {
        let v = self.required(field)?;
        if v.is_object() { Ok(v.clone()) } else { Err(self.invalid(field, "Input should be a valid dictionary")) }
    }

    /// A required list of JSON objects.
    pub fn object_list(&self, field: &str) -> Result<Vec<Value>> {
        let v = self.required(field)?;
        let arr = v.as_array().ok_or_else(|| self.invalid(field, "Input should be a valid list"))?;
        if arr.iter().all(Value::is_object) {
            Ok(arr.clone())
        } else {
            Err(self.invalid(field, "Input should be a valid dictionary"))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn args(v: Value) -> Args {
        Args::new("t", v.as_object().unwrap().clone())
    }

    #[test]
    fn coercions() {
        let a = args(json!({"f": 3, "s": "2.5", "i": 4.0, "b": "true", "n": null, "l": ["a"]}));
        assert_eq!(a.f64("f").unwrap(), 3.0);
        assert_eq!(a.f64("s").unwrap(), 2.5);
        assert_eq!(a.i64_or("i", 0).unwrap(), 4);
        assert!(a.bool_or("b", false).unwrap());
        assert_eq!(a.opt_str("n").unwrap(), None);
        assert_eq!(a.opt_str_list("n").unwrap(), None);
        assert_eq!(a.str_or("missing", "d").unwrap(), "d");
        assert_eq!(a.str_list("l").unwrap(), vec!["a"]);
        assert!(a.str("missing").unwrap_err().to_string().contains("Missing required argument"));
        assert!(a.i64_or("s", 0).is_err());
    }
}
