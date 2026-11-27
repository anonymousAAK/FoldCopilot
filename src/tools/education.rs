//! Education mode (port of `tools/education.py`).
use serde_json::Value;

pub fn explain_plddt(score: f64) -> Value {
    let _ = score;
    todo!()
}

pub fn explain_pae(mean_pae: f64, context: &str) -> Value {
    let _ = (mean_pae, context);
    todo!()
}

pub fn explain_hallucination_warning(af_plddt: f64, idr_source: &str, severity: &str) -> Value {
    let _ = (af_plddt, idr_source, severity);
    todo!()
}

pub fn explain_confidence_report(report: &Value) -> Value {
    let _ = report;
    todo!()
}
