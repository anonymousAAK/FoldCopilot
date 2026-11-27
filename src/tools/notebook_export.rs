//! Notebook export (port of `tools/notebook_export.py`).
use serde_json::Value;

pub fn export_confidence_notebook(uniprot_id: &str, confidence_report: &Value) -> Value {
    let _ = (uniprot_id, confidence_report);
    todo!()
}

pub fn export_benchmark_notebook(batch_results: &Value, dataset_name: &str, backend_name: &str) -> Value {
    let _ = (batch_results, dataset_name, backend_name);
    todo!()
}
