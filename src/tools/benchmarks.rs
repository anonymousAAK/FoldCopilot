//! Benchmarking harness (port of `tools/benchmarks.py`).
use anyhow::Result;
use indexmap::IndexMap;
use serde_json::Value;

/// The BENCHMARK_DATASETS table.
pub fn benchmark_datasets() -> Value {
    todo!()
}

pub fn list_benchmark_datasets() -> Value {
    todo!()
}

/// `target_name` is passed through as-is (it may come from user JSON).
pub fn evaluate_structure_pair(predicted_pdb: &str, reference_pdb: &str, target_name: Value) -> Result<Value> {
    let _ = (predicted_pdb, reference_pdb, target_name);
    todo!()
}

/// Each pair: {predicted_pdb, reference_pdb, target_name?}. Missing keys are an error (KeyError in Python).
pub fn evaluate_batch(pairs: &[Value]) -> Result<Value> {
    let _ = pairs;
    todo!()
}

pub fn accuracy_by_plddt_bucket(ca_distances: &IndexMap<i64, f64>, plddt: &IndexMap<i64, f64>) -> Value {
    let _ = (ca_distances, plddt);
    todo!()
}

pub fn generate_benchmark_report(batch_results: &Value, dataset_name: &str, backend_name: &str) -> Value {
    let _ = (batch_results, dataset_name, backend_name);
    todo!()
}
