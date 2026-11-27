//! Benchmarking harness (port of `tools/benchmarks.py`).
use std::time::Instant;

use anyhow::{anyhow, Result};
use indexmap::IndexMap;
use serde_json::{json, Map, Value};

use crate::models::prediction::now_ts;
use crate::tools::ensemble::{compute_ca_distances, compute_rmsd, parse_ca_coords, parse_plddt_from_pdb};
use crate::util::py::round;
use crate::util::stats::{argmax, argmin, corrcoef, fraction, max, mean, median};

/// The BENCHMARK_DATASETS table.
pub fn benchmark_datasets() -> Value {
    json!({
        "disprot_hallucination": {
            "name": "DisProt AF3 Hallucination Set",
            "description": "72 DisProt proteins where AF3 hallucinations are documented. Based on arXiv 2510.15939: 22% of IDR residues falsely predicted as ordered.",
            "source": "arXiv 2510.15939",
            "size": 72,
            "type": "hallucination_detection"
        },
        "casp16_monomers": {
            "name": "CASP16 Monomer Targets",
            "description": "Free modeling targets from CASP16 with experimental structures. CASP16 monomer assessment published (PMC 12157625, 2026). Single-domain fold prediction largely solved — no target folds incorrectly predicted. AF3 key for confidence estimation.",
            "source": "predictioncenter.org",
            "reference": "PMC 12157625",
            "size": null,
            "type": "structure_accuracy"
        },
        "casp16_multimers": {
            "name": "CASP16 Multimer Targets",
            "description": "Multimer/complex targets from CASP16 with experimental structures. CASP16 monomer assessment published (PMC 12157625, 2026). Multimer prediction remains challenging: <25% high quality. AF3 key for confidence estimation.",
            "source": "predictioncenter.org",
            "reference": "PMC 12157625",
            "size": null,
            "type": "structure_accuracy"
        },
        "psbench": {
            "name": "PSBench",
            "description": "1.4M annotated protein structure models with global, local, and interface quality scores (U Missouri, Feb 2026)",
            "source": "https://github.com/BioinfoMachineLearning/PSBench",
            "categories": ["global_quality", "local_quality", "interface_quality"],
            "size": "1.4M models",
            "type": "structure_quality"
        },
        "custom": {
            "name": "Custom Dataset",
            "description": "User-provided PDB pairs for benchmarking.",
            "source": "user",
            "size": null,
            "type": "structure_accuracy"
        }
    })
}

/// {"datasets": BENCHMARK_DATASETS}
pub fn list_benchmark_datasets() -> Value {
    json!({ "datasets": benchmark_datasets() })
}

/// Python `np.argmin`: the first NaN wins, otherwise the first minimum.
fn np_argmin(v: &[f64]) -> usize {
    v.iter().position(|x| x.is_nan()).unwrap_or_else(|| argmin(v))
}

/// Python `np.argmax`: the first NaN wins, otherwise the first maximum.
fn np_argmax(v: &[f64]) -> usize {
    v.iter().position(|x| x.is_nan()).unwrap_or_else(|| argmax(v))
}

/// `"error" in result`.
fn has_error(result: &Value) -> bool {
    result.as_object().is_some_and(|o| o.contains_key("error"))
}

/// `target_name` is passed through as-is (it may come from user JSON).
pub fn evaluate_structure_pair(predicted_pdb: &str, reference_pdb: &str, target_name: Value) -> Result<Value> {
    let pred_coords = parse_ca_coords(predicted_pdb)?;
    let ref_coords = parse_ca_coords(reference_pdb)?;
    let pred_plddt = parse_plddt_from_pdb(predicted_pdb)?;

    if pred_coords.is_empty() || ref_coords.is_empty() {
        return Ok(json!({
            "error": "Could not parse CA atoms from one or both PDB inputs.",
            "target": target_name
        }));
    }

    let ca_distances = compute_ca_distances(&pred_coords, &ref_coords);
    if ca_distances.is_empty() {
        return Ok(json!({
            "error": "No overlapping residues between predicted and reference.",
            "target": target_name
        }));
    }

    let rmsd = compute_rmsd(&ca_distances);
    let distances: Vec<f64> = ca_distances.values().copied().collect();

    // GDT-TS: fraction of CA atoms within 1, 2, 4, 8 Angstroms.
    let gdt_1 = fraction(&distances, |d| d < 1.0);
    let gdt_2 = fraction(&distances, |d| d < 2.0);
    let gdt_4 = fraction(&distances, |d| d < 4.0);
    let gdt_8 = fraction(&distances, |d| d < 8.0);
    let gdt_ts = (gdt_1 + gdt_2 + gdt_4 + gdt_8) / 4.0;

    // pLDDT vs accuracy correlation: higher pLDDT should correlate with lower distance.
    let mut plddt_accuracy_corr: Option<f64> = None;
    if !pred_plddt.is_empty() {
        let mut matched_plddt = Vec::new();
        let mut matched_dist = Vec::new();
        for (res_idx, dist) in &ca_distances {
            if let Some(p) = pred_plddt.get(res_idx) {
                matched_plddt.push(*p);
                matched_dist.push(*dist);
            }
        }
        if matched_plddt.len() >= 3 {
            let neg_dist: Vec<f64> = matched_dist.iter().map(|d| -d).collect();
            plddt_accuracy_corr = Some(corrcoef(&matched_plddt, &neg_dist));
        }
    }

    let bucket_accuracy = accuracy_by_plddt_bucket(&ca_distances, &pred_plddt);

    Ok(json!({
        "target": target_name,
        "aligned_residues": ca_distances.len(),
        "ca_rmsd": round(rmsd, 2),
        "gdt_ts": round(gdt_ts, 4),
        "gdt_1A": round(gdt_1, 4),
        "gdt_2A": round(gdt_2, 4),
        "gdt_4A": round(gdt_4, 4),
        "gdt_8A": round(gdt_8, 4),
        "mean_ca_distance": round(mean(&distances), 2),
        "median_ca_distance": round(median(&distances), 2),
        "max_ca_distance": round(max(&distances), 2),
        "plddt_accuracy_correlation": plddt_accuracy_corr.map(|c| round(c, 3)),
        "accuracy_by_plddt_bucket": bucket_accuracy
    }))
}

/// Each pair: {predicted_pdb, reference_pdb, target_name?}. Missing keys are an error (KeyError in Python).
pub fn evaluate_batch(pairs: &[Value]) -> Result<Value> {
    let start = Instant::now();
    let mut results: Vec<Value> = Vec::with_capacity(pairs.len());

    for (i, pair) in pairs.iter().enumerate() {
        let obj = pair
            .as_object()
            .ok_or_else(|| anyhow!("TypeError: benchmark pair {} is not a dict", i + 1))?;
        let predicted = obj
            .get("predicted_pdb")
            .ok_or_else(|| anyhow!("KeyError: 'predicted_pdb'"))?
            .as_str()
            .ok_or_else(|| anyhow!("predicted_pdb must be a string"))?;
        let reference = obj
            .get("reference_pdb")
            .ok_or_else(|| anyhow!("KeyError: 'reference_pdb'"))?
            .as_str()
            .ok_or_else(|| anyhow!("reference_pdb must be a string"))?;
        // `pair.get("target_name", f"target_{i+1}")`: a present null stays null.
        let target = obj
            .get("target_name")
            .cloned()
            .unwrap_or_else(|| json!(format!("target_{}", i + 1)));
        results.push(evaluate_structure_pair(predicted, reference, target)?);
    }

    let valid: Vec<&Value> = results.iter().filter(|r| !has_error(r)).collect();
    let summary = if valid.is_empty() {
        json!({
            "total_targets": pairs.len(),
            "successful": 0,
            "failed": pairs.len()
        })
    } else {
        // Results are our own dicts; a missing or NaN value serialises as null, read back as NaN.
        let rmsds: Vec<f64> = valid
            .iter()
            .map(|r| r.get("ca_rmsd").and_then(Value::as_f64).unwrap_or(f64::NAN))
            .collect();
        let gdt_scores: Vec<f64> = valid
            .iter()
            .map(|r| r.get("gdt_ts").and_then(Value::as_f64).unwrap_or(f64::NAN))
            .collect();
        let best = valid[np_argmin(&rmsds)].get("target").cloned().unwrap_or(Value::Null);
        let worst = valid[np_argmax(&rmsds)].get("target").cloned().unwrap_or(Value::Null);
        json!({
            "total_targets": pairs.len(),
            "successful": valid.len(),
            "failed": pairs.len() - valid.len(),
            "mean_rmsd": round(mean(&rmsds), 2),
            "median_rmsd": round(median(&rmsds), 2),
            "mean_gdt_ts": round(mean(&gdt_scores), 4),
            "median_gdt_ts": round(median(&gdt_scores), 4),
            "best_target": best,
            "worst_target": worst
        })
    };

    Ok(json!({
        "summary": summary,
        "per_target": results,
        "elapsed_seconds": round(start.elapsed().as_secs_f64(), 2)
    }))
}

/// Break down prediction accuracy by pLDDT confidence bucket.
pub fn accuracy_by_plddt_bucket(ca_distances: &IndexMap<i64, f64>, plddt: &IndexMap<i64, f64>) -> Value {
    const NAMES: [&str; 4] = ["very_high_gt90", "high_70_90", "low_50_70", "very_low_lt50"];
    let mut buckets: [Vec<f64>; 4] = Default::default();

    for (res_idx, &dist) in ca_distances {
        let Some(&score) = plddt.get(res_idx) else {
            continue;
        };
        let idx = if score > 90.0 {
            0
        } else if score > 70.0 {
            1
        } else if score > 50.0 {
            2
        } else {
            3
        };
        buckets[idx].push(dist);
    }

    let mut result = Map::new();
    for (name, distances) in NAMES.iter().zip(buckets.iter()) {
        let entry = if distances.is_empty() {
            json!({ "count": 0 })
        } else {
            json!({
                "count": distances.len(),
                "mean_ca_distance": round(mean(distances), 2),
                "fraction_under_2A": round(fraction(distances, |d| d < 2.0), 3)
            })
        };
        result.insert(name.to_string(), entry);
    }
    Value::Object(result)
}

/// Generate a formatted benchmark report suitable for publication.
pub fn generate_benchmark_report(batch_results: &Value, dataset_name: &str, backend_name: &str) -> Value {
    let get_or = |obj: &Value, key: &str, default: Value| obj.get(key).cloned().unwrap_or(default);

    let summary = get_or(batch_results, "summary", json!({}));
    let per_target: Vec<Value> = batch_results
        .get("per_target")
        .and_then(Value::as_array)
        .cloned()
        .unwrap_or_default();

    // Leaderboard entry format.
    let leaderboard_entry = json!({
        "backend": backend_name,
        "dataset": dataset_name,
        "n_targets": get_or(&summary, "total_targets", json!(0)),
        "mean_rmsd": get_or(&summary, "mean_rmsd", Value::Null),
        "median_rmsd": get_or(&summary, "median_rmsd", Value::Null),
        "mean_gdt_ts": get_or(&summary, "mean_gdt_ts", Value::Null),
        "median_gdt_ts": get_or(&summary, "median_gdt_ts", Value::Null),
        "timestamp": now_ts()
    });

    // Per-bucket accuracy across all targets, in first-seen order.
    let mut all_bucket_data: IndexMap<String, Vec<f64>> = IndexMap::new();
    for result in &per_target {
        if has_error(result) {
            continue;
        }
        let Some(buckets) = result.get("accuracy_by_plddt_bucket").and_then(Value::as_object) else {
            continue;
        };
        for (bucket, data) in buckets {
            if let Some(m) = data.get("mean_ca_distance").and_then(Value::as_f64) {
                all_bucket_data.entry(bucket.clone()).or_default().push(m);
            }
        }
    }

    let mut aggregated = Map::new();
    for (bucket, values) in &all_bucket_data {
        aggregated.insert(
            bucket.clone(),
            json!({
                "mean_ca_distance_across_targets": round(mean(values), 2),
                "n_targets_with_data": values.len()
            }),
        );
    }

    let dataset = benchmark_datasets()
        .get(dataset_name)
        .cloned()
        .unwrap_or_else(|| json!({ "name": dataset_name }));

    json!({
        "report_type": "benchmark",
        "dataset": dataset,
        "leaderboard_entry": leaderboard_entry,
        "plddt_calibration": Value::Object(aggregated),
        "full_results": batch_results.clone(),
        "citation": "If you use this benchmark in your research, please cite: FoldCopilot (https://github.com/adarsh/FoldCopilot)"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tools::ensemble::tests::{make_pdb, PDB_A, PDB_B};

    // Fixtures generated from the Python implementation.
    const PY_BM_PAIR: &str = r##"{"target":"t1","aligned_residues":16,"ca_rmsd":2.26,"gdt_ts":0.8125,"gdt_1A":0.75,"gdt_2A":0.75,"gdt_4A":0.75,"gdt_8A":1.0,"mean_ca_distance":1.29,"median_ca_distance":0.3,"max_ca_distance":4.5,"plddt_accuracy_correlation":-0.159,"accuracy_by_plddt_bucket":{"very_high_gt90":{"count":4,"mean_ca_distance":1.15,"fraction_under_2A":0.75},"high_70_90":{"count":9,"mean_ca_distance":1.66,"fraction_under_2A":0.667},"low_50_70":{"count":3,"mean_ca_distance":0.37,"fraction_under_2A":1.0},"very_low_lt50":{"count":0}}}"##;
    const PY_BM_PAIR_IDENTICAL: &str = r##"{"target":"t_same","aligned_residues":16,"ca_rmsd":0.0,"gdt_ts":1.0,"gdt_1A":1.0,"gdt_2A":1.0,"gdt_4A":1.0,"gdt_8A":1.0,"mean_ca_distance":0.0,"median_ca_distance":0.0,"max_ca_distance":0.0,"plddt_accuracy_correlation":null,"accuracy_by_plddt_bucket":{"very_high_gt90":{"count":4,"mean_ca_distance":0.0,"fraction_under_2A":1.0},"high_70_90":{"count":9,"mean_ca_distance":0.0,"fraction_under_2A":1.0},"low_50_70":{"count":3,"mean_ca_distance":0.0,"fraction_under_2A":1.0},"very_low_lt50":{"count":0}}}"##;
    const PY_BM_BATCH_SUMMARY: &str = r##"{"total_targets":2,"successful":2,"failed":0,"mean_rmsd":1.13,"median_rmsd":1.13,"mean_gdt_ts":0.9062,"median_gdt_ts":0.9062,"best_target":"t2","worst_target":"t1"}"##;
    const PY_BM_BATCH_PER_TARGET: &str = r##"[{"target":"t1","aligned_residues":16,"ca_rmsd":2.26,"gdt_ts":0.8125,"gdt_1A":0.75,"gdt_2A":0.75,"gdt_4A":0.75,"gdt_8A":1.0,"mean_ca_distance":1.29,"median_ca_distance":0.3,"max_ca_distance":4.5,"plddt_accuracy_correlation":-0.159,"accuracy_by_plddt_bucket":{"very_high_gt90":{"count":4,"mean_ca_distance":1.15,"fraction_under_2A":0.75},"high_70_90":{"count":9,"mean_ca_distance":1.66,"fraction_under_2A":0.667},"low_50_70":{"count":3,"mean_ca_distance":0.37,"fraction_under_2A":1.0},"very_low_lt50":{"count":0}}},{"target":"t2","aligned_residues":16,"ca_rmsd":0.0,"gdt_ts":1.0,"gdt_1A":1.0,"gdt_2A":1.0,"gdt_4A":1.0,"gdt_8A":1.0,"mean_ca_distance":0.0,"median_ca_distance":0.0,"max_ca_distance":0.0,"plddt_accuracy_correlation":null,"accuracy_by_plddt_bucket":{"very_high_gt90":{"count":4,"mean_ca_distance":0.0,"fraction_under_2A":1.0},"high_70_90":{"count":9,"mean_ca_distance":0.0,"fraction_under_2A":1.0},"low_50_70":{"count":3,"mean_ca_distance":0.0,"fraction_under_2A":1.0},"very_low_lt50":{"count":0}}}]"##;

    fn compact(v: &Value) -> String {
        serde_json::to_string(v).unwrap()
    }

    // ---- TestListBenchmarks ----

    #[test]
    fn list_has_datasets() {
        let result = list_benchmark_datasets();
        assert!(result.get("datasets").is_some());
        assert!(result["datasets"].get("disprot_hallucination").is_some());
        assert!(result["datasets"].get("casp16_monomers").is_some());
    }

    // ---- TestEvaluateStructurePair ----

    #[test]
    fn evaluate_identical() {
        let pdb = make_pdb(&[
            ("ALA", 1, 1.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 4.0, 0.0, 0.0, 85.0),
            ("VAL", 3, 7.0, 0.0, 0.0, 80.0),
            ("LEU", 4, 10.0, 0.0, 0.0, 75.0),
            ("ILE", 5, 13.0, 0.0, 0.0, 92.0),
        ]);
        let result = evaluate_structure_pair(&pdb, &pdb, json!("test_identical")).unwrap();
        assert_eq!(result["ca_rmsd"], json!(0.0));
        assert_eq!(result["gdt_ts"], json!(1.0));
        assert_eq!(result["gdt_1A"], json!(1.0));
        assert_eq!(result["target"], json!("test_identical"));
    }

    #[test]
    fn evaluate_shifted() {
        let pred = make_pdb(&[
            ("ALA", 1, 0.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 3.0, 0.0, 0.0, 85.0),
            ("VAL", 3, 6.0, 0.0, 0.0, 40.0), // low pLDDT
        ]);
        let reference = make_pdb(&[
            ("ALA", 1, 1.5, 0.0, 0.0, 90.0),
            ("GLY", 2, 4.5, 0.0, 0.0, 85.0),
            ("VAL", 3, 16.0, 0.0, 0.0, 40.0), // 10A off
        ]);
        let result = evaluate_structure_pair(&pred, &reference, json!("test_shifted")).unwrap();
        assert!(result["ca_rmsd"].as_f64().unwrap() > 0.0);
        assert!(result["gdt_ts"].as_f64().unwrap() < 1.0);
        assert_eq!(result["aligned_residues"], json!(3));
    }

    #[test]
    fn evaluate_empty_pdb_returns_error() {
        let result = evaluate_structure_pair("", "ATOM...", json!("bad")).unwrap();
        assert!(result.get("error").is_some());
        assert_eq!(result["target"], json!("bad"));
    }

    #[test]
    fn evaluate_gdt_components() {
        let pdb = make_pdb(&[
            ("ALA", 1, 0.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 3.0, 0.0, 0.0, 80.0),
        ]);
        let result = evaluate_structure_pair(&pdb, &pdb, json!("target")).unwrap();
        assert_eq!(result["gdt_1A"], json!(1.0));
        assert_eq!(result["gdt_2A"], json!(1.0));
        assert_eq!(result["gdt_4A"], json!(1.0));
        assert_eq!(result["gdt_8A"], json!(1.0));
    }

    #[test]
    fn evaluate_plddt_accuracy_correlation() {
        // High pLDDT residue is accurate, low pLDDT is inaccurate.
        let pred = make_pdb(&[
            ("ALA", 1, 0.0, 0.0, 0.0, 95.0),
            ("GLY", 2, 3.0, 0.0, 0.0, 95.0),
            ("VAL", 3, 6.0, 0.0, 0.0, 30.0),
            ("LEU", 4, 9.0, 0.0, 0.0, 30.0),
        ]);
        let reference = make_pdb(&[
            ("ALA", 1, 0.0, 0.0, 0.0, 0.0),
            ("GLY", 2, 3.0, 0.0, 0.0, 0.0),
            ("VAL", 3, 20.0, 0.0, 0.0, 0.0),
            ("LEU", 4, 25.0, 0.0, 0.0, 0.0),
        ]);
        let result = evaluate_structure_pair(&pred, &reference, json!("target")).unwrap();
        assert!(!result["plddt_accuracy_correlation"].is_null());
    }

    #[test]
    fn evaluate_plddt_correlation_null_with_fewer_than_three_matches() {
        let pdb = make_pdb(&[("ALA", 1, 0.0, 0.0, 0.0, 90.0), ("GLY", 2, 3.0, 0.0, 0.0, 80.0)]);
        let result = evaluate_structure_pair(&pdb, &pdb, json!("t")).unwrap();
        assert!(result["plddt_accuracy_correlation"].is_null());
    }

    #[test]
    fn evaluate_matches_python_output_exactly() {
        let out = evaluate_structure_pair(PDB_A, PDB_B, json!("t1")).unwrap();
        assert_eq!(compact(&out), PY_BM_PAIR);
    }

    #[test]
    fn evaluate_identical_matches_python_output_exactly() {
        let out = evaluate_structure_pair(PDB_A, PDB_A, json!("t_same")).unwrap();
        assert_eq!(compact(&out), PY_BM_PAIR_IDENTICAL);
    }

    // ---- TestAccuracyByBucket ----

    #[test]
    fn accuracy_all_buckets() {
        let distances: IndexMap<i64, f64> = [(1, 0.5), (2, 1.0), (3, 3.0), (4, 8.0)].into_iter().collect();
        let plddt: IndexMap<i64, f64> = [(1, 95.0), (2, 80.0), (3, 60.0), (4, 30.0)].into_iter().collect();
        let result = accuracy_by_plddt_bucket(&distances, &plddt);
        assert_eq!(result["very_high_gt90"]["count"], json!(1));
        assert_eq!(result["high_70_90"]["count"], json!(1));
        assert_eq!(result["low_50_70"]["count"], json!(1));
        assert_eq!(result["very_low_lt50"]["count"], json!(1));
    }

    #[test]
    fn accuracy_empty() {
        let result = accuracy_by_plddt_bucket(&IndexMap::new(), &IndexMap::new());
        for bucket in result.as_object().unwrap().values() {
            assert_eq!(bucket["count"], json!(0));
        }
    }

    #[test]
    fn accuracy_bucket_boundaries_are_exclusive_lower() {
        // Python: >90, >70, >50, else. 90.0 falls in the 70-90 bucket.
        let distances: IndexMap<i64, f64> = [(1, 1.0), (2, 1.0), (3, 1.0), (4, 1.0)].into_iter().collect();
        let plddt: IndexMap<i64, f64> = [(1, 90.0), (2, 70.0), (3, 50.0), (4, 49.9)].into_iter().collect();
        let result = accuracy_by_plddt_bucket(&distances, &plddt);
        assert_eq!(result["high_70_90"]["count"], json!(1));
        assert_eq!(result["low_50_70"]["count"], json!(1));
        assert_eq!(result["very_low_lt50"]["count"], json!(2));
    }

    // ---- TestEvaluateBatch ----

    fn batch_pairs() -> Vec<Value> {
        vec![
            json!({"predicted_pdb": PDB_A, "reference_pdb": PDB_B, "target_name": "t1"}),
            json!({"predicted_pdb": PDB_A, "reference_pdb": PDB_A, "target_name": "t2"}),
        ]
    }

    #[test]
    fn batch_summary_counts() {
        let pdb = make_pdb(&[
            ("ALA", 1, 1.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 4.0, 0.0, 0.0, 85.0),
            ("VAL", 3, 7.0, 0.0, 0.0, 80.0),
        ]);
        let pairs = vec![
            json!({"predicted_pdb": pdb, "reference_pdb": pdb, "target_name": "t1"}),
            json!({"predicted_pdb": pdb, "reference_pdb": pdb, "target_name": "t2"}),
        ];
        let result = evaluate_batch(&pairs).unwrap();
        assert_eq!(result["summary"]["total_targets"], json!(2));
        assert_eq!(result["summary"]["successful"], json!(2));
        assert_eq!(result["summary"]["mean_rmsd"], json!(0.0));
        assert!(result.get("elapsed_seconds").is_some());
    }

    #[test]
    fn batch_empty() {
        let result = evaluate_batch(&[]).unwrap();
        assert_eq!(result["summary"]["total_targets"], json!(0));
        assert_eq!(result["summary"]["successful"], json!(0));
        assert_eq!(result["summary"]["failed"], json!(0));
        assert_eq!(result["per_target"], json!([]));
    }

    #[test]
    fn batch_counts_failures_and_skips_them_in_stats() {
        let pairs = vec![
            json!({"predicted_pdb": PDB_A, "reference_pdb": PDB_A, "target_name": "good"}),
            json!({"predicted_pdb": "", "reference_pdb": PDB_A, "target_name": "bad"}),
        ];
        let result = evaluate_batch(&pairs).unwrap();
        assert_eq!(result["summary"]["successful"], json!(1));
        assert_eq!(result["summary"]["failed"], json!(1));
        assert_eq!(result["summary"]["best_target"], json!("good"));
        assert_eq!(result["summary"]["worst_target"], json!("good"));
    }

    #[test]
    fn batch_all_failed_has_short_summary() {
        let pairs = vec![json!({"predicted_pdb": "", "reference_pdb": "", "target_name": "x"})];
        let result = evaluate_batch(&pairs).unwrap();
        assert_eq!(result["summary"], json!({"total_targets": 1, "successful": 0, "failed": 1}));
    }

    #[test]
    fn batch_default_target_name_and_null_passthrough() {
        let pairs = vec![
            json!({"predicted_pdb": PDB_A, "reference_pdb": PDB_A}),
            json!({"predicted_pdb": PDB_A, "reference_pdb": PDB_A, "target_name": null}),
        ];
        let result = evaluate_batch(&pairs).unwrap();
        assert_eq!(result["per_target"][0]["target"], json!("target_1"));
        assert_eq!(result["per_target"][1]["target"], Value::Null);
    }

    #[test]
    fn batch_missing_predicted_pdb_is_error() {
        let pairs = vec![json!({"reference_pdb": PDB_A})];
        assert!(evaluate_batch(&pairs).is_err());
    }

    #[test]
    fn batch_missing_reference_pdb_is_error() {
        let pairs = vec![json!({"predicted_pdb": PDB_A})];
        assert!(evaluate_batch(&pairs).is_err());
    }

    #[test]
    fn batch_matches_python_output_exactly() {
        let result = evaluate_batch(&batch_pairs()).unwrap();
        assert_eq!(compact(&result["summary"]), PY_BM_BATCH_SUMMARY);
        assert_eq!(compact(&result["per_target"]), PY_BM_BATCH_PER_TARGET);
    }

    // ---- TestGenerateReport ----

    #[test]
    fn report_structure() {
        let pdb = make_pdb(&[
            ("ALA", 1, 1.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 4.0, 0.0, 0.0, 85.0),
            ("VAL", 3, 7.0, 0.0, 0.0, 80.0),
        ]);
        let pairs = vec![json!({"predicted_pdb": pdb, "reference_pdb": pdb, "target_name": "t1"})];
        let batch = evaluate_batch(&pairs).unwrap();
        let report = generate_benchmark_report(&batch, "custom", "boltz2");
        assert_eq!(report["report_type"], json!("benchmark"));
        assert_eq!(report["leaderboard_entry"]["backend"], json!("boltz2"));
        assert_eq!(report["leaderboard_entry"]["mean_rmsd"], json!(0.0));
        assert!(report.get("citation").is_some());
        assert_eq!(report["dataset"]["name"], json!("Custom Dataset"));
    }

    #[test]
    fn report_unknown_dataset_falls_back_to_name() {
        let report = generate_benchmark_report(&json!({}), "my_set", "unknown");
        assert_eq!(report["dataset"], json!({"name": "my_set"}));
        assert_eq!(report["leaderboard_entry"]["n_targets"], json!(0));
        assert!(report["leaderboard_entry"]["mean_rmsd"].is_null());
        assert_eq!(report["plddt_calibration"], json!({}));
        assert_eq!(report["full_results"], json!({}));
    }

    #[test]
    fn report_aggregates_buckets_across_targets() {
        let batch = json!({
            "summary": {"total_targets": 2, "mean_rmsd": 1.5},
            "per_target": [
                {"target": "a", "accuracy_by_plddt_bucket": {
                    "very_high_gt90": {"count": 2, "mean_ca_distance": 1.0, "fraction_under_2A": 1.0},
                    "high_70_90": {"count": 0}}},
                {"target": "b", "accuracy_by_plddt_bucket": {
                    "very_high_gt90": {"count": 1, "mean_ca_distance": 2.0, "fraction_under_2A": 0.0}}},
                {"error": "x", "target": "c"}
            ]
        });
        let report = generate_benchmark_report(&batch, "casp16_monomers", "af3");
        let cal = &report["plddt_calibration"];
        assert_eq!(cal["very_high_gt90"]["mean_ca_distance_across_targets"], json!(1.5));
        assert_eq!(cal["very_high_gt90"]["n_targets_with_data"], json!(2));
        assert!(cal.get("high_70_90").is_none());
        assert_eq!(report["dataset"]["reference"], json!("PMC 12157625"));
        assert_eq!(report["leaderboard_entry"]["n_targets"], json!(2));
        assert_eq!(
            report["citation"],
            json!("If you use this benchmark in your research, please cite: FoldCopilot (https://github.com/adarsh/FoldCopilot)")
        );
    }

    #[test]
    fn report_timestamp_is_recent_epoch_seconds() {
        let report = generate_benchmark_report(&json!({}), "custom", "x");
        let ts = report["leaderboard_entry"]["timestamp"].as_f64().unwrap();
        assert!(ts > 1.7e9);
    }
}
