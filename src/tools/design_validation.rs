//! Design validation (port of `tools/design_validation.py`).
use anyhow::{Result, anyhow};
use indexmap::IndexMap;
use serde_json::{Value, json};

use crate::util::py::{parse_float, parse_int, round, slice, splitlines, strip};

/// Builtin `sum()` over floats: a plain sequential loop (not numpy's pairwise sum).
fn seq_sum(values: &[f64]) -> f64 {
    let mut total = 0.0;
    for &v in values {
        total += v;
    }
    total
}

/// One low-confidence region: `(chain, res_seq, b_factor)` entries.
fn region(span: &[(String, i64, f64)]) -> Value {
    let bs: Vec<f64> = span.iter().map(|x| x.2).collect();
    json!({
        "chain": span[0].0,
        "start": span[0].1,
        "end": span[span.len() - 1].1,
        "length": span.len(),
        "mean_confidence": round(seq_sum(&bs) / span.len() as f64, 1),
    })
}

pub fn validate_design(pdb_content: &str, design_tool: &str, design_intent: &str) -> Result<Value> {
    let lines = splitlines(strip(pdb_content));

    // Extract CA atoms and B-factors, keyed by (chain, res_seq) in insertion order.
    let mut residues: IndexMap<(String, i64), f64> = IndexMap::new();
    for line in lines {
        if line.starts_with("ATOM") && strip(slice(line, 12, 16)) == "CA" {
            let res_seq = parse_int(strip(slice(line, 22, 26)))?;
            let chain = slice(line, 21, 22);
            if chain.is_empty() {
                return Err(anyhow!("string index out of range"));
            }
            let b_factor = parse_float(strip(slice(line, 60, 66)))?;
            residues.insert((chain.to_string(), res_seq), b_factor);
        }
    }

    if residues.is_empty() {
        return Ok(json!({
            "status": "error",
            "message": "No CA atoms found in PDB content. Ensure valid PDB format."
        }));
    }

    let b_factors: Vec<f64> = residues.values().copied().collect();
    let n_residues = b_factors.len();
    let mean_confidence = seq_sum(&b_factors) / n_residues as f64;

    // Confidence bucketing (pLDDT-style), as percentages.
    let pct = |pred: &dyn Fn(f64) -> bool| -> f64 {
        b_factors.iter().filter(|&&b| pred(b)).count() as f64 / n_residues as f64 * 100.0
    };
    let very_high = pct(&|b: f64| b > 90.0);
    let confident = pct(&|b: f64| 70.0 < b && b <= 90.0);
    let low = pct(&|b: f64| 50.0 < b && b <= 70.0);
    let very_low = pct(&|b: f64| b <= 50.0);

    // Low-confidence spans: runs of b < 70 with at least 3 residues, in (chain, res) order.
    let mut sorted: Vec<((String, i64), f64)> = residues.iter().map(|(k, v)| (k.clone(), *v)).collect();
    sorted.sort_by(|a, b| a.0.cmp(&b.0));

    let mut low_conf_regions: Vec<Value> = Vec::new();
    let mut current_span: Vec<(String, i64, f64)> = Vec::new();
    for ((chain, res_seq), b) in sorted {
        if b < 70.0 {
            current_span.push((chain, res_seq, b));
        } else {
            if current_span.len() >= 3 {
                low_conf_regions.push(region(&current_span));
            }
            current_span.clear();
        }
    }
    if current_span.len() >= 3 {
        low_conf_regions.push(region(&current_span));
    }

    let guidance = design_guidance(design_tool, mean_confidence, very_low, low_conf_regions.len());

    // Quality verdict.
    let (verdict, verdict_text) = if mean_confidence > 85.0 && very_low < 5.0 {
        ("high_quality", "Design has high structural confidence. Suitable for experimental validation.")
    } else if mean_confidence > 70.0 && very_low < 15.0 {
        (
            "moderate_quality",
            "Design has moderate confidence. Consider redesigning low-confidence regions before experimental work.",
        )
    } else {
        (
            "low_quality",
            "Design has significant low-confidence regions. Structural reliability is uncertain. Recommend redesign.",
        )
    };

    let recommendation = if verdict != "high_quality" {
        "Re-predict with Boltz-2 or Protenix-v2 and compare via compare_predictions() for ensemble validation."
    } else {
        "Consider direct experimental validation."
    };

    Ok(json!({
        "status": "success",
        "design_tool": design_tool,
        "design_intent": design_intent,
        "n_residues": n_residues,
        "mean_confidence": round(mean_confidence, 1),
        "confidence_distribution": {
            "very_high_pct": round(very_high, 1),
            "confident_pct": round(confident, 1),
            "low_pct": round(low, 1),
            "very_low_pct": round(very_low, 1)
        },
        "low_confidence_regions": low_conf_regions,
        "verdict": verdict,
        "verdict_text": verdict_text,
        "guidance": guidance,
        "recommendation": recommendation
    }))
}

/// Tool-specific design guidance. `n_regions` is `len(regions)` of the Python original.
fn design_guidance(tool: &str, mean_conf: f64, very_low_pct: f64, n_regions: usize) -> Vec<String> {
    let mut guidance: Vec<String> = Vec::new();
    let tool_lower = tool.to_lowercase();

    if tool_lower.contains("bindcraft") {
        guidance.push("BindCraft designs: interface residues with pLDDT < 70 may indicate weak binding. Check interface PAE with compare_predictions().".into());
        if very_low_pct > 10.0 {
            guidance.push("Consider increasing BindCraft optimization cycles or adjusting hotspot residues.".into());
        }
    } else if tool_lower.contains("rfdiffusion") {
        guidance.push("RFdiffusion3 designs: low-confidence backbone regions may need sequence optimization via ProteinMPNN/LigandMPNN.".into());
        if n_regions > 0 {
            guidance.push(format!(
                "Found {n_regions} low-confidence spans — consider constraining these regions in the diffusion process."
            ));
        }
    } else if tool_lower.contains("proteinmpnn") || tool_lower.contains("ligandmpnn") {
        guidance.push("Sequence design output: re-predict structure with Boltz-2 to verify the designed sequence folds as intended.".into());
        guidance.push(
            "Compare designed vs target structure using compare_predictions() for self-consistency check.".into(),
        );
    } else {
        guidance.push("Re-predict this design with at least 2 backends (e.g., Boltz-2 + Protenix-v2) and check ensemble agreement.".into());
    }

    if mean_conf < 70.0 {
        guidance.push("Overall confidence is low. The design may not fold as predicted. Consider iterating on the design before wet-lab work.".into());
    }

    guidance
}

#[cfg(test)]
mod tests {
    use super::*;

    // Fixtures generated from the Python implementation.
    const DV_PDB: &str = r##"ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 92.00           C  
ATOM      2  CA  ALA A   2       0.000   0.000   0.000  1.00 88.00           C  
ATOM      3  CA  ALA A   3       0.000   0.000   0.000  1.00 75.00           C  
ATOM      4  CA  ALA A   4       0.000   0.000   0.000  1.00 66.00           C  
ATOM      5  CA  ALA A   5       0.000   0.000   0.000  1.00 64.00           C  
ATOM      6  CA  ALA A   6       0.000   0.000   0.000  1.00 45.00           C  
ATOM      7  CA  ALA A   7       0.000   0.000   0.000  1.00 30.00           C  
ATOM      8  CA  ALA A   8       0.000   0.000   0.000  1.00 71.00           C  
ATOM      9  CA  ALA A   9       0.000   0.000   0.000  1.00 69.00           C  
ATOM     10  CA  ALA A  10       0.000   0.000   0.000  1.00 68.00           C  
ATOM     11  CA  ALA A  11       0.000   0.000   0.000  1.00 80.00           C  
ATOM     12  CA  ALA A  12       0.000   0.000   0.000  1.00 95.00           C  
ATOM     13  CA  ALA B   1       0.000   0.000   0.000  1.00 40.00           C  
ATOM     14  CA  ALA B   2       0.000   0.000   0.000  1.00 42.00           C  
ATOM     15  CA  ALA B   3       0.000   0.000   0.000  1.00 44.00           C  
ATOM     16  CA  ALA B   4       0.000   0.000   0.000  1.00 50.00           C  
ATOM     17  CA  ALA B   5       0.000   0.000   0.000  1.00 79.00           C  
ATOM     18  CA  ALA B   6       0.000   0.000   0.000  1.00 91.00           C  
END"##;
    const PY_DV_RESULT: &str = r##"{"status":"success","design_tool":"rfdiffusion3","design_intent":"binder for EGFR — test","n_residues":18,"mean_confidence":66.1,"confidence_distribution":{"very_high_pct":16.7,"confident_pct":27.8,"low_pct":22.2,"very_low_pct":33.3},"low_confidence_regions":[{"chain":"A","start":4,"end":7,"length":4,"mean_confidence":51.2},{"chain":"B","start":1,"end":4,"length":4,"mean_confidence":44.0}],"verdict":"low_quality","verdict_text":"Design has significant low-confidence regions. Structural reliability is uncertain. Recommend redesign.","guidance":["RFdiffusion3 designs: low-confidence backbone regions may need sequence optimization via ProteinMPNN/LigandMPNN.","Found 2 low-confidence spans — consider constraining these regions in the diffusion process.","Overall confidence is low. The design may not fold as predicted. Consider iterating on the design before wet-lab work."],"recommendation":"Re-predict with Boltz-2 or Protenix-v2 and compare via compare_predictions() for ensemble validation."}"##;
    const PY_DV_RESULT_BINDCRAFT: &str = r##"{"status":"success","design_tool":"BindCraft","design_intent":"","n_residues":18,"mean_confidence":66.1,"confidence_distribution":{"very_high_pct":16.7,"confident_pct":27.8,"low_pct":22.2,"very_low_pct":33.3},"low_confidence_regions":[{"chain":"A","start":4,"end":7,"length":4,"mean_confidence":51.2},{"chain":"B","start":1,"end":4,"length":4,"mean_confidence":44.0}],"verdict":"low_quality","verdict_text":"Design has significant low-confidence regions. Structural reliability is uncertain. Recommend redesign.","guidance":["BindCraft designs: interface residues with pLDDT < 70 may indicate weak binding. Check interface PAE with compare_predictions().","Consider increasing BindCraft optimization cycles or adjusting hotspot residues.","Overall confidence is low. The design may not fold as predicted. Consider iterating on the design before wet-lab work."],"recommendation":"Re-predict with Boltz-2 or Protenix-v2 and compare via compare_predictions() for ensemble validation."}"##;
    const PY_DV_RESULT_MPNN: &str = r##"{"status":"success","design_tool":"ligandmpnn","design_intent":"x","n_residues":18,"mean_confidence":66.1,"confidence_distribution":{"very_high_pct":16.7,"confident_pct":27.8,"low_pct":22.2,"very_low_pct":33.3},"low_confidence_regions":[{"chain":"A","start":4,"end":7,"length":4,"mean_confidence":51.2},{"chain":"B","start":1,"end":4,"length":4,"mean_confidence":44.0}],"verdict":"low_quality","verdict_text":"Design has significant low-confidence regions. Structural reliability is uncertain. Recommend redesign.","guidance":["Sequence design output: re-predict structure with Boltz-2 to verify the designed sequence folds as intended.","Compare designed vs target structure using compare_predictions() for self-consistency check.","Overall confidence is low. The design may not fold as predicted. Consider iterating on the design before wet-lab work."],"recommendation":"Re-predict with Boltz-2 or Protenix-v2 and compare via compare_predictions() for ensemble validation."}"##;

    /// Same layout as the Python `_make_pdb` helper: chain at column 21.
    fn make_pdb(residues: &[(&str, i64, f64)]) -> String {
        let mut lines: Vec<String> = residues
            .iter()
            .enumerate()
            .map(|(i, &(chain, resseq, bfactor))| {
                format!(
                    "ATOM  {:5}  CA  ALA {chain}{resseq:4}       0.000   0.000   0.000  1.00{bfactor:6.2}           C  ",
                    i + 1
                )
            })
            .collect();
        lines.push("END".to_string());
        lines.join("\n")
    }

    fn chain_a(bs: impl IntoIterator<Item = f64>, start: i64) -> Vec<(&'static str, i64, f64)> {
        bs.into_iter().enumerate().map(|(i, b)| ("A", start + i as i64, b)).collect()
    }

    fn compact(v: &Value) -> String {
        serde_json::to_string(v).unwrap()
    }

    #[test]
    fn high_quality_design() {
        let residues: Vec<(&str, i64, f64)> = (1..=50).map(|i| ("A", i, 92.0)).collect();
        let pdb = make_pdb(&residues);
        let result = validate_design(&pdb, "bindcraft", "test binder").unwrap();
        assert_eq!(result["status"], json!("success"));
        assert_eq!(result["verdict"], json!("high_quality"));
        assert_eq!(result["n_residues"], json!(50));
        assert!(result["mean_confidence"].as_f64().unwrap() > 90.0);
    }

    #[test]
    fn low_quality_design() {
        let residues: Vec<(&str, i64, f64)> = (1..=50).map(|i| ("A", i, 35.0)).collect();
        let pdb = make_pdb(&residues);
        let result = validate_design(&pdb, "rfdiffusion3", "").unwrap();
        assert_eq!(result["verdict"], json!("low_quality"));
        assert!(result["confidence_distribution"]["very_low_pct"].as_f64().unwrap() > 90.0);
    }

    #[test]
    fn empty_pdb() {
        let result = validate_design("HEADER\nEND", "unknown", "").unwrap();
        assert_eq!(result["status"], json!("error"));
        assert_eq!(result["message"], json!("No CA atoms found in PDB content. Ensure valid PDB format."));
    }

    #[test]
    fn low_confidence_spans() {
        let mut residues = chain_a((1..=10).map(|_| 92.0), 1);
        residues.extend(chain_a((11..=20).map(|_| 40.0), 11));
        residues.extend(chain_a((21..=30).map(|_| 92.0), 21));
        let pdb = make_pdb(&residues);
        let result = validate_design(&pdb, "unknown", "").unwrap();
        let regions = result["low_confidence_regions"].as_array().unwrap();
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0]["start"], json!(11));
        assert_eq!(regions[0]["end"], json!(20));
        assert_eq!(regions[0]["length"], json!(10));
    }

    #[test]
    fn short_low_runs_are_not_reported() {
        // Two residues below 70 do not form a region (needs at least 3).
        let residues = chain_a([92.0, 40.0, 40.0, 92.0], 1);
        let result = validate_design(&make_pdb(&residues), "unknown", "").unwrap();
        assert!(result["low_confidence_regions"].as_array().unwrap().is_empty());
    }

    #[test]
    fn design_tool_guidance() {
        let residues: Vec<(&str, i64, f64)> = (1..=20).map(|i| ("A", i, 75.0)).collect();
        let pdb = make_pdb(&residues);
        let result = validate_design(&pdb, "bindcraft", "").unwrap();
        let guidance = result["guidance"].as_array().unwrap();
        assert!(guidance.iter().any(|g| g.as_str().unwrap().contains("BindCraft")));
    }

    #[test]
    fn moderate_quality() {
        let mut residues = chain_a((1..=45).map(|_| 80.0), 1);
        residues.extend(chain_a((46..=50).map(|_| 45.0), 46));
        let result = validate_design(&make_pdb(&residues), "unknown", "").unwrap();
        assert_eq!(result["verdict"], json!("moderate_quality"));
        assert_eq!(
            result["recommendation"],
            json!(
                "Re-predict with Boltz-2 or Protenix-v2 and compare via compare_predictions() for ensemble validation."
            )
        );
    }

    #[test]
    fn high_quality_recommendation_text() {
        let residues: Vec<(&str, i64, f64)> = (1..=10).map(|i| ("A", i, 95.0)).collect();
        let result = validate_design(&make_pdb(&residues), "unknown", "").unwrap();
        assert_eq!(result["recommendation"], json!("Consider direct experimental validation."));
    }

    #[test]
    fn residues_sorted_by_chain_then_residue_number() {
        // Input order is scrambled; spans must be found in (chain, res) order.
        let pdb = make_pdb(&[
            ("B", 1, 40.0),
            ("A", 9, 40.0),
            ("A", 10, 40.0),
            ("A", 11, 40.0),
            ("A", 12, 92.0), // breaks the run so chain A and chain B stay separate
            ("B", 2, 40.0),
            ("B", 3, 40.0),
            ("B", 4, 40.0),
        ]);
        let result = validate_design(&pdb, "unknown", "").unwrap();
        let regions = result["low_confidence_regions"].as_array().unwrap();
        assert_eq!(regions.len(), 2);
        assert_eq!(regions[0]["chain"], json!("A"));
        assert_eq!(regions[0]["start"], json!(9));
        assert_eq!(regions[1]["chain"], json!("B"));
        assert_eq!(regions[1]["start"], json!(1));
        assert_eq!(regions[1]["end"], json!(4));
    }

    #[test]
    fn truncated_ca_line_is_an_error() {
        // The residue-number field is missing, so int() fails as it does in Python.
        let pdb = "ATOM      1  CA  ALA";
        assert!(validate_design(pdb, "unknown", "").is_err());
    }

    #[test]
    fn matches_python_output_exactly() {
        let out = validate_design(DV_PDB, "rfdiffusion3", "binder for EGFR \u{2014} test").unwrap();
        assert_eq!(compact(&out), PY_DV_RESULT);
    }

    #[test]
    fn matches_python_output_bindcraft() {
        let out = validate_design(DV_PDB, "BindCraft", "").unwrap();
        assert_eq!(compact(&out), PY_DV_RESULT_BINDCRAFT);
    }

    #[test]
    fn matches_python_output_ligandmpnn() {
        let out = validate_design(DV_PDB, "ligandmpnn", "x").unwrap();
        assert_eq!(compact(&out), PY_DV_RESULT_MPNN);
    }
}
