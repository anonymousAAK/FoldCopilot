//! Therapeutic vertical packs (port of `tools/verticals.py`).
use anyhow::{anyhow, bail, Result};
use serde_json::{json, Value};

use crate::clients::{afdb, alphafill, alphamissense, tmalphafold};
use crate::context::Ctx;
use crate::tools::confidence;
use crate::util::py;
use crate::util::stats;

/// Python `{"error": str(e)}` for a failed sub-step.
fn err_value(e: impl std::fmt::Display) -> Value {
    json!({ "error": e.to_string() })
}

/// Python `d.get(key, default)` on a JSON object: a present null stays null.
fn get_or(v: &Value, key: &str, default: Value) -> Value {
    v.get(key).cloned().unwrap_or(default)
}

fn get_null(v: &Value, key: &str) -> Value {
    get_or(v, key, Value::Null)
}

/// `len(target_confidence.get("hallucination_warnings", []))`.
fn hallucination_count(report: &Value) -> usize {
    report
        .get("hallucination_warnings")
        .and_then(Value::as_array)
        .map_or(0, Vec::len)
}

/// Antibody Pack — comprehensive antibody structure analysis.
///
/// `light_chain` is `None` for VHH/nanobodies. An empty target id is treated as absent.
pub async fn antibody_analysis(
    ctx: &Ctx,
    heavy_chain: &str,
    light_chain: Option<&str>,
    target_uniprot_id: Option<&str>,
) -> Result<Value> {
    let light = light_chain.filter(|s| !s.is_empty());

    // Identify CDR regions (Kabat numbering approximation)
    let mut cdrs = identify_cdrs(heavy_chain, "heavy");
    if let Some(lc) = light {
        cdrs.extend(identify_cdrs(lc, "light"));
    }

    let mut result = json!({
        "pack": "antibody",
        "heavy_chain_length": py::char_len(heavy_chain),
        "light_chain_length": light.map_or(0, py::char_len),
        "is_nanobody": light_chain.is_none(),
        "predicted_cdrs": cdrs,
        "cdr_warnings": [
            "CDR loops (especially CDR-H3) are inherently flexible and often \
             predicted with low confidence. Low pLDDT in CDRs is expected and \
             does NOT necessarily indicate a bad prediction.",
            "For antibody engineering, experimental validation of CDR conformations \
             is essential. Crystal structures or cryo-EM should be used for \
             lead optimization.",
        ],
    });

    if let Some(target) = target_uniprot_id.filter(|s| !s.is_empty()) {
        result["target_confidence"] = match confidence::assess_confidence(ctx, target).await {
            Ok(tc) => json!({
                "uniprot_id": target,
                "overall_mean_plddt": get_null(&tc, "overall_mean_plddt"),
                "hallucination_count": hallucination_count(&tc),
            }),
            Err(e) => err_value(e),
        };
    }

    result["recommendations"] = json!([
        "Use Boltz-2 or Chai-1 for antibody-antigen co-folding (predict_structure with 2+ chains).",
        "Compare predictions from multiple backends using compare_predictions to identify \
         uncertain CDR loop conformations.",
        "Cross-reference with SAbDab (Structural Antibody Database) for similar antibody structures.",
        "Protenix-v2 (Apache-2.0) is the best open antibody-antigen predictor as of May 2026, \
         with 49-65% success rates on Ab-Ag benchmarks.",
    ]);

    Ok(result)
}

/// Antibody Design Pack — guidance for de novo antibody design campaigns.
///
/// `format` is "VHH", "VHH-Fc" or "mAb".
pub async fn antibody_design_guidance(ctx: &Ctx, target_uniprot_id: &str, format: &str) -> Result<Value> {
    let mut result = json!({
        "pack": "antibody_design",
        "format": format,
        "target_uniprot_id": target_uniprot_id,
    });

    result["target_quality"] = match confidence::assess_confidence(ctx, target_uniprot_id).await {
        Ok(tc) => json!({
            "uniprot_id": target_uniprot_id,
            "overall_mean_plddt": get_null(&tc, "overall_mean_plddt"),
            "hallucination_count": hallucination_count(&tc),
            "note": "Higher target pLDDT generally correlates with better design \
                     outcomes. Targets with extensive disorder may be challenging.",
        }),
        Err(e) => err_value(e),
    };

    result["design_backends"] = json!([
        {
            "name": "Protenix-v2",
            "license": "Apache-2.0",
            "strengths": "Best-in-class for de novo antibody design. 100% target-level \
                          success rate in novelty-controlled VHH-Fc campaigns. Hit rates \
                          up to 48%. Best for VHH and VHH-Fc formats.",
            "reference": "bioRxiv 2026.04.10.717613",
            "recommended_for": ["VHH", "VHH-Fc"],
        },
        {
            "name": "Boltz-2",
            "license": "MIT",
            "strengths": "Good for structure prediction and affinity prediction via \
                          predict_affinity=True. Fast (~20s/GPU). Commercial-safe.",
            "recommended_for": ["validation", "affinity_prediction"],
        },
        {
            "name": "Chai-1",
            "license": "Apache-2.0",
            "strengths": "Multi-modal, good for complex antibody formats and \
                          multi-chain co-folding. Commercial-safe.",
            "recommended_for": ["mAb", "complex_formats"],
        },
    ]);

    result["expected_hit_rates"] = json!({
        "VHH-Fc": "16-48% (Protenix-v2 benchmarks)",
        "VHH": "Similar to VHH-Fc (Protenix-v2 benchmarks)",
        "mAb": "Up to 50% (format-dependent, fewer benchmarks available)",
    });

    result["recommended_workflow"] = json!([
        "1. Assess target confidence with assess_confidence(target_uniprot_id) — \
         higher pLDDT targets generally yield better design outcomes.",
        "2. Predict target structure with predict_structure if not already in AFDB.",
        "3. Use Protenix-v2 for de novo binder design — best available hit rates \
         for VHH/VHH-Fc formats.",
        "4. Validate designed binders with predict_structure using multiple backends \
         (Boltz-2, Chai-1) to check structural plausibility.",
        "5. Compare predictions with compare_predictions to assess CDR confidence \
         and identify uncertain loop conformations.",
        "6. Cross-reference with SAbDab (Structural Antibody Database) for similar \
         known binders to inform design choices.",
    ]);

    result["caveats"] = json!([
        "Hit rates are from controlled benchmarks and may vary on novel targets.",
        "Protenix-v2 benchmarks used novelty-controlled campaigns — real-world \
         performance depends on target tractability.",
        "CDR-H3 loop conformations remain challenging for all prediction methods. \
         Experimental validation is essential for lead candidates.",
        "Affinity maturation and developability optimization are beyond the scope \
         of structure-based design — integrate with sequence-based methods.",
        "All hit rates assume proper experimental validation (SPR, BLI, or ELISA).",
    ]);

    Ok(result)
}

/// Compounds treated as ATP-site ligands (common kinase inhibitors included).
const ATP_SITE_COMPOUNDS: [&str; 9] = ["ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "STU", "STI", "NIL"];

/// Kinase cofactor section (the body of the Python `try` block).
fn kinase_cofactors(cofactors: &Value) -> Result<Value> {
    if !py::truthy(&get_null(cofactors, "available")) {
        return Ok(json!({"available": false}));
    }

    let transplants: &[Value] = cofactors
        .get("transplants")
        .and_then(Value::as_array)
        .map(Vec::as_slice)
        .unwrap_or(&[]);

    let mut atp_related: Vec<&Value> = Vec::new();
    for t in transplants {
        let compound = match t.get("compound_id") {
            None => String::new(),
            Some(Value::String(s)) => s.to_uppercase(),
            Some(other) => bail!("'{}' object has no attribute 'upper'", json_type_name(other)),
        };
        if ATP_SITE_COMPOUNDS.contains(&compound.as_str()) {
            atp_related.push(t);
        }
    }

    let mut compounds = Vec::with_capacity(atp_related.len());
    for t in &atp_related {
        let compound_id = t.get("compound_id").cloned().unwrap_or(Value::Null);
        let source_pdb = t
            .get("source_pdb")
            .cloned()
            .ok_or_else(|| anyhow!("'source_pdb'"))?;
        compounds.push(json!({
            "compound_id": compound_id,
            "compound_name": get_null(t, "compound_name"),
            "source_pdb": source_pdb,
            "rmsd": get_null(t, "rmsd"),
        }));
    }

    Ok(json!({
        "total_transplants": get_null(cofactors, "total_transplants"),
        "atp_site_hits": atp_related.len(),
        "atp_related_compounds": compounds,
    }))
}

/// Python type name for a JSON value, for error messages.
fn json_type_name(v: &Value) -> &'static str {
    match v {
        Value::Null => "NoneType",
        Value::Bool(_) => "bool",
        Value::Number(_) => "int",
        Value::String(_) => "str",
        Value::Array(_) => "list",
        Value::Object(_) => "dict",
    }
}

/// Kinase Pack — kinase-specific structural analysis.
pub async fn kinase_analysis(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let mut result = json!({
        "pack": "kinase",
        "uniprot_id": uniprot_id,
    });

    // Confidence assessment
    result["confidence"] = match afdb::get_plddt_scores(ctx, uniprot_id).await {
        Ok(scores) => json!({
            "mean_plddt": py::round(stats::mean(&scores), 1),
            "residue_count": scores.len(),
        }),
        Err(e) => err_value(e),
    };

    // AlphaMissense
    result["missense"] = match alphamissense::get_missense_predictions(ctx, uniprot_id).await {
        Ok(m) => json!({
            "available": get_or(&m, "available", json!(false)),
            "pathogenic_fraction": get_null(&m, "pathogenic_fraction"),
            "total_variants": get_null(&m, "total_variants"),
        }),
        Err(e) => err_value(e),
    };

    // AlphaFill (cofactors — ATP/ADP binding)
    result["cofactors"] = match alphafill::get_alphafill_data(ctx, uniprot_id).await {
        Ok(c) => kinase_cofactors(&c).unwrap_or_else(|e| err_value(e)),
        Err(e) => err_value(e),
    };

    result["kinase_motifs"] = json!({
        "note": "DFG motif and activation loop positions require sequence annotation. \
                 Cross-reference with KLIFS (Kinase-Ligand Interaction Fingerprints) \
                 for precise kinase domain mapping.",
        "databases": ["KLIFS (klifs.net)", "KinBase", "KinMap"],
    });

    result["recommendations"] = json!([
        "Use Boltz-2 with predict_affinity=True for kinase-inhibitor binding prediction.",
        "Check DFG-in vs DFG-out conformation — critical for inhibitor type selectivity.",
        "Cross-reference AlphaMissense hotspots with ATP binding site proximity.",
        "Compare prediction confidence at the activation loop — often flexible and uncertain.",
        "Boltz-2 affinity prediction works well for small-molecule binding but underperforms \
         sequence-based methods for protein-protein affinity (arXiv 2512.06592). Consider \
         hybrid approaches for PPI.",
    ]);

    Ok(result)
}

/// GPCR Pack — G protein-coupled receptor analysis.
pub async fn gpcr_analysis(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let mut result = json!({
        "pack": "gpcr",
        "uniprot_id": uniprot_id,
    });

    // Confidence
    result["confidence"] = match afdb::get_plddt_scores(ctx, uniprot_id).await {
        Ok(scores) => json!({
            "mean_plddt": py::round(stats::mean(&scores), 1),
            "residue_count": scores.len(),
            "note": "GPCRs typically show high confidence in TM helices \
                     but low confidence in loop regions (ICL3, N/C-termini).",
        }),
        Err(e) => err_value(e),
    };

    // AlphaFill
    result["cofactors"] = match alphafill::get_alphafill_data(ctx, uniprot_id).await {
        Ok(c) => {
            if py::truthy(&get_null(&c, "available")) {
                json!({
                    "total_transplants": get_null(&c, "total_transplants"),
                    "type_summary": get_null(&c, "type_summary"),
                })
            } else {
                json!({"available": false})
            }
        }
        Err(e) => err_value(e),
    };

    // AlphaMissense
    result["missense"] = match alphamissense::get_missense_predictions(ctx, uniprot_id).await {
        Ok(m) => json!({
            "available": get_or(&m, "available", json!(false)),
            "pathogenic_fraction": get_null(&m, "pathogenic_fraction"),
        }),
        Err(e) => err_value(e),
    };

    // TMalphaFold membrane context
    result["membrane_context"] = match tmalphafold::get_membrane_context(ctx, uniprot_id).await {
        Ok(membrane) => membrane,
        Err(e) => err_value(e),
    };

    result["gpcr_context"] = json!({
        "activation_states": "GPCRs can adopt active, inactive, and intermediate conformations. \
                              AlphaFold typically predicts one dominant conformation — it may not \
                              capture all functionally relevant states.",
        "databases": [
            "GPCRdb (gpcrdb.org) — GPCR-specific annotations",
            "TMalphaFold — membrane protein orientation",
            "OPM (Orientations of Proteins in Membranes)",
        ],
    });

    result["recommendations"] = json!([
        "TM helices should have high pLDDT (>80). Low confidence in TM regions is unusual.",
        "ICL3 (intracellular loop 3) is often disordered — low pLDDT is expected.",
        "N/C-termini are frequently disordered in GPCRs. Check DisProt cross-reference.",
        "For ligand binding analysis, combine AlphaFill transplants with Boltz-2 co-folding.",
        "Protenix-v2 shows improved performance on GPCR targets with VHH-Fc hit rates of 16-88%.",
    ]);

    Ok(result)
}

/// Approximate CDR identification using sequence length heuristics.
///
/// This is a simplified Kabat-like numbering approximation.
/// For production use, integrate ANARCI or IMGT numbering.
pub fn identify_cdrs(sequence: &str, chain_type: &str) -> Vec<Value> {
    let seq_len = py::char_len(sequence);

    match chain_type {
        // Approximate CDR positions for typical heavy chains
        // CDR-H1: ~26-35, CDR-H2: ~50-65, CDR-H3: ~95-102 (variable)
        "heavy" if seq_len >= 110 => vec![
            json!({
                "cdr": "CDR-H1",
                "approximate_start": 26,
                "approximate_end": 35,
                "note": "Framework 1 -> CDR-H1. Usually well-predicted.",
            }),
            json!({
                "cdr": "CDR-H2",
                "approximate_start": 50,
                "approximate_end": 65,
                "note": "CDR-H2. Moderately variable.",
            }),
            json!({
                "cdr": "CDR-H3",
                "approximate_start": 95,
                "approximate_end": seq_len.min(102),
                "note": "CDR-H3. Highly variable length and conformation. \
                         Most likely to have low pLDDT. This is expected.",
            }),
        ],
        "light" if seq_len >= 100 => vec![
            json!({
                "cdr": "CDR-L1",
                "approximate_start": 24,
                "approximate_end": 34,
                "note": "CDR-L1. Variable length.",
            }),
            json!({
                "cdr": "CDR-L2",
                "approximate_start": 50,
                "approximate_end": 56,
                "note": "CDR-L2. Usually short and well-predicted.",
            }),
            json!({
                "cdr": "CDR-L3",
                "approximate_start": 89,
                "approximate_end": 97,
                "note": "CDR-L3. Moderate variability.",
            }),
        ],
        _ => Vec::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(cdrs: &[Value]) -> Vec<&str> {
        cdrs.iter().map(|c| c["cdr"].as_str().unwrap()).collect()
    }

    #[test]
    fn heavy_chain_cdrs() {
        // Typical heavy chain ~120 residues
        let cdrs = identify_cdrs(&"A".repeat(130), "heavy");
        assert_eq!(names(&cdrs), ["CDR-H1", "CDR-H2", "CDR-H3"]);
    }

    #[test]
    fn light_chain_cdrs() {
        let cdrs = identify_cdrs(&"A".repeat(110), "light");
        assert_eq!(names(&cdrs), ["CDR-L1", "CDR-L2", "CDR-L3"]);
    }

    #[test]
    fn short_sequence_has_no_cdrs() {
        assert!(identify_cdrs(&"A".repeat(50), "heavy").is_empty());
    }

    #[test]
    fn length_thresholds_are_inclusive() {
        assert!(identify_cdrs(&"A".repeat(109), "heavy").is_empty());
        assert_eq!(identify_cdrs(&"A".repeat(110), "heavy").len(), 3);
        assert!(identify_cdrs(&"A".repeat(99), "light").is_empty());
        assert_eq!(identify_cdrs(&"A".repeat(100), "light").len(), 3);
    }

    #[test]
    fn unknown_chain_type_has_no_cdrs() {
        assert!(identify_cdrs(&"A".repeat(130), "other").is_empty());
    }

    #[test]
    fn cdr_h3_note_mentions_variability() {
        let cdrs = identify_cdrs(&"A".repeat(130), "heavy");
        let h3 = cdrs.iter().find(|c| c["cdr"] == "CDR-H3").unwrap();
        let note = h3["note"].as_str().unwrap().to_lowercase();
        assert!(note.contains("variable") || note.contains("low plddt"));
    }

    #[test]
    fn cdr_positions_are_valid() {
        let heavy = "A".repeat(130);
        for cdr in identify_cdrs(&heavy, "heavy") {
            let start = cdr["approximate_start"].as_u64().unwrap();
            let end = cdr["approximate_end"].as_u64().unwrap();
            assert!(start > 0);
            assert!(end > start);
            assert!(end <= heavy.len() as u64);
        }
    }

    #[test]
    fn cdr_h3_end_is_capped_at_102() {
        let cdrs = identify_cdrs(&"A".repeat(130), "heavy");
        assert_eq!(cdrs[2]["approximate_end"], 102);
        // Smallest heavy chain with CDRs (110): min(102, 110) = 102.
        let short = identify_cdrs(&"A".repeat(110), "heavy");
        assert_eq!(short[2]["approximate_end"], 102);
    }

    #[tokio::test]
    async fn nanobody_detection() {
        let ctx = Ctx::default();
        let result = antibody_analysis(&ctx, &"A".repeat(130), None, None).await.unwrap();
        assert_eq!(result["is_nanobody"], true);
        assert_eq!(result["light_chain_length"], 0);
        assert_eq!(result["pack"], "antibody");
        assert!(result.get("target_confidence").is_none());
    }

    #[tokio::test]
    async fn full_antibody_has_six_cdrs() {
        let ctx = Ctx::default();
        let result = antibody_analysis(&ctx, &"A".repeat(130), Some(&"G".repeat(110)), None)
            .await
            .unwrap();
        assert_eq!(result["is_nanobody"], false);
        assert_eq!(result["light_chain_length"], 110);
        assert_eq!(result["predicted_cdrs"].as_array().unwrap().len(), 6);
    }

    #[tokio::test]
    async fn antibody_has_warnings_and_recommendations() {
        let ctx = Ctx::default();
        let result = antibody_analysis(&ctx, &"A".repeat(130), None, None).await.unwrap();
        assert!(!result["cdr_warnings"].as_array().unwrap().is_empty());
        assert!(!result["recommendations"].as_array().unwrap().is_empty());
    }
}
