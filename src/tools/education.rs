//! Education mode (port of `tools/education.py`).
use serde_json::{Value, json};

use crate::models::confidence::ConfidenceBucket;
use crate::util::py;
use crate::util::py::Dict;

const PLDDT_CITATION: &str = concat!(
    "Jumper et al., Nature 2021. pLDDT is a per-residue confidence ",
    "metric (0-100) representing the predicted lDDT-Ca score. ",
    "See also: EBI's 'Interpreting AlphaFold structures' guide."
);

const PAE_CITATION: &str = concat!(
    "PAE (Predicted Aligned Error) represents the expected position ",
    "error (in Angstroms) of residue X when the structure is aligned ",
    "on residue Y. Evans et al., bioRxiv 2021."
);

const HALLUCINATION_BACKGROUND: &str = concat!(
    "AlphaFold 3 hallucinations in disordered regions: ~22% of IDR ",
    "residues are falsely predicted as ordered (arXiv 2510.15939). ",
    "This is a known limitation, not a bug."
);

/// Plain-language explanation of a pLDDT score (bucket chosen by `ConfidenceBucket::from_plddt`).
pub fn explain_plddt(score: f64) -> Value {
    let bucket = ConfidenceBucket::from_plddt(score);
    let (summary, meaning, action, analogy) = match bucket {
        ConfidenceBucket::VeryHigh => (
            "Very high confidence",
            concat!(
                "AlphaFold is highly confident in both the backbone AND side-chain ",
                "positions at this residue. The local structure is likely correct."
            ),
            concat!(
                "This region is suitable for structure-based analysis: active site ",
                "identification, docking, mutation design, and molecular dynamics."
            ),
            concat!(
                "Think of this like a high-resolution crystal structure region ",
                "(~1.5A resolution equivalent). You can trust atom positions."
            ),
        ),
        ConfidenceBucket::High => (
            "High confidence",
            concat!(
                "AlphaFold is confident in the backbone trace (the overall fold) ",
                "but less certain about exact side-chain rotamers."
            ),
            concat!(
                "The overall fold is trustworthy. Use for domain identification, ",
                "fold classification, and general structural analysis. Be cautious ",
                "about precise side-chain contacts."
            ),
            concat!(
                "Like a medium-resolution crystal structure (~2-3A). ",
                "You know the shape but not every atomic detail."
            ),
        ),
        ConfidenceBucket::Low => (
            "Low confidence",
            concat!(
                "AlphaFold is uncertain about this region. The predicted structure ",
                "may be partially correct but could also be significantly wrong."
            ),
            concat!(
                "DO NOT use this region for precise structural analysis. ",
                "It might be a flexible loop, a crystal packing artifact, ",
                "or an intrinsically disordered region. Validate experimentally."
            ),
            concat!(
                "Like trying to photograph something that's moving. ",
                "You get a blur \u{2014} the general area is right but details are lost."
            ),
        ),
        ConfidenceBucket::VeryLow => (
            "Very low confidence \u{2014} do not interpret",
            concat!(
                "AlphaFold essentially does not know what this region looks like. ",
                "The predicted coordinates are likely meaningless."
            ),
            concat!(
                "IGNORE this region structurally. It is almost certainly ",
                "intrinsically disordered (no fixed 3D structure), a flexible linker, ",
                "or a region that only folds upon binding a partner."
            ),
            concat!(
                "Like a cooked spaghetti noodle \u{2014} it doesn't have a fixed shape. ",
                "AlphaFold had to put atoms somewhere, but those positions are fiction."
            ),
        ),
    };

    json!({
        "score": score,
        "bucket": bucket.as_str(),
        "summary": summary,
        "what_it_means": meaning,
        "what_to_do": action,
        "analogy": analogy,
        "citation": PLDDT_CITATION,
    })
}

/// Plain-language explanation of PAE. `context` is "general", "interface" or "domain".
pub fn explain_pae(mean_pae: f64, context: &str) -> Value {
    let (quality, meaning, action) = if mean_pae < 5.0 {
        (
            "excellent",
            concat!(
                "The relative positions of residues are predicted with high accuracy. ",
                "Domain arrangements and interfaces are likely correct."
            ),
            "Trust the relative domain positioning and interface geometry.",
        )
    } else if mean_pae < 10.0 {
        (
            "moderate",
            concat!(
                "Moderate confidence in relative positioning. Individual domains ",
                "are probably correct, but their exact arrangement may be off."
            ),
            concat!(
                "Trust individual domain structures but be cautious about ",
                "inter-domain angles and distances."
            ),
        )
    } else if mean_pae < 20.0 {
        (
            "poor",
            concat!(
                "Low confidence in relative positioning. Domains may be ",
                "correctly folded individually but their arrangement is uncertain."
            ),
            concat!(
                "Analyze domains separately. Do NOT trust the relative ",
                "orientation of domains or chains. The 'hinge' between domains ",
                "is likely flexible in reality."
            ),
        )
    } else {
        (
            "very poor",
            concat!(
                "AlphaFold has essentially no idea how these regions relate ",
                "to each other spatially. This often indicates intrinsic disorder ",
                "or that the regions only adopt fixed positions when bound to partners."
            ),
            concat!(
                "These regions should be treated as independent structural units. ",
                "Their relative positioning in the prediction is meaningless."
            ),
        )
    };

    let interface_note = match context {
        "interface" => concat!(
            "For protein-protein interfaces, PAE > 10A strongly suggests ",
            "the predicted interface is unreliable. The proteins may interact ",
            "differently or not at all. Validate with co-IP, crosslinking-MS, ",
            "or cryo-EM."
        ),
        "domain" => concat!(
            "For multi-domain proteins, high inter-domain PAE is common and ",
            "often reflects real flexibility. The domains may 'wobble' relative ",
            "to each other. Consider using SAXS or cryo-EM to determine the ",
            "ensemble of domain arrangements."
        ),
        _ => "",
    };

    json!({
        "mean_pae_angstroms": mean_pae,
        "quality": quality,
        "what_it_means": meaning,
        "what_to_do": action,
        "context_note": if interface_note.is_empty() { Value::Null } else { json!(interface_note) },
        "citation": PAE_CITATION,
    })
}

/// Plain-language explanation of a hallucination warning. `severity` is "high" or anything else (moderate).
pub fn explain_hallucination_warning(af_plddt: f64, idr_source: &str, severity: &str) -> Value {
    let plddt = py::fmt_fixed(af_plddt, 0);
    let (headline, explanation, impact, what_to_do) = if severity == "high" {
        (
            "AlphaFold is CONFIDENTLY WRONG here".to_string(),
            format!(
                "AlphaFold predicts an ordered structure (pLDDT {plddt}) \
                 for this region, but {idr_source} \u{2014} a curated database of \
                 experimentally verified disorder \u{2014} says this region is \
                 intrinsically disordered (no fixed structure)."
            ),
            concat!(
                "This is a hallucination. AlphaFold generated a plausible-looking ",
                "structure that does not exist in reality. If you used this region ",
                "for docking, active site analysis, or mutation design, your ",
                "conclusions may be wrong."
            )
            .to_string(),
            concat!(
                "1. Do NOT trust the atomic coordinates in this region.\n",
                "2. This region is likely a flexible loop, linker, or IDR.\n",
                "3. It may fold upon binding a partner (coupled folding).\n",
                "4. Use circular dichroism, NMR, or SAXS to confirm disorder.\n",
                "5. Check the literature for known binding-induced folding."
            )
            .to_string(),
        )
    } else {
        (
            "AlphaFold may be partially wrong here".to_string(),
            format!(
                "AlphaFold predicts moderate structure (pLDDT {plddt}) \
                 for this region, but {idr_source} indicates disorder. \
                 The prediction may capture a transient or partially ordered state."
            ),
            concat!(
                "This region is ambiguous. It might be partially structured or ",
                "conditionally ordered (e.g., folds upon binding). Treat with caution."
            )
            .to_string(),
            concat!(
                "1. Consider this region uncertain, not definitively structured.\n",
                "2. Look for binding partners that might stabilize it.\n",
                "3. Experimental validation recommended before any design work."
            )
            .to_string(),
        )
    };

    json!({
        "headline": headline,
        "severity": severity,
        "explanation": explanation,
        "real_world_impact": impact,
        "what_to_do": what_to_do,
        "background": HALLUCINATION_BACKGROUND,
    })
}

/// Plain-language summary of a full ConfidenceReport (JSON as produced by the report serialiser).
pub fn explain_confidence_report(report: &Value) -> Value {
    // report.get("overall_mean_plddt", 0): missing or null is treated as 0 for the comparisons,
    // while the echoed value is the original JSON value whenever the key is present.
    let plddt_json = report
        .as_object()
        .and_then(|o| o.get("overall_mean_plddt"))
        .cloned()
        .unwrap_or(json!(0));
    let plddt = plddt_json.as_f64().unwrap_or(0.0);

    let hallucinations = list_field(report, "hallucination_warnings");
    let idr_flags = list_field(report, "idr_flags");
    let chain_summaries = list_field(report, "chain_summaries");
    let pae = py::get(report, "pae_summary");

    let has_hallucinations = !hallucinations.is_empty();
    let (verdict, verdict_detail) = if plddt > 85.0 && !has_hallucinations {
        (
            "HIGH CONFIDENCE \u{2014} this prediction is likely reliable",
            concat!(
                "The overall structure has high confidence with no hallucination ",
                "warnings. Individual low-confidence regions (if any) are noted below."
            ),
        )
    } else if plddt > 70.0 && hallucinations.len() <= 2 {
        (
            "MODERATE CONFIDENCE \u{2014} mostly reliable with some caveats",
            concat!(
                "The core structure is probably correct but some regions need ",
                "attention. Check the warnings below."
            ),
        )
    } else if plddt > 50.0 {
        (
            "LOW CONFIDENCE \u{2014} interpret with caution",
            concat!(
                "Significant portions of this structure are uncertain. ",
                "Only use high-confidence regions for analysis."
            ),
        )
    } else {
        (
            "VERY LOW CONFIDENCE \u{2014} this prediction is mostly unreliable",
            concat!(
                "Most of this protein lacks confident structure prediction. ",
                "It may be largely disordered or require binding partners to fold."
            ),
        )
    };

    // Low-confidence regions summary
    let mut low_regions: Vec<String> = Vec::new();
    for chain in &chain_summaries {
        for span in list_field(chain, "low_confidence_spans") {
            low_regions.push(format!(
                "Residues {}-{} (pLDDT {}, {} residues)",
                field_str(span, "start"),
                field_str(span, "end"),
                py::fmt_fixed(field_f64(span, "mean_plddt"), 0),
                field_str(span, "length"),
            ));
        }
    }

    // Hallucination summary
    let hallucination_summary: Vec<String> = hallucinations
        .iter()
        .map(|h| {
            format!(
                "Residues {}-{}: AF predicts order (pLDDT {}) but {} says DISORDERED [{} severity]",
                field_str(h, "start"),
                field_str(h, "end"),
                py::fmt_fixed(field_f64(h, "af_mean_plddt"), 0),
                field_str(h, "idr_source"),
                field_str(h, "severity"),
            )
        })
        .collect();

    // The Python passes the raw JSON values through, so they are echoed unchanged (an int stays an int).
    let pae_explanation = match pae {
        Some(p) if py::truthy(p) => match py::get(p, "mean_pae") {
            Some(m) if py::truthy(m) => {
                let mut explanation = explain_pae(m.as_f64().unwrap_or(0.0), "general");
                explanation["mean_pae_angstroms"] = m.clone();
                explanation
            }
            _ => Value::Null,
        },
        _ => Value::Null,
    };
    let mut plddt_explanation = explain_plddt(plddt);
    plddt_explanation["score"] = plddt_json.clone();

    let mut bottom_line = String::new();
    if plddt > 80.0 && !has_hallucinations {
        bottom_line.push_str("Trust this structure for analysis.");
    }
    if has_hallucinations {
        bottom_line.push_str("Check flagged regions before using.");
    }
    if plddt < 70.0 {
        bottom_line.push_str("Consider experimental validation for key regions.");
    }
    let bottom_line = match py::strip(&bottom_line) {
        "" => "Review the details above for region-specific guidance.".to_string(),
        s => s.to_string(),
    };

    let mut out = Dict::new();
    out.insert("verdict".into(), json!(verdict));
    out.insert("verdict_detail".into(), json!(verdict_detail));
    out.insert("overall_plddt".into(), plddt_json);
    out.insert("plddt_explanation".into(), plddt_explanation);
    out.insert(
        "low_confidence_regions".into(),
        if low_regions.is_empty() {
            json!(["None \u{2014} all regions are confident"])
        } else {
            json!(low_regions)
        },
    );
    out.insert(
        "hallucination_warnings".into(),
        if hallucination_summary.is_empty() {
            json!(["None detected"])
        } else {
            json!(hallucination_summary)
        },
    );
    out.insert("idr_database_hits".into(), json!(idr_flags.len()));
    out.insert("pae_explanation".into(), pae_explanation);
    out.insert("bottom_line".into(), json!(bottom_line));
    Value::Object(out)
}

/// `report.get(key, [])` as a list (missing, null or non-list values count as empty).
fn list_field<'a>(v: &'a Value, key: &str) -> Vec<&'a Value> {
    py::get(v, key)
        .and_then(Value::as_array)
        .map(|a| a.iter().collect())
        .unwrap_or_default()
}

/// `d[key]` rendered with Python `str()`; a missing key renders as `None`.
fn field_str(v: &Value, key: &str) -> String {
    py::py_str(py::get(v, key).unwrap_or(&Value::Null))
}

/// `d[key]` as a float for `:.0f` formatting; missing values count as 0.
fn field_f64(v: &Value, key: &str) -> f64 {
    py::get(v, key).and_then(Value::as_f64).unwrap_or(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plddt_buckets_and_fields() {
        let r = explain_plddt(95.0);
        assert_eq!(r["bucket"], "very_high");
        assert!(
            r["what_it_means"]
                .as_str()
                .unwrap()
                .contains("backbone AND side-chain")
        );
        assert!(!r["analogy"].as_str().unwrap().is_empty());
        assert!(!r["citation"].as_str().unwrap().is_empty());

        assert_eq!(explain_plddt(80.0)["bucket"], "high");
        assert!(
            explain_plddt(80.0)["what_it_means"]
                .as_str()
                .unwrap()
                .contains("backbone")
        );

        let low = explain_plddt(60.0);
        assert_eq!(low["bucket"], "low");
        assert!(low["what_to_do"].as_str().unwrap().contains("DO NOT"));

        let vlow = explain_plddt(30.0);
        assert_eq!(vlow["bucket"], "very_low");
        assert!(vlow["what_to_do"].as_str().unwrap().contains("IGNORE"));
        assert!(vlow["analogy"].as_str().unwrap().contains("spaghetti"));

        // <= 90 is HIGH
        assert_eq!(explain_plddt(90.0)["bucket"], "high");

        for score in [95.0, 80.0, 60.0, 30.0] {
            let r = explain_plddt(score);
            for key in [
                "summary",
                "what_it_means",
                "what_to_do",
                "analogy",
                "citation",
            ] {
                assert!(r.get(key).is_some(), "missing {key}");
            }
        }
    }

    #[test]
    fn plddt_exact_text() {
        let r = explain_plddt(30.0);
        assert_eq!(
            r["summary"],
            "Very low confidence \u{2014} do not interpret"
        );
        assert_eq!(
            r["what_to_do"],
            "IGNORE this region structurally. It is almost certainly intrinsically disordered (no fixed 3D structure), a flexible linker, or a region that only folds upon binding a partner."
        );
        let keys: Vec<&str> = r.as_object().unwrap().keys().map(String::as_str).collect();
        assert_eq!(
            keys,
            [
                "score",
                "bucket",
                "summary",
                "what_it_means",
                "what_to_do",
                "analogy",
                "citation"
            ]
        );
    }

    #[test]
    fn pae_quality_bands() {
        assert_eq!(explain_pae(3.0, "general")["quality"], "excellent");
        assert_eq!(explain_pae(7.0, "general")["quality"], "moderate");
        assert_eq!(explain_pae(15.0, "general")["quality"], "poor");
        assert_eq!(explain_pae(25.0, "general")["quality"], "very poor");
    }

    #[test]
    fn pae_context_notes() {
        let iface = explain_pae(12.0, "interface");
        assert!(
            iface["context_note"]
                .as_str()
                .unwrap()
                .to_lowercase()
                .contains("interface")
        );
        let domain = explain_pae(12.0, "domain");
        assert!(
            domain["context_note"]
                .as_str()
                .unwrap()
                .to_lowercase()
                .contains("domain")
        );
        assert!(explain_pae(12.0, "general")["context_note"].is_null());
    }

    #[test]
    fn hallucination_high_and_moderate() {
        let high = explain_hallucination_warning(85.0, "disprot", "high");
        assert!(
            high["headline"]
                .as_str()
                .unwrap()
                .contains("CONFIDENTLY WRONG")
        );
        assert_eq!(high["severity"], "high");
        assert!(high["explanation"].as_str().unwrap().contains("disprot"));
        assert!(high.get("background").is_some());
        assert!(high["explanation"].as_str().unwrap().contains("(pLDDT 85)"));

        let moderate = explain_hallucination_warning(60.0, "mobidb", "moderate");
        assert!(
            moderate["headline"]
                .as_str()
                .unwrap()
                .contains("partially wrong")
        );
        assert!(moderate["explanation"].as_str().unwrap().contains("mobidb"));

        assert!(high["what_to_do"].as_str().unwrap().contains("1."));
    }

    fn make_report(plddt: f64, hallucinations: Vec<Value>, idr_flags: Vec<Value>) -> Value {
        json!({
            "overall_mean_plddt": plddt,
            "hallucination_warnings": hallucinations,
            "idr_flags": idr_flags,
            "chain_summaries": [
                {"low_confidence_spans": [
                    {"start": 50, "end": 60, "mean_plddt": 45.0, "length": 11}
                ]}
            ],
            "pae_summary": {"mean_pae": 5.0},
        })
    }

    #[test]
    fn verdicts() {
        let v = |p| {
            explain_confidence_report(&make_report(p, vec![], vec![]))["verdict"]
                .as_str()
                .unwrap()
                .to_string()
        };
        assert!(v(90.0).contains("HIGH CONFIDENCE"));
        assert!(v(75.0).contains("MODERATE"));
        assert!(v(55.0).contains("LOW CONFIDENCE"));
        assert!(v(35.0).contains("VERY LOW"));
    }

    #[test]
    fn includes_plddt_explanation() {
        let r = explain_confidence_report(&make_report(85.0, vec![], vec![]));
        assert_eq!(r["plddt_explanation"]["bucket"], "high");
        assert_eq!(r["overall_plddt"], 85.0);
    }

    #[test]
    fn low_regions_summary() {
        let r = explain_confidence_report(&make_report(85.0, vec![], vec![]));
        let regions = r["low_confidence_regions"].as_array().unwrap();
        assert!(!regions.is_empty());
        assert!(regions[0].as_str().unwrap().contains("50-60"));
        assert_eq!(regions[0], "Residues 50-60 (pLDDT 45, 11 residues)");
    }

    #[test]
    fn no_low_regions_fallback() {
        let r = json!({"overall_mean_plddt": 85.0});
        let out = explain_confidence_report(&r);
        assert_eq!(
            out["low_confidence_regions"],
            json!(["None \u{2014} all regions are confident"])
        );
        assert_eq!(out["hallucination_warnings"], json!(["None detected"]));
        assert_eq!(out["idr_database_hits"], 0);
    }

    #[test]
    fn hallucination_summary_text() {
        let h = json!({
            "start": 20, "end": 40,
            "af_mean_plddt": 85.0,
            "idr_source": "disprot",
            "severity": "high",
        });
        let r = explain_confidence_report(&make_report(75.0, vec![h], vec![]));
        let first = r["hallucination_warnings"][0].as_str().unwrap();
        assert!(first.contains("DISORDERED"));
        assert_eq!(
            first,
            "Residues 20-40: AF predicts order (pLDDT 85) but disprot says DISORDERED [high severity]"
        );
    }

    #[test]
    fn no_pae_gives_null() {
        let mut report = make_report(85.0, vec![], vec![]);
        report["pae_summary"] = Value::Null;
        assert!(explain_confidence_report(&report)["pae_explanation"].is_null());
    }

    #[test]
    fn pae_explanation_present() {
        let r = explain_confidence_report(&make_report(85.0, vec![], vec![]));
        // mean_pae 5.0 sits on the excellent/moderate boundary: `< 5` is excellent, so this is moderate.
        assert_eq!(r["pae_explanation"]["quality"], "moderate");
    }

    #[test]
    fn bottom_line_variants() {
        let trust = explain_confidence_report(&make_report(85.0, vec![], vec![]));
        assert_eq!(trust["bottom_line"], "Trust this structure for analysis.");

        let h = json!({"start": 1, "end": 2, "af_mean_plddt": 80.0, "idr_source": "mobidb", "severity": "moderate"});
        let flagged = explain_confidence_report(&make_report(85.0, vec![h], vec![]));
        assert_eq!(
            flagged["bottom_line"],
            "Check flagged regions before using."
        );

        let low = explain_confidence_report(&make_report(60.0, vec![], vec![]));
        assert_eq!(
            low["bottom_line"],
            "Consider experimental validation for key regions."
        );

        let mid = explain_confidence_report(&make_report(75.0, vec![], vec![]));
        assert_eq!(
            mid["bottom_line"],
            "Review the details above for region-specific guidance."
        );
    }

    #[test]
    fn idr_hits_counted() {
        let flag = json!({"source": "disprot", "start": 1, "end": 5, "annotation": null});
        let r = explain_confidence_report(&make_report(85.0, vec![], vec![flag.clone(), flag]));
        assert_eq!(r["idr_database_hits"], 2);
    }
}
