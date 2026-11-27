//! assess_confidence (port of `tools/confidence.py`).
use std::collections::BTreeSet;

use anyhow::{anyhow, bail, Result};
use serde_json::{json, Value};

use crate::clients::{afdb, disprot, mobidb};
use crate::context::Ctx;
use crate::models::confidence::{
    ChainConfidenceSummary, ConfidenceBucket, ConfidenceReport, HallucinationWarning, IdrFlag,
    LowConfidenceSpan, PaeSummary,
};
use crate::util::py::{self, Dict};
use crate::util::stats;

const IDR_PREAMBLE: &str = "For IDR identification, AF2 is preferred over AF3 — AF2 avoids structural \
    hallucinations in disordered regions while AF3 creates them (PubMed 41454828).";

const CONFIDENCE_INTERPRETATION_NOTE: &str = "CASP16 assessment (2026) confirms monomer fold prediction is largely solved. \
    Remaining challenges: multimers (<25% high quality), irregular secondary \
    structures, and interaction-induced conformational changes.";

pub fn bucket(plddt: f64) -> ConfidenceBucket {
    ConfidenceBucket::from_plddt(plddt)
}

/// Half-open index runs `[start, end)` of consecutive scores below `threshold`.
fn runs_below(scores: &[f64], threshold: f64) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut start: Option<usize> = None;
    for (i, &s) in scores.iter().enumerate() {
        if s < threshold {
            if start.is_none() {
                start = Some(i);
            }
        } else if let Some(st) = start.take() {
            runs.push((st, i));
        }
    }
    if let Some(st) = start {
        runs.push((st, scores.len()));
    }
    runs
}

/// Contiguous spans where pLDDT < threshold (defaults 70.0, min_length 3), 1-indexed inclusive.
pub fn find_low_confidence_spans(scores: &[f64], threshold: f64, min_length: usize) -> Vec<LowConfidenceSpan> {
    runs_below(scores, threshold)
        .into_iter()
        .filter(|&(s, e)| e - s >= min_length)
        .map(|(s, e)| {
            let mean = stats::mean(&scores[s..e]);
            LowConfidenceSpan {
                start: s as i64 + 1,
                end: e as i64,
                mean_plddt: py::round(mean, 1),
                bucket: bucket(mean),
                length: (e - s) as i64,
            }
        })
        .collect()
}

/// Spans where pLDDT < threshold (default 50.0): objects {start, end, mean_plddt, length}.
pub fn extract_af2_disorder_regions(scores: &[f64], threshold: f64) -> Vec<Value> {
    runs_below(scores, threshold)
        .into_iter()
        .map(|(s, e)| {
            json!({
                "start": s + 1,
                "end": e,
                "mean_plddt": py::round(stats::mean(&scores[s..e]), 1),
                "length": e - s,
            })
        })
        .collect()
}

/// Read an integer coordinate (`region["start"]` in Python). Accepts ints, integral floats and
/// numeric strings; anything else is an error.
fn coord(region: &Value, key: &str) -> Result<i64> {
    let v = region.get(key).ok_or_else(|| anyhow!("'{key}'"))?;
    match v {
        Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                return Ok(i);
            }
            match n.as_f64() {
                Some(f) if f.is_finite() && f.fract() == 0.0 => Ok(f as i64),
                _ => bail!("'{key}' must be an integer, got {}", py::py_repr(v)),
            }
        }
        Value::String(s) => py::parse_int(s),
        other => bail!("'{key}' must be an integer, got {}", py::py_repr(other)),
    }
}

/// `region.get("annotation")` as an optional string.
fn annotation(region: &Value) -> Option<String> {
    py::get(region, "annotation").map(py::py_str)
}

/// Hallucination warnings for IDR regions (objects with start/end/annotation) where mean pLDDT > 50.
///
/// Python raises on malformed coordinates; this signature has no error channel, so such regions
/// are skipped instead.
pub fn check_hallucinations(scores: &[f64], idr_regions: &[Value], source: &str) -> Vec<HallucinationWarning> {
    let mut warnings = Vec::new();
    for region in idr_regions {
        let (Ok(r_start), Ok(r_end)) = (coord(region, "start"), coord(region, "end")) else {
            continue;
        };
        let start = (r_start - 1).max(0);
        let end = r_end.min(scores.len() as i64);
        if start >= end {
            continue;
        }
        let mean = stats::mean(&scores[start as usize..end as usize]);
        if mean > 50.0 {
            warnings.push(HallucinationWarning {
                start: r_start,
                end: r_end,
                af_mean_plddt: py::round(mean, 1),
                idr_source: source.to_string(),
                idr_annotation: annotation(region),
                severity: if mean > 70.0 { "high" } else { "moderate" }.to_string(),
            });
        }
    }
    warnings
}

fn int_field(v: &Value, key: &str) -> i64 {
    v.get(key).and_then(Value::as_i64).unwrap_or(0)
}

/// The IDR strategy note: how the AF2 disorder spans relate to DisProt/MobiDB annotations.
/// `af2_regions` are the objects produced by [`extract_af2_disorder_regions`].
pub fn build_idr_strategy_note(af2_regions: &[Value], idr_flags: &[IdrFlag]) -> String {
    let mut parts: Vec<String> = vec![IDR_PREAMBLE.to_string()];

    if af2_regions.is_empty() {
        parts.push(
            "No AF2 pLDDT < 50 spans detected — AF2 predicts confident structure throughout the sequence."
                .to_string(),
        );
        return parts.join(" ");
    }

    let total_residues: i64 = af2_regions.iter().map(|r| int_field(r, "length")).sum();
    parts.push(format!(
        "AF2 pLDDT < 50 identifies {} disorder span(s) covering {} residues.",
        af2_regions.len(),
        total_residues
    ));

    let db_ranges: BTreeSet<i64> = idr_flags.iter().flat_map(|f| f.start..=f.end).collect();
    if db_ranges.is_empty() {
        parts.push(
            "No DisProt/MobiDB annotations available for cross-reference; \
             AF2 disorder spans are the sole disorder signal."
                .to_string(),
        );
        return parts.join(" ");
    }

    let mut agreements = 0usize;
    let mut af2_only = 0usize;
    let mut af2_residues: BTreeSet<i64> = BTreeSet::new();
    for region in af2_regions {
        let (s, e) = (int_field(region, "start"), int_field(region, "end"));
        if (s..=e).any(|x| db_ranges.contains(&x)) {
            agreements += 1;
        } else {
            af2_only += 1;
        }
        af2_residues.extend(s..=e);
    }

    if agreements > 0 {
        parts.push(format!(
            "{agreements} AF2 disorder span(s) overlap with DisProt/MobiDB annotations \
             (concordant — high-confidence disorder)."
        ));
    }
    if af2_only > 0 {
        parts.push(format!(
            "{af2_only} AF2 disorder span(s) lack DisProt/MobiDB annotations \
             (novel AF2-only disorder candidates)."
        ));
    }
    let db_only = db_ranges.iter().filter(|x| !af2_residues.contains(x)).count();
    if db_only > 0 {
        parts.push(format!(
            "{db_only} database-annotated IDR residue(s) have AF2 pLDDT >= 50 — \
             potential hallucination risk if using AF3."
        ));
    }

    parts.join(" ")
}

/// Full ConfidenceReport (`model_dump()`) for an AFDB entry.
pub async fn assess_confidence(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let scores = afdb::get_plddt_scores(ctx, uniprot_id).await?;
    let pae_matrix = afdb::get_pae_matrix(ctx, uniprot_id).await?;
    let meta = afdb::get_prediction_metadata(ctx, uniprot_id).await?;
    let disprot_regions = disprot::get_disprot_regions(ctx, uniprot_id).await?;
    let mobidb_regions = mobidb::get_mobidb_regions(ctx, uniprot_id).await?;

    // Chain summary (single chain for AFDB monomers)
    let mut bucket_distribution = Dict::new();
    let dist = [
        ("very_high", stats::fraction(&scores, |x| x > 90.0)),
        ("high", stats::fraction(&scores, |x| x > 70.0 && x <= 90.0)),
        ("low", stats::fraction(&scores, |x| x > 50.0 && x <= 70.0)),
        ("very_low", stats::fraction(&scores, |x| x <= 50.0)),
    ];
    for (k, v) in dist {
        bucket_distribution.insert(k.to_string(), py::num(py::round(v, 3)));
    }
    let mean_plddt = py::round(stats::mean(&scores), 1);
    let median_plddt = py::round(stats::median(&scores), 1);
    let chain = ChainConfidenceSummary {
        chain_id: Some("A".to_string()),
        mean_plddt,
        median_plddt,
        bucket_distribution,
        low_confidence_spans: find_low_confidence_spans(&scores, 70.0, 3),
        residue_count: scores.len() as i64,
    };

    // PAE summary (single chain: no interface)
    let pae_summary = pae_matrix.as_ref().map(|m| {
        let flat: Vec<f64> = m.iter().flatten().copied().collect();
        PaeSummary {
            mean_pae: Some(py::round(stats::mean(&flat), 1)),
            median_pae: Some(py::round(stats::median(&flat), 1)),
            interface_pae: None,
            high_error_fraction: Some(py::round(stats::fraction(&flat, |x| x > 10.0), 3)),
        }
    });

    // IDR flags
    let mut idr_flags = Vec::new();
    for (source, regions) in [("disprot", &disprot_regions), ("mobidb", &mobidb_regions)] {
        for r in regions.iter() {
            idr_flags.push(IdrFlag {
                source: source.to_string(),
                start: coord(r, "start")?,
                end: coord(r, "end")?,
                annotation: annotation(r),
            });
        }
    }

    // Hallucination detection
    let mut hallucination_warnings = check_hallucinations(&scores, &disprot_regions, "disprot");
    hallucination_warnings.extend(check_hallucinations(&scores, &mobidb_regions, "mobidb"));

    // AF2-based disorder detection (dual-model IDR strategy)
    let af2_disorder_regions = extract_af2_disorder_regions(&scores, 50.0);
    let idr_strategy_note = build_idr_strategy_note(&af2_disorder_regions, &idr_flags);

    // Python: str(meta.get("latestVersion", "unknown")); a present JSON null becomes "None".
    let model_version = meta
        .get("latestVersion")
        .cloned()
        .unwrap_or_else(|| json!("unknown"));

    let mut report = ConfidenceReport::new("afdb", vec![chain], mean_plddt, median_plddt);
    report.uniprot_id = Some(uniprot_id.to_string());
    report.model_version = Some(py::py_str(&model_version));
    report.pae_summary = pae_summary;
    report.idr_flags = idr_flags;
    report.hallucination_warnings = hallucination_warnings;
    report.af2_disorder_regions = if af2_disorder_regions.is_empty() {
        None
    } else {
        Some(af2_disorder_regions)
    };
    report.idr_strategy_note = Some(idr_strategy_note);
    report.confidence_interpretation_note = Some(CONFIDENCE_INTERPRETATION_NOTE.to_string());
    report.add_standard_caveats();

    Ok(serde_json::to_value(&report)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a score vector from (value, repeat) runs.
    fn seq(parts: &[(f64, usize)]) -> Vec<f64> {
        parts.iter().flat_map(|&(v, n)| std::iter::repeat(v).take(n)).collect()
    }

    fn region(start: i64, end: i64) -> Value {
        json!({"start": start, "end": end, "annotation": "disorder"})
    }

    fn flag(start: i64, end: i64) -> IdrFlag {
        IdrFlag { source: "disprot".to_string(), start, end, annotation: None }
    }

    #[test]
    fn bucket_boundaries() {
        assert_eq!(bucket(95.0), ConfidenceBucket::VeryHigh);
        assert_eq!(bucket(80.0), ConfidenceBucket::High);
        assert_eq!(bucket(60.0), ConfidenceBucket::Low);
        assert_eq!(bucket(30.0), ConfidenceBucket::VeryLow);
        assert_eq!(bucket(90.0), ConfidenceBucket::High);
        assert_eq!(bucket(90.1), ConfidenceBucket::VeryHigh);
        assert_eq!(bucket(70.0), ConfidenceBucket::Low);
        assert_eq!(bucket(50.0), ConfidenceBucket::VeryLow);
    }

    #[test]
    fn no_low_regions() {
        assert!(find_low_confidence_spans(&seq(&[(90.0, 100)]), 70.0, 3).is_empty());
    }

    #[test]
    fn single_span() {
        let spans = find_low_confidence_spans(&seq(&[(90.0, 10), (40.0, 5), (90.0, 10)]), 70.0, 3);
        assert_eq!(spans.len(), 1);
        assert_eq!(spans[0].start, 11);
        assert_eq!(spans[0].end, 15);
        assert_eq!(spans[0].length, 5);
        assert_eq!(spans[0].mean_plddt, 40.0);
        assert_eq!(spans[0].bucket, ConfidenceBucket::VeryLow);
    }

    #[test]
    fn multiple_spans() {
        let scores = seq(&[(90.0, 5), (40.0, 4), (90.0, 5), (30.0, 6), (90.0, 5)]);
        let spans = find_low_confidence_spans(&scores, 70.0, 3);
        assert_eq!(spans.len(), 2);
        assert_eq!((spans[1].start, spans[1].end, spans[1].length), (15, 20, 6));
    }

    #[test]
    fn min_length_filter() {
        assert!(find_low_confidence_spans(&seq(&[(90.0, 5), (40.0, 2), (90.0, 5)]), 70.0, 3).is_empty());
    }

    #[test]
    fn span_at_end() {
        let spans = find_low_confidence_spans(&seq(&[(90.0, 5), (40.0, 5)]), 70.0, 3);
        assert_eq!(spans.len(), 1);
        assert_eq!(spans[0].start, 6);
        assert_eq!(spans[0].end, 10);
    }

    #[test]
    fn hallucination_high_severity() {
        let warnings = check_hallucinations(&vec![85.0; 100], &[region(20, 40)], "disprot");
        assert_eq!(warnings.len(), 1);
        assert_eq!(warnings[0].severity, "high");
        assert!(warnings[0].af_mean_plddt > 70.0);
        assert_eq!(warnings[0].idr_source, "disprot");
        assert_eq!(warnings[0].idr_annotation.as_deref(), Some("disorder"));
    }

    #[test]
    fn hallucination_moderate_severity() {
        let warnings = check_hallucinations(&vec![60.0; 100], &[region(10, 30)], "mobidb");
        assert_eq!(warnings.len(), 1);
        assert_eq!(warnings[0].severity, "moderate");
    }

    #[test]
    fn no_hallucination_when_af_uncertain() {
        assert!(check_hallucinations(&vec![30.0; 100], &[region(10, 30)], "disprot").is_empty());
    }

    #[test]
    fn no_regions_no_warnings() {
        assert!(check_hallucinations(&vec![85.0; 100], &[], "disprot").is_empty());
    }

    #[test]
    fn coordinates_accept_numeric_strings_and_integral_floats() {
        let region = json!({"start": "21", "end": 40.0});
        let warnings = check_hallucinations(&vec![85.0; 100], &[region], "disprot");
        assert_eq!(warnings.len(), 1);
        assert_eq!((warnings[0].start, warnings[0].end), (21, 40));
        assert_eq!(warnings[0].idr_annotation, None);
    }

    #[test]
    fn malformed_coordinates_are_skipped() {
        let bad = json!({"start": "x", "end": 40});
        assert!(check_hallucinations(&vec![85.0; 100], &[bad], "disprot").is_empty());
    }

    #[test]
    fn af2_disorder_no_disorder() {
        assert!(extract_af2_disorder_regions(&[90.0, 85.0, 80.0, 75.0], 50.0).is_empty());
    }

    #[test]
    fn af2_disorder_single_span() {
        let regions = extract_af2_disorder_regions(&[90.0, 40.0, 35.0, 45.0, 85.0], 50.0);
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0]["start"], 2);
        assert_eq!(regions[0]["end"], 4);
        assert_eq!(regions[0]["length"], 3);
        assert_eq!(regions[0]["mean_plddt"], 40.0);
    }

    #[test]
    fn af2_disorder_multiple_spans() {
        let regions = extract_af2_disorder_regions(&[30.0, 25.0, 80.0, 90.0, 40.0, 35.0], 50.0);
        assert_eq!(regions.len(), 2);
    }

    #[test]
    fn af2_disorder_custom_threshold() {
        let regions = extract_af2_disorder_regions(&[70.0, 65.0, 60.0], 70.0);
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0]["start"], 2);
    }

    #[test]
    fn idr_note_concordant() {
        let af2 = extract_af2_disorder_regions(&seq(&[(90.0, 9), (30.0, 11), (90.0, 5)]), 50.0);
        let note = build_idr_strategy_note(&af2, &[flag(12, 18)]);
        let expected = [
            IDR_PREAMBLE,
            "AF2 pLDDT < 50 identifies 1 disorder span(s) covering 11 residues.",
            "1 AF2 disorder span(s) overlap with DisProt/MobiDB annotations \
             (concordant — high-confidence disorder).",
        ]
        .join(" ");
        assert_eq!(note, expected);
    }

    #[test]
    fn idr_note_af2_only_with_database_only_residues() {
        let af2 = vec![json!({"start": 5, "end": 9, "mean_plddt": 30.0, "length": 5})];
        let note = build_idr_strategy_note(&af2, &[flag(100, 110)]);
        let expected = [
            IDR_PREAMBLE,
            "AF2 pLDDT < 50 identifies 1 disorder span(s) covering 5 residues.",
            "1 AF2 disorder span(s) lack DisProt/MobiDB annotations \
             (novel AF2-only disorder candidates).",
            "11 database-annotated IDR residue(s) have AF2 pLDDT >= 50 — \
             potential hallucination risk if using AF3.",
        ]
        .join(" ");
        assert_eq!(note, expected);
    }

    #[test]
    fn idr_note_no_database_annotations() {
        let af2 = vec![json!({"start": 5, "end": 9, "mean_plddt": 30.0, "length": 5})];
        let note = build_idr_strategy_note(&af2, &[]);
        let expected = [
            IDR_PREAMBLE,
            "AF2 pLDDT < 50 identifies 1 disorder span(s) covering 5 residues.",
            "No DisProt/MobiDB annotations available for cross-reference; \
             AF2 disorder spans are the sole disorder signal.",
        ]
        .join(" ");
        assert_eq!(note, expected);
    }

    #[test]
    fn idr_note_no_af2_spans() {
        let note = build_idr_strategy_note(&[], &[flag(1, 10)]);
        assert_eq!(
            note,
            format!(
                "{IDR_PREAMBLE} No AF2 pLDDT < 50 spans detected — AF2 predicts confident structure throughout the sequence."
            )
        );
    }
}
