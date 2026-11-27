//! Ensemble comparison and cross-model disagreement detection (port of `tools/ensemble.py`).
use std::collections::HashMap;
use std::path::Path;

use anyhow::Result;
use indexmap::IndexMap;
use serde_json::{Value, json};

use crate::context::expand_tilde;
use crate::models::ensemble::{AgreementLevel, DisagreementSpan, EnsembleReport, ModelSummary, ResidueDisagreement};
use crate::util::py::{fmt_fixed, fmt_pct0, parse_float, parse_int, round, slice, splitlines, strip};
use crate::util::stats::{corrcoef, mean, median};

/// A CA atom parsed from a PDB ATOM record.
#[derive(Debug, Clone, PartialEq)]
pub struct CaAtom {
    pub res_seq: i64,
    pub res_name: String,
    pub xyz: [f64; 3],
}

/// `line.startswith("ATOM") and line[12:16].strip() == "CA"`.
fn is_ca_line(line: &str) -> bool {
    line.starts_with("ATOM") && strip(slice(line, 12, 16)) == "CA"
}

/// CA atoms in file order.
pub fn parse_ca_coords(pdb_text: &str) -> Result<Vec<CaAtom>> {
    let mut cas = Vec::new();
    for line in splitlines(pdb_text) {
        if is_ca_line(line) {
            let res_seq = parse_int(strip(slice(line, 22, 26)))?;
            let res_name = strip(slice(line, 17, 20)).to_string();
            let x = parse_float(strip(slice(line, 30, 38)))?;
            let y = parse_float(strip(slice(line, 38, 46)))?;
            let z = parse_float(strip(slice(line, 46, 54)))?;
            cas.push(CaAtom { res_seq, res_name, xyz: [x, y, z] });
        }
    }
    Ok(cas)
}

/// {res_seq: CA B-factor}, insertion-ordered like a Python dict (later duplicates overwrite).
pub fn parse_plddt_from_pdb(pdb_text: &str) -> Result<IndexMap<i64, f64>> {
    let mut plddt = IndexMap::new();
    for line in splitlines(pdb_text) {
        if is_ca_line(line) {
            let res_seq = parse_int(strip(slice(line, 22, 26)))?;
            let b_factor = parse_float(strip(slice(line, 60, 66)))?;
            plddt.insert(res_seq, b_factor);
        }
    }
    Ok(plddt)
}

/// Per-residue CA-CA distances matched by residue index, in `coords_a` order.
pub fn compute_ca_distances(coords_a: &[CaAtom], coords_b: &[CaAtom]) -> IndexMap<i64, f64> {
    // Dict comprehension semantics: a later duplicate residue index wins.
    let mut map_b: HashMap<i64, [f64; 3]> = HashMap::new();
    for c in coords_b {
        map_b.insert(c.res_seq, c.xyz);
    }
    let mut distances = IndexMap::new();
    for a in coords_a {
        if let Some(b) = map_b.get(&a.res_seq) {
            let dx = a.xyz[0] - b[0];
            let dy = a.xyz[1] - b[1];
            let dz = a.xyz[2] - b[2];
            // np.linalg.norm of a 3-vector: sqrt(dot(x, x)).
            distances.insert(a.res_seq, (dx * dx + dy * dy + dz * dz).sqrt());
        }
    }
    distances
}

/// sqrt(mean(d^2)); +inf when empty.
pub fn compute_rmsd(distances: &IndexMap<i64, f64>) -> f64 {
    if distances.is_empty() {
        return f64::INFINITY;
    }
    let squares: Vec<f64> = distances.values().map(|d| d * d).collect();
    mean(&squares).sqrt()
}

pub fn classify_agreement(
    plddt_a: f64,
    plddt_b: f64,
    ca_distance: Option<f64>,
    plddt_threshold: f64,
    distance_threshold: f64,
) -> AgreementLevel {
    let a_confident = plddt_a >= plddt_threshold;
    let b_confident = plddt_b >= plddt_threshold;

    if !a_confident && !b_confident {
        return AgreementLevel::BothUncertain;
    }

    let Some(dist) = ca_distance else {
        // Can't compare structure, use pLDDT agreement only.
        return if a_confident && b_confident { AgreementLevel::ModerateAgree } else { AgreementLevel::BothUncertain };
    };

    let structures_match = dist < distance_threshold;

    if a_confident && b_confident {
        if structures_match { AgreementLevel::StrongAgree } else { AgreementLevel::Disagree }
    } else if structures_match {
        AgreementLevel::ModerateAgree
    } else {
        AgreementLevel::Disagree
    }
}

/// Contiguous spans of `target_level` (at least `min_length` residues long).
pub fn find_disagreement_spans(
    residues: &[ResidueDisagreement],
    target_level: AgreementLevel,
    min_length: usize,
) -> Vec<DisagreementSpan> {
    let mut spans = Vec::new();
    let mut span_start: Option<usize> = None;

    for (i, r) in residues.iter().enumerate() {
        if r.agreement == target_level {
            if span_start.is_none() {
                span_start = Some(i);
            }
        } else if let Some(s) = span_start.take()
            && i - s >= min_length
        {
            spans.push(make_span(&residues[s..i], target_level));
        }
    }

    // Handle span at end.
    if let Some(s) = span_start
        && residues.len() - s >= min_length
    {
        spans.push(make_span(&residues[s..], target_level));
    }

    spans
}

fn make_span(residues: &[ResidueDisagreement], level: AgreementLevel) -> DisagreementSpan {
    let distances: Vec<f64> = residues.iter().filter_map(|r| r.ca_distance).collect();
    let mean_dist = if distances.is_empty() { None } else { Some(mean(&distances)) };
    let plddt_a: Vec<f64> = residues.iter().map(|r| r.plddt_a).collect();
    let plddt_b: Vec<f64> = residues.iter().map(|r| r.plddt_b).collect();
    let mean_a = mean(&plddt_a);
    let mean_b = mean(&plddt_b);
    let n = residues.len();

    // Python truthiness: None and 0.0 are both falsy, NaN is truthy.
    let dist = mean_dist.filter(|d| *d != 0.0);

    let interpretation = match level {
        AgreementLevel::Disagree => match dist {
            Some(d) => format!(
                "Models disagree across {n} residues (mean CA distance: {} A). \
                 Both models are confident (pLDDT {} vs {}) but predict different structures. \
                 Experimental validation recommended.",
                fmt_fixed(d, 1),
                fmt_fixed(mean_a, 0),
                fmt_fixed(mean_b, 0)
            ),
            None => format!("Models disagree across {n} residues. Experimental validation recommended."),
        },
        AgreementLevel::StrongAgree => match dist {
            Some(d) => format!(
                "Models strongly agree across {n} residues (mean CA distance: {} A, pLDDT {}/{}). \
                 High structural confidence.",
                fmt_fixed(d, 1),
                fmt_fixed(mean_a, 0),
                fmt_fixed(mean_b, 0)
            ),
            None => format!("Models agree across {n} residues."),
        },
        other => format!("{} across {n} residues.", other.as_str()),
    };

    DisagreementSpan {
        start: residues[0].residue_index,
        end: residues[n - 1].residue_index,
        length: n as i64,
        mean_ca_distance: dist.map(|d| round(d, 2)),
        mean_plddt_a: round(mean_a, 1),
        mean_plddt_b: round(mean_b, 1),
        agreement: level,
        interpretation,
    }
}

fn generate_interpretation(
    agreement_frac: f64,
    disagree_frac: f64,
    rmsd: Option<f64>,
    model_a: &str,
    model_b: &str,
) -> String {
    let mut parts: Vec<String> = Vec::new();

    if agreement_frac > 0.9 {
        parts.push(format!(
            "{model_a} and {model_b} show strong overall agreement ({} of residues).",
            fmt_pct0(agreement_frac)
        ));
    } else if agreement_frac > 0.7 {
        parts.push(format!(
            "{model_a} and {model_b} show moderate agreement ({} of residues).",
            fmt_pct0(agreement_frac)
        ));
    } else {
        parts.push(format!(
            "{model_a} and {model_b} show significant disagreement ({} of residues disagree).",
            fmt_pct0(disagree_frac)
        ));
    }

    if let Some(r) = rmsd {
        if r < 2.0 {
            parts.push(format!("Global CA-RMSD is {} A (very similar structures).", fmt_fixed(r, 1)));
        } else if r < 5.0 {
            parts.push(format!("Global CA-RMSD is {} A (moderately similar).", fmt_fixed(r, 1)));
        } else {
            parts.push(format!("Global CA-RMSD is {} A (substantially different structures).", fmt_fixed(r, 1)));
        }
    }

    if disagree_frac > 0.1 {
        parts.push(
            "Regions where both models are confident but predict different \
             structures should be prioritized for experimental validation."
                .to_string(),
        );
    }

    parts.join(" ")
}

/// EnsembleReport (`model_dump()`) or {"error": ...}.
pub fn compare_structures(
    pdb_a: &str,
    pdb_b: &str,
    model_a_name: &str,
    model_b_name: &str,
    plddt_threshold: f64,
    distance_threshold: f64,
) -> Result<Value> {
    // Parse structures (same order as the original, so the first failure is the same).
    let coords_a = parse_ca_coords(pdb_a)?;
    let coords_b = parse_ca_coords(pdb_b)?;
    let plddt_a = parse_plddt_from_pdb(pdb_a)?;
    let plddt_b = parse_plddt_from_pdb(pdb_b)?;

    if coords_a.is_empty() || coords_b.is_empty() {
        return Ok(json!({"error": "Could not parse CA atoms from one or both PDB inputs."}));
    }

    let ca_distances = compute_ca_distances(&coords_a, &coords_b);
    let rmsd = if ca_distances.is_empty() { None } else { Some(compute_rmsd(&ca_distances)) };

    // Per-residue agreement over the sorted intersection of residue indices.
    let mut all_residues: Vec<i64> = plddt_a.keys().copied().filter(|k| plddt_b.contains_key(k)).collect();
    all_residues.sort_unstable();
    if all_residues.is_empty() {
        return Ok(json!({"error": "No overlapping residues between structures."}));
    }

    let residue_agreements: Vec<ResidueDisagreement> = all_residues
        .iter()
        .map(|&res_idx| {
            let pa = plddt_a[&res_idx];
            let pb = plddt_b[&res_idx];
            let dist = ca_distances.get(&res_idx).copied();
            ResidueDisagreement {
                residue_index: res_idx,
                residue_name: None,
                model_a: model_a_name.to_string(),
                model_b: model_b_name.to_string(),
                plddt_a: round(pa, 1),
                plddt_b: round(pb, 1),
                ca_distance: dist.map(|d| round(d, 2)),
                agreement: classify_agreement(pa, pb, dist, plddt_threshold, distance_threshold),
            }
        })
        .collect();

    // Count agreement levels (fractions over all levels).
    let total = residue_agreements.len();
    let mut counts: HashMap<AgreementLevel, f64> = HashMap::new();
    for level in AgreementLevel::ALL {
        let n = residue_agreements.iter().filter(|r| r.agreement == level).count();
        counts.insert(level, n as f64 / total as f64);
    }
    let count_of = |level: AgreementLevel| counts[&level];

    let disagree_spans = find_disagreement_spans(&residue_agreements, AgreementLevel::Disagree, 3);
    let agree_spans = find_disagreement_spans(&residue_agreements, AgreementLevel::StrongAgree, 5);

    // pLDDT correlation and per-model summaries.
    let plddt_vals_a: Vec<f64> = all_residues.iter().map(|r| plddt_a[r]).collect();
    let plddt_vals_b: Vec<f64> = all_residues.iter().map(|r| plddt_b[r]).collect();
    let plddt_corr = corrcoef(&plddt_vals_a, &plddt_vals_b);

    let summary_a = ModelSummary {
        model_name: model_a_name.to_string(),
        mean_plddt: round(mean(&plddt_vals_a), 1),
        median_plddt: round(median(&plddt_vals_a), 1),
        residue_count: plddt_a.len() as i64,
        pdb_path: None,
    };
    let summary_b = ModelSummary {
        model_name: model_b_name.to_string(),
        mean_plddt: round(mean(&plddt_vals_b), 1),
        median_plddt: round(median(&plddt_vals_b), 1),
        residue_count: plddt_b.len() as i64,
        pdb_path: None,
    };

    let agreement_frac = count_of(AgreementLevel::StrongAgree) + count_of(AgreementLevel::ModerateAgree);

    let mut report = EnsembleReport {
        models: vec![summary_a, summary_b],
        residue_count: total as i64,
        mean_ca_rmsd: rmsd.map(|r| round(r, 2)),
        plddt_correlation: Some(round(plddt_corr, 3)),
        agreement_fraction: round(agreement_frac, 3),
        strong_agree_fraction: round(count_of(AgreementLevel::StrongAgree), 3),
        moderate_agree_fraction: round(count_of(AgreementLevel::ModerateAgree), 3),
        disagree_fraction: round(count_of(AgreementLevel::Disagree), 3),
        both_uncertain_fraction: round(count_of(AgreementLevel::BothUncertain), 3),
        disagreement_spans: disagree_spans,
        high_confidence_consensus_spans: agree_spans,
        interpretation: generate_interpretation(
            agreement_frac,
            count_of(AgreementLevel::Disagree),
            rmsd,
            model_a_name,
            model_b_name,
        ),
        caveats: Vec::new(),
    };
    report.add_standard_caveats();

    Ok(serde_json::to_value(&report)?)
}

/// compare_structures on two files (leading `~` expanded); {"error": "File not found: ..."} if missing.
pub fn compare_by_paths(
    pdb_path_a: &str,
    pdb_path_b: &str,
    model_a_name: &str,
    model_b_name: &str,
    plddt_threshold: f64,
    distance_threshold: f64,
) -> Result<Value> {
    // `Path("")` is the current directory in Python, which exists.
    let resolve = |p: &str| if p.is_empty() { std::path::PathBuf::from(".") } else { expand_tilde(p) };
    let path_a = resolve(pdb_path_a);
    let path_b = resolve(pdb_path_b);

    if !Path::new(&path_a).exists() {
        return Ok(json!({"error": format!("File not found: {pdb_path_a}")}));
    }
    if !Path::new(&path_b).exists() {
        return Ok(json!({"error": format!("File not found: {pdb_path_b}")}));
    }

    let pdb_a = std::fs::read_to_string(&path_a)?;
    let pdb_b = std::fs::read_to_string(&path_b)?;

    compare_structures(&pdb_a, &pdb_b, model_a_name, model_b_name, plddt_threshold, distance_threshold)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    // Helper: a PDB CA line formatted exactly like the Python `_pdb_ca_line`.
    fn pdb_ca_line(serial: usize, res_name: &str, res_seq: i64, x: f64, y: f64, z: f64, b: f64) -> String {
        format!("ATOM  {serial:5}  CA  {res_name:<3} A{res_seq:4}    {x:8.3}{y:8.3}{z:8.3}  1.00{b:6.2}           C")
    }

    /// Minimal PDB text. Each tuple: (res_name, res_seq, x, y, z, bfactor).
    pub(crate) fn make_pdb(residues: &[(&str, i64, f64, f64, f64, f64)]) -> String {
        let mut lines: Vec<String> = residues
            .iter()
            .enumerate()
            .map(|(i, &(name, seq, x, y, z, b))| pdb_ca_line(i + 1, name, seq, x, y, z, b))
            .collect();
        lines.push("END".to_string());
        lines.join("\n")
    }

    fn ca(res_idx: i64, name: &str, xyz: [f64; 3]) -> CaAtom {
        CaAtom { res_seq: res_idx, res_name: name.to_string(), xyz }
    }

    fn residue(i: i64, a: AgreementLevel) -> ResidueDisagreement {
        ResidueDisagreement {
            residue_index: i,
            residue_name: None,
            model_a: "a".into(),
            model_b: "b".into(),
            plddt_a: 85.0,
            plddt_b: 80.0,
            ca_distance: Some(if a == AgreementLevel::StrongAgree { 1.0 } else { 6.0 }),
            agreement: a,
        }
    }

    fn make_residues(agreements: &[AgreementLevel]) -> Vec<ResidueDisagreement> {
        agreements.iter().enumerate().map(|(i, &a)| residue(i as i64 + 1, a)).collect()
    }

    // Fixtures generated from the Python implementation (see the scratchpad generator).
    // PDB_A / PDB_B: 16 residues, with a disagreement block (res 6-9), a strong-agreement
    // block, and uncertain residues.
    pub(crate) const PDB_A: &str = r##"ATOM      1  CA  ALA A   1       3.800   0.000   0.400  1.00 92.50           C
ATOM      2  CA  GLY A   2       7.600   1.800   0.800  1.00 88.10           C
ATOM      3  CA  VAL A   3      11.400   3.600   1.200  1.00 75.00           C
ATOM      4  CA  LEU A   4      15.200   0.900   1.600  1.00 71.50           C
ATOM      5  CA  ILE A   5      19.000   2.700   2.000  1.00 72.00           C
ATOM      6  CA  SER A   6      22.800   0.000   2.400  1.00 81.00           C
ATOM      7  CA  THR A   7      26.600   1.800   2.800  1.00 83.40           C
ATOM      8  CA  ASN A   8      30.400   3.600   3.200  1.00 90.90           C
ATOM      9  CA  ALA A   9      34.200   0.900   3.600  1.00 77.70           C
ATOM     10  CA  GLY A  10      38.000   2.700   4.000  1.00 71.00           C
ATOM     11  CA  VAL A  11      41.800   0.000   4.400  1.00 69.90           C
ATOM     12  CA  LEU A  12      45.600   1.800   4.800  1.00 95.00           C
ATOM     13  CA  ILE A  13      49.400   3.600   5.200  1.00 93.30           C
ATOM     14  CA  SER A  14      53.200   0.900   5.600  1.00 60.00           C
ATOM     15  CA  THR A  15      57.000   2.700   6.000  1.00 52.50           C
ATOM     16  CA  ASN A  16      60.800   0.000   6.400  1.00 88.80           C
END"##;

    pub(crate) const PDB_B: &str = r##"ATOM      1  CA  ALA A   1       3.800   0.000   0.400  1.00 91.00           C
ATOM      2  CA  GLY A   2       8.100   1.800   0.800  1.00 87.00           C
ATOM      3  CA  VAL A   3      11.600   3.600   1.200  1.00 72.50           C
ATOM      4  CA  LEU A   4      15.200   0.900   1.600  1.00 74.00           C
ATOM      5  CA  ILE A   5      19.300   2.700   2.000  1.00 75.00           C
ATOM      6  CA  SER A   6      27.300   0.000   2.400  1.00 85.50           C
ATOM      7  CA  THR A   7      31.100   1.800   2.800  1.00 80.00           C
ATOM      8  CA  ASN A   8      34.900   3.600   3.200  1.00 92.00           C
ATOM      9  CA  ALA A   9      38.700   0.900   3.600  1.00 70.00           C
ATOM     10  CA  GLY A  10      38.400   2.700   4.000  1.00 74.00           C
ATOM     11  CA  VAL A  11      42.000   0.000   4.400  1.00 60.00           C
ATOM     12  CA  LEU A  12      45.700   1.800   4.800  1.00 94.00           C
ATOM     13  CA  ILE A  13      49.400   3.600   5.200  1.00 90.10           C
ATOM     14  CA  SER A  14      53.800   0.900   5.600  1.00 65.00           C
ATOM     15  CA  THR A  15      57.300   2.700   6.000  1.00 51.00           C
ATOM     16  CA  ASN A  16      60.800   0.000   6.400  1.00 89.00           C
END"##;

    pub(crate) const PY_ENS_COMPARE: &str = r##"{"models":[{"model_name":"boltz2","mean_plddt":78.9,"median_plddt":79.3,"residue_count":16,"pdb_path":null},{"model_name":"af3","mean_plddt":78.1,"median_plddt":77.5,"residue_count":16,"pdb_path":null}],"residue_count":16,"mean_ca_rmsd":2.26,"plddt_correlation":0.946,"agreement_fraction":0.562,"strong_agree_fraction":0.562,"moderate_agree_fraction":0.0,"disagree_fraction":0.25,"both_uncertain_fraction":0.188,"disagreement_spans":[{"start":6,"end":9,"length":4,"mean_ca_distance":4.5,"mean_plddt_a":83.2,"mean_plddt_b":81.9,"agreement":"disagree","interpretation":"Models disagree across 4 residues (mean CA distance: 4.5 A). Both models are confident (pLDDT 83 vs 82) but predict different structures. Experimental validation recommended."}],"high_confidence_consensus_spans":[{"start":1,"end":5,"length":5,"mean_ca_distance":0.2,"mean_plddt_a":79.8,"mean_plddt_b":79.9,"agreement":"strong_agree","interpretation":"Models strongly agree across 5 residues (mean CA distance: 0.2 A, pLDDT 80/80). High structural confidence."}],"interpretation":"boltz2 and af3 show significant disagreement (25% of residues disagree). Global CA-RMSD is 2.3 A (moderately similar). Regions where both models are confident but predict different structures should be prioritized for experimental validation.","caveats":["Cross-model agreement increases confidence but does not guarantee correctness — models share training data biases.","Disagreement regions warrant experimental validation. Both models may be wrong in the same way for some fold classes.","RMSD comparison assumes aligned sequences. Insertions/deletions inflate RMSD at boundaries.","This assessment is for research use only."]}"##;

    pub(crate) const PY_ENS_IDENTICAL: &str = r##"{"models":[{"model_name":"a","mean_plddt":78.9,"median_plddt":79.3,"residue_count":16,"pdb_path":null},{"model_name":"b","mean_plddt":78.9,"median_plddt":79.3,"residue_count":16,"pdb_path":null}],"residue_count":16,"mean_ca_rmsd":0.0,"plddt_correlation":1.0,"agreement_fraction":0.812,"strong_agree_fraction":0.812,"moderate_agree_fraction":0.0,"disagree_fraction":0.0,"both_uncertain_fraction":0.188,"disagreement_spans":[],"high_confidence_consensus_spans":[{"start":1,"end":10,"length":10,"mean_ca_distance":null,"mean_plddt_a":80.3,"mean_plddt_b":80.3,"agreement":"strong_agree","interpretation":"Models agree across 10 residues."}],"interpretation":"a and b show moderate agreement (81% of residues). Global CA-RMSD is 0.0 A (very similar structures).","caveats":["Cross-model agreement increases confidence but does not guarantee correctness — models share training data biases.","Disagreement regions warrant experimental validation. Both models may be wrong in the same way for some fold classes.","RMSD comparison assumes aligned sequences. Insertions/deletions inflate RMSD at boundaries.","This assessment is for research use only."]}"##;

    fn to_compact(v: &Value) -> String {
        serde_json::to_string(v).unwrap()
    }

    // ---- TestParseCaCoords ----

    #[test]
    fn parse_ca_coords_basic() {
        let pdb = make_pdb(&[("ALA", 1, 1.0, 2.0, 3.0, 85.0)]);
        let coords = parse_ca_coords(&pdb).unwrap();
        assert_eq!(coords.len(), 1);
        assert_eq!(coords[0].res_seq, 1);
        assert_eq!(coords[0].res_name, "ALA");
        assert_eq!(coords[0].xyz, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn parse_ca_coords_multiple_residues() {
        let pdb = make_pdb(&[
            ("ALA", 1, 1.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 4.0, 0.0, 0.0, 80.0),
            ("VAL", 3, 7.0, 0.0, 0.0, 50.0),
        ]);
        assert_eq!(parse_ca_coords(&pdb).unwrap().len(), 3);
    }

    #[test]
    fn parse_ca_coords_rejects_bad_number() {
        let pdb = "ATOM      1  CA  ALA A   x       1.000   2.000   3.000  1.00 85.00           C";
        assert!(parse_ca_coords(pdb).is_err());
    }

    // ---- TestParsePlddt ----

    #[test]
    fn parse_plddt_basic() {
        let pdb = make_pdb(&[("ALA", 1, 0.0, 0.0, 0.0, 85.5), ("GLY", 2, 0.0, 0.0, 0.0, 92.3)]);
        let plddt = parse_plddt_from_pdb(&pdb).unwrap();
        assert_eq!(plddt[&1], 85.5);
        assert_eq!(plddt[&2], 92.3);
    }

    #[test]
    fn parse_plddt_duplicate_residue_keeps_last_value_first_position() {
        let pdb = make_pdb(&[
            ("ALA", 2, 0.0, 0.0, 0.0, 10.0),
            ("GLY", 1, 0.0, 0.0, 0.0, 20.0),
            ("VAL", 2, 0.0, 0.0, 0.0, 30.0),
        ]);
        let plddt = parse_plddt_from_pdb(&pdb).unwrap();
        assert_eq!(plddt.keys().copied().collect::<Vec<_>>(), vec![2, 1]);
        assert_eq!(plddt[&2], 30.0);
    }

    // ---- TestCaDistances ----

    #[test]
    fn ca_distances_identical() {
        let coords = vec![ca(1, "ALA", [0.0, 0.0, 0.0])];
        let distances = compute_ca_distances(&coords, &coords);
        assert_eq!(distances[&1], 0.0);
    }

    #[test]
    fn ca_distances_known_distance() {
        let a = vec![ca(1, "ALA", [0.0, 0.0, 0.0])];
        let b = vec![ca(1, "ALA", [3.0, 4.0, 0.0])];
        let distances = compute_ca_distances(&a, &b);
        assert!((distances[&1] - 5.0).abs() < 0.001);
    }

    #[test]
    fn ca_distances_missing_residue() {
        let a = vec![ca(1, "ALA", [0.0, 0.0, 0.0]), ca(2, "GLY", [1.0, 0.0, 0.0])];
        let b = vec![ca(1, "ALA", [0.0, 0.0, 0.0])];
        let distances = compute_ca_distances(&a, &b);
        assert!(distances.contains_key(&1));
        assert!(!distances.contains_key(&2));
    }

    // ---- TestRMSD ----

    #[test]
    fn rmsd_zero() {
        let d: IndexMap<i64, f64> = [(1, 0.0), (2, 0.0)].into_iter().collect();
        assert_eq!(compute_rmsd(&d), 0.0);
    }

    #[test]
    fn rmsd_known() {
        // RMSD of [3, 4] = sqrt((9+16)/2) = sqrt(12.5) ~ 3.536
        let d: IndexMap<i64, f64> = [(1, 3.0), (2, 4.0)].into_iter().collect();
        assert!((compute_rmsd(&d) - 3.536).abs() < 0.01);
    }

    #[test]
    fn rmsd_empty() {
        assert_eq!(compute_rmsd(&IndexMap::new()), f64::INFINITY);
    }

    // ---- TestClassifyAgreement ----

    #[test]
    fn classify_strong_agree() {
        assert_eq!(classify_agreement(90.0, 85.0, Some(1.5), 70.0, 3.0), AgreementLevel::StrongAgree);
    }

    #[test]
    fn classify_disagree() {
        assert_eq!(classify_agreement(90.0, 85.0, Some(5.0), 70.0, 3.0), AgreementLevel::Disagree);
    }

    #[test]
    fn classify_both_uncertain() {
        assert_eq!(classify_agreement(40.0, 35.0, Some(1.0), 70.0, 3.0), AgreementLevel::BothUncertain);
    }

    #[test]
    fn classify_moderate_agree() {
        // One confident, one not, structures close
        assert_eq!(classify_agreement(85.0, 50.0, Some(2.0), 70.0, 3.0), AgreementLevel::ModerateAgree);
    }

    #[test]
    fn classify_no_distance() {
        assert_eq!(classify_agreement(90.0, 85.0, None, 70.0, 3.0), AgreementLevel::ModerateAgree);
    }

    #[test]
    fn classify_custom_thresholds() {
        assert_eq!(classify_agreement(60.0, 65.0, Some(1.0), 50.0, 3.0), AgreementLevel::StrongAgree);
    }

    // ---- TestDisagreementSpans ----

    #[test]
    fn spans_no_disagreement() {
        let residues = make_residues(&[AgreementLevel::StrongAgree; 10]);
        assert!(find_disagreement_spans(&residues, AgreementLevel::Disagree, 3).is_empty());
    }

    #[test]
    fn spans_single_span() {
        let mut agreements = vec![AgreementLevel::StrongAgree; 5];
        agreements.extend([AgreementLevel::Disagree; 4]);
        agreements.extend([AgreementLevel::StrongAgree; 5]);
        let residues = make_residues(&agreements);
        let spans = find_disagreement_spans(&residues, AgreementLevel::Disagree, 3);
        assert_eq!(spans.len(), 1);
        assert_eq!(spans[0].start, 6);
        assert_eq!(spans[0].end, 9);
        assert_eq!(spans[0].length, 4);
    }

    #[test]
    fn spans_min_length_filter() {
        let mut agreements = vec![AgreementLevel::StrongAgree; 5];
        agreements.extend([AgreementLevel::Disagree; 2]); // too short
        agreements.extend([AgreementLevel::StrongAgree; 5]);
        let residues = make_residues(&agreements);
        assert!(find_disagreement_spans(&residues, AgreementLevel::Disagree, 3).is_empty());
    }

    #[test]
    fn spans_span_at_end() {
        let mut agreements = vec![AgreementLevel::StrongAgree; 5];
        agreements.extend([AgreementLevel::Disagree; 4]);
        let residues = make_residues(&agreements);
        let spans = find_disagreement_spans(&residues, AgreementLevel::Disagree, 3);
        assert_eq!(spans.len(), 1);
        assert_eq!(spans[0].end, 9);
    }

    #[test]
    fn spans_find_agree_spans() {
        let residues = make_residues(&[AgreementLevel::StrongAgree; 10]);
        let spans = find_disagreement_spans(&residues, AgreementLevel::StrongAgree, 5);
        assert_eq!(spans.len(), 1);
        assert_eq!(spans[0].length, 10);
    }

    #[test]
    fn span_zero_mean_distance_is_none_with_alternate_text() {
        // Python: `if mean_dist` is falsy for 0.0, so mean_ca_distance is None and the
        // short interpretation is used.
        let residues: Vec<ResidueDisagreement> = (1..=5)
            .map(|i| ResidueDisagreement {
                residue_index: i,
                residue_name: None,
                model_a: "a".into(),
                model_b: "b".into(),
                plddt_a: 90.0,
                plddt_b: 90.0,
                ca_distance: Some(0.0),
                agreement: AgreementLevel::StrongAgree,
            })
            .collect();
        let spans = find_disagreement_spans(&residues, AgreementLevel::StrongAgree, 5);
        assert_eq!(spans[0].mean_ca_distance, None);
        assert_eq!(spans[0].interpretation, "Models agree across 5 residues.");
    }

    // ---- TestCompareStructures ----

    #[test]
    fn compare_identical_structures() {
        let pdb = make_pdb(&[
            ("ALA", 1, 1.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 4.0, 0.0, 0.0, 85.0),
            ("VAL", 3, 7.0, 0.0, 0.0, 80.0),
            ("LEU", 4, 10.0, 0.0, 0.0, 88.0),
            ("ILE", 5, 13.0, 0.0, 0.0, 92.0),
        ]);
        let result = compare_structures(&pdb, &pdb, "boltz2", "af3", 70.0, 3.0).unwrap();
        assert_eq!(result["mean_ca_rmsd"], json!(0.0));
        assert_eq!(result["agreement_fraction"], json!(1.0));
        assert_eq!(result["disagree_fraction"], json!(0.0));
        assert_eq!(result["strong_agree_fraction"], json!(1.0));
    }

    #[test]
    fn compare_different_structures() {
        let pdb_a = make_pdb(&[
            ("ALA", 1, 0.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 3.0, 0.0, 0.0, 85.0),
            ("VAL", 3, 6.0, 0.0, 0.0, 80.0),
            ("LEU", 4, 9.0, 0.0, 0.0, 88.0),
            ("ILE", 5, 12.0, 0.0, 0.0, 92.0),
        ]);
        // Shift all coords by 10A: clear disagreement.
        let pdb_b = make_pdb(&[
            ("ALA", 1, 10.0, 10.0, 10.0, 90.0),
            ("GLY", 2, 13.0, 10.0, 10.0, 85.0),
            ("VAL", 3, 16.0, 10.0, 10.0, 80.0),
            ("LEU", 4, 19.0, 10.0, 10.0, 88.0),
            ("ILE", 5, 22.0, 10.0, 10.0, 92.0),
        ]);
        let result = compare_structures(&pdb_a, &pdb_b, "boltz2", "af3", 70.0, 3.0).unwrap();
        assert!(result["disagree_fraction"].as_f64().unwrap() > 0.5);
        assert!(result["mean_ca_rmsd"].as_f64().unwrap() > 5.0);
    }

    #[test]
    fn compare_empty_pdb_returns_error_dict() {
        let result = compare_structures("", "ATOM ...", "a", "b", 70.0, 3.0).unwrap();
        assert!(result.get("error").is_some());
        assert_eq!(result["error"], json!("Could not parse CA atoms from one or both PDB inputs."));
    }

    #[test]
    fn compare_no_overlapping_residues_error() {
        let a = make_pdb(&[("ALA", 1, 0.0, 0.0, 0.0, 90.0)]);
        let b = make_pdb(&[("ALA", 7, 0.0, 0.0, 0.0, 90.0)]);
        let result = compare_structures(&a, &b, "a", "b", 70.0, 3.0).unwrap();
        assert_eq!(result["error"], json!("No overlapping residues between structures."));
    }

    #[test]
    fn compare_report_has_caveats() {
        let pdb = make_pdb(&[
            ("ALA", 1, 1.0, 0.0, 0.0, 90.0),
            ("GLY", 2, 4.0, 0.0, 0.0, 85.0),
            ("VAL", 3, 7.0, 0.0, 0.0, 80.0),
        ]);
        let result = compare_structures(&pdb, &pdb, "a", "b", 70.0, 3.0).unwrap();
        let caveats = result["caveats"].as_array().unwrap();
        assert!(caveats.len() >= 3);
        assert!(caveats.iter().any(|c| c.as_str().unwrap().contains("research use")));
    }

    #[test]
    fn compare_matches_python_output_exactly() {
        let out = compare_structures(PDB_A, PDB_B, "boltz2", "af3", 70.0, 3.0).unwrap();
        assert_eq!(to_compact(&out), PY_ENS_COMPARE);
    }

    #[test]
    fn compare_identical_matches_python_output_exactly() {
        let out = compare_structures(PDB_A, PDB_A, "a", "b", 70.0, 3.0).unwrap();
        assert_eq!(to_compact(&out), PY_ENS_IDENTICAL);
    }

    #[test]
    fn compare_by_paths_missing_file_reports_original_path() {
        let out = compare_by_paths("/nonexistent/dir/a.pdb", "/nonexistent/dir/b.pdb", "a", "b", 70.0, 3.0).unwrap();
        assert_eq!(out["error"], json!("File not found: /nonexistent/dir/a.pdb"));
    }

    #[test]
    fn compare_by_paths_reads_files() {
        let dir = std::env::temp_dir().join(format!("fc_ens_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let pa = dir.join("a.pdb");
        let pb = dir.join("b.pdb");
        std::fs::write(&pa, PDB_A).unwrap();
        std::fs::write(&pb, PDB_B).unwrap();
        let out = compare_by_paths(pa.to_str().unwrap(), pb.to_str().unwrap(), "boltz2", "af3", 70.0, 3.0).unwrap();
        assert_eq!(to_compact(&out), PY_ENS_COMPARE);
        std::fs::remove_dir_all(&dir).ok();
    }

    // ---- TestEnsembleReport ----

    #[test]
    fn report_standard_caveats() {
        let mut report = EnsembleReport {
            models: vec![],
            residue_count: 100,
            mean_ca_rmsd: None,
            plddt_correlation: None,
            agreement_fraction: 0.9,
            strong_agree_fraction: 0.7,
            moderate_agree_fraction: 0.2,
            disagree_fraction: 0.05,
            both_uncertain_fraction: 0.05,
            disagreement_spans: vec![],
            high_confidence_consensus_spans: vec![],
            interpretation: "test".into(),
            caveats: vec![],
        };
        report.add_standard_caveats();
        assert_eq!(report.caveats.len(), 4);
        assert!(report.caveats.iter().any(|c| c.contains("training data")));
    }
}
