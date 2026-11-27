//! Ensemble comparison and cross-model disagreement detection (port of `tools/ensemble.py`).
use anyhow::Result;
use indexmap::IndexMap;
use serde_json::Value;

use crate::models::ensemble::{AgreementLevel, DisagreementSpan, ResidueDisagreement};

/// A CA atom parsed from a PDB ATOM record.
#[derive(Debug, Clone, PartialEq)]
pub struct CaAtom {
    pub res_seq: i64,
    pub res_name: String,
    pub xyz: [f64; 3],
}

/// CA atoms in file order.
pub fn parse_ca_coords(pdb_text: &str) -> Result<Vec<CaAtom>> {
    let _ = pdb_text;
    todo!()
}

/// {res_seq: CA B-factor}, insertion-ordered like a Python dict (later duplicates overwrite).
pub fn parse_plddt_from_pdb(pdb_text: &str) -> Result<IndexMap<i64, f64>> {
    let _ = pdb_text;
    todo!()
}

/// Per-residue CA-CA distances matched by residue index, in `coords_a` order.
pub fn compute_ca_distances(coords_a: &[CaAtom], coords_b: &[CaAtom]) -> IndexMap<i64, f64> {
    let _ = (coords_a, coords_b);
    todo!()
}

/// sqrt(mean(d^2)); +inf when empty.
pub fn compute_rmsd(distances: &IndexMap<i64, f64>) -> f64 {
    let _ = distances;
    todo!()
}

pub fn classify_agreement(plddt_a: f64, plddt_b: f64, ca_distance: Option<f64>, plddt_threshold: f64, distance_threshold: f64) -> AgreementLevel {
    let _ = (plddt_a, plddt_b, ca_distance, plddt_threshold, distance_threshold);
    todo!()
}

pub fn find_disagreement_spans(residues: &[ResidueDisagreement], target_level: AgreementLevel, min_length: usize) -> Vec<DisagreementSpan> {
    let _ = (residues, target_level, min_length);
    todo!()
}

/// EnsembleReport (`model_dump()`) or {"error": ...}.
pub fn compare_structures(pdb_a: &str, pdb_b: &str, model_a_name: &str, model_b_name: &str, plddt_threshold: f64, distance_threshold: f64) -> Result<Value> {
    let _ = (pdb_a, pdb_b, model_a_name, model_b_name, plddt_threshold, distance_threshold);
    todo!()
}

/// compare_structures on two files (leading `~` expanded); {"error": "File not found: ..."} if missing.
pub fn compare_by_paths(pdb_path_a: &str, pdb_path_b: &str, model_a_name: &str, model_b_name: &str, plddt_threshold: f64, distance_threshold: f64) -> Result<Value> {
    let _ = (pdb_path_a, pdb_path_b, model_a_name, model_b_name, plddt_threshold, distance_threshold);
    todo!()
}
