//! Foldseek structural search tools (port of `tools/foldseek.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

pub async fn search_structure(ctx: &Ctx, pdb_content: &str, databases: Option<Vec<String>>, mode: &str, max_hits: usize) -> Result<Value> {
    let _ = (ctx, pdb_content, databases, mode, max_hits);
    todo!()
}

pub async fn search_by_uniprot(ctx: &Ctx, uniprot_id: &str, databases: Option<Vec<String>>, mode: &str, max_hits: usize) -> Result<Value> {
    let _ = (ctx, uniprot_id, databases, mode, max_hits);
    todo!()
}

pub async fn search_confident_homologs(ctx: &Ctx, uniprot_id: &str, min_plddt: f64, min_tm_score: f64, max_hits: usize) -> Result<Value> {
    let _ = (ctx, uniprot_id, min_plddt, min_tm_score, max_hits);
    todo!()
}

/// UniProt accession from a Foldseek target ("AF-P12345-F1..." or a raw 6-10 char alphanumeric id).
pub fn extract_uniprot_from_target(target: &str) -> Option<String> {
    let _ = target;
    todo!()
}
