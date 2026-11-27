//! AlphaMissense + AlphaFill annotation tools (port of `tools/annotations.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

pub async fn get_missense_landscape(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

pub async fn get_cofactors(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

pub async fn get_full_annotation(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Likely-pathogenic residues in proteins with transplanted cofactors (top 20 by pathogenicity).
pub fn find_cofactor_pathogenicity_hotspots(missense: &Value, cofactors: &Value) -> Vec<Value> {
    let _ = (missense, cofactors);
    todo!()
}
