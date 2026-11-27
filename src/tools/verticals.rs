//! Therapeutic vertical packs (port of `tools/verticals.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

pub async fn antibody_analysis(ctx: &Ctx, heavy_chain: &str, light_chain: Option<&str>, target_uniprot_id: Option<&str>) -> Result<Value> {
    let _ = (ctx, heavy_chain, light_chain, target_uniprot_id);
    todo!()
}

pub async fn antibody_design_guidance(ctx: &Ctx, target_uniprot_id: &str, format: &str) -> Result<Value> {
    let _ = (ctx, target_uniprot_id, format);
    todo!()
}

pub async fn kinase_analysis(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

pub async fn gpcr_analysis(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Approximate Kabat CDRs ("heavy" needs len >= 110, "light" needs len >= 100).
pub fn identify_cdrs(sequence: &str, chain_type: &str) -> Vec<Value> {
    let _ = (sequence, chain_type);
    todo!()
}
