//! AlphaFill API client (port of `clients/alphafill_client.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

/// AlphaFill transplants for `AF-{id}-F1`.
pub async fn get_alphafill_data(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Classify a transplanted compound: cofactor / metal_ion / nucleotide / solvent / ligand.
pub fn classify_compound(hit: &Value) -> &'static str {
    let _ = hit;
    todo!()
}
