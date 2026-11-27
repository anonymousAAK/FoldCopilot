//! TMalphaFold / OPM client (port of `clients/tmalphaFold_client.py`).
use std::path::PathBuf;

use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

/// `{cache_root}/tmalphaFold/{sha256("{id}:{data_type}")[:16]}.json`.
pub fn cache_path(ctx: &Ctx, uniprot_id: &str, data_type: &str) -> PathBuf {
    let _ = (ctx, uniprot_id, data_type);
    todo!()
}

/// Predicted TM topology from TMalphaFold (cached on success).
pub async fn get_membrane_topology(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Experimental membrane orientation from OPM.
pub async fn get_opm_orientation(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Combined TMalphaFold + OPM context.
pub async fn get_membrane_context(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}
