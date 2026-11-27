//! DisProt API client (port of `clients/disprot_client.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

/// DisProt disorder regions: list of objects {start, end, annotation, evidence_type, [term_namespace, method, conditions]}.
pub async fn get_disprot_regions(ctx: &Ctx, uniprot_id: &str) -> Result<Vec<Value>> {
    let _ = (ctx, uniprot_id);
    todo!()
}
