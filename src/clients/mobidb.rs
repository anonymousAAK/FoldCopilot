//! MobiDB API client (port of `clients/mobidb_client.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

/// MobiDB disorder regions: list of objects {start, end, annotation, source}.
pub async fn get_mobidb_regions(ctx: &Ctx, uniprot_id: &str) -> Result<Vec<Value>> {
    let _ = (ctx, uniprot_id);
    todo!()
}
