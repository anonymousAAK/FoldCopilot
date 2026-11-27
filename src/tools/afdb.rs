//! AFDB lookup tools (port of `tools/afdb.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

pub async fn lookup_structure(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

pub async fn get_plddt(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

pub async fn get_pae(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}
