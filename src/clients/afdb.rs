//! AlphaFold Database API client (port of `clients/afdb_client.py`).
//!
//! Cache: `{cache_root}/afdb/{uniprot_id}_{data_type}_{sha256("{id}:{type}")[:16]}.json`.
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

/// Fetch AFDB prediction metadata (first entry if the API returns a list). Cached ("metadata").
pub async fn get_prediction_metadata(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// URL of the AFDB PDB model: metadata `pdbUrl`, else `{afdb_files}/{entryId or AF-{id}-F1}-model_v4.pdb`.
pub async fn pdb_url(ctx: &Ctx, uniprot_id: &str) -> Result<String> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Download the AFDB PDB text for a UniProt accession (timeout 60s, raise_for_status).
pub async fn fetch_pdb_text(ctx: &Ctx, uniprot_id: &str) -> Result<String> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Per-residue pLDDT from the CA B-factor column, keyed by residue number then sorted. Cached ("plddt").
pub async fn get_plddt_scores(ctx: &Ctx, uniprot_id: &str) -> Result<Vec<f64>> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Parse CA B-factors from PDB text: `{res_seq: bfactor}` (later duplicates overwrite), values sorted by res_seq.
pub fn parse_plddt_from_pdb_text(pdb_text: &str) -> Result<Vec<f64>> {
    let _ = pdb_text;
    todo!()
}

/// PAE matrix (rows), or None on 404 / missing matrix. Cached ("pae").
pub async fn get_pae_matrix(ctx: &Ctx, uniprot_id: &str) -> Result<Option<Vec<Vec<f64>>>> {
    let _ = (ctx, uniprot_id);
    todo!()
}
