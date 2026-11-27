//! AFDB lookup tools (port of `tools/afdb.py`).
use anyhow::{bail, Result};
use serde_json::{json, Value};

use crate::clients::afdb;
use crate::context::Ctx;
use crate::util::{py, stats};

pub async fn lookup_structure(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let meta = afdb::get_prediction_metadata(ctx, uniprot_id).await?;
    let field = |k: &str| py::get(&meta, k).cloned().unwrap_or(Value::Null);
    let int = |k: &str| py::get(&meta, k).and_then(Value::as_i64).unwrap_or(0);
    Ok(json!({
        "uniprot_id": uniprot_id,
        "entry_id": field("entryId"),
        "gene": field("gene"),
        "organism": field("organismScientificName"),
        "sequence_length": int("uniprotEnd") - int("uniprotStart") + 1,
        "model_version": field("latestVersion"),
        "pdb_url": field("pdbUrl"),
        "cif_url": field("cifUrl"),
        "pae_image_url": field("paeImageUrl"),
        "pae_json_url": field("paeDocUrl"),
    }))
}

pub async fn get_plddt(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let scores = afdb::get_plddt_scores(ctx, uniprot_id).await?;
    // numpy's min/max raise on an empty array.
    if scores.is_empty() {
        bail!("zero-size array to reduction operation minimum which has no identity");
    }
    Ok(json!({
        "uniprot_id": uniprot_id,
        "residue_count": scores.len(),
        "mean_plddt": stats::mean(&scores),
        "median_plddt": stats::median(&scores),
        "min_plddt": stats::min(&scores),
        "max_plddt": stats::max(&scores),
        "very_high_fraction": stats::fraction(&scores, |x| x > 90.0),
        "high_fraction": stats::fraction(&scores, |x| x > 70.0 && x <= 90.0),
        "low_fraction": stats::fraction(&scores, |x| x > 50.0 && x <= 70.0),
        "very_low_fraction": stats::fraction(&scores, |x| x <= 50.0),
        "scores": scores,
    }))
}

pub async fn get_pae(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let Some(matrix) = afdb::get_pae_matrix(ctx, uniprot_id).await? else {
        return Ok(json!({
            "uniprot_id": uniprot_id,
            "available": false,
            "message": "PAE data not available for this entry.",
        }));
    };
    let rows = matrix.len();
    let cols = matrix.first().map_or(0, Vec::len);
    let flat: Vec<f64> = matrix.iter().flatten().copied().collect();
    // numpy's max raises on an empty array.
    if flat.is_empty() {
        bail!("zero-size array to reduction operation maximum which has no identity");
    }
    Ok(json!({
        "uniprot_id": uniprot_id,
        "available": true,
        "matrix_size": [rows, cols],
        "mean_pae": stats::mean(&flat),
        "median_pae": stats::median(&flat),
        "max_pae": stats::max(&flat),
        "high_error_fraction": stats::fraction(&flat, |x| x > 10.0),
        "very_high_error_fraction": stats::fraction(&flat, |x| x > 20.0),
    }))
}
