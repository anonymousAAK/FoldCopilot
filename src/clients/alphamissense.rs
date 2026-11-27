//! AlphaMissense client (port of `clients/alphamissense_client.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;

/// Fetch and summarise `{afdb_files}/AF-{id}-F1-aa-substitutions.csv`.
pub async fn get_missense_predictions(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}

/// Residue position from a variant like "M1A" (first run of digits).
pub fn extract_position(variant: &str) -> Option<i64> {
    let _ = variant;
    todo!()
}

/// likely_pathogenic (>= 0.564) / likely_benign (<= 0.34) / ambiguous.
pub fn classify_score(score: f64) -> &'static str {
    let _ = score;
    todo!()
}

/// Fraction (rounded to 4) of variants whose lowercased classification contains `classification`.
pub fn compute_fraction(variants: &[Value], classification: &str) -> f64 {
    let _ = (variants, classification);
    todo!()
}
