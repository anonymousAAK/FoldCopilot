//! assess_confidence (port of `tools/confidence.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;
use crate::models::confidence::{ConfidenceBucket, HallucinationWarning, LowConfidenceSpan};

pub fn bucket(plddt: f64) -> ConfidenceBucket {
    ConfidenceBucket::from_plddt(plddt)
}

/// Contiguous spans where pLDDT < threshold (defaults 70.0, min_length 3), 1-indexed inclusive.
pub fn find_low_confidence_spans(scores: &[f64], threshold: f64, min_length: usize) -> Vec<LowConfidenceSpan> {
    let _ = (scores, threshold, min_length);
    todo!()
}

/// Spans where pLDDT < threshold (default 50.0): objects {start, end, mean_plddt, length}.
pub fn extract_af2_disorder_regions(scores: &[f64], threshold: f64) -> Vec<Value> {
    let _ = (scores, threshold);
    todo!()
}

/// Hallucination warnings for IDR regions (objects with start/end/annotation) where mean pLDDT > 50.
pub fn check_hallucinations(scores: &[f64], idr_regions: &[Value], source: &str) -> Vec<HallucinationWarning> {
    let _ = (scores, idr_regions, source);
    todo!()
}

/// Full ConfidenceReport (`model_dump()`) for an AFDB entry.
pub async fn assess_confidence(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let _ = (ctx, uniprot_id);
    todo!()
}
