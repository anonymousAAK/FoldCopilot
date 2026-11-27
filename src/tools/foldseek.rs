//! Foldseek structural search tools (port of `tools/foldseek.py`).
use anyhow::Result;
use serde_json::{json, Value};

use crate::clients::{afdb, foldseek};
use crate::context::Ctx;
use crate::util::py::{self, Dict};
use crate::util::stats;

/// `databases or DEFAULT_DATABASES`: an absent or empty list means the defaults.
fn effective_databases(databases: &Option<Vec<String>>) -> Vec<String> {
    match databases {
        Some(d) if !d.is_empty() => d.clone(),
        _ => foldseek::DEFAULT_DATABASES.iter().map(|s| s.to_string()).collect(),
    }
}

pub async fn search_structure(
    ctx: &Ctx,
    pdb_content: &str,
    databases: Option<Vec<String>>,
    mode: &str,
    max_hits: usize,
) -> Result<Value> {
    let raw = foldseek::search_pdb(ctx, pdb_content, databases.as_deref(), mode).await?;
    let hits = foldseek::parse_alignments(&raw, max_hits);
    Ok(json!({
        "hit_count": hits.len(),
        "mode": mode,
        "databases": effective_databases(&databases),
        "hits": hits,
    }))
}

pub async fn search_by_uniprot(
    ctx: &Ctx,
    uniprot_id: &str,
    databases: Option<Vec<String>>,
    mode: &str,
    max_hits: usize,
) -> Result<Value> {
    let pdb_content = afdb::fetch_pdb_text(ctx, uniprot_id).await?;
    let raw = foldseek::search_pdb(ctx, &pdb_content, databases.as_deref(), mode).await?;
    let hits = foldseek::parse_alignments(&raw, max_hits);
    Ok(json!({
        "query_uniprot_id": uniprot_id,
        "hit_count": hits.len(),
        "mode": mode,
        "databases": effective_databases(&databases),
        "hits": hits,
    }))
}

pub async fn search_confident_homologs(
    ctx: &Ctx,
    uniprot_id: &str,
    min_plddt: f64,
    min_tm_score: f64,
    max_hits: usize,
) -> Result<Value> {
    // Step 1: query pLDDT
    let query_scores = afdb::get_plddt_scores(ctx, uniprot_id).await?;
    let query_mean_plddt = stats::mean(&query_scores);

    // Step 2: PDB from AFDB, then Foldseek against the Swiss-Prot AFDB subset
    let pdb_content = afdb::fetch_pdb_text(ctx, uniprot_id).await?;
    let swissprot = vec!["afdb-swissprot".to_string()];
    let raw = foldseek::search_pdb(ctx, &pdb_content, Some(swissprot.as_slice()), "3diaa").await?;
    let all_hits = foldseek::parse_alignments(&raw, 50);
    let total_foldseek_hits = all_hits.len();

    // Step 3: TM-score filter (`(h.get("tm_score") or 0) >= min_tm_score`)
    let tm_filtered: Vec<Dict> = all_hits
        .into_iter()
        .filter(|h| h.get("tm_score").and_then(Value::as_f64).unwrap_or(0.0) >= min_tm_score)
        .collect();
    let tm_filtered_hits = tm_filtered.len();

    // Step 4: check pLDDT of AFDB targets
    let mut confident_hits: Vec<Dict> = Vec::new();
    for mut hit in tm_filtered.into_iter().take(max_hits.saturating_mul(2)) {
        let target = hit.get("target").and_then(Value::as_str).unwrap_or("").to_string();
        let target_id = extract_uniprot_from_target(&target).filter(|id| !id.is_empty());
        let Some(target_id) = target_id else {
            // Non-AFDB hit: included, confidence unknown. Python `continue`s here, so the
            // max_hits check below is skipped for this hit.
            hit.insert("target_confidence".to_string(), json!("unknown"));
            confident_hits.push(hit);
            continue;
        };

        match afdb::get_plddt_scores(ctx, &target_id).await {
            Ok(target_scores) => {
                let target_mean = stats::mean(&target_scores);
                let is_confident = target_mean >= min_plddt;
                hit.insert("target_uniprot_id".to_string(), json!(target_id));
                hit.insert("target_mean_plddt".to_string(), py::num(py::round(target_mean, 1)));
                hit.insert(
                    "target_confidence".to_string(),
                    json!(if is_confident { "high" } else { "low" }),
                );
                if is_confident {
                    confident_hits.push(hit);
                }
            }
            Err(_) => {
                hit.insert("target_confidence".to_string(), json!("fetch_error"));
                confident_hits.push(hit);
            }
        }

        if confident_hits.len() >= max_hits {
            break;
        }
    }

    let confident_hit_count = confident_hits.len();
    confident_hits.truncate(max_hits);

    Ok(json!({
        "query_uniprot_id": uniprot_id,
        "query_mean_plddt": py::round(query_mean_plddt, 1),
        "min_plddt_filter": min_plddt,
        "min_tm_score_filter": min_tm_score,
        "total_foldseek_hits": total_foldseek_hits,
        "tm_filtered_hits": tm_filtered_hits,
        "confident_hit_count": confident_hit_count,
        "hits": confident_hits,
    }))
}

/// UniProt accession from a Foldseek target ("AF-P12345-F1..." or a raw 6-10 char alphanumeric id).
///
/// May return `Some("")` for a malformed `AF--...` identifier, as Python does; callers treat an
/// empty accession as absent.
pub fn extract_uniprot_from_target(target: &str) -> Option<String> {
    if target.is_empty() {
        return None;
    }
    // Pattern: AF-{UNIPROT}-F{N}
    if target.starts_with("AF-") {
        let parts: Vec<&str> = target.split('-').collect();
        if parts.len() >= 3 {
            return Some(parts[1].to_string());
        }
    }
    // Could also be a raw UniProt accession (6-10 alphanumeric characters)
    let len = py::char_len(target);
    if (6..=10).contains(&len) && py::isalnum(target) {
        return Some(target.to_string());
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn afdb_format() {
        assert_eq!(extract_uniprot_from_target("AF-P12345-F1").as_deref(), Some("P12345"));
    }

    #[test]
    fn afdb_with_version() {
        assert_eq!(extract_uniprot_from_target("AF-Q9NZJ5-F1-model_v4").as_deref(), Some("Q9NZJ5"));
    }

    #[test]
    fn raw_accession() {
        assert_eq!(extract_uniprot_from_target("P12345").as_deref(), Some("P12345"));
    }

    #[test]
    fn pdb_id_is_not_uniprot() {
        // Too short for UniProt, no AF- prefix
        assert_eq!(extract_uniprot_from_target("1abc"), None);
    }

    #[test]
    fn empty_target() {
        assert_eq!(extract_uniprot_from_target(""), None);
    }

    #[test]
    fn long_accession() {
        assert_eq!(extract_uniprot_from_target("A0A0A0MRZ7").as_deref(), Some("A0A0A0MRZ7"));
    }

    #[test]
    fn af_prefix_without_enough_parts_falls_through() {
        // "AF-" has no accession part and is too short for the raw-accession pattern.
        assert_eq!(extract_uniprot_from_target("AF-"), None);
    }
}
