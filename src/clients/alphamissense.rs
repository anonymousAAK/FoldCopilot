//! AlphaMissense client — missense variant pathogenicity predictions (port of `clients/alphamissense_client.py`).
//!
//! AlphaMissense (Cheng et al., Science 2023) predicts pathogenicity of all possible single
//! amino acid substitutions. Data is served from the AFDB files endpoint.
use std::collections::BTreeMap;
use std::path::PathBuf;

use anyhow::Result;
use serde_json::{Map, Value, json};

use crate::context::{Ctx, read_cache, sha256_prefix, write_cache};
use crate::util::{py, stats};

fn cache_path(ctx: &Ctx, uniprot_id: &str) -> PathBuf {
    ctx.cache_dir("alphamissense").join(format!(
        "{uniprot_id}_{}.json",
        sha256_prefix(uniprot_id, 12)
    ))
}

/// Fetch and summarise `{afdb_files}/AF-{id}-F1-aa-substitutions.csv`.
///
/// Returns per-residue pathogenicity landscape and variant-level scores. A 404 yields
/// `available: false` and is not cached.
pub async fn get_missense_predictions(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let cp = cache_path(ctx, uniprot_id);
    if let Some(cached) = read_cache(&cp) {
        return Ok(cached);
    }

    let url = format!(
        "{}/AF-{uniprot_id}-F1-aa-substitutions.csv",
        ctx.endpoints.afdb_files
    );
    let resp = ctx.get(&url, 60).await?;
    if resp.status == 404 {
        return Ok(json!({
            "uniprot_id": uniprot_id,
            "available": false,
            "message": "AlphaMissense data not available for this protein.",
        }));
    }
    resp.raise_for_status()?;

    // Columns: protein_variant, am_pathogenicity, am_class. Skip comment lines and find the header.
    let lines = py::splitlines(py::strip(&resp.text));
    let mut header_idx = 0usize;
    for (i, line) in lines.iter().enumerate() {
        if line.starts_with('#') {
            header_idx = i + 1;
            continue;
        }
        let lower = line.to_lowercase();
        if lower.contains("protein_variant") || lower.contains("am_pathogenicity") {
            header_idx = i + 1;
            break;
        }
    }

    let mut variants: Vec<Value> = Vec::new();
    let mut residue_scores: BTreeMap<i64, Vec<f64>> = BTreeMap::new();
    for line in &lines[header_idx..] {
        let parts: Vec<&str> = py::strip(line).split(',').collect();
        if parts.len() < 3 {
            continue;
        }
        let variant = py::strip(parts[0]);
        let Ok(score) = py::parse_float(parts[1]) else {
            continue;
        };
        let classification = py::strip(parts[2]);

        if let Some(pos) = extract_position(variant) {
            residue_scores.entry(pos).or_default().push(score);
        }
        variants.push(json!({
            "variant": variant,
            "pathogenicity_score": score,
            "classification": classification,
        }));
    }

    let mut residue_landscape = Map::new();
    for (pos, scores) in &residue_scores {
        let mean_score = stats::mean(scores);
        residue_landscape.insert(
            pos.to_string(),
            json!({
                "mean_pathogenicity": py::round(mean_score, 4),
                "classification": classify_score(mean_score),
                "n_variants": scores.len(),
            }),
        );
    }

    let result = json!({
        "uniprot_id": uniprot_id,
        "available": true,
        "total_variants": variants.len(),
        "residue_count": residue_landscape.len(),
        "residue_landscape": Value::Object(residue_landscape),
        "pathogenic_fraction": compute_fraction(&variants, "pathogenic"),
        "benign_fraction": compute_fraction(&variants, "benign"),
        "ambiguous_fraction": compute_fraction(&variants, "ambiguous"),
    });

    write_cache(&cp, &result)?;
    Ok(result)
}

/// Residue position from a variant like "M1A" (first run of digits).
pub fn extract_position(variant: &str) -> Option<i64> {
    let mut digits = String::new();
    let mut started = false;
    for c in variant.chars() {
        if c.is_ascii_digit() {
            digits.push(c);
            started = true;
        } else if started {
            break;
        }
    }
    if digits.is_empty() {
        None
    } else {
        digits.parse::<i64>().ok()
    }
}

/// likely_pathogenic (>= 0.564) / likely_benign (<= 0.34) / ambiguous.
pub fn classify_score(score: f64) -> &'static str {
    if score >= 0.564 {
        "likely_pathogenic"
    } else if score <= 0.34 {
        "likely_benign"
    } else {
        "ambiguous"
    }
}

/// Fraction (rounded to 4) of variants whose lowercased classification contains `classification`.
pub fn compute_fraction(variants: &[Value], classification: &str) -> f64 {
    if variants.is_empty() {
        return 0.0;
    }
    let count = variants
        .iter()
        .filter(|v| {
            py::get_str(v, "classification")
                .to_lowercase()
                .contains(classification)
        })
        .count();
    py::round(count as f64 / variants.len() as f64, 4)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::Endpoints;
    use wiremock::matchers::{method, path};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    #[test]
    fn extract_position_cases() {
        assert_eq!(extract_position("M1A"), Some(1));
        assert_eq!(extract_position("G123R"), Some(123));
        assert_eq!(extract_position("W456F"), Some(456));
        assert_eq!(extract_position(""), None);
        assert_eq!(extract_position("ABC"), None);
    }

    #[test]
    fn classify_score_thresholds() {
        assert_eq!(classify_score(0.9), "likely_pathogenic");
        assert_eq!(classify_score(0.564), "likely_pathogenic");
        assert_eq!(classify_score(0.1), "likely_benign");
        assert_eq!(classify_score(0.34), "likely_benign");
        assert_eq!(classify_score(0.45), "ambiguous");
        assert_eq!(classify_score(0.5), "ambiguous");
    }

    #[test]
    fn compute_fraction_cases() {
        assert_eq!(compute_fraction(&[], "pathogenic"), 0.0);
        let all = vec![
            json!({"classification": "likely_pathogenic"}),
            json!({"classification": "likely_pathogenic"}),
        ];
        assert_eq!(compute_fraction(&all, "pathogenic"), 1.0);
        let mixed = vec![
            json!({"classification": "likely_pathogenic"}),
            json!({"classification": "likely_benign"}),
            json!({"classification": "ambiguous"}),
            json!({"classification": "likely_pathogenic"}),
        ];
        assert_eq!(compute_fraction(&mixed, "pathogenic"), 0.5);
        assert_eq!(compute_fraction(&mixed, "benign"), 0.25);
    }

    #[tokio::test]
    async fn parses_csv_and_summarises() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        let csv = "# AlphaMissense substitutions\nprotein_variant,am_pathogenicity,am_class\n\
                   M1A,0.1,likely_benign\nM1C,0.2,likely_benign\nG2R,0.9,likely_pathogenic\nbad,xx,ambiguous\n";
        Mock::given(method("GET"))
            .and(path("/afdb/files/AF-P12345-F1-aa-substitutions.csv"))
            .respond_with(ResponseTemplate::new(200).set_body_string(csv))
            .mount(&server)
            .await;

        let result = get_missense_predictions(&ctx, "P12345").await.unwrap();
        assert_eq!(result["available"], true);
        assert_eq!(result["total_variants"], 3);
        assert_eq!(result["residue_count"], 2);
        assert_eq!(
            result["residue_landscape"],
            json!({
                "1": {"mean_pathogenicity": 0.15, "classification": "likely_benign", "n_variants": 2},
                "2": {"mean_pathogenicity": 0.9, "classification": "likely_pathogenic", "n_variants": 1},
            })
        );
        assert_eq!(result["pathogenic_fraction"], 0.3333);
        assert_eq!(result["benign_fraction"], 0.6667);
        assert_eq!(result["ambiguous_fraction"], 0.0);

        server.reset().await;
        assert_eq!(
            get_missense_predictions(&ctx, "P12345").await.unwrap(),
            result
        );
    }

    #[tokio::test]
    async fn not_found_is_unavailable_and_not_cached() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/afdb/files/AF-P99999-F1-aa-substitutions.csv"))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;

        let result = get_missense_predictions(&ctx, "P99999").await.unwrap();
        assert_eq!(result["available"], false);
        assert!(!cache_path(&ctx, "P99999").exists());
    }
}
