//! AlphaMissense + AlphaFill annotation tools (port of `tools/annotations.py`).
use anyhow::Result;
use serde_json::{Value, json};

use crate::clients::{alphafill, alphamissense};
use crate::context::Ctx;
use crate::util::py;

const HOTSPOT_LIMIT: usize = 20;

pub async fn get_missense_landscape(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    alphamissense::get_missense_predictions(ctx, uniprot_id).await
}

pub async fn get_cofactors(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    alphafill::get_alphafill_data(ctx, uniprot_id).await
}

pub async fn get_full_annotation(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let missense = alphamissense::get_missense_predictions(ctx, uniprot_id).await?;
    let cofactors = alphafill::get_alphafill_data(ctx, uniprot_id).await?;

    // Cross-reference: flag pathogenic variants near cofactor binding sites
    let hotspots = find_cofactor_pathogenicity_hotspots(&missense, &cofactors);

    Ok(json!({
        "uniprot_id": uniprot_id,
        "missense": missense,
        "cofactors": cofactors,
        "cofactor_pathogenicity_hotspots": hotspots,
        "caveats": [
            "AlphaMissense scores are predictions, not experimental measurements. \
             Validate pathogenic variants with clinical data.",
            "AlphaFill transplantation is based on structural homology. \
             Transplanted ligands may not reflect true binding.",
            "This annotation is for research use only.",
        ],
    }))
}

/// Find residues near cofactor sites with high pathogenicity scores.
///
/// These are likely functionally important residues where mutations could disrupt cofactor
/// binding. Returns the top 20 likely-pathogenic residues by mean pathogenicity (descending,
/// ties keep landscape order).
pub fn find_cofactor_pathogenicity_hotspots(missense: &Value, cofactors: &Value) -> Vec<Value> {
    let available = |v: &Value| py::get(v, "available").is_some_and(py::truthy);
    if !available(missense) || !available(cofactors) {
        return Vec::new();
    }

    let transplant_count = match py::get(cofactors, "transplants") {
        Some(Value::Array(t)) if !t.is_empty() => t.len(),
        Some(Value::Object(t)) if !t.is_empty() => t.len(),
        _ => return Vec::new(),
    };

    let Some(landscape) = py::get(missense, "residue_landscape").and_then(Value::as_object) else {
        return Vec::new();
    };

    // For now, flag all residues with high pathogenicity in proteins with cofactor binding
    // (positional cross-ref needs 3D coordinates which we'd get from the structure).
    let mut hotspots: Vec<(f64, Value)> = Vec::new();
    for (pos_str, data) in landscape {
        let Some(data) = data.as_object() else {
            continue;
        };
        if data.get("classification").and_then(Value::as_str) != Some("likely_pathogenic") {
            continue;
        }
        // int(pos_str); unparsable keys are skipped.
        let Ok(position) = py::parse_int(pos_str) else {
            continue;
        };
        let pathogenicity = data
            .get("mean_pathogenicity")
            .cloned()
            .unwrap_or(Value::Null);
        let sort_key = pathogenicity.as_f64().unwrap_or(f64::NEG_INFINITY);
        hotspots.push((
            sort_key,
            json!({
                "residue_position": position,
                "mean_pathogenicity": pathogenicity,
                "n_cofactors_in_protein": transplant_count,
                "note": format!(
                    "Likely pathogenic residue in a protein with {transplant_count} transplanted cofactor(s). \
                     Check 3D proximity to binding sites."
                ),
            }),
        ));
    }

    // Stable sort, descending by pathogenicity (like Python's sort(reverse=True)).
    hotspots.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    hotspots
        .into_iter()
        .take(HOTSPOT_LIMIT)
        .map(|(_, v)| v)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn landscape_entry(classification: &str, mean: f64) -> Value {
        json!({"classification": classification, "mean_pathogenicity": mean})
    }

    #[test]
    fn no_data() {
        let result = find_cofactor_pathogenicity_hotspots(
            &json!({"available": false}),
            &json!({"available": false}),
        );
        assert!(result.is_empty());
    }

    #[test]
    fn no_transplants() {
        let missense = json!({
            "available": true,
            "residue_landscape": {"1": landscape_entry("likely_pathogenic", 0.9)},
        });
        let cofactors = json!({"available": true, "transplants": []});
        assert!(find_cofactor_pathogenicity_hotspots(&missense, &cofactors).is_empty());
    }

    #[test]
    fn finds_hotspots() {
        let missense = json!({
            "available": true,
            "residue_landscape": {
                "10": landscape_entry("likely_pathogenic", 0.95),
                "20": landscape_entry("likely_benign", 0.1),
                "30": landscape_entry("likely_pathogenic", 0.8),
            },
        });
        let cofactors = json!({
            "available": true,
            "transplants": [{"compound_id": "ATP", "source_pdb": "1ATP"}],
        });
        let result = find_cofactor_pathogenicity_hotspots(&missense, &cofactors);
        assert_eq!(result.len(), 2); // positions 10 and 30
        assert_eq!(result[0]["residue_position"], 10);
        assert_eq!(result[0]["mean_pathogenicity"], 0.95);
        assert_eq!(result[1]["residue_position"], 30);
        assert_eq!(result[0]["n_cofactors_in_protein"], 1);
        assert_eq!(
            result[0]["note"],
            "Likely pathogenic residue in a protein with 1 transplanted cofactor(s). Check 3D proximity to binding sites."
        );
        let keys: Vec<&str> = result[0]
            .as_object()
            .unwrap()
            .keys()
            .map(String::as_str)
            .collect();
        assert_eq!(
            keys,
            [
                "residue_position",
                "mean_pathogenicity",
                "n_cofactors_in_protein",
                "note"
            ]
        );
    }

    #[test]
    fn max_20_hotspots() {
        let mut landscape = serde_json::Map::new();
        for i in 0..50 {
            landscape.insert(i.to_string(), landscape_entry("likely_pathogenic", 0.9));
        }
        let missense = json!({"available": true, "residue_landscape": landscape});
        let cofactors = json!({"available": true, "transplants": [{"compound_id": "NAD"}]});
        let result = find_cofactor_pathogenicity_hotspots(&missense, &cofactors);
        assert_eq!(result.len(), 20);
    }

    #[test]
    fn sorted_descending_with_stable_ties() {
        let missense = json!({
            "available": true,
            "residue_landscape": {
                "5": landscape_entry("likely_pathogenic", 0.7),
                "3": landscape_entry("likely_pathogenic", 0.9),
                "4": landscape_entry("likely_pathogenic", 0.7),
                "x": landscape_entry("likely_pathogenic", 0.99),
                " 7 ": landscape_entry("likely_pathogenic", 0.5),
            },
        });
        let cofactors = json!({"available": true, "transplants": [{"compound_id": "HEM"}]});
        let positions: Vec<i64> = find_cofactor_pathogenicity_hotspots(&missense, &cofactors)
            .iter()
            .map(|h| h["residue_position"].as_i64().unwrap())
            .collect();
        // "x" is unparsable and skipped; " 7 " parses as 7 like int() does; ties keep landscape order (5 before 4).
        assert_eq!(positions, [3, 5, 4, 7]);
    }
}
