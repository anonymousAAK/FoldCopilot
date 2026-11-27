//! AlphaFill API client — cofactor and ligand transplantation (port of `clients/alphafill_client.py`).
//!
//! AlphaFill (Hekkelman et al., Nature Methods 2023) transplants ligands,
//! cofactors, and ions from experimental PDB structures into AlphaFold models.
use std::path::PathBuf;

use anyhow::Result;
use serde_json::{Map, Value, json};

use crate::context::{Ctx, read_cache, sha256_prefix, write_cache};
use crate::util::py;

fn cache_path(ctx: &Ctx, uniprot_id: &str) -> PathBuf {
    ctx.cache_dir("alphafill").join(format!(
        "{uniprot_id}_{}.json",
        sha256_prefix(uniprot_id, 12)
    ))
}

/// Python `d.get(key, default)`: a present key wins even when its value is null.
fn raw_or(v: &Value, key: &str, default: Value) -> Value {
    v.get(key).cloned().unwrap_or(default)
}

/// Fetch AlphaFill transplanted ligands/cofactors for `AF-{id}-F1`.
///
/// Returns transplanted compounds with their source PDB, identity, RMSD and confidence metrics.
/// A 404 yields `available: false` and is not cached.
pub async fn get_alphafill_data(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let cp = cache_path(ctx, uniprot_id);
    if let Some(cached) = read_cache(&cp) {
        return Ok(cached);
    }

    let url = format!("{}/aff/AF-{uniprot_id}-F1", ctx.endpoints.alphafill_api);
    let resp = ctx.get(&url, 60).await?;
    if resp.status == 404 {
        return Ok(json!({
            "uniprot_id": uniprot_id,
            "available": false,
            "message": "AlphaFill data not available for this protein.",
        }));
    }
    resp.raise_for_status()?;
    let data = resp.json()?;

    let hits: &[Value] = data
        .get("hits")
        .and_then(Value::as_array)
        .map(Vec::as_slice)
        .unwrap_or(&[]);
    let mut transplants = Vec::with_capacity(hits.len());
    let mut type_summary = Map::new();
    for hit in hits {
        let compound_type = classify_compound(hit);
        let count = type_summary
            .get(compound_type)
            .and_then(Value::as_u64)
            .unwrap_or(0)
            + 1;
        type_summary.insert(compound_type.to_string(), json!(count));
        transplants.push(json!({
            "compound_id": raw_or(hit, "compound_id", json!("")),
            "compound_name": raw_or(hit, "compound_name", json!("")),
            "compound_type": compound_type,
            "source_pdb": raw_or(hit, "pdb_id", json!("")),
            "source_chain": raw_or(hit, "chain_id", json!("")),
            "identity": raw_or(hit, "identity", Value::Null),
            "rmsd": raw_or(hit, "rmsd", Value::Null),
            "clash_count": raw_or(hit, "clash_count", json!(0)),
            "analogue_count": raw_or(hit, "analogue_count", json!(0)),
        }));
    }

    let result = json!({
        "uniprot_id": uniprot_id,
        "available": true,
        "total_transplants": transplants.len(),
        "type_summary": Value::Object(type_summary),
        "transplants": transplants,
        "cif_url": raw_or(&data, "cif_url", Value::Null),
    });

    write_cache(&cp, &result)?;
    Ok(result)
}

/// Classify a transplanted compound: cofactor / metal_ion / nucleotide / solvent / ligand.
pub fn classify_compound(hit: &Value) -> &'static str {
    let compound_id = py::get_str(hit, "compound_id").to_uppercase();
    // The name check mirrors the Python original; its branch also resolves to "ligand".
    let compound_name = py::get_str(hit, "compound_name").to_lowercase();
    let _named_ligand = ["inhibitor", "drug", "substrate"]
        .iter()
        .any(|kw| compound_name.contains(kw));

    match compound_id.as_str() {
        "NAD" | "NAP" | "FAD" | "FMN" | "COA" | "SAM" | "SAH" | "PLP" | "TPP" | "HEM" | "HEC"
        | "BCL" | "CLA" | "FES" | "SF4" | "F3S" => "cofactor",
        "ZN" | "MG" | "CA" | "FE" | "MN" | "CU" | "CO" | "NI" | "CD" | "NA" | "K" | "FE2"
        | "MG2" | "CA2" | "ZN2" => "metal_ion",
        "ATP" | "ADP" | "AMP" | "GTP" | "GDP" | "GMP" | "CTP" | "UTP" | "TTP" => "nucleotide",
        "HOH" | "DOD" | "WAT" => "solvent",
        _ => "ligand",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::Endpoints;
    use wiremock::matchers::{method, path};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    #[test]
    fn classify_by_id() {
        assert_eq!(
            classify_compound(&json!({"compound_id": "NAD"})),
            "cofactor"
        );
        assert_eq!(
            classify_compound(&json!({"compound_id": "fad"})),
            "cofactor"
        );
        assert_eq!(
            classify_compound(&json!({"compound_id": "HEM"})),
            "cofactor"
        );
        assert_eq!(
            classify_compound(&json!({"compound_id": "ZN"})),
            "metal_ion"
        );
        assert_eq!(
            classify_compound(&json!({"compound_id": "MG"})),
            "metal_ion"
        );
        assert_eq!(
            classify_compound(&json!({"compound_id": "CA"})),
            "metal_ion"
        );
        assert_eq!(
            classify_compound(&json!({"compound_id": "ATP"})),
            "nucleotide"
        );
        assert_eq!(
            classify_compound(&json!({"compound_id": "GTP"})),
            "nucleotide"
        );
        assert_eq!(classify_compound(&json!({"compound_id": "HOH"})), "solvent");
        assert_eq!(classify_compound(&json!({"compound_id": "XYZ"})), "ligand");
        assert_eq!(classify_compound(&json!({})), "ligand");
        assert_eq!(
            classify_compound(&json!({"compound_id": "ABC", "compound_name": "kinase inhibitor"})),
            "ligand"
        );
    }

    #[tokio::test]
    async fn parses_hits_and_summarises_types() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/alphafill/aff/AF-P12345-F1"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({
                "hits": [
                    {"compound_id": "NAD", "compound_name": "NICOTINAMIDE", "pdb_id": "1ABC", "chain_id": "A",
                     "identity": 0.9, "rmsd": 0.4, "clash_count": 0, "analogue_count": 2},
                    {"compound_id": "ZN", "pdb_id": "2XYZ", "chain_id": "B", "rmsd": 0.8},
                    {"compound_id": "ABC", "compound_name": "kinase inhibitor", "pdb_id": "3DEF"}
                ],
                "cif_url": "https://example.invalid/model.cif"
            })))
            .mount(&server)
            .await;

        let result = get_alphafill_data(&ctx, "P12345").await.unwrap();
        assert_eq!(result["available"], true);
        assert_eq!(result["total_transplants"], 3);
        assert_eq!(
            result["type_summary"],
            json!({"cofactor": 1, "metal_ion": 1, "ligand": 1})
        );
        assert_eq!(result["transplants"][0]["compound_type"], "cofactor");
        assert_eq!(result["transplants"][0]["source_pdb"], "1ABC");
        assert_eq!(result["transplants"][1]["compound_name"], "");
        assert_eq!(result["transplants"][1]["identity"], Value::Null);
        assert_eq!(result["transplants"][1]["clash_count"], 0);
        assert_eq!(result["cif_url"], "https://example.invalid/model.cif");

        server.reset().await;
        assert_eq!(get_alphafill_data(&ctx, "P12345").await.unwrap(), result);
    }

    #[tokio::test]
    async fn not_found_is_unavailable_and_not_cached() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/alphafill/aff/AF-P99999-F1"))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;

        let result = get_alphafill_data(&ctx, "P99999").await.unwrap();
        assert_eq!(result["available"], false);
        assert_eq!(
            result["message"],
            "AlphaFill data not available for this protein."
        );
        assert!(!cache_path(&ctx, "P99999").exists());
    }
}
