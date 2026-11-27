//! MobiDB API client (port of `clients/mobidb_client.py`).
use std::collections::HashSet;
use std::path::PathBuf;

use anyhow::Result;
use serde_json::{Map, Value, json};

use crate::context::{Ctx, read_cache, sha256_prefix, write_cache};
use crate::util::py;

fn cache_path(ctx: &Ctx, uniprot_id: &str) -> PathBuf {
    ctx.cache_dir("mobidb").join(format!(
        "{uniprot_id}_{}.json",
        sha256_prefix(uniprot_id, 12)
    ))
}

/// Python `d.get(key, default)`: a present key wins even when its value is null.
fn raw_or(v: &Value, key: &str, default: Value) -> Value {
    v.get(key).cloned().unwrap_or(default)
}

/// Python `d.get(key, [])` iterated as a list (missing or non-list means no items).
fn list<'a>(v: Option<&'a Value>, key: &str) -> &'a [Value] {
    v.and_then(|v| v.get(key))
        .and_then(Value::as_array)
        .map(Vec::as_slice)
        .unwrap_or(&[])
}

/// Hashable identity for a (start, end) pair: numbers compare by value (Python `1 == 1.0`).
fn dedupe_key(v: &Value) -> String {
    match v.as_f64() {
        Some(f) => format!("n{}", py::float_repr(f)),
        None => format!("o{}", py::py_repr(v)),
    }
}

/// MobiDB disorder regions: list of objects {start, end, annotation, source}.
pub async fn get_mobidb_regions(ctx: &Ctx, uniprot_id: &str) -> Result<Vec<Value>> {
    let cp = cache_path(ctx, uniprot_id);
    if let Some(Value::Array(items)) = read_cache(&cp) {
        return Ok(items);
    }

    let url = format!("{}?acc={uniprot_id}&format=json", ctx.endpoints.mobidb_api);
    let resp = ctx.get(&url, 30).await?;
    if resp.status == 404 {
        write_cache(&cp, &Value::Array(vec![]))?;
        return Ok(vec![]);
    }
    resp.raise_for_status()?;
    let data = resp.json()?;

    // MobiDB returns a dict with the accession, or a list of them.
    let entries: Vec<&Value> = match &data {
        Value::Array(items) => items.iter().collect(),
        other => vec![other],
    };

    let mut regions: Vec<Value> = Vec::new();
    for entry in entries {
        let disorder = entry
            .get("mobidb_consensus")
            .and_then(|c| c.get("disorder"));

        // Consensus disorder predictors.
        for feature in list(disorder, "predictors") {
            for region in list(Some(feature), "regions") {
                let mut item = Map::new();
                item.insert(
                    "start".into(),
                    region.get(0).cloned().unwrap_or(Value::Null),
                );
                item.insert("end".into(), region.get(1).cloned().unwrap_or(Value::Null));
                item.insert("annotation".into(), json!("disorder"));
                let method = py::py_str(&raw_or(feature, "method", json!("consensus")));
                item.insert("source".into(), json!(format!("mobidb_{method}")));
                regions.push(Value::Object(item));
            }
        }

        // Curated disorder.
        for feature in list(disorder, "curated") {
            for region in list(Some(feature), "regions") {
                let mut item = Map::new();
                item.insert(
                    "start".into(),
                    region.get(0).cloned().unwrap_or(Value::Null),
                );
                item.insert("end".into(), region.get(1).cloned().unwrap_or(Value::Null));
                item.insert("annotation".into(), json!("disorder_curated"));
                let source = py::py_str(&raw_or(feature, "source", json!("curated")));
                item.insert("source".into(), json!(format!("mobidb_{source}")));
                regions.push(Value::Object(item));
            }
        }
    }

    // Deduplicate by (start, end), keeping the first occurrence.
    let mut seen = HashSet::new();
    let mut unique = Vec::new();
    for r in regions {
        let key = (
            dedupe_key(&raw_or(&r, "start", Value::Null)),
            dedupe_key(&raw_or(&r, "end", Value::Null)),
        );
        if seen.insert(key) {
            unique.push(r);
        }
    }

    write_cache(&cp, &Value::Array(unique.clone()))?;
    Ok(unique)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::Endpoints;
    use wiremock::matchers::{method, path, query_param};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    #[tokio::test]
    async fn parses_predictors_and_curated_and_dedupes() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        let body = json!({
            "mobidb_consensus": {"disorder": {
                "predictors": [{"method": "disembl", "regions": [[1, 10], [1, 10], [20, 30]]}],
                "curated": [{"source": "DisProt", "regions": [[20, 30], [40, 50]]}]
            }}
        });
        Mock::given(method("GET"))
            .and(path("/mobidb"))
            .and(query_param("acc", "P12345"))
            .and(query_param("format", "json"))
            .respond_with(ResponseTemplate::new(200).set_body_json(body))
            .mount(&server)
            .await;

        let regions = get_mobidb_regions(&ctx, "P12345").await.unwrap();
        assert_eq!(
            regions,
            vec![
                json!({"start": 1, "end": 10, "annotation": "disorder", "source": "mobidb_disembl"}),
                json!({"start": 20, "end": 30, "annotation": "disorder", "source": "mobidb_disembl"}),
                json!({"start": 40, "end": 50, "annotation": "disorder_curated", "source": "mobidb_DisProt"}),
            ]
        );

        server.reset().await;
        assert_eq!(get_mobidb_regions(&ctx, "P12345").await.unwrap(), regions);
    }

    #[tokio::test]
    async fn not_found_caches_empty_list() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/mobidb"))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;

        assert!(get_mobidb_regions(&ctx, "P99999").await.unwrap().is_empty());
        assert!(cache_path(&ctx, "P99999").exists());
    }
}
