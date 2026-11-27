//! DisProt API client (port of `clients/disprot_client.py`).
use std::collections::HashSet;
use std::path::PathBuf;

use anyhow::Result;
use serde_json::{Map, Value, json};

use crate::context::{Ctx, read_cache, sha256_prefix, write_cache};
use crate::util::py;

fn cache_path(ctx: &Ctx, uniprot_id: &str) -> PathBuf {
    ctx.cache_dir("disprot").join(format!(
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

/// DisProt disorder regions: list of objects {start, end, annotation, evidence_type, [term_namespace, method, conditions]}.
pub async fn get_disprot_regions(ctx: &Ctx, uniprot_id: &str) -> Result<Vec<Value>> {
    let cp = cache_path(ctx, uniprot_id);
    if let Some(Value::Array(items)) = read_cache(&cp) {
        return Ok(items);
    }

    let url = format!("{}/{uniprot_id}", ctx.endpoints.disprot_api);
    let resp = ctx
        .get_with_headers(&url, &[("Accept", "application/json")], 30)
        .await?;
    if resp.status == 404 {
        write_cache(&cp, &Value::Array(vec![]))?;
        return Ok(vec![]);
    }
    resp.raise_for_status()?;
    let data = resp.json()?;

    let mut regions: Vec<Value> = Vec::new();

    // Consensus structural states.
    let consensus = py::get(&data, "disprot_consensus");
    for region in list(consensus, "structural_state") {
        if matches!(
            region.get("type").and_then(Value::as_str),
            Some("disorder") | Some("D")
        ) {
            let mut entry = Map::new();
            entry.insert("start".into(), raw_or(region, "start", Value::Null));
            entry.insert("end".into(), raw_or(region, "end", Value::Null));
            entry.insert("annotation".into(), json!("disorder"));
            entry.insert("evidence_type".into(), json!("disprot_consensus"));
            if let Some(ns) = py::get(region, "term_namespace").filter(|v| py::truthy(v)) {
                entry.insert("term_namespace".into(), ns.clone());
            }
            regions.push(Value::Object(entry));
        }
    }

    // Individual annotations.
    for ann in list(Some(&data), "regions") {
        let term = py::get_str(ann, "term_name").to_lowercase();
        if term.contains("disorder") || term.contains("flexible") {
            let mut entry = Map::new();
            entry.insert("start".into(), raw_or(ann, "start", Value::Null));
            entry.insert("end".into(), raw_or(ann, "end", Value::Null));
            entry.insert(
                "annotation".into(),
                raw_or(ann, "term_name", json!("disorder")),
            );
            entry.insert(
                "evidence_type".into(),
                raw_or(ann, "evidence_code", json!("unknown")),
            );
            // DisProt 2026: IDPO ontology namespace and MIADE evidence details.
            for key in ["term_namespace", "method", "conditions"] {
                if let Some(v) = py::get(ann, key).filter(|v| py::truthy(v)) {
                    entry.insert(key.into(), v.clone());
                }
            }
            regions.push(Value::Object(entry));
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
    use wiremock::matchers::{method, path};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    fn body() -> Value {
        json!({
            "disprot_consensus": {"structural_state": [
                {"start": 1, "end": 10, "type": "disorder", "term_namespace": "IDPO:00076"},
                {"start": 20, "end": 30, "type": "order"}
            ]},
            "regions": [
                {"start": 1, "end": 10, "term_name": "Disorder", "evidence_code": "ECO:0000006"},
                {"start": 40, "end": 50, "term_name": "flexible linker", "method": "NMR", "conditions": "pH 7"},
                {"start": 60, "end": 70, "term_name": "binding"}
            ]
        })
    }

    #[tokio::test]
    async fn parses_consensus_and_annotations_and_dedupes() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/disprot/P12345"))
            .respond_with(ResponseTemplate::new(200).set_body_json(body()))
            .mount(&server)
            .await;

        let regions = get_disprot_regions(&ctx, "P12345").await.unwrap();
        assert_eq!(
            regions,
            vec![
                json!({"start": 1, "end": 10, "annotation": "disorder", "evidence_type": "disprot_consensus",
                       "term_namespace": "IDPO:00076"}),
                json!({"start": 40, "end": 50, "annotation": "flexible linker", "evidence_type": "unknown",
                       "method": "NMR", "conditions": "pH 7"}),
            ]
        );

        // Second call is served from the cache.
        server.reset().await;
        assert_eq!(get_disprot_regions(&ctx, "P12345").await.unwrap(), regions);
    }

    #[tokio::test]
    async fn not_found_caches_empty_list() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/disprot/P99999"))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;

        assert!(
            get_disprot_regions(&ctx, "P99999")
                .await
                .unwrap()
                .is_empty()
        );
        assert!(cache_path(&ctx, "P99999").exists());
        server.reset().await;
        assert!(
            get_disprot_regions(&ctx, "P99999")
                .await
                .unwrap()
                .is_empty()
        );
    }

    #[tokio::test]
    async fn server_error_is_err() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/disprot/P11111"))
            .respond_with(ResponseTemplate::new(503))
            .mount(&server)
            .await;
        assert!(get_disprot_regions(&ctx, "P11111").await.is_err());
    }
}
