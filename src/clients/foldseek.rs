//! Foldseek webserver client (port of `clients/foldseek_client.py`).
use std::cmp::Ordering;
use std::path::PathBuf;

use anyhow::{Result, anyhow, bail};
use serde_json::{Map, Value, json};

use crate::context::{Ctx, read_cache, write_cache};
use crate::util::py::{self, Dict};

/// Default databases when none are given.
pub const DEFAULT_DATABASES: [&str; 3] = ["afdb50", "afdb-swissprot", "pdb100"];

/// Timeout of the submit request (Python `httpx.AsyncClient(timeout=60)`).
const SUBMIT_TIMEOUT_SECS: u64 = 60;
/// Timeout of ticket / result requests while polling (Python `httpx.AsyncClient(timeout=30)`).
const POLL_TIMEOUT_SECS: u64 = 30;
/// `max_wait` used by `search_pdb`.
const SEARCH_MAX_WAIT_SECS: f64 = 300.0;

fn cache_key(ctx: &Ctx, ticket_id: &str) -> PathBuf {
    ctx.cache_dir("foldseek").join(format!("{ticket_id}.json"))
}

/// Python `d.get(key, default)`: a present key wins even when its value is null.
fn raw_or(v: &Value, key: &str, default: Value) -> Value {
    v.get(key).cloned().unwrap_or(default)
}

/// Python formatting of `max_wait`: whole numbers print without a decimal point.
fn fmt_secs(x: f64) -> String {
    if x.is_finite() && x.fract() == 0.0 {
        format!("{}", x as i64)
    } else {
        py::float_repr(x)
    }
}

/// Submit a search (multipart: file `q`=query.pdb text/plain, `mode`, repeated `database[]`). Returns ticket id.
pub async fn submit_search(
    ctx: &Ctx,
    pdb_content: &str,
    databases: Option<&[String]>,
    mode: &str,
) -> Result<String> {
    let databases: Vec<String> = match databases {
        Some(dbs) => dbs.to_vec(),
        None => DEFAULT_DATABASES.iter().map(|s| s.to_string()).collect(),
    };

    // Field order matches httpx: data fields first (mode, then each database), then the file.
    let mut form = reqwest::multipart::Form::new().text("mode", mode.to_string());
    for db in databases {
        form = form.text("database[]", db);
    }
    let file = reqwest::multipart::Part::text(pdb_content.to_string())
        .file_name("query.pdb")
        .mime_str("text/plain")?;
    form = form.part("q", file);

    let url = format!("{}/ticket", ctx.endpoints.foldseek_api);
    let resp = ctx
        .send(
            ctx.http.post(url.as_str()).multipart(form),
            &url,
            SUBMIT_TIMEOUT_SECS,
        )
        .await?;
    resp.raise_for_status()?;
    let result = resp.json()?;

    match py::get(&result, "id").filter(|v| py::truthy(v)) {
        Some(id) => Ok(py::py_str(id)),
        None => bail!(
            "Foldseek did not return a ticket ID: {}",
            py::py_repr(&result)
        ),
    }
}

/// Poll Foldseek for search results. Blocks until complete or timeout.
///
/// Checks the cache (keyed by ticket id) first. Returns the full result dict with alignments.
pub async fn poll_result(ctx: &Ctx, ticket_id: &str, max_wait_secs: f64) -> Result<Value> {
    let ck = cache_key(ctx, ticket_id);
    if let Some(cached) = read_cache(&ck) {
        return Ok(cached);
    }

    let interval = ctx.foldseek_poll_interval;
    let mut elapsed = 0.0_f64;
    while elapsed < max_wait_secs {
        let url = format!("{}/ticket/{ticket_id}", ctx.endpoints.foldseek_api);
        let resp = ctx.get(&url, POLL_TIMEOUT_SECS).await?;
        resp.raise_for_status()?;
        let data = resp.json()?;

        let status = raw_or(&data, "status", Value::Null);
        match status.as_str() {
            Some("COMPLETE") => {
                let result_url = format!("{}/result/{ticket_id}/0", ctx.endpoints.foldseek_api);
                let result_resp = ctx.get(&result_url, POLL_TIMEOUT_SECS).await?;
                result_resp.raise_for_status()?;
                let results = result_resp.json()?;
                write_cache(&ck, &results)?;
                return Ok(results);
            }
            Some("ERROR") => {
                let error = py::py_str(&raw_or(&data, "error", json!("unknown")));
                bail!("Foldseek search failed: {error}");
            }
            Some("PENDING") | Some("RUNNING") => {
                tokio::time::sleep(std::time::Duration::from_secs_f64(interval)).await;
                elapsed += interval;
            }
            _ => bail!("Unknown Foldseek status: {}", py::py_str(&status)),
        }
    }

    Err(anyhow!(
        "Foldseek search timed out after {}s (ticket: {ticket_id})",
        fmt_secs(max_wait_secs)
    ))
}

/// Submit a Foldseek search and wait for results (max_wait 300s).
pub async fn search_pdb(
    ctx: &Ctx,
    pdb_content: &str,
    databases: Option<&[String]>,
    mode: &str,
) -> Result<Value> {
    let ticket = submit_search(ctx, pdb_content, databases, mode).await?;
    poll_result(ctx, &ticket, SEARCH_MAX_WAIT_SECS).await
}

/// Alignment objects of one database result, flattened one level (the API returns either a flat
/// list or one list per query chain), limited to the first `max_hits` entries (Python `[:max_hits]`).
fn flatten_alignments(db_result: &Value, max_hits: usize) -> Vec<&Value> {
    let Some(items) = py::get(db_result, "alignments").and_then(Value::as_array) else {
        return Vec::new();
    };
    let mut flat: Vec<&Value> = Vec::new();
    for item in items {
        match item {
            Value::Array(inner) => flat.extend(inner.iter()),
            other => flat.push(other),
        }
    }
    flat.into_iter()
        .filter(|v| v.is_object())
        .take(max_hits)
        .collect()
}

/// `h.get(key) or default` as a number: falsy or missing values take the default.
fn number_or(h: &Dict, key: &str, default: f64) -> f64 {
    match h.get(key) {
        Some(v) if py::truthy(v) => v.as_f64().unwrap_or(default),
        _ => default,
    }
}

/// Parse raw results into hit objects sorted by (evalue or 999, -(tm_score or 0)), truncated to max_hits.
pub fn parse_alignments(raw_results: &Value, max_hits: usize) -> Vec<Dict> {
    // Foldseek returns one object per database; accept a single object as well as a list.
    let db_results: Vec<&Value> = match py::get(raw_results, "results") {
        None => Vec::new(),
        Some(Value::Array(items)) => items.iter().collect(),
        Some(other) => vec![other],
    };

    let mut hits: Vec<Dict> = Vec::new();
    for db_result in db_results {
        let db_name = raw_or(db_result, "db", json!("unknown"));
        for alignment in flatten_alignments(db_result, max_hits) {
            let mut hit = Map::new();
            hit.insert("database".into(), db_name.clone());
            hit.insert("target".into(), raw_or(alignment, "target", json!("")));
            hit.insert(
                "target_description".into(),
                raw_or(alignment, "tDescription", json!("")),
            );
            hit.insert("probability".into(), raw_or(alignment, "prob", Value::Null));
            hit.insert("evalue".into(), raw_or(alignment, "eval", Value::Null));
            hit.insert("score".into(), raw_or(alignment, "score", Value::Null));
            hit.insert("tm_score".into(), raw_or(alignment, "tmScore", Value::Null));
            hit.insert(
                "aligned_length".into(),
                raw_or(alignment, "alnLength", Value::Null),
            );
            hit.insert(
                "sequence_identity".into(),
                raw_or(alignment, "seqId", Value::Null),
            );
            hit.insert(
                "query_start".into(),
                raw_or(alignment, "qStartPos", Value::Null),
            );
            hit.insert(
                "query_end".into(),
                raw_or(alignment, "qEndPos", Value::Null),
            );
            hit.insert(
                "target_start".into(),
                raw_or(alignment, "tStartPos", Value::Null),
            );
            hit.insert(
                "target_end".into(),
                raw_or(alignment, "tEndPos", Value::Null),
            );
            hits.push(hit);
        }
    }

    // Lower e-value first, then higher TM-score. Python's `or` maps 0/None/missing to the defaults.
    let sort_key = |h: &Dict| {
        (
            number_or(h, "evalue", 999.0),
            -number_or(h, "tm_score", 0.0),
        )
    };
    hits.sort_by(|a, b| {
        let (ea, ta) = sort_key(a);
        let (eb, tb) = sort_key(b);
        ea.partial_cmp(&eb)
            .unwrap_or(Ordering::Equal)
            .then(ta.partial_cmp(&tb).unwrap_or(Ordering::Equal))
    });
    hits.truncate(max_hits);
    hits
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::Endpoints;
    use wiremock::matchers::{body_string_contains, method, path};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    #[test]
    fn empty_results() {
        assert!(parse_alignments(&json!({}), 20).is_empty());
        assert!(parse_alignments(&json!({"results": []}), 20).is_empty());
    }

    #[test]
    fn single_hit_fields() {
        let raw = json!({"results": [{"db": "pdb100", "alignments": [{
            "target": "1abc_A", "tDescription": "Some protein", "prob": 99.0, "eval": 1e-50,
            "score": 500, "tmScore": 0.95, "alnLength": 200, "seqId": 0.85,
            "qStartPos": 1, "qEndPos": 200, "tStartPos": 1, "tEndPos": 200
        }]}]});
        let hits = parse_alignments(&raw, 20);
        assert_eq!(hits.len(), 1);
        let h = &hits[0];
        assert_eq!(h["database"], "pdb100");
        assert_eq!(h["target"], "1abc_A");
        assert_eq!(h["tm_score"], 0.95);
        assert_eq!(h["evalue"], 1e-50);
        let keys: Vec<&String> = h.keys().collect();
        assert_eq!(
            keys,
            vec![
                "database",
                "target",
                "target_description",
                "probability",
                "evalue",
                "score",
                "tm_score",
                "aligned_length",
                "sequence_identity",
                "query_start",
                "query_end",
                "target_start",
                "target_end"
            ]
        );
    }

    #[test]
    fn multiple_databases_sorted_by_evalue() {
        let raw = json!({"results": [
            {"db": "pdb100", "alignments": [{"target": "1abc_A", "eval": 1e-50, "tmScore": 0.9}]},
            {"db": "afdb50", "alignments": [{"target": "AF-P12345-F1", "eval": 1e-30, "tmScore": 0.8}]}
        ]});
        let hits = parse_alignments(&raw, 20);
        assert_eq!(hits.len(), 2);
        assert_eq!(hits[0]["evalue"], 1e-50);
    }

    #[test]
    fn single_object_results_and_missing_db_name() {
        let raw = json!({"results": {"alignments": [{"target": "x", "eval": 1e-5}]}});
        let hits = parse_alignments(&raw, 20);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0]["database"], "unknown");
    }

    #[test]
    fn max_hits_limit() {
        let alns: Vec<Value> = (0..50)
            .map(|i| json!({"target": format!("hit_{i}"), "eval": i as f64, "tmScore": 0.5}))
            .collect();
        let raw = json!({"results": [{"db": "pdb100", "alignments": alns}]});
        assert_eq!(parse_alignments(&raw, 5).len(), 5);
    }

    #[test]
    fn sort_by_evalue_then_tm() {
        let raw = json!({"results": [{"db": "pdb100", "alignments": [
            {"target": "a", "eval": 1e-10, "tmScore": 0.5},
            {"target": "b", "eval": 1e-10, "tmScore": 0.9},
            {"target": "c", "eval": 1e-50, "tmScore": 0.7}
        ]}]});
        let hits = parse_alignments(&raw, 20);
        assert_eq!(hits[0]["target"], "c");
        assert_eq!(hits[1]["target"], "b");
        assert_eq!(hits[2]["target"], "a");
    }

    #[test]
    fn zero_or_missing_evalue_sorts_last() {
        let raw = json!({"results": [{"db": "pdb100", "alignments": [
            {"target": "zero", "eval": 0, "tmScore": 0.9},
            {"target": "real", "eval": 1e-3, "tmScore": 0.1},
            {"target": "missing", "tmScore": 0.99}
        ]}]});
        // Missing and zero e-values both rank as 999; the tie breaks on -TM (0.99 before 0.9).
        let order: Vec<String> = parse_alignments(&raw, 20)
            .iter()
            .map(|h| h["target"].as_str().unwrap().to_string())
            .collect();
        assert_eq!(order, vec!["real", "missing", "zero"]);
    }

    #[test]
    fn nested_alignment_lists_are_flattened() {
        let raw = json!({"results": [{"db": "afdb50", "alignments": [
            [{"target": "chainA_1", "eval": 1e-20}, {"target": "chainA_2", "eval": 1e-5}],
            [{"target": "chainB_1", "eval": 1e-30}]
        ]}]});
        let hits = parse_alignments(&raw, 20);
        let targets: Vec<&str> = hits.iter().map(|h| h["target"].as_str().unwrap()).collect();
        assert_eq!(targets, vec!["chainB_1", "chainA_1", "chainA_2"]);
    }

    fn ctx_for(server: &MockServer, tmp: &tempfile::TempDir) -> Ctx {
        let mut ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        ctx.foldseek_poll_interval = 0.01;
        ctx
    }

    #[tokio::test]
    async fn submit_poll_round_trip() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);

        Mock::given(method("POST"))
            .and(path("/foldseek/ticket"))
            .and(body_string_contains("name=\"database[]\""))
            .and(body_string_contains("ATOM  "))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({"id": "tkt123"})))
            .expect(1)
            .mount(&server)
            .await;
        // First poll: still running; second poll: complete.
        Mock::given(method("GET"))
            .and(path("/foldseek/ticket/tkt123"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({"status": "PENDING"})))
            .up_to_n_times(1)
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path("/foldseek/ticket/tkt123"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({"status": "COMPLETE"})))
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path("/foldseek/result/tkt123/0"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({
                "results": [{"db": "pdb100", "alignments": [{"target": "1abc_A", "eval": 1e-40, "tmScore": 0.9}]}]
            })))
            .mount(&server)
            .await;

        let pdb = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00\n";
        let result = search_pdb(&ctx, pdb, None, "3diaa").await.unwrap();
        let hits = parse_alignments(&result, 20);
        assert_eq!(hits[0]["target"], "1abc_A");

        // The result is cached under the ticket id; a later poll does not hit the server.
        assert!(cache_key(&ctx, "tkt123").exists());
        server.reset().await;
        assert_eq!(poll_result(&ctx, "tkt123", 300.0).await.unwrap(), result);
    }

    #[tokio::test]
    async fn error_status_is_reported() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/foldseek/ticket/bad1"))
            .respond_with(
                ResponseTemplate::new(200)
                    .set_body_json(json!({"status": "ERROR", "error": "boom"})),
            )
            .mount(&server)
            .await;
        let err = poll_result(&ctx, "bad1", 300.0).await.unwrap_err();
        assert_eq!(err.to_string(), "Foldseek search failed: boom");
    }

    #[tokio::test]
    async fn missing_ticket_id_is_reported() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("POST"))
            .and(path("/foldseek/ticket"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({"error": "nope"})))
            .mount(&server)
            .await;
        let err = submit_search(&ctx, "ATOM", None, "3diaa")
            .await
            .unwrap_err();
        assert_eq!(
            err.to_string(),
            "Foldseek did not return a ticket ID: {'error': 'nope'}"
        );
    }
}
