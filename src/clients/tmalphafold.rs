//! TMalphaFold / OPM client — membrane orientation data (port of `clients/tmalphaFold_client.py`).
//!
//! TMalphaFold provides predicted transmembrane topology for AlphaFold structures. OPM
//! (Orientations of Proteins in Membranes) provides experimentally validated membrane boundaries.
use std::path::PathBuf;

use anyhow::Result;
use serde_json::{Value, json};

use crate::context::{Ctx, RequestError, read_cache, sha256_prefix, write_cache_pretty};
use crate::util::py;

/// Python `d.get(key, default)`: a present key wins even when its value is null.
fn raw_or(v: &Value, key: &str, default: Value) -> Value {
    v.get(key).cloned().unwrap_or(default)
}

/// `topology.get("found", False)` truthiness.
fn found(v: &Value) -> bool {
    v.get("found").is_some_and(py::truthy)
}

/// `{cache_root}/tmalphaFold/{sha256("{id}:{data_type}")[:16]}.json`.
pub fn cache_path(ctx: &Ctx, uniprot_id: &str, data_type: &str) -> PathBuf {
    let key = sha256_prefix(&format!("{uniprot_id}:{data_type}"), 16);
    ctx.cache_dir("tmalphaFold").join(format!("{key}.json"))
}

/// Predicted TM topology from TMalphaFold (cached on success).
///
/// Returns transmembrane segments, membrane insertion angle, and topology type. Request
/// failures are reported as `{"error": ...}` values rather than Err, as in the Python original.
pub async fn get_membrane_topology(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let cache = cache_path(ctx, uniprot_id, "topology");
    if let Some(cached) = read_cache(&cache) {
        return Ok(cached);
    }

    let url = format!("{}/protein/{uniprot_id}", ctx.endpoints.tmalphafold_api);
    let resp = match ctx.get(&url, 30).await {
        Ok(resp) => resp,
        Err(e) => match e.downcast_ref::<RequestError>() {
            Some(req) => return Ok(json!({"error": format!("TMalphaFold request failed: {req}")})),
            None => return Err(e),
        },
    };
    if resp.status == 404 {
        return Ok(json!({
            "uniprot_id": uniprot_id,
            "found": false,
            "message": format!("No TMalphaFold data for {uniprot_id}. May not be a transmembrane protein."),
        }));
    }
    if resp.status >= 400 {
        return Ok(json!({"error": format!("TMalphaFold API error: {}", resp.status)}));
    }
    let data = resp.json()?;

    let segments: &[Value] = data
        .get("tm_segments")
        .and_then(Value::as_array)
        .map(Vec::as_slice)
        .unwrap_or(&[]);
    let tm_segments: Vec<Value> = segments
        .iter()
        .map(|seg| {
            json!({
                "start": raw_or(seg, "start", Value::Null),
                "end": raw_or(seg, "end", Value::Null),
                "type": raw_or(seg, "type", json!("transmembrane")),
            })
        })
        .collect();

    let result = json!({
        "uniprot_id": uniprot_id,
        "found": true,
        "topology_type": raw_or(&data, "type", json!("unknown")),
        "tm_segments": tm_segments,
        "n_tm_segments": segments.len(),
        "membrane_insertion_angle": raw_or(&data, "tilt_angle", Value::Null),
        "source": "TMalphaFold",
    });

    write_cache_pretty(&cache, &result)?;
    Ok(result)
}

/// Experimentally validated membrane orientation from OPM.
///
/// Falls back gracefully if the protein is not in the OPM database.
pub async fn get_opm_orientation(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let not_available = || {
        json!({
            "uniprot_id": uniprot_id,
            "found": false,
            "message": "OPM data not available.",
        })
    };

    let url = format!("{}/search", ctx.endpoints.opm_api);
    let resp = match ctx.get_query(&url, &[("query", uniprot_id)], 30).await {
        Ok(resp) => resp,
        Err(_) => return Ok(not_available()),
    };
    if resp.status >= 400 {
        return Ok(not_available());
    }
    let data = resp.json()?;

    if !py::truthy(&data) {
        return Ok(json!({
            "uniprot_id": uniprot_id,
            "found": false,
            "message": format!("No OPM entry for {uniprot_id}."),
        }));
    }

    // Non-empty by the check above, so the first element exists.
    let entry = match &data {
        Value::Array(items) => &items[0],
        other => other,
    };
    Ok(json!({
        "uniprot_id": uniprot_id,
        "found": true,
        "pdb_id": raw_or(entry, "pdbid", Value::Null),
        "type": raw_or(entry, "type_subunit", json!("unknown")),
        "thickness": raw_or(entry, "thickness", Value::Null),
        "tilt_angle": raw_or(entry, "tilt", Value::Null),
        "source": "OPM",
    }))
}

/// Combined membrane context: TMalphaFold topology + OPM orientation.
///
/// Use this for GPCR and other transmembrane protein analysis.
pub async fn get_membrane_context(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    let topology = get_membrane_topology(ctx, uniprot_id).await?;
    let opm = get_opm_orientation(ctx, uniprot_id).await?;

    let is_tm = found(&topology) || found(&opm);
    let interpretation = if found(&topology) {
        format!(
            "Predicted {} transmembrane segments. Topology type: {}.",
            py::py_str(&raw_or(&topology, "n_tm_segments", json!(0))),
            py::py_str(&raw_or(&topology, "topology_type", json!("unknown"))),
        )
    } else {
        "No transmembrane topology predicted. May be a soluble protein.".to_string()
    };

    Ok(json!({
        "uniprot_id": uniprot_id,
        "is_transmembrane": is_tm,
        "tmalphaFold": topology,
        "opm": opm,
        "interpretation": interpretation,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::Endpoints;
    use wiremock::matchers::{method, path, query_param};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    fn ctx_for(server: &MockServer, tmp: &tempfile::TempDir) -> Ctx {
        Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()))
    }

    #[tokio::test]
    async fn topology_not_found() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/tmaf/protein/P04637"))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;

        let result = get_membrane_topology(&ctx, "P04637").await.unwrap();
        assert_eq!(result["found"], false);
        assert_eq!(
            result["message"],
            "No TMalphaFold data for P04637. May not be a transmembrane protein."
        );
        // Failures are not cached.
        assert!(!cache_path(&ctx, "P04637", "topology").exists());
    }

    #[tokio::test]
    async fn topology_found_and_cached() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/tmaf/protein/P08172"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({
                "type": "alpha-helical",
                "tm_segments": [
                    {"start": 30, "end": 55, "type": "transmembrane"},
                    {"start": 70, "end": 95}
                ],
                "tilt_angle": 15.3
            })))
            .mount(&server)
            .await;

        let result = get_membrane_topology(&ctx, "P08172").await.unwrap();
        assert_eq!(result["found"], true);
        assert_eq!(result["n_tm_segments"], 2);
        assert_eq!(result["topology_type"], "alpha-helical");
        assert_eq!(result["membrane_insertion_angle"], 15.3);
        assert_eq!(
            result["tm_segments"][1],
            json!({"start": 70, "end": 95, "type": "transmembrane"})
        );
        assert_eq!(result["source"], "TMalphaFold");

        server.reset().await;
        assert_eq!(get_membrane_topology(&ctx, "P08172").await.unwrap(), result);
    }

    #[tokio::test]
    async fn topology_server_error_reported_not_raised() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/tmaf/protein/P00001"))
            .respond_with(ResponseTemplate::new(500))
            .mount(&server)
            .await;
        let result = get_membrane_topology(&ctx, "P00001").await.unwrap();
        assert_eq!(result, json!({"error": "TMalphaFold API error: 500"}));
    }

    #[tokio::test]
    async fn opm_found_and_not_found() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/opm/search"))
            .and(query_param("query", "P08172"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!([
                {"pdbid": "2RH1", "type_subunit": "alpha", "thickness": 27.0, "tilt": 3.0}
            ])))
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path("/opm/search"))
            .and(query_param("query", "P04637"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!([])))
            .mount(&server)
            .await;

        let found = get_opm_orientation(&ctx, "P08172").await.unwrap();
        assert_eq!(found["found"], true);
        assert_eq!(found["pdb_id"], "2RH1");
        assert_eq!(found["tilt_angle"], 3.0);
        assert_eq!(found["source"], "OPM");

        let empty = get_opm_orientation(&ctx, "P04637").await.unwrap();
        assert_eq!(
            empty,
            json!({"uniprot_id": "P04637", "found": false, "message": "No OPM entry for P04637."})
        );
    }

    #[tokio::test]
    async fn opm_http_error_is_not_available() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/opm/search"))
            .respond_with(ResponseTemplate::new(503))
            .mount(&server)
            .await;
        let result = get_opm_orientation(&ctx, "P08172").await.unwrap();
        assert_eq!(result["message"], "OPM data not available.");
    }

    #[tokio::test]
    async fn combined_context_for_membrane_protein() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/tmaf/protein/P08172"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({
                "type": "alpha-helical",
                "tm_segments": [{"start": 1, "end": 20}, {"start": 30, "end": 50}, {"start": 60, "end": 80}, {"start": 90, "end": 110}, {"start": 120, "end": 140}, {"start": 150, "end": 170}, {"start": 180, "end": 200}]
            })))
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path("/opm/search"))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;

        let result = get_membrane_context(&ctx, "P08172").await.unwrap();
        assert_eq!(result["is_transmembrane"], true);
        assert_eq!(result["tmalphaFold"]["n_tm_segments"], 7);
        assert_eq!(result["opm"]["found"], false);
        assert_eq!(
            result["interpretation"],
            "Predicted 7 transmembrane segments. Topology type: alpha-helical."
        );
    }

    #[tokio::test]
    async fn combined_context_for_soluble_protein() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&server, &tmp);
        Mock::given(method("GET"))
            .and(path("/tmaf/protein/P04637"))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path("/opm/search"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!([])))
            .mount(&server)
            .await;

        let result = get_membrane_context(&ctx, "P04637").await.unwrap();
        assert_eq!(result["is_transmembrane"], false);
        assert!(
            result["interpretation"]
                .as_str()
                .unwrap()
                .to_lowercase()
                .contains("soluble")
        );
    }
}
