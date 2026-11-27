//! AlphaFold Database API client (port of `clients/afdb_client.py`).
//!
//! Cache: `{cache_root}/afdb/{uniprot_id}_{data_type}_{sha256("{id}:{type}")[:16]}.json`.
use std::collections::BTreeMap;
use std::path::PathBuf;

use anyhow::{Result, anyhow, bail};
use serde_json::Value;

use crate::context::{Ctx, read_cache, sha256_prefix, write_cache};
use crate::util::py;

fn cache_key(ctx: &Ctx, uniprot_id: &str, data_type: &str) -> PathBuf {
    let h = sha256_prefix(&format!("{uniprot_id}:{data_type}"), 16);
    ctx.cache_dir("afdb")
        .join(format!("{uniprot_id}_{data_type}_{h}.json"))
}

/// `entryId` from the metadata, or `AF-{id}-F1` (Python `meta.get("entryId", default)`).
fn entry_id(meta: &Value, uniprot_id: &str) -> String {
    match meta.get("entryId") {
        Some(v) => py::py_str(v),
        None => format!("AF-{uniprot_id}-F1"),
    }
}

/// Metadata fetch with an explicit timeout (Python passes a shared client with 60s into the
/// pLDDT/PAE helpers, and a fresh 30s client everywhere else).
async fn metadata_with_timeout(ctx: &Ctx, uniprot_id: &str, timeout_secs: u64) -> Result<Value> {
    let key = cache_key(ctx, uniprot_id, "metadata");
    if let Some(cached) = read_cache(&key) {
        return Ok(cached);
    }
    let url = format!("{}/prediction/{uniprot_id}", ctx.endpoints.afdb_api);
    let resp = ctx.get(&url, timeout_secs).await?;
    resp.raise_for_status()?;
    let data = match resp.json()? {
        // AFDB returns a list; take the first entry.
        Value::Array(items) => items
            .into_iter()
            .next()
            .ok_or_else(|| anyhow!("list index out of range"))?,
        other => other,
    };
    write_cache(&key, &data)?;
    Ok(data)
}

/// Fetch AFDB prediction metadata (first entry if the API returns a list). Cached ("metadata").
pub async fn get_prediction_metadata(ctx: &Ctx, uniprot_id: &str) -> Result<Value> {
    metadata_with_timeout(ctx, uniprot_id, 30).await
}

/// PDB URL from metadata: `pdbUrl` when truthy, else `{afdb_files}/{entryId}-model_v4.pdb`.
fn pdb_url_from_meta(meta: &Value, uniprot_id: &str, afdb_files: &str) -> String {
    match py::get(meta, "pdbUrl").filter(|v| py::truthy(v)) {
        Some(url) => py::py_str(url),
        None => format!("{afdb_files}/{}-model_v4.pdb", entry_id(meta, uniprot_id)),
    }
}

/// URL of the AFDB PDB model: metadata `pdbUrl`, else `{afdb_files}/{entryId or AF-{id}-F1}-model_v4.pdb`.
pub async fn pdb_url(ctx: &Ctx, uniprot_id: &str) -> Result<String> {
    let meta = get_prediction_metadata(ctx, uniprot_id).await?;
    Ok(pdb_url_from_meta(
        &meta,
        uniprot_id,
        &ctx.endpoints.afdb_files,
    ))
}

/// Download the AFDB PDB text for a UniProt accession (timeout 60s, raise_for_status).
pub async fn fetch_pdb_text(ctx: &Ctx, uniprot_id: &str) -> Result<String> {
    let meta = metadata_with_timeout(ctx, uniprot_id, 60).await?;
    let url = pdb_url_from_meta(&meta, uniprot_id, &ctx.endpoints.afdb_files);
    let resp = ctx.get(&url, 60).await?;
    resp.raise_for_status()?;
    Ok(resp.text)
}

/// Per-residue pLDDT from the CA B-factor column, keyed by residue number then sorted. Cached ("plddt").
pub async fn get_plddt_scores(ctx: &Ctx, uniprot_id: &str) -> Result<Vec<f64>> {
    let key = cache_key(ctx, uniprot_id, "plddt");
    if let Some(Value::Array(items)) = read_cache(&key) {
        // Non-numeric entries only come from NaN values, which JSON stores as null.
        return Ok(items
            .iter()
            .map(|v| v.as_f64().unwrap_or(f64::NAN))
            .collect());
    }
    let pdb_text = fetch_pdb_text(ctx, uniprot_id).await?;
    let scores = parse_plddt_from_pdb_text(&pdb_text)?;
    write_cache(
        &key,
        &Value::Array(scores.iter().map(|x| py::num(*x)).collect()),
    )?;
    Ok(scores)
}

/// Parse CA B-factors from PDB text: `{res_seq: bfactor}` (later duplicates overwrite), values sorted by res_seq.
pub fn parse_plddt_from_pdb_text(pdb_text: &str) -> Result<Vec<f64>> {
    let mut by_residue: BTreeMap<i64, f64> = BTreeMap::new();
    for line in py::splitlines(pdb_text) {
        if line.starts_with("ATOM") && py::strip(py::slice(line, 12, 16)) == "CA" {
            let res_seq = py::parse_int(py::slice(line, 22, 26))?;
            let b_factor = py::parse_float(py::slice(line, 60, 66))?;
            by_residue.insert(res_seq, b_factor);
        }
    }
    Ok(by_residue.into_values().collect())
}

/// Convert a PAE matrix JSON value like `np.array(v, dtype=np.float32)`: numbers are rounded
/// to float32 precision, bools become 0/1, null becomes NaN, numeric strings are parsed.
fn to_matrix(v: &Value) -> Result<Vec<Vec<f64>>> {
    let rows = v
        .as_array()
        .ok_or_else(|| anyhow!("PAE matrix must be a list of rows"))?;
    let mut out = Vec::with_capacity(rows.len());
    let mut width: Option<usize> = None;
    for row in rows {
        let cells = row
            .as_array()
            .ok_or_else(|| anyhow!("PAE matrix must be a list of rows"))?;
        match width {
            Some(w) if w != cells.len() => {
                bail!(
                    "setting an array element with a sequence. The requested array has an inhomogeneous shape"
                )
            }
            _ => width = Some(cells.len()),
        }
        let mut line = Vec::with_capacity(cells.len());
        for c in cells {
            let x = match c {
                Value::Number(n) => n.as_f64().unwrap_or(f64::NAN),
                Value::Bool(b) => f64::from(u8::from(*b)),
                Value::Null => f64::NAN,
                Value::String(s) => py::parse_float(s)?,
                other => bail!(
                    "float() argument must be a string or a real number, not {}",
                    py::py_repr(other)
                ),
            };
            line.push(f64::from(x as f32));
        }
        out.push(line);
    }
    Ok(out)
}

fn matrix_to_json(m: &[Vec<f64>]) -> Value {
    Value::Array(
        m.iter()
            .map(|row| Value::Array(row.iter().map(|x| py::num(*x)).collect()))
            .collect(),
    )
}

/// PAE matrix (rows), or None on 404 / missing matrix. Cached ("pae").
pub async fn get_pae_matrix(ctx: &Ctx, uniprot_id: &str) -> Result<Option<Vec<Vec<f64>>>> {
    let key = cache_key(ctx, uniprot_id, "pae");
    if let Some(cached) = read_cache(&key) {
        return Ok(Some(to_matrix(&cached)?));
    }

    let meta = metadata_with_timeout(ctx, uniprot_id, 60).await?;
    let pae_url = match meta.get("paeImageUrl") {
        None | Some(Value::Null) => String::new(),
        Some(Value::String(s)) => s.replace("png", "json"),
        Some(other) => bail!("'{}' object has no attribute 'replace'", py::py_repr(other)),
    };
    let pae_url = if pae_url.is_empty() {
        format!(
            "{}/{}-predicted_aligned_error_v4.json",
            ctx.endpoints.afdb_files,
            entry_id(&meta, uniprot_id)
        )
    } else {
        pae_url
    };

    let resp = ctx.get(&pae_url, 60).await?;
    if resp.status == 404 {
        return Ok(None);
    }
    resp.raise_for_status()?;

    let pae_data = resp.json()?;
    // AFDB PAE JSON: a list with one dict holding "predicted_aligned_error" (or "pae") as a 2D list.
    let lookup = |obj: &serde_json::Map<String, Value>| -> Option<Value> {
        match obj
            .get("predicted_aligned_error")
            .or_else(|| obj.get("pae"))
        {
            None | Some(Value::Null) => None,
            Some(m) => Some(m.clone()),
        }
    };
    let matrix = match &pae_data {
        Value::Array(items) if !items.is_empty() => match items[0].as_object() {
            Some(obj) => lookup(obj),
            None => bail!("'{}' object has no attribute 'get'", py::py_repr(&items[0])),
        },
        Value::Object(obj) => lookup(obj),
        _ => None,
    };
    let Some(matrix) = matrix else {
        return Ok(None);
    };

    let arr = to_matrix(&matrix)?;
    write_cache(&key, &matrix_to_json(&arr))?;
    Ok(Some(arr))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::Endpoints;
    use wiremock::matchers::{method, path};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    fn atom_line(serial: usize, atom: &str, res: i64, b: f64) -> String {
        format!(
            "ATOM  {serial:>5} {atom:<4} ALA A{res:>4}    {:>8.3}{:>8.3}{:>8.3}{:>6.2}{b:>6.2}",
            0.0, 0.0, 0.0, 1.0
        )
    }

    fn pdb_text() -> String {
        [
            atom_line(1, "N", 1, 10.0),
            atom_line(2, "CA", 2, 80.5),
            atom_line(3, "CA", 1, 91.25),
            atom_line(4, "CA", 3, 42.0),
            atom_line(5, "CA", 2, 77.0), // duplicate residue: later value wins
            "HETATM    6  CA  HOH A   9      0.000   0.000   0.000  1.00 99.00".to_string(),
        ]
        .join("\n")
    }

    fn metadata_json(base: &str) -> Value {
        serde_json::json!([{
            "entryId": "AF-P12345-F1",
            "pdbUrl": format!("{base}/afdb/files/AF-P12345-F1-model_v4.pdb"),
            "paeImageUrl": format!("{base}/afdb/files/AF-P12345-F1-predicted_aligned_error_v4.png"),
        }])
    }

    #[test]
    fn plddt_parsed_from_ca_atoms_sorted_by_residue() {
        let scores = parse_plddt_from_pdb_text(&pdb_text()).unwrap();
        assert_eq!(scores, vec![91.25, 77.0, 42.0]);
    }

    #[test]
    fn plddt_empty_when_no_ca_atoms() {
        assert!(
            parse_plddt_from_pdb_text("HEADER\nEND\n")
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn plddt_bad_number_is_error() {
        // Same layout as atom_line, but the B-factor field holds text.
        let bad = format!(
            "ATOM  {:>5} {:<4} ALA A{:>4}{:>36}{:>6}",
            1, "CA", 1, "", "xx"
        );
        assert!(parse_plddt_from_pdb_text(&bad).is_err());
    }

    #[tokio::test]
    async fn metadata_plddt_pae_and_caching() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        let base = server.uri();

        Mock::given(method("GET"))
            .and(path("/afdb/api/prediction/P12345"))
            .respond_with(ResponseTemplate::new(200).set_body_json(metadata_json(&base)))
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path("/afdb/files/AF-P12345-F1-model_v4.pdb"))
            .respond_with(ResponseTemplate::new(200).set_body_string(pdb_text()))
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path(
                "/afdb/files/AF-P12345-F1-predicted_aligned_error_v4.json",
            ))
            .respond_with(ResponseTemplate::new(200).set_body_json(serde_json::json!([
                {"predicted_aligned_error": [[0.0, 1.5], [2.0, 0.0]]}
            ])))
            .mount(&server)
            .await;

        let meta = get_prediction_metadata(&ctx, "P12345").await.unwrap();
        assert_eq!(meta["entryId"], "AF-P12345-F1");
        assert_eq!(
            pdb_url(&ctx, "P12345").await.unwrap(),
            format!("{base}/afdb/files/AF-P12345-F1-model_v4.pdb")
        );

        assert_eq!(
            get_plddt_scores(&ctx, "P12345").await.unwrap(),
            vec![91.25, 77.0, 42.0]
        );
        assert_eq!(
            get_pae_matrix(&ctx, "P12345").await.unwrap(),
            Some(vec![vec![0.0, 1.5], vec![2.0, 0.0]])
        );

        // Everything is cached now: the server no longer answers, results must still come back.
        server.reset().await;
        assert_eq!(
            get_plddt_scores(&ctx, "P12345").await.unwrap(),
            vec![91.25, 77.0, 42.0]
        );
        assert_eq!(
            get_pae_matrix(&ctx, "P12345").await.unwrap(),
            Some(vec![vec![0.0, 1.5], vec![2.0, 0.0]])
        );
        assert_eq!(
            get_prediction_metadata(&ctx, "P12345").await.unwrap()["entryId"],
            "AF-P12345-F1"
        );
    }

    #[tokio::test]
    async fn pae_404_is_none_and_not_cached() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        let base = server.uri();

        Mock::given(method("GET"))
            .and(path("/afdb/api/prediction/P12345"))
            .respond_with(ResponseTemplate::new(200).set_body_json(metadata_json(&base)))
            .mount(&server)
            .await;
        Mock::given(method("GET"))
            .and(path(
                "/afdb/files/AF-P12345-F1-predicted_aligned_error_v4.json",
            ))
            .respond_with(ResponseTemplate::new(404))
            .mount(&server)
            .await;

        assert_eq!(get_pae_matrix(&ctx, "P12345").await.unwrap(), None);
        // Nothing cached for a 404, so the PAE cache file must not exist.
        assert!(read_cache(&cache_key(&ctx, "P12345", "pae")).is_none());
    }

    #[tokio::test]
    async fn metadata_http_error_is_err() {
        let server = MockServer::start().await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));
        Mock::given(method("GET"))
            .and(path("/afdb/api/prediction/P00000"))
            .respond_with(ResponseTemplate::new(500))
            .mount(&server)
            .await;
        assert!(get_prediction_metadata(&ctx, "P00000").await.is_err());
    }
}
