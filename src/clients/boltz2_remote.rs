//! Remote Boltz-2 via a `foldcopilot-worker` endpoint (`BOLTZ2_ENDPOINT`).
//!
//! Used by `predict_structure` when `boltz` is not installed locally but
//! `BOLTZ2_ENDPOINT` points at a worker (see `deploy/README.md`). The returned PDB is
//! stored under the prediction directory together with a reproducibility manifest, so
//! results look the same as local runs.

use std::time::Instant;

use serde_json::{Value, json};

use crate::clients::backend_common::new_job_id;
use crate::context::Ctx;
use crate::models::prediction::{
    JobStatus, ManifestExtras, PredictionInput, PredictionResult, ReproducibilityManifest,
};
use crate::util::py::{round, truncate_chars};

/// Configured worker endpoint (base URL), if any.
pub fn endpoint() -> Option<String> {
    std::env::var("BOLTZ2_ENDPOINT").ok().map(|s| s.trim().trim_end_matches('/').to_string()).filter(|s| !s.is_empty())
}

/// Mean CA B-factor (pLDDT) of PDB text, rounded to 1 decimal.
fn mean_plddt_from_text(pdb: &str) -> Option<f64> {
    let scores: Vec<f64> = crate::util::py::splitlines(pdb)
        .into_iter()
        .filter(|l| l.starts_with("ATOM") && crate::util::py::strip(crate::util::py::slice(l, 12, 16)) == "CA")
        .filter_map(|l| crate::util::py::parse_float(crate::util::py::slice(l, 60, 66)).ok())
        .collect();
    (!scores.is_empty()).then(|| round(crate::util::stats::mean(&scores), 1))
}

/// Run a Boltz-2 prediction on the worker at `endpoint`.
pub async fn predict_remote(ctx: &Ctx, input: &PredictionInput, endpoint: &str) -> PredictionResult {
    let job_id = new_job_id();
    let started = Instant::now();
    let elapsed = |s: &Instant| Some(round(s.elapsed().as_secs_f64(), 1));
    let fail = |msg: String, el: Option<f64>| PredictionResult::failed(&job_id, "boltz2", &input.sequences, msg, el);

    if input.sequences.len() != 1 || input.predict_affinity {
        return fail(
            "The remote Boltz-2 worker (BOLTZ2_ENDPOINT) supports single-chain predictions without affinity. \
             Install boltz locally for multi-chain or affinity jobs."
                .into(),
            None,
        );
    }

    let body = json!({
        "sequence": input.sequences[0],
        "name": format!("foldcopilot_{job_id}"),
        "recycling_steps": input.recycling_steps,
        "sampling_steps": input.sampling_steps,
        "diffusion_samples": input.diffusion_samples,
    });
    let url = format!("{endpoint}/predict");
    let mut rb = ctx.http.post(&url).json(&body);
    if let Ok(token) = std::env::var("BOLTZ2_ENDPOINT_TOKEN") {
        rb = rb.bearer_auth(token);
    }
    let resp = match ctx.send(rb, &url, 600).await {
        Ok(r) => r,
        Err(e) => return fail(format!("Remote Boltz-2 request failed: {e}"), elapsed(&started)),
    };
    let data: Value = match resp.json() {
        Ok(v) => v,
        Err(_) => {
            return fail(
                format!("Remote Boltz-2 error {}: {}", resp.status, truncate_chars(&resp.text, 500)),
                elapsed(&started),
            );
        }
    };
    // RunPod-style responses wrap the result in "output".
    let data = data.get("output").filter(|v| v.is_object()).cloned().unwrap_or(data);
    if data.get("error") != Some(&Value::Bool(false)) {
        let msg = data.get("message").and_then(Value::as_str).unwrap_or("Remote Boltz-2 prediction failed");
        let stderr = data.get("stderr").and_then(Value::as_str).unwrap_or("");
        let detail =
            if stderr.is_empty() { msg.to_string() } else { format!("{msg}: {}", truncate_chars(stderr, 500)) };
        return fail(detail, elapsed(&started));
    }
    let Some(pdb) = data.get("pdb_content").and_then(Value::as_str) else {
        return fail("Remote Boltz-2 response did not include pdb_content".into(), elapsed(&started));
    };

    let output_dir = ctx.prediction_dir().join(format!("remote_{job_id}")).join("output");
    let pdb_path = output_dir.join("prediction.pdb");
    let manifest = ReproducibilityManifest::create(
        "boltz2",
        &input.sequences,
        json!({
            "recycling_steps": input.recycling_steps,
            "sampling_steps": input.sampling_steps,
            "diffusion_samples": input.diffusion_samples,
            "use_msa": input.use_msa,
            "predict_affinity": input.predict_affinity,
            "remote_endpoint": endpoint,
        })
        .as_object()
        .cloned()
        .unwrap_or_default(),
        ManifestExtras {
            training_data_source: Some("Boltz-2 training data (Passaro et al., bioRxiv 2025.06.14.659707)".into()),
            ..Default::default()
        },
    );
    let write = std::fs::create_dir_all(&output_dir)
        .and_then(|_| std::fs::write(&pdb_path, pdb))
        .and_then(|_| std::fs::write(output_dir.join("reproducibility_manifest.json"), manifest.to_json_pretty()));
    if let Err(e) = write {
        return fail(e.to_string(), elapsed(&started));
    }

    PredictionResult {
        job_id: job_id.clone(),
        status: JobStatus::Complete,
        backend: "boltz2".into(),
        sequences: input.sequences.clone(),
        output_pdb_path: Some(pdb_path.to_string_lossy().into_owned()),
        output_cif_path: None,
        confidence_json_path: None,
        mean_plddt: mean_plddt_from_text(pdb),
        per_chain_plddt: None,
        predicted_tm_score: None,
        predicted_affinity: None,
        manifest: Some(manifest),
        error_message: None,
        elapsed_seconds: elapsed(&started),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wiremock::matchers::{method, path};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    fn input(seqs: &[&str]) -> PredictionInput {
        PredictionInput::new(seqs.iter().map(|s| s.to_string()).collect()).unwrap()
    }

    #[tokio::test]
    async fn remote_success_writes_outputs() {
        let server = MockServer::start().await;
        let pdb = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C\n\
                   ATOM      2  CA  GLY A   2       1.000   0.000   0.000  1.00 90.00           C\n";
        Mock::given(method("POST"))
            .and(path("/predict"))
            .respond_with(ResponseTemplate::new(200).set_body_json(json!({"error": false, "pdb_content": pdb})))
            .mount(&server)
            .await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Default::default());
        let r = predict_remote(&ctx, &input(&["MKTVRQERLK"]), &server.uri()).await;
        assert_eq!(r.status, JobStatus::Complete, "{:?}", r.error_message);
        assert_eq!(r.mean_plddt, Some(85.0));
        let out = std::path::Path::new(r.output_pdb_path.as_ref().unwrap());
        assert!(out.exists());
        assert!(out.parent().unwrap().join("reproducibility_manifest.json").exists());
    }

    #[tokio::test]
    async fn remote_failures() {
        let server = MockServer::start().await;
        Mock::given(method("POST"))
            .respond_with(
                ResponseTemplate::new(422).set_body_json(
                    json!({"error": true, "message": "Boltz-2 prediction failed", "stderr": "CUDA OOM"}),
                ),
            )
            .mount(&server)
            .await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Default::default());
        let r = predict_remote(&ctx, &input(&["MKTVRQERLK"]), &server.uri()).await;
        assert_eq!(r.status, JobStatus::Failed);
        assert!(r.error_message.unwrap().contains("CUDA OOM"));
        let multi = predict_remote(&ctx, &input(&["MKTVRQERLK", "MKTVRQERLK"]), &server.uri()).await;
        assert!(multi.error_message.unwrap().contains("single-chain"));
    }
}
