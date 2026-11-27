//! Boltz-2 prediction client (port of `clients/boltz2_client.py`).
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::Result;
use serde_json::{Value, json};

use crate::clients::backend_common::{
    chain_id, check_gpu, complete_result, fallback_mean_plddt, has_json_suffix, json_dict, new_job_id, path_string,
    plddt_mean, read_json_object, rglob, run_command, status_json, unix_secs, which, write_manifest,
};
use crate::context::Ctx;
use crate::models::prediction::{
    JobStatus, ManifestExtras, PredictionInput, PredictionResult, ReproducibilityManifest,
};
use crate::util::py::{self, Dict};

const BACKEND: &str = "boltz2";
const NIM_BACKEND: &str = "boltz2-nim";
const NOT_FOUND: &str = "Boltz-2 CLI not found in PATH. Install with: \
pip install boltz (requires GPU). \
See https://github.com/jwohlwend/boltz for setup.";
const SETUP: &str = "Install Boltz-2: pip install boltz\n\
Requires NVIDIA GPU with CUDA. See https://github.com/jwohlwend/boltz\n\
For cloud GPU: use Modal (modal.com) or RunPod (runpod.io)";
const TRAINING_DATA: &str = "Boltz-2 training data (Passaro et al., bioRxiv 2025.06.14.659707)";

/// Keys: output_pdb_path, output_cif_path, confidence_json_path, mean_plddt, predicted_tm_score, predicted_affinity.
pub fn write_input_fasta(sequences: &[String], work_dir: &Path) -> Result<PathBuf> {
    let mut text = String::new();
    for (i, seq) in sequences.iter().enumerate() {
        text.push_str(&format!(">chain_{}\n{seq}\n", chain_id(i)));
    }
    let path = work_dir.join("input.fasta");
    std::fs::write(&path, text)?;
    Ok(path)
}

pub fn write_input_yaml(sequences: &[String], work_dir: &Path, predict_affinity: bool) -> Result<PathBuf> {
    let mut lines = vec!["version: 1".to_string(), "sequences:".to_string()];
    for (i, seq) in sequences.iter().enumerate() {
        lines.push("  - protein:".into());
        lines.push(format!("      id: {}", chain_id(i)));
        lines.push(format!("      sequence: {seq}"));
    }
    if predict_affinity && sequences.len() >= 2 {
        lines.push("properties:".into());
        lines.push("  - affinity:".into());
        lines.push("      binder: A".into());
        lines.push("      target: B".into());
    }
    let path = work_dir.join("input.yaml");
    std::fs::write(&path, lines.join("\n"))?;
    Ok(path)
}

/// Keys: output_pdb_path, output_cif_path, confidence_json_path, mean_plddt, predicted_tm_score, predicted_affinity.
pub fn parse_boltz_output(output_dir: &Path) -> Dict {
    let mut result = Dict::new();

    for ext in ["pdb", "cif"] {
        if let Some(first) = rglob(output_dir, &format!("*.{ext}")).first() {
            result.insert(format!("output_{ext}_path"), json!(path_string(first)));
        }
    }

    let confidence = [rglob(output_dir, "*confidence*"), rglob(output_dir, "*scores*")].concat();
    if let Some(first) = confidence.first() {
        result.insert("confidence_json_path".into(), json!(path_string(first)));
    }

    for cf in confidence.iter().filter(|p| has_json_suffix(p)) {
        let Some(data) = read_json_object(cf) else {
            continue;
        };
        if let Some(mean) = data.get("plddt").and_then(|v| plddt_mean(v, false)) {
            result.insert("mean_plddt".into(), json!(mean));
        }
        if let Some(v) = data.get("ptm") {
            result.insert("predicted_tm_score".into(), v.clone());
        }
        if let Some(v) = data.get("affinity") {
            result.insert("predicted_affinity".into(), v.clone());
        }
    }

    fallback_mean_plddt(&mut result);
    result
}

pub async fn predict_local(ctx: &Ctx, input: &PredictionInput) -> PredictionResult {
    let job_id = new_job_id();
    let start = Instant::now();

    let Some(boltz_path) = which("boltz") else {
        return PredictionResult::failed(&job_id, BACKEND, &input.sequences, NOT_FOUND.into(), None);
    };

    let work_dir = ctx.prediction_dir().join(&job_id);
    let output_dir = work_dir.join("output");
    if let Err(e) = std::fs::create_dir_all(&output_dir) {
        return PredictionResult::failed(&job_id, BACKEND, &input.sequences, e.to_string(), None);
    }

    match run_local(&boltz_path, input, &job_id, &work_dir, &output_dir, start).await {
        Ok(result) => result,
        Err(e) => PredictionResult::failed(
            &job_id,
            BACKEND,
            &input.sequences,
            e.to_string(),
            Some(py::round(start.elapsed().as_secs_f64(), 1)),
        ),
    }
}

/// The body of the Python `try` block in `predict_local`.
async fn run_local(
    boltz_path: &str,
    input: &PredictionInput,
    job_id: &str,
    work_dir: &Path,
    output_dir: &Path,
    start: Instant,
) -> Result<PredictionResult> {
    let input_path = if input.predict_affinity || input.sequences.len() > 1 {
        write_input_yaml(&input.sequences, work_dir, input.predict_affinity)?
    } else {
        write_input_fasta(&input.sequences, work_dir)?
    };

    let mut cmd = vec![
        boltz_path.to_string(),
        "predict".into(),
        path_string(&input_path),
        "--out_dir".into(),
        path_string(output_dir),
        "--recycling_steps".into(),
        input.recycling_steps.to_string(),
        "--sampling_steps".into(),
        input.sampling_steps.to_string(),
        "--diffusion_samples".into(),
        input.diffusion_samples.to_string(),
    ];
    if !input.use_msa {
        cmd.push("--no_msa".into());
    }

    let (code, stderr) = run_command(&cmd, work_dir).await?;
    let elapsed = py::round(start.elapsed().as_secs_f64(), 1);
    if code != 0 {
        let message = format!("Boltz-2 exited with code {code}: {}", py::truncate_chars(&stderr, 500));
        return Ok(PredictionResult::failed(job_id, BACKEND, &input.sequences, message, Some(elapsed)));
    }

    let parsed = parse_boltz_output(output_dir);
    let manifest = ReproducibilityManifest::create(
        BACKEND,
        &input.sequences,
        json_dict(json!({
            "recycling_steps": input.recycling_steps,
            "sampling_steps": input.sampling_steps,
            "diffusion_samples": input.diffusion_samples,
            "use_msa": input.use_msa,
            "predict_affinity": input.predict_affinity,
        })),
        ManifestExtras { training_data_source: Some(TRAINING_DATA.into()), ..Default::default() },
    );
    write_manifest(output_dir, &manifest)?;

    Ok(complete_result(job_id, BACKEND, &input.sequences, &parsed, manifest, elapsed))
}

pub fn get_boltz_status(ctx: &Ctx) -> Value {
    status_json(which("boltz"), check_gpu(), &ctx.prediction_dir(), SETUP)
}

/// `NVIDIA_API_KEY` from the environment, treating an empty value as unset.
fn env_nvidia_key() -> Option<String> {
    std::env::var("NVIDIA_API_KEY").ok().filter(|k| !k.is_empty())
}

/// Boltz-2 via the NVIDIA NIM REST API (key from argument or NVIDIA_API_KEY).
pub async fn predict_nim(ctx: &Ctx, input: &PredictionInput, api_key: Option<String>) -> PredictionResult {
    let Some(key) = api_key.filter(|k| !k.is_empty()).or_else(env_nvidia_key) else {
        return PredictionResult::failed(
            &format!("nim-{}", unix_secs()),
            NIM_BACKEND,
            &input.sequences,
            "NVIDIA_API_KEY not set. Get one at build.nvidia.com".into(),
            None,
        );
    };

    let start = Instant::now();
    let job_id = format!("nim-{}", unix_secs());
    let url = ctx.endpoints.nim_boltz2.clone();
    let payload = json!({
        "sequences": input.sequences,
        "diffusion_samples": input.diffusion_samples,
        "recycling_steps": input.recycling_steps,
        "sampling_steps": input.sampling_steps,
    });
    let request = ctx
        .http
        .post(&url)
        .header("Authorization", format!("Bearer {key}"))
        .header("Content-Type", "application/json")
        .json(&payload);

    let failed = |message: String| {
        PredictionResult::failed(
            &job_id,
            NIM_BACKEND,
            &input.sequences,
            message,
            Some(py::round(start.elapsed().as_secs_f64(), 1)),
        )
    };

    let resp = match ctx.send(request, &url, 120).await {
        Ok(resp) => resp,
        Err(e) => return failed(e.to_string()),
    };
    if resp.status != 200 {
        return failed(format!("NIM API error {}: {}", resp.status, py::truncate_chars(&resp.text, 500)));
    }
    let data = match resp.json() {
        Ok(data) => data,
        Err(e) => return failed(e.to_string()),
    };
    let elapsed = py::round(start.elapsed().as_secs_f64(), 1);

    let manifest = ReproducibilityManifest::create(
        NIM_BACKEND,
        &input.sequences,
        json_dict(json!({
            "diffusion_samples": input.diffusion_samples,
            "recycling_steps": input.recycling_steps,
            "sampling_steps": input.sampling_steps,
            "nim_endpoint": url,
        })),
        ManifestExtras { training_data_source: Some(TRAINING_DATA.into()), ..Default::default() },
    );

    let number = |key: &str| py::get(&data, key).and_then(Value::as_f64);
    PredictionResult {
        job_id: job_id.clone(),
        status: JobStatus::Complete,
        backend: NIM_BACKEND.into(),
        sequences: input.sequences.clone(),
        output_pdb_path: None,
        output_cif_path: None,
        confidence_json_path: None,
        mean_plddt: number("mean_plddt"),
        per_chain_plddt: None,
        predicted_tm_score: number("predicted_tm_score"),
        predicted_affinity: number("predicted_affinity"),
        manifest: Some(manifest),
        error_message: None,
        elapsed_seconds: Some(elapsed),
    }
}

pub fn get_nim_status(ctx: &Ctx) -> Value {
    let has_key = env_nvidia_key().is_some();
    json!({
        "available": has_key,
        "endpoint": ctx.endpoints.nim_boltz2,
        "setup": if has_key {
            "API key configured"
        } else {
            "Set NVIDIA_API_KEY environment variable. Get key at build.nvidia.com"
        },
    })
}

#[cfg(test)]
#[allow(clippy::await_holding_lock)] // env-var tests are serialised on purpose
mod tests {
    use super::*;
    use crate::clients::backend_common::test_support::{PathGuard, env_lock, write_script};
    use crate::context::Endpoints;
    use wiremock::matchers::{header, method, path};
    use wiremock::{Mock, MockServer, ResponseTemplate};

    fn seqs(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    fn input(sequences: &[&str]) -> PredictionInput {
        PredictionInput::new(seqs(sequences)).unwrap()
    }

    const PDB_LINE: &str = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 85.50           C\n\
                            END\n";

    #[test]
    fn fasta_input_format() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_fasta(&seqs(&["MKFL", "GHIJ"]), tmp.path()).unwrap();
        assert_eq!(path.file_name().unwrap(), "input.fasta");
        let content = std::fs::read_to_string(path).unwrap();
        assert_eq!(content, ">chain_A\nMKFL\n>chain_B\nGHIJ\n");
    }

    #[test]
    fn yaml_input_format() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_yaml(&seqs(&["MKFL", "GHIJ"]), tmp.path(), false).unwrap();
        let content = std::fs::read_to_string(path).unwrap();
        assert!(content.contains("version: 1"));
        assert!(content.contains("sequence: MKFL"));
        assert!(content.contains("sequence: GHIJ"));
        assert!(!content.contains("affinity"));
    }

    #[test]
    fn yaml_input_with_affinity() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_yaml(&seqs(&["MKFL", "GHIJ"]), tmp.path(), true).unwrap();
        let content = std::fs::read_to_string(path).unwrap();
        assert!(content.contains("affinity"));
        assert!(content.contains("binder: A"));
        assert!(content.contains("target: B"));
        // Affinity needs two chains.
        let single = write_input_yaml(&seqs(&["MKFL"]), tmp.path(), true).unwrap();
        assert!(!std::fs::read_to_string(single).unwrap().contains("affinity"));
    }

    #[test]
    fn parse_empty_dir() {
        let tmp = tempfile::tempdir().unwrap();
        assert!(!parse_boltz_output(tmp.path()).contains_key("output_pdb_path"));
    }

    #[test]
    fn parse_finds_pdb() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::write(tmp.path().join("result.pdb"), PDB_LINE).unwrap();
        let parsed = parse_boltz_output(tmp.path());
        assert!(parsed["output_pdb_path"].as_str().unwrap().ends_with(".pdb"));
        // Falls back to the CA B-factor when there is no confidence JSON.
        assert_eq!(parsed["mean_plddt"].as_f64(), Some(85.5));
    }

    #[test]
    fn parse_finds_confidence_json() {
        let tmp = tempfile::tempdir().unwrap();
        let conf = json!({"plddt": [85.0, 90.0, 70.0], "ptm": 0.85, "affinity": -1.2});
        std::fs::write(tmp.path().join("confidence_scores.json"), conf.to_string()).unwrap();
        let parsed = parse_boltz_output(tmp.path());
        assert!((parsed["mean_plddt"].as_f64().unwrap() - 81.7).abs() < 0.1);
        assert_eq!(parsed["predicted_tm_score"], 0.85);
        assert_eq!(parsed["predicted_affinity"], -1.2);
        assert!(parsed["confidence_json_path"].as_str().unwrap().ends_with("confidence_scores.json"));
    }

    #[test]
    fn status_shape_is_consistent() {
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        let status = get_boltz_status(&ctx);
        let installed = status["installed"].as_bool().unwrap();
        assert_eq!(status["path"].is_string(), installed);
        assert_eq!(status["setup_instructions"].is_null(), installed);
        assert_eq!(status["prediction_dir"].as_str().unwrap(), ctx.prediction_dir().to_str().unwrap());
        assert!(status["gpu_available"].is_boolean());
    }

    #[tokio::test]
    async fn predict_fails_when_cli_missing() {
        let _guard = env_lock();
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        let empty = tempfile::tempdir().unwrap();
        // Replace PATH entirely so no `boltz` binary can be found.
        // SAFETY: serialised by env_lock.
        let old = std::env::var("PATH").unwrap_or_default();
        unsafe { std::env::set_var("PATH", empty.path()) };
        let result = predict_local(&ctx, &input(&["MKFLILLFNILCLFPVLAAD"])).await;
        unsafe { std::env::set_var("PATH", old) };
        assert_eq!(result.status, JobStatus::Failed);
        assert!(result.error_message.unwrap().starts_with("Boltz-2 CLI not found in PATH."));
        assert_eq!(result.elapsed_seconds, None);
    }

    #[tokio::test]
    async fn predict_end_to_end_with_fake_boltz() {
        let _guard = env_lock();
        let tmp = tempfile::tempdir().unwrap();
        let bin = tempfile::tempdir().unwrap();
        // Fake CLI: writes a PDB and a confidence file into the --out_dir it is given.
        write_script(
            bin.path(),
            "boltz",
            r#"out=""
while [ $# -gt 0 ]; do
  if [ "$1" = "--out_dir" ]; then out="$2"; fi
  shift
done
mkdir -p "$out/predictions"
cat > "$out/predictions/result.pdb" <<'EOF'
ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 85.50           C
ATOM      2  CA  GLY A   2       4.000   5.000   6.000  1.00 92.30           C
END
EOF
echo '{"plddt": [85.0, 90.0, 70.0], "ptm": 0.85}' > "$out/predictions/confidence_x.json"
"#,
        );
        let _path = PathGuard::prepend(bin.path());
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());

        let result = predict_local(&ctx, &input(&["MKFLILLFNILCLFPVLAAD", "GHIJKLMNOPQRSTUVWY"])).await;

        assert_eq!(result.status, JobStatus::Complete, "{:?}", result.error_message);
        assert!((result.mean_plddt.unwrap() - 81.7).abs() < 0.1);
        assert_eq!(result.predicted_tm_score, Some(0.85));
        assert!(result.output_pdb_path.as_deref().unwrap().ends_with("result.pdb"));
        assert!(result.confidence_json_path.as_deref().unwrap().ends_with("confidence_x.json"));
        assert!(result.elapsed_seconds.is_some());
        let manifest_path =
            ctx.prediction_dir().join(&result.job_id).join("output").join("reproducibility_manifest.json");
        assert!(manifest_path.exists());
        let manifest: Value = serde_json::from_str(&std::fs::read_to_string(manifest_path).unwrap()).unwrap();
        assert_eq!(manifest["backend"], "boltz2");
        assert_eq!(manifest["parameters"]["recycling_steps"], 3);
        assert_eq!(manifest["parameters"]["use_msa"], true);
    }

    #[tokio::test]
    async fn predict_reports_nonzero_exit() {
        let _guard = env_lock();
        let tmp = tempfile::tempdir().unwrap();
        let bin = tempfile::tempdir().unwrap();
        write_script(bin.path(), "boltz", "echo 'model weights missing' >&2\nexit 3\n");
        let _path = PathGuard::prepend(bin.path());
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());

        let result = predict_local(&ctx, &input(&["MKFLILLFNILCLFPVLAAD"])).await;

        assert_eq!(result.status, JobStatus::Failed);
        let msg = result.error_message.unwrap();
        assert!(msg.starts_with("Boltz-2 exited with code 3: "), "{msg}");
        assert!(msg.contains("model weights missing"), "{msg}");
        assert!(result.elapsed_seconds.is_some());
        assert!(result.manifest.is_none());
    }

    #[tokio::test]
    async fn nim_requires_key() {
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        let _guard = env_lock();
        let old = std::env::var("NVIDIA_API_KEY").ok();
        unsafe { std::env::remove_var("NVIDIA_API_KEY") };
        let result = predict_nim(&ctx, &input(&["MKFLILLFNILCLFPVLAAD"]), Some(String::new())).await;
        if let Some(v) = old {
            unsafe { std::env::set_var("NVIDIA_API_KEY", v) };
        }
        assert_eq!(result.status, JobStatus::Failed);
        assert_eq!(result.backend, "boltz2-nim");
        assert_eq!(result.error_message.as_deref(), Some("NVIDIA_API_KEY not set. Get one at build.nvidia.com"));
        assert_eq!(get_nim_status(&ctx)["endpoint"], ctx.endpoints.nim_boltz2);
    }

    #[tokio::test]
    async fn nim_posts_to_endpoint_with_bearer_key() {
        let server = MockServer::start().await;
        Mock::given(method("POST"))
            .and(path("/nim"))
            .and(header("authorization", "Bearer test-key"))
            .respond_with(
                ResponseTemplate::new(200).set_body_json(json!({"mean_plddt": 80.5, "predicted_tm_score": 0.7})),
            )
            .expect(1)
            .mount(&server)
            .await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));

        let result = predict_nim(&ctx, &input(&["MKFLILLFNILCLFPVLAAD"]), Some("test-key".into())).await;

        assert_eq!(result.status, JobStatus::Complete, "{:?}", result.error_message);
        assert_eq!(result.backend, "boltz2-nim");
        assert_eq!(result.mean_plddt, Some(80.5));
        assert_eq!(result.predicted_tm_score, Some(0.7));
        assert!(result.job_id.starts_with("nim-"));
        assert_eq!(result.manifest.unwrap().parameters["nim_endpoint"], ctx.endpoints.nim_boltz2);
    }

    #[tokio::test]
    async fn nim_reports_http_error() {
        let server = MockServer::start().await;
        Mock::given(method("POST"))
            .and(path("/nim"))
            .respond_with(ResponseTemplate::new(500).set_body_string("upstream exploded"))
            .mount(&server)
            .await;
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&server.uri()));

        let result = predict_nim(&ctx, &input(&["MKFLILLFNILCLFPVLAAD"]), Some("k".into())).await;

        assert_eq!(result.status, JobStatus::Failed);
        assert_eq!(result.error_message.as_deref(), Some("NIM API error 500: upstream exploded"));
    }
}
