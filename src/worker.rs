//! `foldcopilot-worker`: a minimal GPU-side HTTP service that runs `boltz predict`.
//!
//! FoldCopilot is client-only — it never hosts inference. This worker is the reference
//! way to put Boltz-2 on a remote GPU (RunPod, a cloud VM, Kubernetes, ...): build the
//! image in `deploy/Dockerfile.worker`, run it, and point FoldCopilot at it with
//! `BOLTZ2_ENDPOINT=http://host:8000`.
//!
//! API
//! - `POST /predict` — body `{"sequence", "name"?, "recycling_steps"?, "sampling_steps"?,
//!   "diffusion_samples"?}` or the same wrapped as `{"input": {...}}` (RunPod style).
//!   Returns `{"error": false, "name", "pdb_content", "pdb_files", "num_residues",
//!   "num_samples"}` or `{"error": true, "name", "message", "stderr"?, "stdout"?}`.
//! - `GET /health` and `GET /ping` — readiness (`{"status": "ok", "boltz": path|null}`).

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

use axum::extract::State;
use axum::http::StatusCode;
use axum::routing::{get, post};
use axum::{Json, Router};
use serde_json::{Value, json};
use tokio::sync::Semaphore;

/// Worker configuration.
#[derive(Debug, Clone)]
pub struct WorkerConfig {
    /// `boltz` executable (default: found on PATH).
    pub boltz: String,
    /// Directory for scratch work (default: system temp dir).
    pub work_root: PathBuf,
    /// Optional directory where the best PDB of each job is kept (`/cache/{name}/{name}.pdb`).
    pub cache_dir: Option<PathBuf>,
    /// Hard limit for one `boltz predict` run.
    pub timeout: Duration,
    /// Number of predictions allowed to run at once (one per GPU).
    pub max_concurrent: usize,
}

impl Default for WorkerConfig {
    fn default() -> Self {
        Self {
            boltz: which::which("boltz").map(|p| p.to_string_lossy().into_owned()).unwrap_or_else(|_| "boltz".into()),
            work_root: std::env::temp_dir(),
            cache_dir: std::env::var_os("WORKER_CACHE_DIR").map(PathBuf::from),
            timeout: Duration::from_secs(540),
            max_concurrent: 1,
        }
    }
}

#[derive(Clone)]
struct AppState {
    config: Arc<WorkerConfig>,
    slots: Arc<Semaphore>,
}

/// The worker's HTTP routes.
pub fn router(config: WorkerConfig) -> Router {
    let slots = Arc::new(Semaphore::new(config.max_concurrent.max(1)));
    let state = AppState { config: Arc::new(config), slots };
    Router::new()
        .route("/predict", post(predict_handler))
        .route("/health", get(health_handler))
        .route("/ping", get(health_handler))
        .with_state(state)
}

async fn health_handler(State(state): State<AppState>) -> Json<Value> {
    let boltz = which::which(&state.config.boltz).ok().map(|p| p.to_string_lossy().into_owned());
    Json(json!({ "status": "ok", "boltz": boltz }))
}

async fn predict_handler(State(state): State<AppState>, Json(body): Json<Value>) -> (StatusCode, Json<Value>) {
    let input = body.get("input").filter(|v| v.is_object()).unwrap_or(&body).clone();
    let _permit = state.slots.acquire().await.expect("semaphore open");
    let out = run_prediction(&state.config, &input).await;
    let status = if out["error"] == json!(false) { StatusCode::OK } else { StatusCode::UNPROCESSABLE_ENTITY };
    (status, Json(out))
}

fn tail(s: &str, n: usize) -> String {
    let chars: Vec<char> = s.chars().collect();
    chars[chars.len().saturating_sub(n)..].iter().collect()
}

fn job_failed(name: &str, message: impl Into<String>) -> Value {
    json!({ "error": true, "name": name, "message": message.into() })
}

/// Run one Boltz-2 prediction described by `input`.
pub async fn run_prediction(config: &WorkerConfig, input: &Value) -> Value {
    let name = input.get("name").and_then(Value::as_str).unwrap_or("query").to_string();
    if name.is_empty() || !name.chars().all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c)) || name.starts_with('.')
    {
        return job_failed(&name, "Invalid job name. Use letters, digits, '-', '_' or '.'.");
    }
    let Some(sequence) = input.get("sequence").and_then(Value::as_str) else {
        return job_failed(&name, "Missing required field: sequence");
    };
    let cleaned = sequence.trim().to_uppercase();
    if cleaned.is_empty() || !cleaned.chars().all(|c| "ACDEFGHIKLMNPQRSTVWY".contains(c)) {
        return job_failed(&name, "Invalid amino acid sequence. Use standard one-letter codes.");
    }
    let int = |k: &str, d: i64| input.get(k).and_then(Value::as_i64).unwrap_or(d);
    let (recycling, sampling, samples) =
        (int("recycling_steps", 3), int("sampling_steps", 200), int("diffusion_samples", 1));

    let work_dir = config.work_root.join(format!("foldcopilot-worker-{}", uuid::Uuid::new_v4()));
    let result = predict_in(config, &work_dir, &name, &cleaned, recycling, sampling, samples).await;
    let _ = tokio::fs::remove_dir_all(&work_dir).await;
    result
}

async fn predict_in(
    config: &WorkerConfig,
    work_dir: &Path,
    name: &str,
    sequence: &str,
    recycling: i64,
    sampling: i64,
    samples: i64,
) -> Value {
    if let Err(e) = tokio::fs::create_dir_all(work_dir).await {
        return job_failed(name, format!("Could not create work directory: {e}"));
    }
    let fasta = work_dir.join(format!("{name}.fasta"));
    if let Err(e) = tokio::fs::write(&fasta, format!(">{name}\n{sequence}\n")).await {
        return job_failed(name, format!("Could not write input: {e}"));
    }
    let out_dir = work_dir.join("output");
    let mut cmd = tokio::process::Command::new(&config.boltz);
    cmd.arg("predict")
        .arg(&fasta)
        .arg("--out_dir")
        .arg(&out_dir)
        .args(["--recycling_steps", &recycling.to_string()])
        .args(["--sampling_steps", &sampling.to_string()])
        .args(["--diffusion_samples", &samples.to_string()])
        .args(["--output_format", "pdb"])
        .current_dir(work_dir)
        .kill_on_drop(true);
    let output = match tokio::time::timeout(config.timeout, cmd.output()).await {
        Err(_) => return job_failed(name, format!("Boltz-2 timed out after {}s", config.timeout.as_secs())),
        Ok(Err(e)) => return job_failed(name, format!("Could not start boltz: {e}")),
        Ok(Ok(o)) => o,
    };
    if !output.status.success() {
        return json!({
            "error": true,
            "name": name,
            "message": "Boltz-2 prediction failed",
            "stderr": tail(&String::from_utf8_lossy(&output.stderr), 2000),
            "stdout": tail(&String::from_utf8_lossy(&output.stdout), 2000),
        });
    }

    let mut pdb_files: Vec<PathBuf> = walkdir::WalkDir::new(&out_dir)
        .into_iter()
        .filter_map(Result::ok)
        .filter(|e| e.file_type().is_file() && e.path().extension().is_some_and(|x| x == "pdb"))
        .map(|e| e.into_path())
        .collect();
    pdb_files.sort();
    let Some(best) = pdb_files.first() else {
        return job_failed(name, "No PDB output generated");
    };
    let pdb_content = match tokio::fs::read_to_string(best).await {
        Ok(s) => s,
        Err(e) => return job_failed(name, format!("Could not read output: {e}")),
    };
    if let Some(cache) = &config.cache_dir {
        let dir = cache.join(name);
        if tokio::fs::create_dir_all(&dir).await.is_ok() {
            let _ = tokio::fs::write(dir.join(format!("{name}.pdb")), &pdb_content).await;
        }
    }
    json!({
        "error": false,
        "name": name,
        "pdb_content": pdb_content,
        "pdb_files": pdb_files
            .iter()
            .map(|p| p.strip_prefix(&out_dir).unwrap_or(p).to_string_lossy().into_owned())
            .collect::<Vec<_>>(),
        "num_residues": sequence.chars().count(),
        "num_samples": samples,
    })
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    fn fake_boltz(dir: &Path, body: &str) -> String {
        let path = dir.join("boltz");
        std::fs::write(&path, format!("#!/bin/sh\n{body}\n")).unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
        path.to_string_lossy().into_owned()
    }

    fn config(tmp: &Path, boltz: String) -> WorkerConfig {
        WorkerConfig {
            boltz,
            work_root: tmp.join("work"),
            cache_dir: Some(tmp.join("cache")),
            timeout: Duration::from_secs(30),
            max_concurrent: 1,
        }
    }

    #[tokio::test]
    async fn successful_prediction() {
        let tmp = tempfile::tempdir().unwrap();
        // `$4` is the --out_dir value: predict <fasta> --out_dir <dir> ...
        let boltz = fake_boltz(
            tmp.path(),
            r#"mkdir -p "$4/predictions/x" && echo "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C" > "$4/predictions/x/x_model_0.pdb""#,
        );
        let cfg = config(tmp.path(), boltz);
        let out = run_prediction(&cfg, &json!({"input": {"sequence": "mktvrqerlk", "name": "demo"}})["input"]).await;
        assert_eq!(out["error"], json!(false), "{out}");
        assert_eq!(out["num_residues"], 10);
        assert!(out["pdb_content"].as_str().unwrap().contains("CA  ALA"));
        assert_eq!(out["pdb_files"], json!(["predictions/x/x_model_0.pdb"]));
        assert!(tmp.path().join("cache/demo/demo.pdb").exists());
    }

    #[tokio::test]
    async fn failures() {
        let tmp = tempfile::tempdir().unwrap();
        let boltz = fake_boltz(tmp.path(), "echo boom >&2; exit 3");
        let cfg = config(tmp.path(), boltz);
        let out = run_prediction(&cfg, &json!({"sequence": "MKTVRQERLK"})).await;
        assert_eq!(out["error"], json!(true));
        assert_eq!(out["stderr"], "boom\n");
        let bad = run_prediction(&cfg, &json!({"sequence": "MK1"})).await;
        assert!(bad["message"].as_str().unwrap().contains("Invalid amino acid"));
        let bad_name = run_prediction(&cfg, &json!({"sequence": "MKTV", "name": "../x"})).await;
        assert!(bad_name["message"].as_str().unwrap().contains("Invalid job name"));
        let missing = run_prediction(&cfg, &json!({})).await;
        assert!(missing["message"].as_str().unwrap().contains("sequence"));
    }
}
