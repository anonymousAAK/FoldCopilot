//! Protenix prediction client (port of `clients/protenix_client.py`).
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::Result;
use serde_json::{Value, json};

use crate::clients::backend_common::{
    check_gpu, complete_result, json_dict, new_job_id, parse_af3_style_output, path_string, run_command, status_json,
    which, write_af3_style_input_json, write_manifest,
};
use crate::context::Ctx;
use crate::models::prediction::{ManifestExtras, PredictionInput, PredictionResult, ReproducibilityManifest};
use crate::util::py::{self, Dict};

const BACKEND: &str = "protenix";
const NOT_FOUND: &str = "Protenix not found in PATH. \
Install Protenix: https://github.com/bytedance/Protenix\n\
Apache-2.0 license \u{2014} commercial use OK.\n\
Protenix-v2: 464M params, best open antibody-antigen predictor.";
const SETUP: &str = "Install Protenix: https://github.com/bytedance/Protenix\n\
Apache-2.0 license \u{2014} commercial use OK.\n\
Protenix-v2: 464M params, best open antibody-antigen predictor.";
const TRAINING_DATA: &str = "Protenix training data (same cutoff as AF3, ByteDance Feb/Apr 2026)";

/// Write Protenix input JSON (`input.json`, AF3-style).
pub fn write_input_json(sequences: &[String], work_dir: &Path) -> Result<PathBuf> {
    write_af3_style_input_json(sequences, work_dir)
}

/// Parse a Protenix output directory. Keys: output_pdb_path, output_cif_path, confidence_json_path,
/// mean_plddt, predicted_tm_score, predicted_iptm.
pub fn parse_output(output_dir: &Path) -> Dict {
    parse_af3_style_output(output_dir)
}

pub async fn predict_local(ctx: &Ctx, input: &PredictionInput) -> PredictionResult {
    let job_id = new_job_id();
    let start = Instant::now();

    let Some(protenix_path) = which("protenix") else {
        return PredictionResult::failed(&job_id, BACKEND, &input.sequences, NOT_FOUND.into(), None);
    };

    let work_dir = ctx.prediction_dir().join(format!("protenix_{job_id}"));
    let output_dir = work_dir.join("output");
    if let Err(e) = std::fs::create_dir_all(&output_dir) {
        return PredictionResult::failed(&job_id, BACKEND, &input.sequences, e.to_string(), None);
    }

    match run_local(&protenix_path, input, &job_id, &work_dir, &output_dir, start).await {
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
    protenix_path: &str,
    input: &PredictionInput,
    job_id: &str,
    work_dir: &Path,
    output_dir: &Path,
    start: Instant,
) -> Result<PredictionResult> {
    let input_path = write_input_json(&input.sequences, work_dir)?;

    let mut cmd = vec![
        protenix_path.to_string(),
        "--input".into(),
        path_string(&input_path),
        "--output_dir".into(),
        path_string(output_dir),
    ];
    if !input.use_msa {
        cmd.push("--no_msa".into());
    }

    let (code, stderr) = run_command(&cmd, work_dir).await?;
    let elapsed = py::round(start.elapsed().as_secs_f64(), 1);
    if code != 0 {
        let message = format!("Protenix exited with code {code}: {}", py::truncate_chars(&stderr, 500));
        return Ok(PredictionResult::failed(job_id, BACKEND, &input.sequences, message, Some(elapsed)));
    }

    let parsed = parse_output(output_dir);
    let manifest = ReproducibilityManifest::create(
        BACKEND,
        &input.sequences,
        json_dict(json!({
            "use_msa": input.use_msa,
            "diffusion_samples": input.diffusion_samples,
        })),
        ManifestExtras { training_data_source: Some(TRAINING_DATA.into()), ..Default::default() },
    );
    write_manifest(output_dir, &manifest)?;

    Ok(complete_result(job_id, BACKEND, &input.sequences, &parsed, manifest, elapsed))
}

pub fn get_status(ctx: &Ctx) -> Value {
    status_json(which("protenix"), check_gpu(), &ctx.prediction_dir(), SETUP)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context::Endpoints;

    fn tmp_ctx() -> (tempfile::TempDir, Ctx) {
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        (tmp, ctx)
    }

    #[test]
    fn parse_empty_dir() {
        let tmp = tempfile::tempdir().unwrap();
        assert!(!parse_output(tmp.path()).contains_key("output_pdb_path"));
    }

    #[test]
    fn parse_finds_pdb() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::write(
            tmp.path().join("result.pdb"),
            "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 85.50           C\nEND\n",
        )
        .unwrap();
        let parsed = parse_output(tmp.path());
        assert!(parsed["output_pdb_path"].as_str().unwrap().ends_with(".pdb"));
        // No confidence JSON, so the mean comes from the CA B-factors.
        assert_eq!(parsed["mean_plddt"].as_f64(), Some(85.5));
    }

    #[test]
    fn parse_finds_cif() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::write(tmp.path().join("result.cif"), "data_test\n").unwrap();
        let parsed = parse_output(tmp.path());
        assert!(parsed["output_cif_path"].as_str().unwrap().ends_with(".cif"));
    }

    #[test]
    fn parse_finds_confidence_json() {
        let tmp = tempfile::tempdir().unwrap();
        let conf = json!({"plddt": [85.0, 90.0, 70.0], "ptm": 0.85});
        std::fs::write(tmp.path().join("confidence_scores.json"), conf.to_string()).unwrap();
        let parsed = parse_output(tmp.path());
        assert!((parsed["mean_plddt"].as_f64().unwrap() - 81.7).abs() < 0.1);
        assert_eq!(parsed["predicted_tm_score"], 0.85);
    }

    #[test]
    fn parse_finds_iptm() {
        let tmp = tempfile::tempdir().unwrap();
        let conf = json!({"plddt": [80.0], "iptm": 0.72});
        std::fs::write(tmp.path().join("confidence_summary.json"), conf.to_string()).unwrap();
        let parsed = parse_output(tmp.path());
        assert_eq!(parsed["predicted_iptm"], 0.72);
    }

    #[test]
    fn input_json_two_chains() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_json(&["MKFL".to_string(), "GHIJ".to_string()], tmp.path()).unwrap();
        assert!(path.exists());
        let data: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        assert_eq!(data["name"], "foldcopilot_job");
        assert_eq!(data["sequences"].as_array().unwrap().len(), 2);
        assert_eq!(data["sequences"][0]["id"], "A");
        assert_eq!(data["sequences"][0]["sequence"], "MKFL");
        assert_eq!(data["sequences"][0]["type"], "protein");
        assert_eq!(data["sequences"][1]["id"], "B");
        assert_eq!(data["sequences"][1]["sequence"], "GHIJ");
        assert_eq!(data["modelSeeds"], json!([42]));
    }

    #[test]
    fn input_json_single_chain() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_json(&["ACDEFG".to_string()], tmp.path()).unwrap();
        let data: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        assert_eq!(data["sequences"].as_array().unwrap().len(), 1);
        assert_eq!(data["sequences"][0]["id"], "A");
        assert_eq!(data["sequences"][0]["sequence"], "ACDEFG");
    }

    #[test]
    fn status_has_expected_keys() {
        let (_tmp, ctx) = tmp_ctx();
        let status = get_status(&ctx);
        for key in ["installed", "path", "gpu_available", "prediction_dir", "setup_instructions"] {
            assert!(status.get(key).is_some(), "missing {key}");
        }
        assert!(status["installed"].is_boolean());
        assert!(status["gpu_available"].is_boolean());
        assert_eq!(status["installed"].as_bool().unwrap(), status["path"].is_string());
    }
}
