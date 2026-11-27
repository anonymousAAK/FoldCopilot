//! Chai-1 prediction client (port of `clients/chai1_client.py`).
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::Result;
use serde_json::{Value, json};

use crate::clients::backend_common::{
    chain_id, check_gpu, complete_result, fallback_mean_plddt, has_json_suffix, json_dict, new_job_id, path_string,
    plddt_mean, python_exe, python_module_available, read_json_object, rglob, run_command, status_json, which,
    write_manifest,
};
use crate::context::Ctx;
use crate::models::prediction::{PredictionInput, PredictionResult, ReproducibilityManifest};
use crate::util::py::{self, Dict};

const BACKEND: &str = "chai1";
const NOT_FOUND: &str = "Chai-1 not found. Install with: pip install chai_lab\n\
See: https://github.com/chaidiscovery/chai-lab\n\
Apache-2.0 license \u{2014} commercial use OK.";
const SETUP: &str = "Install Chai-1: pip install chai_lab\n\
See: https://github.com/chaidiscovery/chai-lab\n\
Apache-2.0 license \u{2014} commercial use OK.";

/// Chai-1 CLI path, or the `chai_lab (python module)` marker when only the Python API is importable.
fn check_chai_available() -> Option<String> {
    which("chai").or_else(|| python_module_available("chai_lab").then(|| "chai_lab (python module)".to_string()))
}

/// Write Chai-1 input FASTA (`>protein|name=chain_X` headers).
pub fn write_input_fasta(sequences: &[String], work_dir: &Path) -> Result<PathBuf> {
    let mut text = String::new();
    for (i, seq) in sequences.iter().enumerate() {
        text.push_str(&format!(">protein|name=chain_{}\n{seq}\n", chain_id(i)));
    }
    let path = work_dir.join("input.fasta");
    std::fs::write(&path, text)?;
    Ok(path)
}

/// Parse a Chai-1 output directory. Keys: output_pdb_path, output_cif_path, confidence_json_path,
/// mean_plddt, predicted_tm_score.
pub fn parse_output(output_dir: &Path) -> Dict {
    let mut result = Dict::new();

    // Chai-1 writes ranked models; the rank-0 model is the first one by file name.
    for ext in ["pdb", "cif"] {
        let mut candidates = rglob(output_dir, &format!("*.{ext}"));
        candidates.sort_by(|a, b| a.file_name().cmp(&b.file_name()));
        if let Some(first) = candidates.first() {
            result.insert(format!("output_{ext}_path"), json!(path_string(first)));
        }
    }

    let score_files = [rglob(output_dir, "*scores*"), rglob(output_dir, "*confidence*")].concat();
    for sf in score_files.iter().filter(|p| has_json_suffix(p)) {
        let Some(data) = read_json_object(sf) else {
            continue;
        };
        if let Some(mean) = data.get("plddt").and_then(|v| plddt_mean(v, true)) {
            result.insert("mean_plddt".into(), json!(mean));
        }
        if let Some(v) = data.get("ptm") {
            result.insert("predicted_tm_score".into(), v.clone());
        }
        result.insert("confidence_json_path".into(), json!(path_string(sf)));
    }

    fallback_mean_plddt(&mut result);
    result
}

pub async fn predict_local(ctx: &Ctx, input: &PredictionInput) -> PredictionResult {
    let job_id = new_job_id();
    let start = Instant::now();

    if check_chai_available().is_none() {
        return PredictionResult::failed(&job_id, BACKEND, &input.sequences, NOT_FOUND.into(), None);
    }

    let work_dir = ctx.prediction_dir().join(format!("chai1_{job_id}"));
    let output_dir = work_dir.join("output");
    if let Err(e) = std::fs::create_dir_all(&output_dir) {
        return PredictionResult::failed(&job_id, BACKEND, &input.sequences, e.to_string(), None);
    }

    match run_local(input, &job_id, &work_dir, &output_dir, start).await {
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
    input: &PredictionInput,
    job_id: &str,
    work_dir: &Path,
    output_dir: &Path,
    start: Instant,
) -> Result<PredictionResult> {
    let input_path = write_input_fasta(&input.sequences, work_dir)?;
    let input_str = path_string(&input_path);
    let output_str = path_string(output_dir);

    // Try the CLI first, fall back to the Python API.
    let cli = which("chai");
    let cmd: Vec<String> = match &cli {
        Some(cli_path) => vec![
            cli_path.clone(),
            "fold".into(),
            input_str,
            "--output-dir".into(),
            output_str,
            "--num-diffusion-samples".into(),
            input.diffusion_samples.to_string(),
        ],
        None => vec![
            python_exe().unwrap_or_else(|| "python".into()),
            "-c".into(),
            format!(
                "from chai_lab.chai1 import run_inference; \
                 run_inference(fasta_file='{input_str}', output_dir='{output_str}', \
                 num_trunk_recycles={}, num_diffn_timesteps={})",
                input.recycling_steps, input.sampling_steps
            ),
        ],
    };

    let (code, stderr) = run_command(&cmd, work_dir).await?;
    let elapsed = py::round(start.elapsed().as_secs_f64(), 1);
    if code != 0 {
        let detail = py::truncate_chars(&stderr, 500);
        let message = if cli.is_some() {
            format!("Chai-1 exited with code {code}: {detail}")
        } else {
            format!("Chai-1 Python API failed: {detail}")
        };
        return Ok(PredictionResult::failed(job_id, BACKEND, &input.sequences, message, Some(elapsed)));
    }

    let parsed = parse_output(output_dir);
    let manifest = ReproducibilityManifest::create(
        BACKEND,
        &input.sequences,
        json_dict(json!({
            "recycling_steps": input.recycling_steps,
            "sampling_steps": input.sampling_steps,
            "diffusion_samples": input.diffusion_samples,
            "use_msa": input.use_msa,
        })),
        Default::default(),
    );
    write_manifest(output_dir, &manifest)?;

    Ok(complete_result(job_id, BACKEND, &input.sequences, &parsed, manifest, elapsed))
}

pub fn get_status(ctx: &Ctx) -> Value {
    status_json(check_chai_available(), check_gpu(), &ctx.prediction_dir(), SETUP)
}

#[cfg(test)]
#[allow(clippy::await_holding_lock)] // env-var tests are serialised on purpose
mod tests {
    use super::*;
    use crate::clients::backend_common::test_support::{PathGuard, env_lock, write_script};
    use crate::context::Endpoints;
    use crate::models::prediction::JobStatus;

    #[test]
    fn fasta_header_format() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_fasta(&["MKFL".to_string(), "GHIJ".to_string()], tmp.path()).unwrap();
        let content = std::fs::read_to_string(path).unwrap();
        assert_eq!(content, ">protein|name=chain_A\nMKFL\n>protein|name=chain_B\nGHIJ\n");
    }

    #[test]
    fn parse_empty_dir() {
        let tmp = tempfile::tempdir().unwrap();
        assert!(!parse_output(tmp.path()).contains_key("output_pdb_path"));
    }

    #[test]
    fn parse_picks_first_ranked_model_by_name() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::create_dir_all(tmp.path().join("sub")).unwrap();
        std::fs::write(tmp.path().join("pred.rank_1.pdb"), "").unwrap();
        std::fs::write(tmp.path().join("sub/pred.rank_0.pdb"), "").unwrap();
        let parsed = parse_output(tmp.path());
        assert!(parsed["output_pdb_path"].as_str().unwrap().ends_with("pred.rank_0.pdb"));
    }

    #[test]
    fn parse_finds_cif() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::write(tmp.path().join("result.cif"), "data_test\n").unwrap();
        let parsed = parse_output(tmp.path());
        assert!(parsed["output_cif_path"].as_str().unwrap().ends_with(".cif"));
    }

    #[test]
    fn parse_scores_json() {
        let tmp = tempfile::tempdir().unwrap();
        let conf = json!({"plddt": [85.0, 90.0, 70.0], "ptm": 0.85});
        std::fs::write(tmp.path().join("scores.model_idx_0.json"), conf.to_string()).unwrap();
        let parsed = parse_output(tmp.path());
        assert!((parsed["mean_plddt"].as_f64().unwrap() - 81.7).abs() < 0.1);
        assert_eq!(parsed["predicted_tm_score"], 0.85);
        assert!(parsed["confidence_json_path"].as_str().unwrap().ends_with("scores.model_idx_0.json"));
    }

    #[test]
    fn parse_accepts_scalar_plddt_and_skips_bad_json() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::write(tmp.path().join("confidence_a.json"), r#"{"plddt": 77.26}"#).unwrap();
        std::fs::write(tmp.path().join("confidence_b.json"), "not json").unwrap();
        let parsed = parse_output(tmp.path());
        assert_eq!(parsed["mean_plddt"].as_f64(), Some(77.3));
        assert!(parsed["confidence_json_path"].as_str().unwrap().ends_with("confidence_a.json"));
    }

    #[test]
    fn status_shape_is_consistent() {
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        let status = get_status(&ctx);
        let installed = status["installed"].as_bool().unwrap();
        assert_eq!(status["path"].is_string(), installed);
        assert_eq!(status["setup_instructions"].is_null(), installed);
    }

    #[tokio::test]
    async fn end_to_end_with_fake_cli() {
        let _guard = env_lock();
        let tmp = tempfile::tempdir().unwrap();
        let bin = tempfile::tempdir().unwrap();
        // Fake `chai fold <fasta> --output-dir <dir> ...`: writes a ranked PDB and a scores file.
        write_script(
            bin.path(),
            "chai",
            r#"out=""
while [ $# -gt 0 ]; do
  if [ "$1" = "--output-dir" ]; then out="$2"; fi
  shift
done
mkdir -p "$out"
printf 'ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 60.00           C\nEND\n' > "$out/pred.model_idx_0.pdb"
echo '{"plddt": [80.0, 90.0], "ptm": 0.5}' > "$out/scores.model_idx_0.json"
"#,
        );
        let _path = PathGuard::prepend(bin.path());
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());

        let result = predict_local(&ctx, &PredictionInput::new(vec!["MKFLILLFNILCLFPVLAAD".into()]).unwrap()).await;

        assert_eq!(result.status, JobStatus::Complete, "{:?}", result.error_message);
        assert_eq!(result.backend, "chai1");
        assert_eq!(result.mean_plddt, Some(85.0));
        assert_eq!(result.predicted_tm_score, Some(0.5));
        assert!(result.output_pdb_path.as_deref().unwrap().ends_with("pred.model_idx_0.pdb"));
    }
}
