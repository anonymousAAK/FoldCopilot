//! OpenFold3 prediction client (port of `clients/openfold3_client.py`); also serves AF3 and AQAffinity modes.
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

const SETUP: &str = "Install OpenFold3: https://github.com/aqlaboratory/openfold3\n\
Apache-2.0 license \u{2014} commercial use OK.\n\
Bitwise reproduction of AlphaFold 3.";
const TRAINING_DATA: &str = "OpenFold3 training data (AWS Open Data Registry, March 2026 release)";

fn check_openfold3_available() -> Option<String> {
    which("openfold3").or_else(|| which("of3"))
}

/// Write OpenFold3 input JSON (`input.json`).
pub fn write_input_json(sequences: &[String], work_dir: &Path) -> Result<PathBuf> {
    write_af3_style_input_json(sequences, work_dir)
}

/// Parse an OpenFold3 output directory. Keys: output_pdb_path, output_cif_path, confidence_json_path,
/// mean_plddt, predicted_tm_score, predicted_iptm.
pub fn parse_output(output_dir: &Path) -> Dict {
    parse_af3_style_output(output_dir)
}

/// Run OpenFold3 prediction locally.
///
/// `af3_mode` uses AF3 BYO-weights instead of the OpenFold3 default weights; `aqaffinity_mode`
/// enables the SandboxAQ affinity head.
pub async fn predict_local(
    ctx: &Ctx,
    input: &PredictionInput,
    af3_mode: bool,
    aqaffinity_mode: bool,
) -> PredictionResult {
    let backend_label = if af3_mode {
        "alphafold3"
    } else if aqaffinity_mode {
        "aqaffinity"
    } else {
        "openfold3"
    };
    let job_id = new_job_id();
    let start = Instant::now();

    let Some(of3_path) = check_openfold3_available() else {
        let message = format!(
            "OpenFold3 not found in PATH. Install from: https://github.com/aqlaboratory/openfold3\n\
             Requires GPU + genetic databases. Apache-2.0 license.{}{}",
            if af3_mode { "\nFor AF3 mode: supply your own AF3 weights (CC-BY-NC-SA 4.0)." } else { "" },
            if aqaffinity_mode { "\nFor AQAffinity: requires SandboxAQ affinity head." } else { "" },
        );
        return PredictionResult::failed(&job_id, backend_label, &input.sequences, message, None);
    };

    let work_dir = ctx.prediction_dir().join(format!("of3_{job_id}"));
    let output_dir = work_dir.join("output");
    if let Err(e) = std::fs::create_dir_all(&output_dir) {
        return PredictionResult::failed(&job_id, backend_label, &input.sequences, e.to_string(), None);
    }

    match run_local(&of3_path, input, backend_label, &job_id, &work_dir, &output_dir, start, af3_mode, aqaffinity_mode)
        .await
    {
        Ok(result) => result,
        Err(e) => PredictionResult::failed(
            &job_id,
            backend_label,
            &input.sequences,
            e.to_string(),
            Some(py::round(start.elapsed().as_secs_f64(), 1)),
        ),
    }
}

/// The body of the Python `try` block in `predict_local`.
#[allow(clippy::too_many_arguments)]
async fn run_local(
    of3_path: &str,
    input: &PredictionInput,
    backend_label: &str,
    job_id: &str,
    work_dir: &Path,
    output_dir: &Path,
    start: Instant,
    af3_mode: bool,
    aqaffinity_mode: bool,
) -> Result<PredictionResult> {
    let input_path = write_input_json(&input.sequences, work_dir)?;

    let mut cmd = vec![
        of3_path.to_string(),
        "--input".into(),
        path_string(&input_path),
        "--output_dir".into(),
        path_string(output_dir),
    ];
    if af3_mode {
        cmd.extend(["--weights".to_string(), "af3".to_string()]);
    }
    if aqaffinity_mode {
        cmd.extend(["--affinity_head".to_string(), "aqaffinity".to_string()]);
    }
    if !input.use_msa {
        cmd.push("--no_msa".into());
    }

    let (code, stderr) = run_command(&cmd, work_dir).await?;
    let elapsed = py::round(start.elapsed().as_secs_f64(), 1);
    if code != 0 {
        let message = format!("OpenFold3 exited with code {code}: {}", py::truncate_chars(&stderr, 500));
        return Ok(PredictionResult::failed(job_id, backend_label, &input.sequences, message, Some(elapsed)));
    }

    let parsed = parse_output(output_dir);
    let manifest = ReproducibilityManifest::create(
        backend_label,
        &input.sequences,
        json_dict(json!({
            "use_msa": input.use_msa,
            "diffusion_samples": input.diffusion_samples,
            "af3_mode": af3_mode,
            "aqaffinity_mode": aqaffinity_mode,
        })),
        ManifestExtras { training_data_source: Some(TRAINING_DATA.into()), ..Default::default() },
    );
    write_manifest(output_dir, &manifest)?;

    Ok(complete_result(job_id, backend_label, &input.sequences, &parsed, manifest, elapsed))
}

pub fn get_status(ctx: &Ctx) -> Value {
    status_json(check_openfold3_available(), check_gpu(), &ctx.prediction_dir(), SETUP)
}

#[cfg(test)]
#[allow(clippy::await_holding_lock)] // env-var tests are serialised on purpose
mod tests {
    use super::*;
    use crate::clients::backend_common::test_support::{PathGuard, env_lock, write_script};
    use crate::context::Endpoints;
    use crate::models::prediction::JobStatus;

    #[test]
    fn input_json_format() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_json(&["MKFL".to_string(), "GHIJ".to_string()], tmp.path()).unwrap();
        assert_eq!(path.file_name().unwrap(), "input.json");
        let data: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        assert_eq!(data["name"], "foldcopilot_job");
        assert_eq!(data["modelSeeds"], json!([42]));
        assert_eq!(data["sequences"].as_array().unwrap().len(), 2);
        assert_eq!(data["sequences"][0], json!({"id": "A", "sequence": "MKFL", "type": "protein"}));
        assert_eq!(data["sequences"][1], json!({"id": "B", "sequence": "GHIJ", "type": "protein"}));
    }

    #[test]
    fn input_json_keeps_python_key_order_and_indent() {
        let tmp = tempfile::tempdir().unwrap();
        let path = write_input_json(&["ACDEFG".to_string()], tmp.path()).unwrap();
        let text = std::fs::read_to_string(path).unwrap();
        assert!(
            text.starts_with("{\n  \"name\": \"foldcopilot_job\",\n  \"sequences\": [\n    {\n      \"id\": \"A\",")
        );
        assert!(text.ends_with("\"modelSeeds\": [\n    42\n  ]\n}"));
    }

    #[test]
    fn parse_empty_dir() {
        let tmp = tempfile::tempdir().unwrap();
        assert!(!parse_output(tmp.path()).contains_key("output_pdb_path"));
    }

    #[test]
    fn parse_reads_summary_iptm() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::write(tmp.path().join("result.pdb"), "").unwrap();
        std::fs::write(tmp.path().join("confidence_summary.json"), r#"{"plddt": [80.0], "iptm": 0.72}"#).unwrap();
        let parsed = parse_output(tmp.path());
        assert!(parsed["output_pdb_path"].as_str().unwrap().ends_with("result.pdb"));
        assert_eq!(parsed["predicted_iptm"], 0.72);
        assert_eq!(parsed["mean_plddt"].as_f64(), Some(80.0));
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
    async fn missing_binary_message_includes_mode_suffixes() {
        let _guard = env_lock();
        let tmp = tempfile::tempdir().unwrap();
        let empty = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        // Use an empty PATH so no openfold3/of3 binary is found.
        let old = std::env::var("PATH").unwrap_or_default();
        unsafe { std::env::set_var("PATH", empty.path()) };
        let input = PredictionInput::new(vec!["MKFLILLFNILCLFPVLAAD".into()]).unwrap();
        let plain = predict_local(&ctx, &input, false, false).await;
        let af3 = predict_local(&ctx, &input, true, false).await;
        let aq = predict_local(&ctx, &input, false, true).await;
        unsafe { std::env::set_var("PATH", old) };

        assert_eq!(plain.backend, "openfold3");
        assert_eq!(af3.backend, "alphafold3");
        assert_eq!(aq.backend, "aqaffinity");
        let plain_msg = plain.error_message.unwrap();
        assert!(
            plain_msg
                .starts_with("OpenFold3 not found in PATH. Install from: https://github.com/aqlaboratory/openfold3\n")
        );
        assert!(plain_msg.ends_with("Requires GPU + genetic databases. Apache-2.0 license."));
        assert!(af3.error_message.unwrap().ends_with("\nFor AF3 mode: supply your own AF3 weights (CC-BY-NC-SA 4.0)."));
        assert!(aq.error_message.unwrap().ends_with("\nFor AQAffinity: requires SandboxAQ affinity head."));
    }

    #[tokio::test]
    async fn end_to_end_passes_af3_flags() {
        let _guard = env_lock();
        let tmp = tempfile::tempdir().unwrap();
        let bin = tempfile::tempdir().unwrap();
        // Fake CLI: records its arguments and writes a PDB plus a confidence summary.
        write_script(
            bin.path(),
            "openfold3",
            r#"out=""
for a in "$@"; do echo "$a" >> "$(dirname "$0")/args.log"; done
while [ $# -gt 0 ]; do
  if [ "$1" = "--output_dir" ]; then out="$2"; fi
  shift
done
mkdir -p "$out"
echo 'ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 70.00           C' > "$out/model.pdb"
echo '{"plddt": [70.0], "ptm": 0.6}' > "$out/confidence_model.json"
"#,
        );
        let _path = PathGuard::prepend(bin.path());
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        let input = PredictionInput::new(vec!["MKFLILLFNILCLFPVLAAD".into()]).unwrap();

        let result = predict_local(&ctx, &input, true, false).await;

        assert_eq!(result.status, JobStatus::Complete, "{:?}", result.error_message);
        assert_eq!(result.backend, "alphafold3");
        assert_eq!(result.mean_plddt, Some(70.0));
        assert_eq!(result.predicted_tm_score, Some(0.6));
        let args = std::fs::read_to_string(bin.path().join("args.log")).unwrap();
        assert!(args.contains("--weights\naf3\n"), "{args}");
        assert!(!args.contains("--affinity_head"), "{args}");
    }
}
