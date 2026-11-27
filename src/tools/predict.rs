//! Prediction tools (port of `tools/predict.py`).
use serde_json::{Value, json};
use tokio::sync::mpsc::UnboundedSender;

use crate::clients::{boltz2, chai1, openfold3, protenix};
use crate::context::Ctx;
use crate::models::prediction::{LicenseType, PredictionBackend, PredictionInput};
use crate::util::py::repr_str_list;
use crate::util::validation::validate_sequences;

/// Progress events (progress, total, message).
pub type ProgressSender = UnboundedSender<(f64, f64, String)>;

/// Arguments of predict_structure (defaults match the Python signature).
#[derive(Debug, Clone)]
pub struct PredictArgs {
    pub sequences: Vec<String>,
    pub backend: String,
    pub commercial_use: bool,
    pub af3_noncommercial_attestation: bool,
    pub recycling_steps: i64,
    pub sampling_steps: i64,
    pub diffusion_samples: i64,
    pub use_msa: bool,
    pub predict_affinity: bool,
}

impl Default for PredictArgs {
    fn default() -> Self {
        Self {
            sequences: Vec::new(),
            backend: "boltz2".into(),
            commercial_use: false,
            af3_noncommercial_attestation: false,
            recycling_steps: 3,
            sampling_steps: 200,
            diffusion_samples: 1,
            use_msa: true,
            predict_affinity: false,
        }
    }
}

/// Maximum number of chains accepted by the prediction tools.
const MAX_CHAINS: usize = 10;

/// Message returned when AF3 is requested without the non-commercial attestation.
const AF3_ATTESTATION_ERROR: &str = "AF3 requires af3_noncommercial_attestation=True. \
AlphaFold 3 weights are licensed under CC-BY-NC-SA 4.0 and \
may only be used for non-commercial purposes. You must supply \
your own weights (BYO-weights). Set af3_noncommercial_attestation=True \
to confirm non-commercial use.";

fn failed(message: String) -> Value {
    json!({"error": message, "status": "failed"})
}

fn all_backend_names() -> Vec<&'static str> {
    PredictionBackend::ALL.iter().map(PredictionBackend::value).collect()
}

pub fn check_license_compatibility(backend: PredictionBackend, commercial: bool) -> Option<String> {
    if commercial && backend.license() == LicenseType::NonCommercial {
        return Some(format!(
            "{} is not licensed for commercial use. Use boltz2 (MIT) or openfold3 (Apache-2.0) instead.",
            backend.value()
        ));
    }
    None
}

fn report(progress: &Option<ProgressSender>, step: f64, total: f64, message: &str) {
    if let Some(tx) = progress {
        let _ = tx.send((step, total, message.to_string()));
    }
}

pub async fn predict_structure(ctx: &Ctx, args: PredictArgs, progress: Option<ProgressSender>) -> Value {
    // Validate sequences at the system boundary.
    let sequences = match validate_sequences(&args.sequences, MAX_CHAINS) {
        Ok(seqs) => seqs,
        Err(e) => return failed(e.to_string()),
    };

    let Some(backend) = PredictionBackend::parse(&args.backend) else {
        return failed(format!(
            "Unknown backend '{}'. Available: {}",
            args.backend,
            repr_str_list(&all_backend_names())
        ));
    };

    if let Some(err) = check_license_compatibility(backend, args.commercial_use) {
        return failed(err);
    }

    // AF3 requires explicit non-commercial attestation (BYO-weights gate).
    if backend == PredictionBackend::Af3 && !args.af3_noncommercial_attestation {
        return failed(AF3_ATTESTATION_ERROR.into());
    }

    let input = PredictionInput {
        sequences,
        backend,
        commercial_use: args.commercial_use,
        af3_noncommercial_attestation: args.af3_noncommercial_attestation,
        recycling_steps: args.recycling_steps,
        sampling_steps: args.sampling_steps,
        diffusion_samples: args.diffusion_samples,
        use_msa: args.use_msa,
        predict_affinity: args.predict_affinity,
    };

    report(&progress, 1.0, 4.0, &format!("Starting {} prediction", args.backend));
    report(
        &progress,
        2.0,
        4.0,
        if args.use_msa { "Running MSA alignment" } else { "Skipping MSA (single-sequence mode)" },
    );

    let result = match backend {
        PredictionBackend::Boltz2 => match crate::clients::boltz2_remote::endpoint() {
            // No local boltz, but a remote foldcopilot-worker is configured.
            Some(ep) if crate::clients::backend_common::which("boltz").is_none() => {
                crate::clients::boltz2_remote::predict_remote(ctx, &input, &ep).await
            }
            _ => boltz2::predict_local(ctx, &input).await,
        },
        PredictionBackend::OpenFold3 => openfold3::predict_local(ctx, &input, false, false).await,
        PredictionBackend::Chai1 => chai1::predict_local(ctx, &input).await,
        PredictionBackend::Protenix => protenix::predict_local(ctx, &input).await,
        PredictionBackend::Af3 => openfold3::predict_local(ctx, &input, true, false).await,
        PredictionBackend::AqAffinity => openfold3::predict_local(ctx, &input, false, true).await,
    };

    report(&progress, 3.0, 4.0, "Parsing output and building reproducibility manifest");

    result.to_value()
}

/// `installed` / `gpu_available` flags of an OpenFold3 status object.
fn openfold3_flags(ctx: &Ctx) -> (bool, bool) {
    let base = openfold3::get_status(ctx);
    (base["installed"].as_bool().unwrap_or(false), base["gpu_available"].as_bool().unwrap_or(false))
}

fn af3_status(ctx: &Ctx) -> Value {
    let (installed, gpu_available) = openfold3_flags(ctx);
    json!({
        "installed": installed,
        "gpu_available": gpu_available,
        "note": "AF3 requires BYO-weights (CC-BY-NC-SA 4.0, non-commercial only)",
        "weights_required": true,
    })
}

fn aqaffinity_status(ctx: &Ctx) -> Value {
    let (installed, gpu_available) = openfold3_flags(ctx);
    json!({
        "installed": installed,
        "gpu_available": gpu_available,
        "note": "AQAffinity runs on top of OpenFold3 with SandboxAQ affinity head",
    })
}

pub fn get_backend_status(ctx: &Ctx, backend: &str) -> Value {
    match backend {
        "boltz2" => boltz2::get_boltz_status(ctx),
        "openfold3" => openfold3::get_status(ctx),
        "chai1" => chai1::get_status(ctx),
        "protenix" => protenix::get_status(ctx),
        "alphafold3" => af3_status(ctx),
        "aqaffinity" => aqaffinity_status(ctx),
        other => json!({
            "error": format!("Unknown backend: {other}. Available: {}", repr_str_list(&all_backend_names()))
        }),
    }
}

pub fn list_backends(ctx: &Ctx) -> Value {
    let backends: Vec<Value> = PredictionBackend::ALL
        .iter()
        .map(|b| {
            let status = match b {
                PredictionBackend::Boltz2 => boltz2::get_boltz_status(ctx),
                PredictionBackend::OpenFold3 => openfold3::get_status(ctx),
                PredictionBackend::Chai1 => chai1::get_status(ctx),
                PredictionBackend::Protenix => protenix::get_status(ctx),
                PredictionBackend::Af3 => af3_status(ctx),
                PredictionBackend::AqAffinity => aqaffinity_status(ctx),
            };
            json!({
                "name": b.value(),
                "license": b.license().value(),
                "implemented": true,
                "installed": status["installed"].as_bool().unwrap_or(false),
                "gpu_available": status["gpu_available"].as_bool().unwrap_or(false),
            })
        })
        .collect();
    json!({ "backends": backends })
}

#[cfg(test)]
#[allow(clippy::await_holding_lock)] // env-var tests are serialised on purpose
mod tests {
    use super::*;
    use crate::clients::backend_common::test_support::{PathGuard, env_lock, write_script};
    use crate::context::Endpoints;
    fn ctx() -> (tempfile::TempDir, Ctx) {
        let tmp = tempfile::tempdir().unwrap();
        let ctx = Ctx::new(tmp.path().to_path_buf(), Endpoints::default());
        (tmp, ctx)
    }

    fn args(sequences: &[&str], backend: &str) -> PredictArgs {
        PredictArgs {
            sequences: sequences.iter().map(|s| s.to_string()).collect(),
            backend: backend.into(),
            ..Default::default()
        }
    }

    #[test]
    fn boltz2_commercial_and_noncommercial_ok() {
        assert_eq!(check_license_compatibility(PredictionBackend::Boltz2, true), None);
        assert_eq!(check_license_compatibility(PredictionBackend::Boltz2, false), None);
    }

    #[test]
    fn af3_is_blocked_for_commercial_use_only() {
        let err = check_license_compatibility(PredictionBackend::Af3, true).unwrap();
        assert!(err.contains("not licensed for commercial use"));
        assert_eq!(
            err,
            "alphafold3 is not licensed for commercial use. Use boltz2 (MIT) or openfold3 (Apache-2.0) instead."
        );
        assert_eq!(check_license_compatibility(PredictionBackend::Af3, false), None);
    }

    #[test]
    fn commercial_backends_pass_license_check() {
        for b in [
            PredictionBackend::AqAffinity,
            PredictionBackend::Protenix,
            PredictionBackend::OpenFold3,
            PredictionBackend::Chai1,
        ] {
            assert_eq!(check_license_compatibility(b, true), None, "{b:?}");
        }
    }

    #[test]
    fn list_backends_reports_all_implemented() {
        let (_tmp, ctx) = ctx();
        let result = list_backends(&ctx);
        let backends = result["backends"].as_array().unwrap();
        let names: Vec<&str> = backends.iter().map(|b| b["name"].as_str().unwrap()).collect();
        assert_eq!(names, ["boltz2", "openfold3", "chai1", "protenix", "alphafold3", "aqaffinity"]);
        for b in backends {
            assert_eq!(b["implemented"], true);
            assert!(b["installed"].is_boolean());
            assert!(b["gpu_available"].is_boolean());
        }
        assert_eq!(backends[4]["license"], "non_commercial");
        assert_eq!(backends[0]["license"], "commercial_ok");
    }

    #[test]
    fn backend_status_known_and_unknown() {
        let (_tmp, ctx) = ctx();
        let af3 = get_backend_status(&ctx, "alphafold3");
        assert_eq!(af3["weights_required"], true);
        assert!(af3["note"].as_str().unwrap().contains("BYO-weights"));
        let aq = get_backend_status(&ctx, "aqaffinity");
        assert!(aq.get("weights_required").is_none());
        assert!(get_backend_status(&ctx, "chai1").get("prediction_dir").is_some());

        let unknown = get_backend_status(&ctx, "nope");
        assert_eq!(
            unknown["error"],
            "Unknown backend: nope. Available: ['boltz2', 'openfold3', 'chai1', 'protenix', 'alphafold3', 'aqaffinity']"
        );
    }

    #[tokio::test]
    async fn af3_requires_attestation() {
        let (_tmp, ctx) = ctx();
        let result = predict_structure(&ctx, args(&["MKFLILLFNILCLFPVLAAD"], "alphafold3"), None).await;
        assert_eq!(result["status"], "failed");
        assert!(result["error"].as_str().unwrap().contains("af3_noncommercial_attestation"));
    }

    #[tokio::test]
    async fn af3_rejects_commercial_use() {
        let (_tmp, ctx) = ctx();
        let mut a = args(&["MKFLILLFNILCLFPVLAAD"], "alphafold3");
        a.commercial_use = true;
        a.af3_noncommercial_attestation = true;
        let result = predict_structure(&ctx, a, None).await;
        assert_eq!(result["status"], "failed");
        assert!(result["error"].as_str().unwrap().contains("not licensed for commercial"));
    }

    #[tokio::test]
    async fn rejects_bad_sequence_and_unknown_backend() {
        let (_tmp, ctx) = ctx();
        let short = predict_structure(&ctx, args(&["ABC"], "boltz2"), None).await;
        assert_eq!(short["status"], "failed");
        assert!(short["error"].as_str().unwrap().to_lowercase().contains("too short"));

        let unknown = predict_structure(&ctx, args(&["MKFLILLFNILCLFPVLAAD"], "esmfold"), None).await;
        assert_eq!(unknown["status"], "failed");
        assert_eq!(
            unknown["error"],
            "Unknown backend 'esmfold'. Available: ['boltz2', 'openfold3', 'chai1', 'protenix', 'alphafold3', 'aqaffinity']"
        );
    }

    #[tokio::test]
    async fn runs_backend_and_reports_progress() {
        let _guard = env_lock();
        let (_tmp, ctx) = ctx();
        let bin = tempfile::tempdir().unwrap();
        write_script(
            bin.path(),
            "boltz",
            r#"out=""
while [ $# -gt 0 ]; do
  if [ "$1" = "--out_dir" ]; then out="$2"; fi
  shift
done
mkdir -p "$out"
echo 'ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 77.00           C' > "$out/model.pdb"
"#,
        );
        let _path = PathGuard::prepend(bin.path());

        let (tx, mut rx) = tokio::sync::mpsc::unbounded_channel();
        let mut a = args(&["MKFLILLFNILCLFPVLAAD"], "boltz2");
        a.use_msa = false;
        let result = predict_structure(&ctx, a, Some(tx)).await;

        assert_eq!(result["status"], "complete", "{result}");
        assert_eq!(result["mean_plddt"], 77.0);
        assert_eq!(result["backend"], "boltz2");

        let mut events = Vec::new();
        while let Ok(event) = rx.try_recv() {
            events.push(event);
        }
        let messages: Vec<&str> = events.iter().map(|e| e.2.as_str()).collect();
        assert_eq!(
            messages,
            [
                "Starting boltz2 prediction",
                "Skipping MSA (single-sequence mode)",
                "Parsing output and building reproducibility manifest",
            ]
        );
        assert_eq!(events[0].0, 1.0);
        assert_eq!(events[2].1, 4.0);
    }
}
