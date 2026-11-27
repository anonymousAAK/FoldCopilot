//! Prediction tools (port of `tools/predict.py`).
use serde_json::Value;
use tokio::sync::mpsc::UnboundedSender;

use crate::context::Ctx;
use crate::models::prediction::PredictionBackend;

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

pub fn check_license_compatibility(backend: PredictionBackend, commercial: bool) -> Option<String> {
    let _ = (backend, commercial);
    todo!()
}

pub async fn predict_structure(ctx: &Ctx, args: PredictArgs, progress: Option<ProgressSender>) -> Value {
    let _ = (ctx, args, progress);
    todo!()
}

pub fn get_backend_status(ctx: &Ctx, backend: &str) -> Value {
    let _ = (ctx, backend);
    todo!()
}

pub fn list_backends(ctx: &Ctx) -> Value {
    let _ = ctx;
    todo!()
}
