//! Boltz-2 prediction client (port of `clients/boltz2_client.py`).
use std::path::{Path, PathBuf};

use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;
use crate::models::prediction::{PredictionInput, PredictionResult};
use crate::util::py::Dict;

pub fn write_input_fasta(sequences: &[String], work_dir: &Path) -> Result<PathBuf> {
    let _ = (sequences, work_dir);
    todo!()
}

pub fn write_input_yaml(sequences: &[String], work_dir: &Path, predict_affinity: bool) -> Result<PathBuf> {
    let _ = (sequences, work_dir, predict_affinity);
    todo!()
}

/// Keys: output_pdb_path, output_cif_path, confidence_json_path, mean_plddt, predicted_tm_score, predicted_affinity.
pub fn parse_boltz_output(output_dir: &Path) -> Dict {
    let _ = output_dir;
    todo!()
}

pub async fn predict_local(ctx: &Ctx, input: &PredictionInput) -> PredictionResult {
    let _ = (ctx, input);
    todo!()
}

pub fn get_boltz_status(ctx: &Ctx) -> Value {
    let _ = ctx;
    todo!()
}

/// Boltz-2 via the NVIDIA NIM REST API (key from argument or NVIDIA_API_KEY).
pub async fn predict_nim(ctx: &Ctx, input: &PredictionInput, api_key: Option<String>) -> PredictionResult {
    let _ = (ctx, input, api_key);
    todo!()
}

pub fn get_nim_status(ctx: &Ctx) -> Value {
    let _ = ctx;
    todo!()
}
