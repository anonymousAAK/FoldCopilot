//! OpenFold3 prediction client (port of `clients/openfold3_client.py`); also serves AF3 and AQAffinity modes.
use std::path::{Path, PathBuf};

use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;
use crate::models::prediction::{PredictionInput, PredictionResult};
use crate::util::py::Dict;

pub fn write_input_json(sequences: &[String], work_dir: &Path) -> Result<PathBuf> {
    let _ = (sequences, work_dir);
    todo!()
}

pub fn parse_output(output_dir: &Path) -> Dict {
    let _ = output_dir;
    todo!()
}

pub async fn predict_local(ctx: &Ctx, input: &PredictionInput, af3_mode: bool, aqaffinity_mode: bool) -> PredictionResult {
    let _ = (ctx, input, af3_mode, aqaffinity_mode);
    todo!()
}

pub fn get_status(ctx: &Ctx) -> Value {
    let _ = ctx;
    todo!()
}
