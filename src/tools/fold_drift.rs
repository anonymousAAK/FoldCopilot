//! Fold-drift tracker (port of `tools/fold_drift.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;
use crate::util::py::Dict;

/// Installed versions of boltz2 ("boltz"), openfold3 ("openfold3"), chai1 ("chai-lab"); null if absent.
pub fn get_current_backend_versions() -> Dict {
    todo!()
}

/// Scan `prediction_dir` (default ctx.prediction_dir(); leading `~` expanded) for manifests.
pub fn check_fold_drift(ctx: &Ctx, prediction_dir: Option<&str>) -> Result<Value> {
    let _ = (ctx, prediction_dir);
    todo!()
}

pub fn check_prediction_drift(manifest_path: &str) -> Result<Value> {
    let _ = manifest_path;
    todo!()
}
