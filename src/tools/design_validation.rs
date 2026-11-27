//! Design validation (port of `tools/design_validation.py`).
use anyhow::Result;
use serde_json::Value;

pub fn validate_design(pdb_content: &str, design_tool: &str, design_intent: &str) -> Result<Value> {
    let _ = (pdb_content, design_tool, design_intent);
    todo!()
}
