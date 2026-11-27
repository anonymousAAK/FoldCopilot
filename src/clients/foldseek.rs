//! Foldseek webserver client (port of `clients/foldseek_client.py`).
use anyhow::Result;
use serde_json::Value;

use crate::context::Ctx;
use crate::util::py::Dict;

/// Default databases when none are given.
pub const DEFAULT_DATABASES: [&str; 3] = ["afdb50", "afdb-swissprot", "pdb100"];

/// Submit a search (multipart: file `q`=query.pdb text/plain, `mode`, repeated `database[]`). Returns ticket id.
pub async fn submit_search(ctx: &Ctx, pdb_content: &str, databases: Option<&[String]>, mode: &str) -> Result<String> {
    let _ = (ctx, pdb_content, databases, mode);
    todo!()
}

/// Poll a ticket until COMPLETE (then fetch `/result/{ticket}/0`), ERROR, unknown status, or timeout.
pub async fn poll_result(ctx: &Ctx, ticket_id: &str, max_wait_secs: f64) -> Result<Value> {
    let _ = (ctx, ticket_id, max_wait_secs);
    todo!()
}

/// submit_search + poll_result (max_wait 300s).
pub async fn search_pdb(ctx: &Ctx, pdb_content: &str, databases: Option<&[String]>, mode: &str) -> Result<Value> {
    let _ = (ctx, pdb_content, databases, mode);
    todo!()
}

/// Parse raw results into hit objects sorted by (evalue or 999, -(tm_score or 0)), truncated to max_hits.
pub fn parse_alignments(raw_results: &Value, max_hits: usize) -> Vec<Dict> {
    let _ = (raw_results, max_hits);
    todo!()
}
