//! MCP server: tool catalogue, argument handling and dispatch.
//!
//! The tool catalogue (`tools.json`: names, descriptions, JSON input schemas) is the
//! public contract of the server. Each tool call is routed to the implementation in
//! [`crate::tools`] / [`crate::clients`].

mod args;

use std::sync::{Arc, LazyLock};
use std::time::Instant;

use rmcp::model::{
    CallToolRequestParams, CallToolResponse, CallToolResult, ContentBlock, Implementation, ListToolsResult,
    PaginatedRequestParams, ProgressNotificationParam, ServerCapabilities, ServerConfig, Tool,
};
use rmcp::service::RequestContext;
use rmcp::{ErrorData as McpError, RoleServer, ServerHandler};
use serde_json::{Value, json};

use crate::context::Ctx;
use crate::tools::{
    afdb, annotations, benchmarks, confidence, design_validation, education, ensemble, fold_drift, foldseek,
    notebook_export, predict, verticals,
};
use crate::util::py::Dict;
use crate::util::sanitize::sanitize_result;
use crate::util::validation::{validate_pdb_content, validate_uniprot_id};
pub use args::Args;

/// Server name advertised during initialisation.
pub const SERVER_NAME: &str = "FoldCopilot";

/// Instructions advertised during initialisation.
pub const INSTRUCTIONS: &str = "FoldCopilot is a confidence-aware interpretation copilot for protein \
structure predictions. Use these tools to look up AlphaFold DB structures, \
assess prediction confidence, and detect potential hallucinations in \
disordered regions. Always present confidence results with appropriate \
caveats — pLDDT is a model's self-assessment, not ground truth.";

/// Supported transports (reported by `health`).
pub const TRANSPORTS: [&str; 2] = ["stdio", "streamable-http"];

static TOOLS_JSON: &str = include_str!("tools.json");

/// The tool catalogue in registration order.
pub static TOOLS: LazyLock<Vec<Tool>> =
    LazyLock::new(|| serde_json::from_str(TOOLS_JSON).expect("src/server/tools.json is valid"));

/// Number of registered tools.
pub fn tools_count() -> usize {
    TOOLS.len()
}

/// Outcome of a tool call that failed with an exception (reported as an MCP tool error).
#[derive(Debug, Clone, PartialEq)]
pub struct ToolError(pub String);

impl std::fmt::Display for ToolError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

/// The FoldCopilot MCP server.
#[derive(Debug, Clone)]
pub struct FoldCopilotServer {
    ctx: Arc<Ctx>,
}

impl Default for FoldCopilotServer {
    fn default() -> Self {
        Self::new(Ctx::default())
    }
}

/// `{"error": msg}` — the shape tools return for rejected input.
fn error_dict(msg: impl std::fmt::Display) -> Value {
    json!({ "error": msg.to_string() })
}

macro_rules! validated_uniprot {
    ($id:expr) => {
        match validate_uniprot_id(&$id) {
            Ok(v) => v,
            Err(e) => return Ok(error_dict(e)),
        }
    };
}

macro_rules! validated_pdb {
    ($pdb:expr) => {
        match validate_pdb_content(&$pdb) {
            Ok(v) => v,
            Err(e) => return Ok(error_dict(e)),
        }
    };
}

impl FoldCopilotServer {
    pub fn new(ctx: Ctx) -> Self {
        Self { ctx: Arc::new(ctx) }
    }

    pub fn ctx(&self) -> &Ctx {
        &self.ctx
    }

    /// Call a tool by name with JSON arguments.
    ///
    /// `Ok(value)` is the tool's result object (which may itself be an `{"error": ...}`
    /// dict for rejected input); `Err` means the tool raised and is reported to the
    /// client as an MCP tool error.
    pub async fn call(
        &self,
        name: &str,
        arguments: Dict,
        progress: Option<predict::ProgressSender>,
    ) -> Result<Value, ToolError> {
        let started = Instant::now();
        let span = crate::observability::tool_span(name, &arguments);
        let _enter = span.enter();
        let result = self.dispatch(name, Args::new(name, arguments), progress).await;
        crate::observability::record_outcome(&span, started, result.is_ok());
        result.map_err(|e| ToolError(format!("Error calling tool '{name}': {e:#}")))
    }

    async fn dispatch(
        &self,
        name: &str,
        a: Args,
        progress: Option<predict::ProgressSender>,
    ) -> anyhow::Result<Value> {
        let ctx = &*self.ctx;
        let v = match name {
            // --- AFDB lookup ---
            "lookup_structure" => afdb::lookup_structure(ctx, &validated_uniprot!(a.str("uniprot_id")?)).await?,
            "get_plddt_scores" => afdb::get_plddt(ctx, &validated_uniprot!(a.str("uniprot_id")?)).await?,
            "get_pae_summary" => afdb::get_pae(ctx, &validated_uniprot!(a.str("uniprot_id")?)).await?,
            "assess_confidence" => {
                confidence::assess_confidence(ctx, &validated_uniprot!(a.str("uniprot_id")?)).await?
            }

            // --- Foldseek ---
            "foldseek_search" => {
                let pdb = a.str("pdb_content")?;
                validated_pdb!(pdb);
                let r = foldseek::search_structure(
                    ctx,
                    &pdb,
                    a.opt_str_list("databases")?,
                    &a.str_or("mode", "3diaa")?,
                    a.usize_or("max_hits", 20)?,
                )
                .await?;
                sanitize_result(r)
            }
            "foldseek_search_uniprot" => {
                let r = foldseek::search_by_uniprot(
                    ctx,
                    &a.str("uniprot_id")?,
                    a.opt_str_list("databases")?,
                    &a.str_or("mode", "3diaa")?,
                    a.usize_or("max_hits", 20)?,
                )
                .await?;
                sanitize_result(r)
            }
            "find_confident_homologs" => {
                foldseek::search_confident_homologs(
                    ctx,
                    &a.str("uniprot_id")?,
                    a.f64_or("min_plddt", 70.0)?,
                    a.f64_or("min_tm_score", 0.5)?,
                    a.usize_or("max_hits", 10)?,
                )
                .await?
            }

            // --- Prediction ---
            "predict_structure" => {
                let args = predict::PredictArgs {
                    sequences: a.str_list("sequences")?,
                    backend: a.str_or("backend", "boltz2")?,
                    commercial_use: a.bool_or("commercial_use", false)?,
                    af3_noncommercial_attestation: a.bool_or("af3_noncommercial_attestation", false)?,
                    recycling_steps: a.i64_or("recycling_steps", 3)?,
                    sampling_steps: a.i64_or("sampling_steps", 200)?,
                    diffusion_samples: a.i64_or("diffusion_samples", 1)?,
                    use_msa: a.bool_or("use_msa", true)?,
                    predict_affinity: a.bool_or("predict_affinity", false)?,
                };
                if let Some(p) = &progress {
                    let _ = p.send((0.0, 4.0, "Validating input and routing backend".into()));
                }
                let r = predict::predict_structure(ctx, args, progress.clone()).await;
                if let Some(p) = &progress {
                    let _ = p.send((4.0, 4.0, "Prediction complete".into()));
                }
                r
            }
            "check_backend_status" => predict::get_backend_status(ctx, &a.str_or("backend", "boltz2")?),
            "list_prediction_backends" => predict::list_backends(ctx),

            // --- Ensemble ---
            "compare_predictions" => ensemble::compare_structures(
                &a.str("pdb_content_a")?,
                &a.str("pdb_content_b")?,
                &a.str_or("model_a_name", "model_a")?,
                &a.str_or("model_b_name", "model_b")?,
                a.f64_or("plddt_threshold", 70.0)?,
                a.f64_or("distance_threshold", 3.0)?,
            )?,
            "compare_prediction_files" => ensemble::compare_by_paths(
                &a.str("pdb_path_a")?,
                &a.str("pdb_path_b")?,
                &a.str_or("model_a_name", "model_a")?,
                &a.str_or("model_b_name", "model_b")?,
                a.f64_or("plddt_threshold", 70.0)?,
                a.f64_or("distance_threshold", 3.0)?,
            )?,

            // --- Annotations ---
            "get_missense_landscape" => sanitize_result(
                annotations::get_missense_landscape(ctx, &validated_uniprot!(a.str("uniprot_id")?)).await?,
            ),
            "get_cofactors" => {
                sanitize_result(annotations::get_cofactors(ctx, &validated_uniprot!(a.str("uniprot_id")?)).await?)
            }
            "get_full_annotation" => {
                annotations::get_full_annotation(ctx, &validated_uniprot!(a.str("uniprot_id")?)).await?
            }

            // --- Therapeutic verticals ---
            "analyze_antibody" => {
                let light = a.opt_str("light_chain")?;
                let target = a.opt_str("target_uniprot_id")?;
                verticals::antibody_analysis(ctx, &a.str("heavy_chain")?, light.as_deref(), target.as_deref()).await?
            }
            "analyze_kinase" => verticals::kinase_analysis(ctx, &a.str("uniprot_id")?).await?,
            "analyze_gpcr" => verticals::gpcr_analysis(ctx, &a.str("uniprot_id")?).await?,
            "design_antibody" => {
                let target = validated_uniprot!(a.str("target_uniprot_id")?);
                verticals::antibody_design_guidance(ctx, &target, &a.str_or("format", "VHH")?).await?
            }
            "validate_design" => {
                let pdb = validated_pdb!(a.str("pdb_content")?);
                design_validation::validate_design(
                    &pdb,
                    &a.str_or("design_tool", "unknown")?,
                    &a.str_or("design_intent", "")?,
                )?
            }

            // --- Education ---
            "explain_score" => education::explain_plddt(a.f64("score")?),
            "explain_pae_score" => education::explain_pae(a.f64("mean_pae")?, &a.str_or("context", "general")?),
            "explain_hallucination" => education::explain_hallucination_warning(
                a.f64("af_plddt")?,
                &a.str("idr_source")?,
                &a.str("severity")?,
            ),
            "explain_report" => education::explain_confidence_report(&a.object("confidence_report")?),

            // --- Benchmarks ---
            "list_benchmarks" => benchmarks::list_benchmark_datasets(),
            "benchmark_prediction" => benchmarks::evaluate_structure_pair(
                &a.str("predicted_pdb")?,
                &a.str("reference_pdb")?,
                Value::String(a.str_or("target_name", "target")?),
            )?,
            "benchmark_batch" => benchmarks::evaluate_batch(&a.object_list("pairs")?)?,
            "generate_report" => benchmarks::generate_benchmark_report(
                &a.object("batch_results")?,
                &a.str_or("dataset_name", "custom")?,
                &a.str_or("backend_name", "unknown")?,
            ),

            // --- Membrane orientation ---
            "get_membrane_context" => {
                crate::clients::tmalphafold::get_membrane_context(ctx, &validated_uniprot!(a.str("uniprot_id")?))
                    .await?
            }

            // --- Notebook export ---
            "export_notebook" => {
                let id = validated_uniprot!(a.str("uniprot_id")?);
                notebook_export::export_confidence_notebook(&id, &a.object("confidence_report")?)
            }
            "export_benchmark_notebook" => notebook_export::export_benchmark_notebook(
                &a.object("batch_results")?,
                &a.str_or("dataset_name", "custom")?,
                &a.str_or("backend_name", "unknown")?,
            ),

            // --- Fold drift ---
            "check_fold_drift" => fold_drift::check_fold_drift(ctx, a.opt_str("prediction_dir")?.as_deref())?,
            "check_prediction_drift" => fold_drift::check_prediction_drift(&a.str("manifest_path")?)?,

            // --- Health ---
            "health" => self.health(),

            other => anyhow::bail!("Unknown tool: {other}"),
        };
        Ok(v)
    }

    /// The `health` tool.
    pub fn health(&self) -> Value {
        let mut backends = Dict::new();
        let mut installed_count = 0;
        for name in crate::models::prediction::PredictionBackend::ALL.map(|b| b.value()) {
            let status = predict::get_backend_status(&self.ctx, name);
            let installed = status.get("installed").and_then(Value::as_bool).unwrap_or(false);
            let gpu = status.get("gpu_available").and_then(Value::as_bool).unwrap_or(false);
            if installed {
                installed_count += 1;
            }
            backends.insert(name.into(), json!({ "installed": installed, "gpu_available": gpu }));
        }
        let cache_dir = &self.ctx.cache_root;
        json!({
            "status": "healthy",
            "version": crate::VERSION,
            "server": SERVER_NAME,
            "tools_count": tools_count(),
            "transport": TRANSPORTS,
            "backends": backends,
            "backends_installed": installed_count,
            "backends_total": 6,
            "cache_dir": cache_dir.to_string_lossy(),
            "cache_exists": cache_dir.exists(),
            "timestamp": chrono::Utc::now().format("%Y-%m-%dT%H:%M:%S%.6f+00:00").to_string(),
        })
    }
}

impl ServerHandler for FoldCopilotServer {
    fn get_info(&self) -> ServerConfig {
        ServerConfig::new(ServerCapabilities::builder().enable_tools().build())
            .with_server_info(Implementation::new(SERVER_NAME, crate::VERSION))
            .with_instructions(INSTRUCTIONS)
    }

    async fn list_tools(
        &self,
        _request: Option<PaginatedRequestParams>,
        _context: RequestContext<RoleServer>,
    ) -> Result<ListToolsResult, McpError> {
        Ok(ListToolsResult::with_all_items(TOOLS.clone()))
    }

    fn get_tool(&self, name: &str) -> Option<Tool> {
        TOOLS.iter().find(|t| t.name == name).cloned()
    }

    async fn call_tool(
        &self,
        request: CallToolRequestParams,
        context: RequestContext<RoleServer>,
    ) -> Result<CallToolResponse, McpError> {
        let name = request.name.to_string();
        if self.get_tool(&name).is_none() {
            return Err(McpError::invalid_params(format!("Unknown tool: {name}"), None));
        }
        let arguments = request.arguments.unwrap_or_default();

        // Forward progress events to the client when it asked for them.
        let (progress, forwarder) = match context.meta.get_progress_token() {
            Some(token) => {
                let (tx, mut rx) = tokio::sync::mpsc::unbounded_channel::<(f64, f64, String)>();
                let peer = context.peer.clone();
                let handle = tokio::spawn(async move {
                    while let Some((progress, total, message)) = rx.recv().await {
                        let _ = peer
                            .notify_progress(
                                ProgressNotificationParam::new(token.clone(), progress)
                                    .with_total(total)
                                    .with_message(message),
                            )
                            .await;
                    }
                });
                (Some(tx), Some(handle))
            }
            None => (None, None),
        };

        let outcome = self.call(&name, arguments, progress).await;
        if let Some(handle) = forwarder {
            // The sender was moved into the call and dropped with it; drain what is left.
            let _ = handle.await;
        }

        let result = match outcome {
            Ok(value) => CallToolResult::structured(value),
            Err(e) => CallToolResult::error(vec![ContentBlock::text(e.0)]),
        };
        Ok(result.into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalogue_matches_server_card() {
        assert_eq!(tools_count(), 34);
        let card: Value = serde_json::from_str(include_str!("../../.well-known/mcp/server-card.json")).unwrap();
        let mut card_names: Vec<&str> = card["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap()).collect();
        let mut names: Vec<&str> = TOOLS.iter().map(|t| t.name.as_ref()).collect();
        names.sort();
        card_names.sort();
        assert_eq!(names, card_names);
        for t in TOOLS.iter() {
            assert!(t.description.as_ref().is_some_and(|d| !d.is_empty()), "{} has no description", t.name);
            assert_eq!(t.input_schema.get("type").and_then(Value::as_str), Some("object"));
        }
    }

    #[tokio::test]
    async fn uniprot_validation_returns_error_dict() {
        let tmp = tempfile::tempdir().unwrap();
        let server = FoldCopilotServer::new(Ctx::new(tmp.path().to_path_buf(), Default::default()));
        let args = json!({"uniprot_id": "P0@"}).as_object().unwrap().clone();
        let v = server.call("lookup_structure", args, None).await.unwrap();
        assert!(v["error"].as_str().unwrap().contains("Invalid UniProt ID"));
    }

    #[tokio::test]
    async fn missing_argument_is_tool_error() {
        let server = FoldCopilotServer::default();
        let e = server.call("explain_score", Dict::new(), None).await.unwrap_err();
        assert!(e.0.contains("score"), "{e}");
    }
}
