//! Tracing and optional OpenTelemetry export.
//!
//! Every tool call runs inside a `mcp.tool.<name>` span carrying the MCP semantic
//! attributes `mcp.tool.name`, `mcp.tool.input_params_hash`, `mcp.tool.duration_ms` and
//! `mcp.tool.status` (ok / error).
//!
//! Logs go to stderr (stdout carries the stdio transport); the level is controlled by
//! `RUST_LOG` (default `warn`). Built with `--features observability`, spans are also
//! exported over OTLP/gRPC to `OTEL_EXPORTER_OTLP_ENDPOINT` (default
//! `http://localhost:4317`). Without the feature this is a no-op beyond local logging.

use std::time::Instant;

use serde_json::Value;
use tracing::Span;
use tracing_subscriber::layer::SubscriberExt;
use tracing_subscriber::util::SubscriberInitExt;
use tracing_subscriber::{EnvFilter, Layer};

use crate::util::py::Dict;

/// Whether OpenTelemetry export was compiled in.
pub fn is_otel_available() -> bool {
    cfg!(feature = "observability")
}

/// Install the global subscriber. Safe to call more than once (later calls are ignored).
pub fn setup_tracing(service_name: &str) {
    let filter = EnvFilter::try_from_default_env().unwrap_or_else(|_| EnvFilter::new("warn"));
    let fmt = tracing_subscriber::fmt::layer().with_writer(std::io::stderr).with_filter(filter);
    let registry = tracing_subscriber::registry().with(fmt);

    #[cfg(feature = "observability")]
    {
        if let Some(layer) = otel::layer(service_name) {
            let _ = registry.with(layer).try_init();
            return;
        }
    }
    let _ = service_name;
    let _ = registry.try_init();
}

/// Flush exported spans before exit (no-op without the `observability` feature).
pub fn shutdown_tracing() {
    #[cfg(feature = "observability")]
    otel::shutdown();
}

/// Short SHA-256 digest of the JSON-serialised parameters (sorted keys), "" when empty.
pub fn hash_params(params: &Dict) -> String {
    if params.is_empty() {
        return String::new();
    }
    fn sorted(v: &Value) -> Value {
        match v {
            Value::Object(o) => {
                let mut keys: Vec<&String> = o.keys().collect();
                keys.sort();
                Value::Object(keys.into_iter().map(|k| (k.clone(), sorted(&o[k]))).collect())
            }
            Value::Array(a) => Value::Array(a.iter().map(sorted).collect()),
            other => other.clone(),
        }
    }
    let raw = crate::util::py::json_dumps(&sorted(&Value::Object(params.clone())));
    crate::context::sha256_prefix(&raw, 16)
}

/// Open the span for a tool call.
pub fn tool_span(name: &str, params: &Dict) -> Span {
    tracing::info_span!(
        "mcp.tool",
        otel.name = %format!("mcp.tool.{name}"),
        mcp.tool.name = %name,
        mcp.tool.input_params_hash = %hash_params(params),
        mcp.tool.duration_ms = tracing::field::Empty,
        mcp.tool.status = tracing::field::Empty,
        otel.status_code = tracing::field::Empty,
    )
}

/// Record duration and status on a tool span.
pub fn record_outcome(span: &Span, started: Instant, ok: bool) {
    let ms = crate::util::py::round(started.elapsed().as_secs_f64() * 1000.0, 2);
    span.record("mcp.tool.duration_ms", ms);
    span.record("mcp.tool.status", if ok { "ok" } else { "error" });
    span.record("otel.status_code", if ok { "OK" } else { "ERROR" });
}

#[cfg(feature = "observability")]
mod otel {
    use std::sync::OnceLock;

    use opentelemetry::trace::TracerProvider as _;
    use opentelemetry_otlp::WithExportConfig;
    use opentelemetry_sdk::Resource;
    use opentelemetry_sdk::trace::SdkTracerProvider;

    static PROVIDER: OnceLock<SdkTracerProvider> = OnceLock::new();

    pub fn layer<S>(
        service_name: &str,
    ) -> Option<tracing_opentelemetry::OpenTelemetryLayer<S, opentelemetry_sdk::trace::Tracer>>
    where
        S: tracing::Subscriber + for<'span> tracing_subscriber::registry::LookupSpan<'span>,
    {
        let endpoint =
            std::env::var("OTEL_EXPORTER_OTLP_ENDPOINT").unwrap_or_else(|_| "http://localhost:4317".to_string());
        let exporter = opentelemetry_otlp::SpanExporter::builder().with_tonic().with_endpoint(endpoint).build().ok()?;
        let resource = Resource::builder()
            .with_service_name(service_name.to_string())
            .with_attribute(opentelemetry::KeyValue::new("service.version", crate::VERSION))
            .build();
        let provider = SdkTracerProvider::builder().with_resource(resource).with_batch_exporter(exporter).build();
        let tracer = provider.tracer(service_name.to_string());
        let _ = PROVIDER.set(provider);
        Some(tracing_opentelemetry::layer().with_tracer(tracer))
    }

    pub fn shutdown() {
        if let Some(p) = PROVIDER.get() {
            let _ = p.shutdown();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn noop_paths_do_not_panic() {
        setup_tracing("foldcopilot-test");
        setup_tracing("foldcopilot-test");
        let params = json!({"b": 1, "a": 2}).as_object().unwrap().clone();
        let span = tool_span("test_tool", &params);
        record_outcome(&span, Instant::now(), true);
        assert_eq!(hash_params(&params).len(), 16);
        assert_eq!(hash_params(&Dict::new()), "");
        // Same hash as Python: sha256(json.dumps({"a": 2, "b": 1}, sort_keys=True))[:16]
        assert_eq!(hash_params(&params), crate::context::sha256_prefix(r#"{"a": 2, "b": 1}"#, 16));
    }
}
