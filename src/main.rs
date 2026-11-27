//! `foldcopilot` — run the FoldCopilot MCP server.
//!
//! ```text
//! foldcopilot                                  # stdio transport (default)
//! foldcopilot --transport http [--host 127.0.0.1] [--port 8000] [--path /mcp]
//! ```

use std::process::ExitCode;

use foldcopilot::server::FoldCopilotServer;
use rmcp::ServiceExt;

const USAGE: &str = "\
FoldCopilot — confidence-aware interpretation copilot for protein structure predictions (MCP server)

Usage: foldcopilot [OPTIONS]

Options:
  --transport <stdio|http>  Transport to serve (default: stdio; env FOLDCOPILOT_TRANSPORT)
  --host <HOST>             HTTP bind host (default: 127.0.0.1; env FOLDCOPILOT_HOST)
  --port <PORT>             HTTP bind port (default: 8000; env FOLDCOPILOT_PORT)
  --path <PATH>             HTTP endpoint path (default: /mcp)
  -V, --version             Print version
  -h, --help                Print help

Environment:
  RUST_LOG                     Log level for stderr logging (default: warn)
  OTEL_EXPORTER_OTLP_ENDPOINT  OTLP endpoint when built with --features observability
  NVIDIA_API_KEY               Optional NVIDIA NIM key for cloud Boltz-2 inference";

struct Options {
    transport: String,
    host: String,
    port: u16,
    path: String,
}

fn parse_args() -> Result<Option<Options>, String> {
    let env = |k: &str, d: &str| std::env::var(k).unwrap_or_else(|_| d.to_string());
    let mut opts = Options {
        transport: env("FOLDCOPILOT_TRANSPORT", "stdio"),
        host: env("FOLDCOPILOT_HOST", "127.0.0.1"),
        port: env("FOLDCOPILOT_PORT", "8000").parse().map_err(|_| "invalid FOLDCOPILOT_PORT".to_string())?,
        path: "/mcp".into(),
    };
    let mut it = std::env::args().skip(1);
    while let Some(arg) = it.next() {
        let (flag, inline) = match arg.split_once('=') {
            Some((f, v)) if f.starts_with("--") => (f.to_string(), Some(v.to_string())),
            _ => (arg.clone(), None),
        };
        let mut value = |name: &str| inline.clone().or_else(|| it.next()).ok_or(format!("{name} requires a value"));
        match flag.as_str() {
            "-h" | "--help" => {
                println!("{USAGE}");
                return Ok(None);
            }
            "-V" | "--version" => {
                println!("foldcopilot {}", foldcopilot::VERSION);
                return Ok(None);
            }
            "--transport" => opts.transport = value("--transport")?,
            "--host" => opts.host = value("--host")?,
            "--port" => opts.port = value("--port")?.parse().map_err(|_| "invalid --port".to_string())?,
            "--path" => opts.path = value("--path")?,
            other => return Err(format!("unknown argument: {other}\n\n{USAGE}")),
        }
    }
    opts.transport = match opts.transport.as_str() {
        "stdio" => "stdio".into(),
        "http" | "streamable-http" => "http".into(),
        other => return Err(format!("unknown transport: {other} (expected stdio or http)")),
    };
    Ok(Some(opts))
}

async fn serve_stdio() -> anyhow::Result<()> {
    let service = FoldCopilotServer::default().serve(rmcp::transport::stdio()).await?;
    service.waiting().await?;
    Ok(())
}

async fn serve_http(opts: &Options) -> anyhow::Result<()> {
    use rmcp::transport::streamable_http_server::{
        StreamableHttpServerConfig, StreamableHttpService, session::local::LocalSessionManager,
    };
    let service = StreamableHttpService::new(
        || Ok(FoldCopilotServer::default()),
        LocalSessionManager::default().into(),
        StreamableHttpServerConfig::default(),
    );
    let router = axum::Router::new().nest_service(&opts.path, service);
    let listener = tokio::net::TcpListener::bind((opts.host.as_str(), opts.port)).await?;
    tracing::warn!("FoldCopilot serving streamable HTTP on http://{}{}", listener.local_addr()?, opts.path);
    axum::serve(listener, router)
        .with_graceful_shutdown(async {
            let _ = tokio::signal::ctrl_c().await;
        })
        .await?;
    Ok(())
}

#[tokio::main]
async fn main() -> ExitCode {
    let opts = match parse_args() {
        Ok(Some(o)) => o,
        Ok(None) => return ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::from(2);
        }
    };
    foldcopilot::observability::setup_tracing("foldcopilot");
    let result = if opts.transport == "http" { serve_http(&opts).await } else { serve_stdio().await };
    foldcopilot::observability::shutdown_tracing();
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("foldcopilot: {e:#}");
            ExitCode::FAILURE
        }
    }
}
