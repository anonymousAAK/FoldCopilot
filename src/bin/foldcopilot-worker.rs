//! `foldcopilot-worker` — GPU-side Boltz-2 HTTP worker (see `foldcopilot::worker`).
//!
//! ```text
//! foldcopilot-worker [--host 0.0.0.0] [--port 8000]
//! ```
//! Environment: `WORKER_HOST`, `WORKER_PORT`, `WORKER_CACHE_DIR`, `WORKER_MAX_CONCURRENT`,
//! `WORKER_TIMEOUT_SECS`, `BOLTZ_BIN`.

use std::time::Duration;

use foldcopilot::worker::{WorkerConfig, router};

#[tokio::main]
async fn main() -> anyhow::Result<()> {
    foldcopilot::observability::setup_tracing("foldcopilot-worker");
    let mut host = std::env::var("WORKER_HOST").unwrap_or_else(|_| "0.0.0.0".into());
    let mut port: u16 = std::env::var("WORKER_PORT").ok().and_then(|p| p.parse().ok()).unwrap_or(8000);
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--host" => host = args.next().ok_or_else(|| anyhow::anyhow!("--host requires a value"))?,
            "--port" => port = args.next().ok_or_else(|| anyhow::anyhow!("--port requires a value"))?.parse()?,
            "-V" | "--version" => {
                println!("foldcopilot-worker {}", foldcopilot::VERSION);
                return Ok(());
            }
            "-h" | "--help" => {
                println!(
                    "Usage: foldcopilot-worker [--host HOST] [--port PORT]\nServes POST /predict, GET /health, GET /ping."
                );
                return Ok(());
            }
            other => anyhow::bail!("unknown argument: {other}"),
        }
    }

    let mut config = WorkerConfig::default();
    if let Ok(b) = std::env::var("BOLTZ_BIN") {
        config.boltz = b;
    }
    if let Some(n) = std::env::var("WORKER_MAX_CONCURRENT").ok().and_then(|v| v.parse().ok()) {
        config.max_concurrent = n;
    }
    if let Some(s) = std::env::var("WORKER_TIMEOUT_SECS").ok().and_then(|v| v.parse().ok()) {
        config.timeout = Duration::from_secs(s);
    }

    let listener = tokio::net::TcpListener::bind((host.as_str(), port)).await?;
    tracing::warn!("foldcopilot-worker listening on http://{}", listener.local_addr()?);
    axum::serve(listener, router(config))
        .with_graceful_shutdown(async {
            let _ = tokio::signal::ctrl_c().await;
        })
        .await?;
    Ok(())
}
