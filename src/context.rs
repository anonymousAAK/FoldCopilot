//! Shared runtime context: HTTP client, external endpoints, and the on-disk cache root.
//!
//! The original implementation hard-coded `~/.cache/foldcopilot` and the public API base
//! URLs. They are the defaults here too; tests point a [`Ctx`] at a mock server and a
//! temporary directory instead.

use std::path::{Path, PathBuf};
use std::time::Duration;

use anyhow::Result;
use serde_json::Value;
use sha2::{Digest, Sha256};

/// Base URLs of every external service FoldCopilot talks to.
#[derive(Debug, Clone)]
pub struct Endpoints {
    pub afdb_api: String,
    pub afdb_files: String,
    pub disprot_api: String,
    pub mobidb_api: String,
    pub foldseek_api: String,
    pub alphafill_api: String,
    pub tmalphafold_api: String,
    pub opm_api: String,
    pub nim_boltz2: String,
}

impl Default for Endpoints {
    fn default() -> Self {
        Self {
            afdb_api: "https://alphafold.ebi.ac.uk/api".into(),
            afdb_files: "https://alphafold.ebi.ac.uk/files".into(),
            disprot_api: "https://disprot.org/api".into(),
            mobidb_api: "https://mobidb.bio.unipd.it/api/download".into(),
            foldseek_api: "https://search.foldseek.com/api".into(),
            alphafill_api: "https://alphafill.eu/v1".into(),
            tmalphafold_api: "https://tmalphafold.ttk.hu/api".into(),
            opm_api: "https://opm.phar.umich.edu/api".into(),
            nim_boltz2: "https://health.api.nvidia.com/v1/biology/mit/boltz-2".into(),
        }
    }
}

impl Endpoints {
    /// Point every endpoint at one mock server (tests). Paths mirror the real services:
    /// `{base}/afdb/api`, `{base}/afdb/files`, `{base}/disprot`, ... .
    pub fn mock(base: &str) -> Self {
        Self {
            afdb_api: format!("{base}/afdb/api"),
            afdb_files: format!("{base}/afdb/files"),
            disprot_api: format!("{base}/disprot"),
            mobidb_api: format!("{base}/mobidb"),
            foldseek_api: format!("{base}/foldseek"),
            alphafill_api: format!("{base}/alphafill"),
            tmalphafold_api: format!("{base}/tmaf"),
            opm_api: format!("{base}/opm"),
            nim_boltz2: format!("{base}/nim"),
        }
    }
}

/// Runtime context passed to every client and tool.
#[derive(Debug, Clone)]
pub struct Ctx {
    pub http: reqwest::Client,
    /// Root of the on-disk cache (default `~/.cache/foldcopilot`).
    pub cache_root: PathBuf,
    pub endpoints: Endpoints,
    /// Foldseek poll interval in seconds (5 in production; tests shorten it).
    pub foldseek_poll_interval: f64,
}

impl Default for Ctx {
    fn default() -> Self {
        Self::new(default_cache_root(), Endpoints::default())
    }
}

/// `~/.cache/foldcopilot`.
pub fn default_cache_root() -> PathBuf {
    dirs::home_dir().unwrap_or_else(|| PathBuf::from(".")).join(".cache").join("foldcopilot")
}

impl Ctx {
    pub fn new(cache_root: PathBuf, endpoints: Endpoints) -> Self {
        let http = reqwest::Client::builder()
            .user_agent(concat!("foldcopilot/", env!("CARGO_PKG_VERSION")))
            .build()
            .expect("HTTP client");
        Self { http, cache_root, endpoints, foldseek_poll_interval: 5.0 }
    }

    /// Cache sub-directory, e.g. `cache_dir("afdb")`.
    pub fn cache_dir(&self, name: &str) -> PathBuf {
        self.cache_root.join(name)
    }

    /// Directory where prediction jobs are written (`~/.cache/foldcopilot/predictions`).
    pub fn prediction_dir(&self) -> PathBuf {
        self.cache_root.join("predictions")
    }

    /// GET `url` with the given timeout (seconds).
    pub async fn get(&self, url: &str, timeout_secs: u64) -> Result<HttpResponse> {
        self.send(self.http.get(url), url, timeout_secs).await
    }

    /// GET with extra headers.
    pub async fn get_with_headers(
        &self,
        url: &str,
        headers: &[(&str, &str)],
        timeout_secs: u64,
    ) -> Result<HttpResponse> {
        let mut rb = self.http.get(url);
        for (k, v) in headers {
            rb = rb.header(*k, *v);
        }
        self.send(rb, url, timeout_secs).await
    }

    /// GET with query parameters.
    pub async fn get_query(&self, url: &str, query: &[(&str, &str)], timeout_secs: u64) -> Result<HttpResponse> {
        self.send(self.http.get(url).query(query), url, timeout_secs).await
    }

    /// Send an arbitrary request builder (POST, multipart, ...).
    pub async fn send(&self, rb: reqwest::RequestBuilder, url: &str, timeout_secs: u64) -> Result<HttpResponse> {
        let resp = rb
            .timeout(Duration::from_secs(timeout_secs))
            .send()
            .await
            .map_err(|e| RequestError { message: request_error_message(&e), url: url.to_string() })?;
        let status = resp.status().as_u16();
        let reason = resp.status().canonical_reason().unwrap_or("").to_string();
        let final_url = resp.url().to_string();
        let text = resp
            .text()
            .await
            .map_err(|e| RequestError { message: request_error_message(&e), url: url.to_string() })?;
        Ok(HttpResponse { status, reason, url: final_url, text })
    }
}

fn request_error_message(e: &reqwest::Error) -> String {
    use std::error::Error as _;
    let mut msg = e.to_string();
    let mut src = e.source();
    while let Some(s) = src {
        msg = format!("{msg}: {s}");
        src = s.source();
    }
    msg
}

/// A fully-read HTTP response.
#[derive(Debug, Clone)]
pub struct HttpResponse {
    pub status: u16,
    pub reason: String,
    pub url: String,
    pub text: String,
}

impl HttpResponse {
    /// Equivalent of `httpx.Response.raise_for_status()` for 4xx/5xx responses.
    pub fn raise_for_status(&self) -> Result<()> {
        if self.status >= 400 {
            return Err(HttpStatusError { status: self.status, reason: self.reason.clone(), url: self.url.clone() }.into());
        }
        Ok(())
    }

    /// Parse the body as JSON.
    pub fn json(&self) -> Result<Value> {
        serde_json::from_str(&self.text).map_err(|e| anyhow::anyhow!("Invalid JSON response from {}: {e}", self.url))
    }
}

/// Non-2xx response. Display matches httpx's `HTTPStatusError` message.
#[derive(Debug, Clone)]
pub struct HttpStatusError {
    pub status: u16,
    pub reason: String,
    pub url: String,
}

impl std::fmt::Display for HttpStatusError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let kind = match self.status {
            400..=499 => "Client error",
            500..=599 => "Server error",
            _ => "Error",
        };
        write!(
            f,
            "{kind} '{} {}' for url '{}'\nFor more information check: https://developer.mozilla.org/en-US/docs/Web/HTTP/Status/{}",
            self.status, self.reason, self.url, self.status
        )
    }
}

impl std::error::Error for HttpStatusError {}

/// Transport-level failure (DNS, connect, timeout). Equivalent of `httpx.RequestError`.
#[derive(Debug, Clone)]
pub struct RequestError {
    pub message: String,
    pub url: String,
}

impl std::fmt::Display for RequestError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for RequestError {}

/// Hex SHA-256 of `s`, truncated to `n` characters.
pub fn sha256_prefix(s: &str, n: usize) -> String {
    let digest = hex::encode(Sha256::digest(s.as_bytes()));
    digest[..n.min(digest.len())].to_string()
}

/// Read a JSON cache file. Missing, unreadable, or `null` content is a cache miss.
pub fn read_cache(path: &Path) -> Option<Value> {
    let text = std::fs::read_to_string(path).ok()?;
    let v: Value = serde_json::from_str(&text).ok()?;
    if v.is_null() { None } else { Some(v) }
}

/// Write a JSON cache file (creating parent directories), compact like `json.dumps`.
pub fn write_cache(path: &Path, data: &Value) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    std::fs::write(path, crate::util::py::json_dumps(data))?;
    Ok(())
}

/// Write a JSON cache file pretty-printed (`json.dumps(indent=2)`).
pub fn write_cache_pretty(path: &Path, data: &Value) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    std::fs::write(path, crate::util::py::json_dumps_indent2(data))?;
    Ok(())
}

/// Expand a leading `~` to the home directory.
pub fn expand_tilde(p: &str) -> PathBuf {
    if p == "~" {
        return dirs::home_dir().unwrap_or_else(|| PathBuf::from(p));
    }
    if let Some(rest) = p.strip_prefix("~/") {
        if let Some(home) = dirs::home_dir() {
            return home.join(rest);
        }
    }
    PathBuf::from(p)
}
