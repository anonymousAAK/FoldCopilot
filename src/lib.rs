//! FoldCopilot — confidence-aware interpretation copilot for protein structure predictions.
//!
//! An MCP server exposing AlphaFold DB lookup, confidence interpretation with IDR
//! cross-checking, Foldseek structural search, local structure prediction backends,
//! cross-model ensemble comparison, annotations, therapeutic vertical packs, education
//! mode, benchmarking, notebook export and fold-drift tracking.

pub mod clients;
pub mod context;
pub mod models;
pub mod observability;
pub mod server;
pub mod tools;
pub mod util;
pub mod worker;

pub use context::Ctx;

/// Crate version (also reported by the `health` tool).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
