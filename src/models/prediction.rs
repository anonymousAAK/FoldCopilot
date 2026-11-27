//! Data models for structure prediction jobs and reproducibility manifests.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};
use serde_json::Value;
use sha2::{Digest, Sha256};

use crate::util::py::Dict;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PredictionBackend {
    #[serde(rename = "boltz2")]
    Boltz2,
    #[serde(rename = "openfold3")]
    OpenFold3,
    #[serde(rename = "chai1")]
    Chai1,
    #[serde(rename = "protenix")]
    Protenix,
    /// BYO-weights only, non-commercial
    #[serde(rename = "alphafold3")]
    Af3,
    /// SandboxAQ, on top of OpenFold3
    #[serde(rename = "aqaffinity")]
    AqAffinity,
}

impl PredictionBackend {
    /// All backends in declaration order.
    pub const ALL: [PredictionBackend; 6] =
        [Self::Boltz2, Self::OpenFold3, Self::Chai1, Self::Protenix, Self::Af3, Self::AqAffinity];

    pub fn value(&self) -> &'static str {
        match self {
            Self::Boltz2 => "boltz2",
            Self::OpenFold3 => "openfold3",
            Self::Chai1 => "chai1",
            Self::Protenix => "protenix",
            Self::Af3 => "alphafold3",
            Self::AqAffinity => "aqaffinity",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|b| b.value() == s)
    }

    /// License routing table.
    pub fn license(&self) -> LicenseType {
        match self {
            Self::Af3 => LicenseType::NonCommercial, // CC-BY-NC-SA 4.0 + non-commercial weights
            _ => LicenseType::CommercialOk,          // MIT / Apache-2.0 / open
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LicenseType {
    CommercialOk,
    NonCommercial,
}

impl LicenseType {
    pub fn value(&self) -> &'static str {
        match self {
            Self::CommercialOk => "commercial_ok",
            Self::NonCommercial => "non_commercial",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum JobStatus {
    Pending,
    Running,
    Complete,
    Failed,
}

/// Input for a structure prediction job.
#[derive(Debug, Clone, PartialEq)]
pub struct PredictionInput {
    pub sequences: Vec<String>,
    pub backend: PredictionBackend,
    pub commercial_use: bool,
    /// Required for AF3
    pub af3_noncommercial_attestation: bool,
    pub recycling_steps: i64,
    pub sampling_steps: i64,
    pub diffusion_samples: i64,
    pub use_msa: bool,
    pub predict_affinity: bool,
}

impl PredictionInput {
    /// Input with defaults. Fails when `sequences` is empty (at least one is required).
    pub fn new(sequences: Vec<String>) -> anyhow::Result<Self> {
        if sequences.is_empty() {
            anyhow::bail!("sequences: List should have at least 1 item after validation, not 0");
        }
        Ok(Self {
            sequences,
            backend: PredictionBackend::Boltz2,
            commercial_use: false,
            af3_noncommercial_attestation: false,
            recycling_steps: 3,
            sampling_steps: 200,
            diffusion_samples: 1,
            use_msa: true,
            predict_affinity: false,
        })
    }
}

/// Ships with every prediction output. Ensures reproducibility.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReproducibilityManifest {
    pub backend: String,
    pub backend_version: Option<String>,
    pub weights_hash: Option<String>,
    pub training_data_source: Option<String>,
    pub input_sequence_hash: String,
    pub parameters: Dict,
    pub seed: Option<i64>,
    pub runtime_env: BTreeMap<String, String>,
    pub gpu_type: Option<String>,
    pub timestamp_utc: f64,
    pub foldcopilot_version: String,
}

/// Optional manifest fields for [`ReproducibilityManifest::create`].
#[derive(Debug, Clone, Default)]
pub struct ManifestExtras {
    pub backend_version: Option<String>,
    pub weights_hash: Option<String>,
    pub training_data_source: Option<String>,
    pub seed: Option<i64>,
    pub gpu_type: Option<String>,
}

impl ReproducibilityManifest {
    pub fn create(backend: &str, sequences: &[String], parameters: Dict, extras: ManifestExtras) -> Self {
        let mut sorted: Vec<&str> = sequences.iter().map(String::as_str).collect();
        sorted.sort();
        let seq_hash = hex::encode(Sha256::digest(sorted.join("|").as_bytes()));
        Self {
            backend: backend.to_string(),
            backend_version: extras.backend_version,
            weights_hash: extras.weights_hash,
            training_data_source: extras.training_data_source,
            input_sequence_hash: seq_hash,
            parameters,
            seed: extras.seed,
            runtime_env: runtime_env(),
            gpu_type: extras.gpu_type,
            timestamp_utc: now_ts(),
            foldcopilot_version: env!("CARGO_PKG_VERSION").to_string(),
        }
    }

    /// `model_dump_json(indent=2)`.
    pub fn to_json_pretty(&self) -> String {
        serde_json::to_string_pretty(self).unwrap_or_default()
    }
}

/// Seconds since the Unix epoch as a float (`time.time()`).
pub fn now_ts() -> f64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs_f64()).unwrap_or(0.0)
}

/// Runtime environment recorded in manifests: the Python interpreter the backend CLIs
/// run under, the OS/kernel platform string, and the CPU architecture.
pub fn runtime_env() -> BTreeMap<String, String> {
    static ENV: OnceLock<BTreeMap<String, String>> = OnceLock::new();
    ENV.get_or_init(|| {
        let python_version = ["python3", "python"]
            .iter()
            .find_map(|exe| {
                let out = std::process::Command::new(exe).arg("--version").output().ok()?;
                let s = String::from_utf8_lossy(if out.stdout.is_empty() { &out.stderr } else { &out.stdout })
                    .trim()
                    .trim_start_matches("Python ")
                    .to_string();
                (out.status.success() && !s.is_empty()).then_some(s)
            })
            .unwrap_or_else(|| "unavailable".into());
        let release = std::fs::read_to_string("/proc/sys/kernel/osrelease").map(|s| s.trim().to_string()).ok();
        let os = match std::env::consts::OS {
            "linux" => "Linux",
            "macos" => "macOS",
            "windows" => "Windows",
            other => other,
        };
        let platform = match release {
            Some(r) => format!("{os}-{r}-{}", std::env::consts::ARCH),
            None => format!("{os}-{}", std::env::consts::ARCH),
        };
        BTreeMap::from([
            ("architecture".to_string(), std::env::consts::ARCH.to_string()),
            ("platform".to_string(), platform),
            ("python_version".to_string(), python_version),
            ("runtime".to_string(), format!("foldcopilot-rust {}", env!("CARGO_PKG_VERSION"))),
        ])
    })
    .clone()
}

/// Result of a structure prediction job.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PredictionResult {
    pub job_id: String,
    pub status: JobStatus,
    pub backend: String,
    pub sequences: Vec<String>,
    pub output_pdb_path: Option<String>,
    pub output_cif_path: Option<String>,
    pub confidence_json_path: Option<String>,
    pub mean_plddt: Option<f64>,
    pub per_chain_plddt: Option<BTreeMap<String, f64>>,
    pub predicted_tm_score: Option<f64>,
    /// Boltz-2 affinity
    pub predicted_affinity: Option<f64>,
    pub manifest: Option<ReproducibilityManifest>,
    pub error_message: Option<String>,
    pub elapsed_seconds: Option<f64>,
}

impl PredictionResult {
    /// A FAILED result with the given message.
    pub fn failed(job_id: &str, backend: &str, sequences: &[String], error: String, elapsed: Option<f64>) -> Self {
        Self {
            job_id: job_id.to_string(),
            status: JobStatus::Failed,
            backend: backend.to_string(),
            sequences: sequences.to_vec(),
            output_pdb_path: None,
            output_cif_path: None,
            confidence_json_path: None,
            mean_plddt: None,
            per_chain_plddt: None,
            predicted_tm_score: None,
            predicted_affinity: None,
            manifest: None,
            error_message: Some(error),
            elapsed_seconds: elapsed,
        }
    }

    /// `model_dump()`.
    pub fn to_value(&self) -> Value {
        serde_json::to_value(self).unwrap_or(Value::Null)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(v: &[&str]) -> Vec<String> {
        v.iter().map(|x| x.to_string()).collect()
    }

    #[test]
    fn licenses() {
        for b in [
            PredictionBackend::Boltz2,
            PredictionBackend::OpenFold3,
            PredictionBackend::Chai1,
            PredictionBackend::AqAffinity,
            PredictionBackend::Protenix,
        ] {
            assert_eq!(b.license(), LicenseType::CommercialOk);
        }
        assert_eq!(PredictionBackend::Af3.license(), LicenseType::NonCommercial);
        assert_eq!(PredictionBackend::ALL.len(), 6);
        assert_eq!(PredictionBackend::Protenix.value(), "protenix");
    }

    #[test]
    fn manifest() {
        let m = ReproducibilityManifest::create(
            "boltz2",
            &s(&["MKFL", "GHIJ"]),
            serde_json::json!({"recycling_steps": 3, "sampling_steps": 200}).as_object().unwrap().clone(),
            ManifestExtras { backend_version: Some("2.0.0".into()), seed: Some(42), ..Default::default() },
        );
        assert_eq!(m.backend, "boltz2");
        assert_eq!(m.backend_version.as_deref(), Some("2.0.0"));
        assert_eq!(m.seed, Some(42));
        assert!(!m.input_sequence_hash.is_empty());
        assert!(!m.runtime_env["python_version"].is_empty());
        assert!(m.timestamp_utc > 0.0);
        assert!(m.training_data_source.is_none());

        let a = ReproducibilityManifest::create("boltz2", &s(&["MKFL", "GHIJ"]), Dict::new(), Default::default());
        let b = ReproducibilityManifest::create("boltz2", &s(&["GHIJ", "MKFL"]), Dict::new(), Default::default());
        assert_eq!(a.input_sequence_hash, b.input_sequence_hash);
        let c = ReproducibilityManifest::create("boltz2", &s(&["GHIJ"]), Dict::new(), Default::default());
        assert_ne!(a.input_sequence_hash, c.input_sequence_hash);
        // Same hash as hashlib.sha256("GHIJ|MKFL".encode())
        assert_eq!(a.input_sequence_hash, hex::encode(Sha256::digest(b"GHIJ|MKFL")));
        let parsed: Value = serde_json::from_str(&a.to_json_pretty()).unwrap();
        assert_eq!(parsed["backend"], "boltz2");
    }

    #[test]
    fn input_defaults() {
        let inp = PredictionInput::new(s(&["MKFL"])).unwrap();
        assert_eq!(inp.backend, PredictionBackend::Boltz2);
        assert_eq!(inp.recycling_steps, 3);
        assert_eq!(inp.sampling_steps, 200);
        assert!(inp.use_msa);
        assert!(!inp.predict_affinity);
        assert!(PredictionInput::new(vec![]).is_err());
    }
}
