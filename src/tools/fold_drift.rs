//! Fold-drift tracker (port of `tools/fold_drift.py`).
use std::path::Path;
use std::process::Command;

use anyhow::{Result, anyhow};
use serde_json::{Map, Value, json};
use walkdir::WalkDir;

use crate::context::{Ctx, expand_tilde};
use crate::util::py::{self, Dict};

const MANIFEST_FILE: &str = "reproducibility_manifest.json";

/// (key in the output, distribution name used by importlib.metadata).
const BACKEND_DISTRIBUTIONS: [(&str, &str); 3] = [
    ("boltz2", "boltz"),
    ("openfold3", "openfold3"),
    ("chai1", "chai-lab"),
];

/// Prints `{"boltz2": <version or null>, ...}`, the same lookups the Python implementation made.
const VERSION_PROBE: &str = r#"import importlib.metadata, json
pkgs = {"boltz2": "boltz", "openfold3": "openfold3", "chai1": "chai-lab"}
out = {}
for key, pkg in pkgs.items():
    try:
        out[key] = importlib.metadata.version(pkg)
    except Exception:
        out[key] = None
print(json.dumps(out))
"#;

/// Installed versions of boltz2 ("boltz"), openfold3 ("openfold3"), chai1 ("chai-lab"); null if absent.
///
/// One interpreter run (`python3`, then `python`). Any failure leaves every version null.
pub fn get_current_backend_versions() -> Dict {
    let probed = probe_backend_versions();
    let mut versions = Dict::new();
    for (key, _) in BACKEND_DISTRIBUTIONS {
        let version = probed
            .as_ref()
            .and_then(|p| py::get(p, key))
            .and_then(Value::as_str)
            .map(|s| Value::String(s.to_string()))
            .unwrap_or(Value::Null);
        versions.insert(key.to_string(), version);
    }
    versions
}

fn probe_backend_versions() -> Option<Value> {
    for interpreter in ["python3", "python"] {
        match Command::new(interpreter)
            .args(["-P", "-c", VERSION_PROBE])
            .output()
        {
            Ok(output) => {
                if !output.status.success() {
                    return None;
                }
                let stdout = String::from_utf8_lossy(&output.stdout);
                return serde_json::from_str(stdout.trim()).ok();
            }
            // Interpreter not on PATH: try the next name.
            Err(_) => continue,
        }
    }
    None
}

/// Every `reproducibility_manifest.json` under `scan_dir`, each with `_manifest_path` and
/// `_prediction_dir` added. Unreadable, invalid or non-object files are skipped.
fn scan_manifests(scan_dir: &Path) -> Vec<Value> {
    if !scan_dir.is_dir() {
        return Vec::new();
    }
    let mut manifests = Vec::new();
    for entry in WalkDir::new(scan_dir)
        .sort_by_file_name()
        .into_iter()
        .filter_map(Result::ok)
    {
        if !entry.file_type().is_file() || entry.file_name().to_str() != Some(MANIFEST_FILE) {
            continue;
        }
        let path = entry.path();
        let Ok(text) = std::fs::read_to_string(path) else {
            continue;
        };
        let Ok(Value::Object(mut data)) = serde_json::from_str::<Value>(&text) else {
            continue;
        };
        data.insert("_manifest_path".into(), json!(path.display().to_string()));
        let parent = path
            .parent()
            .map(|p| p.display().to_string())
            .unwrap_or_default();
        data.insert("_prediction_dir".into(), json!(parent));
        manifests.push(Value::Object(data));
    }
    manifests
}

/// Scan `prediction_dir` (default ctx.prediction_dir(); leading `~` expanded) for manifests.
pub fn check_fold_drift(ctx: &Ctx, prediction_dir: Option<&str>) -> Result<Value> {
    let scan_dir = match prediction_dir.filter(|p| !p.is_empty()) {
        Some(dir) => expand_tilde(dir),
        None => ctx.prediction_dir(),
    };
    let manifests = scan_manifests(&scan_dir);
    if manifests.is_empty() {
        return Ok(json!({
            "status": "no_predictions",
            "message": "No stored predictions found.",
            "predictions_scanned": 0,
        }));
    }
    let current_versions = get_current_backend_versions();
    Ok(fold_drift_report(&manifests, &current_versions))
}

/// Compare each scanned manifest against the installed versions.
fn fold_drift_report(manifests: &[Value], current_versions: &Dict) -> Value {
    let mut drifted = Vec::new();
    let mut stable = Vec::new();
    let mut unknown = Vec::new();

    for m in manifests {
        let backend = m
            .get("backend")
            .cloned()
            .unwrap_or_else(|| json!("unknown"));
        let stored = py::get(m, "backend_version");
        let current = installed_version(current_versions, &backend);

        let mut entry = Map::new();
        entry.insert("backend".into(), backend.clone());
        entry.insert(
            "stored_version".into(),
            stored.cloned().unwrap_or(Value::Null),
        );
        entry.insert(
            "current_version".into(),
            current.clone().map(Value::String).unwrap_or(Value::Null),
        );
        entry.insert(
            "input_sequence_hash".into(),
            m.get("input_sequence_hash")
                .cloned()
                .unwrap_or_else(|| json!("")),
        );
        entry.insert(
            "timestamp_utc".into(),
            m.get("timestamp_utc").cloned().unwrap_or_else(|| json!(0)),
        );
        entry.insert(
            "prediction_dir".into(),
            m.get("_prediction_dir")
                .cloned()
                .unwrap_or_else(|| json!("")),
        );

        match (stored, current) {
            (Some(stored), Some(current)) => {
                if *stored != Value::String(current.clone()) {
                    entry.insert("drift_status".into(), json!("drifted"));
                    entry.insert(
                        "message".into(),
                        json!(format!(
                            "{} updated: {} \u{2192} {}. Re-running may produce different results.",
                            py::py_str(&backend),
                            py::py_str(stored),
                            current
                        )),
                    );
                    drifted.push(Value::Object(entry));
                } else {
                    entry.insert("drift_status".into(), json!("stable"));
                    stable.push(Value::Object(entry));
                }
            }
            _ => {
                entry.insert("drift_status".into(), json!("unknown"));
                unknown.push(Value::Object(entry));
            }
        }
    }

    let recommendation = if drifted.is_empty() {
        "All predictions are consistent with installed backends.".to_string()
    } else {
        format!(
            "{} prediction(s) may produce different results with current backend versions. \
             Consider re-running for reproducibility.",
            drifted.len()
        )
    };

    json!({
        "status": if drifted.is_empty() { "stable" } else { "drift_detected" },
        "predictions_scanned": manifests.len(),
        "drifted": drifted,
        "stable_count": stable.len(),
        "unknown_count": unknown.len(),
        "current_backend_versions": current_versions,
        "recommendation": recommendation,
    })
}

/// `current_versions.get(backend)` as a string; None when the backend is unknown or not installed.
fn installed_version(versions: &Dict, backend: &Value) -> Option<String> {
    backend
        .as_str()
        .and_then(|b| versions.get(b))
        .and_then(Value::as_str)
        .map(str::to_string)
}

/// Check a single prediction's reproducibility manifest for drift.
pub fn check_prediction_drift(manifest_path: &str) -> Result<Value> {
    let path = expand_tilde(manifest_path);
    if !path.exists() {
        return Ok(json!({"error": format!("Manifest not found: {manifest_path}")}));
    }
    let text = std::fs::read_to_string(&path)?;
    let manifest: Value = match serde_json::from_str(&text) {
        Ok(v) => v,
        Err(_) => {
            return Ok(json!({"error": format!("Invalid JSON in manifest: {manifest_path}")}));
        }
    };
    if !manifest.is_object() {
        return Err(anyhow!("Manifest is not a JSON object: {manifest_path}"));
    }
    Ok(manifest_drift(&manifest, &get_current_backend_versions()))
}

/// Drift status of one manifest against the given installed versions.
fn manifest_drift(manifest: &Value, current_versions: &Dict) -> Value {
    let backend = manifest
        .get("backend")
        .cloned()
        .unwrap_or_else(|| json!("unknown"));
    let Some(stored) = py::get(manifest, "backend_version") else {
        return json!({"drift_status": "unknown", "reason": "No version recorded in manifest."});
    };
    let Some(current) = installed_version(current_versions, &backend) else {
        return json!({
            "drift_status": "unknown",
            "reason": format!("{} not currently installed.", py::py_str(&backend)),
        });
    };

    if *stored != Value::String(current.clone()) {
        return json!({
            "drift_status": "drifted",
            "backend": backend,
            "stored_version": stored,
            "current_version": current,
            "weights_hash": manifest.get("weights_hash").cloned().unwrap_or(Value::Null),
            "recommendation": "Re-run prediction with current version for reproducibility.",
        });
    }

    json!({
        "drift_status": "stable",
        "backend": backend,
        "version": stored,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn versions(boltz2: Option<&str>, openfold3: Option<&str>, chai1: Option<&str>) -> Dict {
        let mut d = Dict::new();
        for (k, v) in [
            ("boltz2", boltz2),
            ("openfold3", openfold3),
            ("chai1", chai1),
        ] {
            d.insert(k.to_string(), v.map(|s| json!(s)).unwrap_or(Value::Null));
        }
        d
    }

    fn write_manifest(dir: &Path, manifest: &Value) {
        std::fs::create_dir_all(dir).unwrap();
        std::fs::write(dir.join(MANIFEST_FILE), manifest.to_string()).unwrap();
    }

    fn ctx_for(tmp: &tempfile::TempDir) -> Ctx {
        Ctx::new(
            tmp.path().to_path_buf(),
            crate::context::Endpoints::default(),
        )
    }

    #[test]
    fn backend_versions_have_fixed_keys() {
        let v = get_current_backend_versions();
        let keys: Vec<&str> = v.keys().map(String::as_str).collect();
        assert_eq!(keys, ["boltz2", "openfold3", "chai1"]);
        for value in v.values() {
            assert!(value.is_null() || value.is_string());
        }
    }

    #[test]
    fn no_predictions() {
        let tmp = tempfile::tempdir().unwrap();
        let result = check_fold_drift(&ctx_for(&tmp), Some(tmp.path().to_str().unwrap())).unwrap();
        assert_eq!(result["status"], "no_predictions");
        assert_eq!(result["predictions_scanned"], 0);
        assert_eq!(result["message"], "No stored predictions found.");
    }

    #[test]
    fn missing_prediction_dir_is_no_predictions() {
        let tmp = tempfile::tempdir().unwrap();
        let missing = tmp.path().join("does-not-exist");
        let result = check_fold_drift(&ctx_for(&tmp), Some(missing.to_str().unwrap())).unwrap();
        assert_eq!(result["status"], "no_predictions");
    }

    #[test]
    fn finds_manifests() {
        let tmp = tempfile::tempdir().unwrap();
        let manifest = json!({
            "backend": "boltz2",
            "backend_version": "2.0.0",
            "input_sequence_hash": "abc123",
            "timestamp_utc": 1700000000,
        });
        write_manifest(&tmp.path().join("boltz_abc123").join("output"), &manifest);
        let result = check_fold_drift(&ctx_for(&tmp), Some(tmp.path().to_str().unwrap())).unwrap();
        assert_eq!(result["predictions_scanned"], 1);
    }

    #[test]
    fn detects_drift_scans_old_version() {
        // Whatever is installed on the host, the single manifest lands in exactly one bucket.
        let tmp = tempfile::tempdir().unwrap();
        let manifest = json!({
            "backend": "boltz2",
            "backend_version": "0.0.0-definitely-old",
            "input_sequence_hash": "abc",
            "timestamp_utc": 1700000000,
        });
        write_manifest(&tmp.path().join("pred1").join("output"), &manifest);
        let result = check_fold_drift(&ctx_for(&tmp), Some(tmp.path().to_str().unwrap())).unwrap();
        assert_eq!(result["predictions_scanned"], 1);
        let drifted = result["drifted"].as_array().unwrap().len() as i64;
        let stable = result["stable_count"].as_i64().unwrap();
        let unknown = result["unknown_count"].as_i64().unwrap();
        assert_eq!(drifted + stable + unknown, 1);
    }

    #[test]
    fn invalid_and_non_object_manifests_are_skipped() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::create_dir_all(tmp.path().join("bad")).unwrap();
        std::fs::write(tmp.path().join("bad").join(MANIFEST_FILE), "{not json").unwrap();
        std::fs::create_dir_all(tmp.path().join("list")).unwrap();
        std::fs::write(tmp.path().join("list").join(MANIFEST_FILE), "[1, 2]").unwrap();
        write_manifest(
            &tmp.path().join("good"),
            &json!({"backend": "chai1", "backend_version": "1"}),
        );

        let manifests = scan_manifests(tmp.path());
        assert_eq!(manifests.len(), 1);
        assert_eq!(manifests[0]["backend"], "chai1");
    }

    #[test]
    fn scan_adds_path_fields_and_sorts_by_name() {
        let tmp = tempfile::tempdir().unwrap();
        write_manifest(&tmp.path().join("b"), &json!({"backend": "b"}));
        write_manifest(&tmp.path().join("a"), &json!({"backend": "a"}));
        let manifests = scan_manifests(tmp.path());
        let backends: Vec<&str> = manifests
            .iter()
            .map(|m| m["backend"].as_str().unwrap())
            .collect();
        assert_eq!(backends, ["a", "b"]);
        assert!(
            manifests[0]["_manifest_path"]
                .as_str()
                .unwrap()
                .ends_with(MANIFEST_FILE)
        );
        assert!(
            manifests[0]["_prediction_dir"]
                .as_str()
                .unwrap()
                .ends_with("a")
        );
    }

    #[test]
    fn detects_drift_with_injected_versions() {
        let manifests = vec![
            json!({"backend": "boltz2", "backend_version": "1.0.0", "_prediction_dir": "/p1"}),
            json!({"backend": "boltz2", "backend_version": "2.0.0", "_prediction_dir": "/p2"}),
            json!({"backend": "openfold3", "backend_version": "0.3", "_prediction_dir": "/p3"}),
            json!({"backend": "chai1", "backend_version": "0.6", "_prediction_dir": "/p4"}),
            json!({"backend": "boltz2", "_prediction_dir": "/p5"}),
        ];
        let current = versions(Some("2.0.0"), None, Some("0.7"));
        let result = fold_drift_report(&manifests, &current);

        assert_eq!(result["status"], "drift_detected");
        assert_eq!(result["predictions_scanned"], 5);
        let drifted = result["drifted"].as_array().unwrap();
        assert_eq!(drifted.len(), 2);
        assert_eq!(drifted[0]["drift_status"], "drifted");
        assert_eq!(
            drifted[0]["message"],
            "boltz2 updated: 1.0.0 \u{2192} 2.0.0. Re-running may produce different results."
        );
        assert_eq!(drifted[1]["backend"], "chai1");
        assert_eq!(result["stable_count"], 1);
        assert_eq!(result["unknown_count"], 2);
        assert_eq!(
            result["recommendation"],
            "2 prediction(s) may produce different results with current backend versions. Consider re-running for reproducibility."
        );
        assert_eq!(result["current_backend_versions"]["chai1"], "0.7");
        assert!(result["current_backend_versions"]["openfold3"].is_null());
    }

    #[test]
    fn stable_when_all_match() {
        let manifests = vec![json!({"backend": "boltz2", "backend_version": "2.0.0"})];
        let result = fold_drift_report(&manifests, &versions(Some("2.0.0"), None, None));
        assert_eq!(result["status"], "stable");
        assert_eq!(result["stable_count"], 1);
        assert_eq!(result["drifted"], json!([]));
        assert_eq!(
            result["recommendation"],
            "All predictions are consistent with installed backends."
        );
    }

    #[test]
    fn entry_defaults_and_key_order() {
        let manifests = vec![json!({"backend_version": "1"})];
        let result = fold_drift_report(&manifests, &versions(None, None, None));
        assert_eq!(result["unknown_count"], 1);
        let keys: Vec<&str> = result
            .as_object()
            .unwrap()
            .keys()
            .map(String::as_str)
            .collect();
        assert_eq!(
            keys,
            [
                "status",
                "predictions_scanned",
                "drifted",
                "stable_count",
                "unknown_count",
                "current_backend_versions",
                "recommendation",
            ]
        );
    }

    #[test]
    fn check_fold_drift_default_dir_is_cache_predictions() {
        let tmp = tempfile::tempdir().unwrap();
        let ctx = ctx_for(&tmp);
        // Without an argument the scan uses ctx.prediction_dir(), which is empty here.
        let result = check_fold_drift(&ctx, None).unwrap();
        assert_eq!(result["status"], "no_predictions");
        write_manifest(
            &ctx.prediction_dir().join("p1"),
            &json!({"backend": "boltz2"}),
        );
        let result = check_fold_drift(&ctx, Some("")).unwrap();
        assert_eq!(result["predictions_scanned"], 1);
    }

    #[test]
    fn prediction_drift_missing_manifest() {
        let result = check_prediction_drift("/nonexistent/path/manifest.json").unwrap();
        assert!(result.get("error").is_some());
        assert_eq!(
            result["error"],
            "Manifest not found: /nonexistent/path/manifest.json"
        );
    }

    #[test]
    fn prediction_drift_invalid_json() {
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join(MANIFEST_FILE);
        std::fs::write(&path, "{oops").unwrap();
        let result = check_prediction_drift(path.to_str().unwrap()).unwrap();
        assert!(
            result["error"]
                .as_str()
                .unwrap()
                .starts_with("Invalid JSON in manifest: ")
        );
    }

    #[test]
    fn prediction_drift_valid_manifest() {
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join(MANIFEST_FILE);
        std::fs::write(
            &path,
            json!({"backend": "boltz2", "backend_version": "2.0.0", "weights_hash": "abc123"})
                .to_string(),
        )
        .unwrap();
        let result = check_prediction_drift(path.to_str().unwrap()).unwrap();
        assert!(result.get("drift_status").is_some());
    }

    #[test]
    fn prediction_drift_no_version_is_unknown() {
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join(MANIFEST_FILE);
        std::fs::write(&path, json!({"backend": "boltz2"}).to_string()).unwrap();
        let result = check_prediction_drift(path.to_str().unwrap()).unwrap();
        assert_eq!(result["drift_status"], "unknown");
        assert_eq!(result["reason"], "No version recorded in manifest.");
    }

    #[test]
    fn single_manifest_drift_statuses() {
        let installed = versions(Some("2.0.0"), None, None);

        let drifted = manifest_drift(
            &json!({"backend": "boltz2", "backend_version": "1.0.0", "weights_hash": "w"}),
            &installed,
        );
        assert_eq!(drifted["drift_status"], "drifted");
        assert_eq!(drifted["backend"], "boltz2");
        assert_eq!(drifted["stored_version"], "1.0.0");
        assert_eq!(drifted["current_version"], "2.0.0");
        assert_eq!(drifted["weights_hash"], "w");
        assert_eq!(
            drifted["recommendation"],
            "Re-run prediction with current version for reproducibility."
        );

        let stable = manifest_drift(
            &json!({"backend": "boltz2", "backend_version": "2.0.0"}),
            &installed,
        );
        assert_eq!(
            stable,
            json!({"drift_status": "stable", "backend": "boltz2", "version": "2.0.0"})
        );

        let not_installed = manifest_drift(
            &json!({"backend": "openfold3", "backend_version": "0.1"}),
            &installed,
        );
        assert_eq!(not_installed["drift_status"], "unknown");
        assert_eq!(
            not_installed["reason"],
            "openfold3 not currently installed."
        );

        let missing_backend = manifest_drift(&json!({"backend_version": "0.1"}), &installed);
        assert_eq!(
            missing_backend["reason"],
            "unknown not currently installed."
        );
    }
}
