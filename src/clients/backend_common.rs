//! Helpers shared by the local prediction backends (boltz2, chai1, openfold3, protenix).
use std::path::{Path, PathBuf};
use std::process::Stdio;

use anyhow::{Result, bail};
use serde_json::{Value, json};

use crate::models::prediction::{JobStatus, PredictionResult, ReproducibilityManifest};
use crate::util::py::{self, Dict};
use crate::util::stats;

/// Path of an executable on PATH (`shutil.which`).
pub fn which(name: &str) -> Option<String> {
    ::which::which(name).ok().map(|p| p.to_string_lossy().into_owned())
}

/// A Python interpreter on PATH (`python3`, then `python`).
pub fn python_exe() -> Option<String> {
    ["python3", "python"].into_iter().find_map(which)
}

/// Whether `module` is importable by the Python interpreter on PATH.
pub fn python_module_available(module: &str) -> bool {
    let Some(py) = python_exe() else {
        return false;
    };
    let code = format!("import importlib.util,sys; sys.exit(0 if importlib.util.find_spec('{module}') else 1)");
    std::process::Command::new(py)
        .arg("-c")
        .arg(code)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
}

/// Whether a CUDA/ROCm GPU is available (replacement for `torch.cuda.is_available()`).
pub fn check_gpu() -> bool {
    if let Ok(out) = std::process::Command::new("nvidia-smi").arg("-L").output() {
        if out.status.success() && !out.stdout.is_empty() {
            return true;
        }
    }
    std::process::Command::new("rocm-smi").output().map(|o| o.status.success()).unwrap_or(false)
}

/// 8-character job id (`str(uuid.uuid4())[:8]`).
pub fn new_job_id() -> String {
    uuid::Uuid::new_v4().to_string().chars().take(8).collect()
}

/// All files/dirs under `dir` (recursive, sorted by path) whose file name matches a glob
/// like `*.pdb` or `*confidence*` (only `*` wildcards).
pub fn rglob(dir: &Path, pattern: &str) -> Vec<PathBuf> {
    walkdir::WalkDir::new(dir)
        .min_depth(1)
        .sort_by_file_name()
        .into_iter()
        .filter_map(Result::ok)
        .filter(|e| glob_match(pattern, &e.file_name().to_string_lossy()))
        .map(|e| e.path().to_path_buf())
        .collect()
}

/// Match `name` against a pattern whose only metacharacter is `*` (matches any run of characters).
fn glob_match(pattern: &str, name: &str) -> bool {
    let parts: Vec<&str> = pattern.split('*').collect();
    if parts.len() == 1 {
        return pattern == name;
    }
    let first = parts[0];
    let last = parts[parts.len() - 1];
    if name.len() < first.len() + last.len() || !name.starts_with(first) || !name.ends_with(last) {
        return false;
    }
    let end = name.len() - last.len();
    let mut pos = first.len();
    for mid in &parts[1..parts.len() - 1] {
        match name[pos..end].find(mid) {
            Some(i) => pos += i + mid.len(),
            None => return false,
        }
    }
    true
}

/// Mean pLDDT (rounded to 1) of CA B-factors in a PDB file; None if no CA atoms.
pub fn parse_plddt_from_pdb(pdb_path: &Path) -> Option<f64> {
    let text = std::fs::read_to_string(pdb_path).ok()?;
    let scores: Vec<f64> = py::splitlines(&text)
        .into_iter()
        .filter(|line| line.starts_with("ATOM") && py::strip(py::slice(line, 12, 16)) == "CA")
        .filter_map(|line| py::parse_float(py::slice(line, 60, 66)).ok())
        .collect();
    if scores.is_empty() {
        return None;
    }
    Some(py::round(stats::mean(&scores), 1))
}

/// Run a command in `cwd`, capturing output. Returns (exit code, stderr text).
/// The exit code is -1 when the process was terminated by a signal.
pub async fn run_command(cmd: &[String], cwd: &Path) -> Result<(i32, String)> {
    let Some((program, args)) = cmd.split_first() else {
        bail!("empty command");
    };
    let output = tokio::process::Command::new(program)
        .args(args)
        .current_dir(cwd)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .await?;
    Ok((output.status.code().unwrap_or(-1), String::from_utf8_lossy(&output.stderr).into_owned()))
}

/// Chain id for index i: 'A', 'B', ... (`chr(65 + i)`).
pub fn chain_id(i: usize) -> char {
    char::from_u32(65 + i as u32).unwrap_or('?')
}

// ---------------------------------------------------------------------------
// Crate-internal helpers shared by the backend modules.
// ---------------------------------------------------------------------------

/// `str(path)`.
pub(crate) fn path_string(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

/// Whether `path` has the suffix `.json` (`Path.suffix == ".json"`).
pub(crate) fn has_json_suffix(path: &Path) -> bool {
    path.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.len() > 5 && n.ends_with(".json"))
}

/// Parse a JSON file that must hold an object. None when unreadable, invalid JSON, or not an object
/// (the Python code skips these via `json.JSONDecodeError`).
pub(crate) fn read_json_object(path: &Path) -> Option<Dict> {
    let text = std::fs::read_to_string(path).ok()?;
    match serde_json::from_str::<Value>(&text).ok()? {
        Value::Object(map) => Some(map),
        _ => None,
    }
}

/// Mean pLDDT of a JSON value: a non-empty list of numbers, or (when `allow_scalar`) a single
/// number. Rounded to 1 decimal. None for anything else.
pub(crate) fn plddt_mean(v: &Value, allow_scalar: bool) -> Option<f64> {
    let mean = match v {
        Value::Array(items) => {
            let nums: Vec<f64> = items.iter().map(Value::as_f64).collect::<Option<Vec<f64>>>()?;
            if nums.is_empty() {
                return None;
            }
            stats::mean(&nums)
        }
        Value::Number(n) if allow_scalar => n.as_f64()?,
        _ => return None,
    };
    Some(py::round(mean, 1))
}

/// Fallback `mean_plddt` from the PDB B-factors when the confidence JSON did not provide one.
pub(crate) fn fallback_mean_plddt(result: &mut Dict) {
    if result.contains_key("mean_plddt") {
        return;
    }
    let Some(pdb) = result.get("output_pdb_path").and_then(Value::as_str).map(str::to_owned) else {
        return;
    };
    if let Some(mean) = parse_plddt_from_pdb(Path::new(&pdb)) {
        result.insert("mean_plddt".into(), json!(mean));
    }
}

/// Parse an OpenFold3 / Protenix style output directory (`*confidence*` then `*summary*` JSON files).
pub(crate) fn parse_af3_style_output(output_dir: &Path) -> Dict {
    let mut result = Dict::new();
    for ext in ["pdb", "cif"] {
        if let Some(first) = rglob(output_dir, &format!("*.{ext}")).first() {
            result.insert(format!("output_{ext}_path"), json!(path_string(first)));
        }
    }
    let confidence = [rglob(output_dir, "*confidence*"), rglob(output_dir, "*summary*")].concat();
    for cf in confidence.iter().filter(|p| has_json_suffix(p)) {
        let Some(data) = read_json_object(cf) else {
            continue;
        };
        if let Some(mean) = data.get("plddt").and_then(|v| plddt_mean(v, false)) {
            result.insert("mean_plddt".into(), json!(mean));
        }
        if let Some(v) = data.get("ptm") {
            result.insert("predicted_tm_score".into(), v.clone());
        }
        if let Some(v) = data.get("iptm") {
            result.insert("predicted_iptm".into(), v.clone());
        }
        result.insert("confidence_json_path".into(), json!(path_string(cf)));
    }
    fallback_mean_plddt(&mut result);
    result
}

/// OpenFold3 / Protenix input JSON (`input.json`, AF3-style protein chains, seed 42).
pub(crate) fn write_af3_style_input_json(sequences: &[String], work_dir: &Path) -> Result<PathBuf> {
    let chains: Vec<Value> = sequences
        .iter()
        .enumerate()
        .map(|(i, seq)| json!({"id": chain_id(i).to_string(), "sequence": seq, "type": "protein"}))
        .collect();
    let input = json!({"name": "foldcopilot_job", "sequences": chains, "modelSeeds": [42]});
    let path = work_dir.join("input.json");
    std::fs::write(&path, py::json_dumps_indent2(&input))?;
    Ok(path)
}

/// Write `reproducibility_manifest.json` into the output directory.
pub(crate) fn write_manifest(output_dir: &Path, manifest: &ReproducibilityManifest) -> Result<()> {
    std::fs::write(output_dir.join("reproducibility_manifest.json"), manifest.to_json_pretty())?;
    Ok(())
}

/// A `Dict` from a `json!({...})` object literal.
pub(crate) fn json_dict(v: Value) -> Dict {
    match v {
        Value::Object(map) => map,
        _ => Dict::new(),
    }
}

/// A COMPLETE result built from the parsed output directory.
pub(crate) fn complete_result(
    job_id: &str,
    backend: &str,
    sequences: &[String],
    parsed: &Dict,
    manifest: ReproducibilityManifest,
    elapsed: f64,
) -> PredictionResult {
    let text = |key: &str| parsed.get(key).and_then(Value::as_str).map(str::to_owned);
    PredictionResult {
        job_id: job_id.to_string(),
        status: JobStatus::Complete,
        backend: backend.to_string(),
        sequences: sequences.to_vec(),
        output_pdb_path: text("output_pdb_path"),
        output_cif_path: text("output_cif_path"),
        confidence_json_path: text("confidence_json_path"),
        mean_plddt: parsed.get("mean_plddt").and_then(Value::as_f64),
        per_chain_plddt: None,
        predicted_tm_score: parsed.get("predicted_tm_score").and_then(Value::as_f64),
        predicted_affinity: parsed.get("predicted_affinity").and_then(Value::as_f64),
        manifest: Some(manifest),
        error_message: None,
        elapsed_seconds: Some(elapsed),
    }
}

/// Status object shared by the backend status functions (`installed`, `path`, `gpu_available`,
/// `prediction_dir`, `setup_instructions`; the instructions are null when installed).
pub(crate) fn status_json(path: Option<String>, gpu_available: bool, prediction_dir: &Path, setup: &str) -> Value {
    let installed = path.is_some();
    json!({
        "installed": installed,
        "path": path,
        "gpu_available": gpu_available,
        "prediction_dir": path_string(prediction_dir),
        "setup_instructions": if installed { Value::Null } else { Value::String(setup.to_string()) },
    })
}

/// Seconds since the Unix epoch (`int(time.time())`).
pub(crate) fn unix_secs() -> u64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)
}

/// Test-only helpers: a process-wide lock for tests that change PATH, a PATH guard, and a fake
/// executable writer.
#[cfg(test)]
pub(crate) mod test_support {
    use std::path::Path;
    use std::sync::{Mutex, MutexGuard};

    static ENV_LOCK: Mutex<()> = Mutex::new(());

    /// Serialises tests that modify process environment variables.
    pub(crate) fn env_lock() -> MutexGuard<'static, ()> {
        ENV_LOCK.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Prepends a directory to PATH for its lifetime; restores the old PATH on drop.
    /// Hold [`env_lock`] while it is alive.
    pub(crate) struct PathGuard(String);

    impl PathGuard {
        pub(crate) fn prepend(dir: &Path) -> Self {
            let old = std::env::var("PATH").unwrap_or_default();
            // SAFETY: callers hold ENV_LOCK, so no other test thread changes the environment.
            unsafe { std::env::set_var("PATH", format!("{}:{old}", dir.display())) };
            Self(old)
        }
    }

    impl Drop for PathGuard {
        fn drop(&mut self) {
            // SAFETY: see `prepend`.
            unsafe { std::env::set_var("PATH", &self.0) };
        }
    }

    /// Writes an executable `#!/bin/sh` script named `name` into `dir`.
    pub(crate) fn write_script(dir: &Path, name: &str, body: &str) {
        use std::os::unix::fs::PermissionsExt;
        let path = dir.join(name);
        std::fs::write(&path, format!("#!/bin/sh\n{body}")).unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glob_patterns() {
        assert!(glob_match("*.pdb", "result.pdb"));
        assert!(!glob_match("*.pdb", "result.pdb.json"));
        assert!(glob_match("*confidence*", "confidence_scores.json"));
        assert!(glob_match("*confidence*", "x_confidence.json"));
        assert!(!glob_match("*confidence*", "scores.json"));
        assert!(glob_match("exact.txt", "exact.txt"));
        assert!(!glob_match("exact.txt", "exact.txt2"));
        assert!(glob_match("a*b*c", "aXbYc"));
        assert!(glob_match("a*b*c", "abc"));
        assert!(!glob_match("a*b*c", "acb"));
        assert!(glob_match("*", "anything"));
        assert!(!glob_match("ab*", "a"));
    }

    #[test]
    fn rglob_finds_recursively_and_excludes_root() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        std::fs::create_dir_all(root.join("sub/deep")).unwrap();
        std::fs::write(root.join("a.pdb"), "").unwrap();
        std::fs::write(root.join("sub/b.pdb"), "").unwrap();
        std::fs::write(root.join("sub/deep/confidence_x.json"), "{}").unwrap();
        std::fs::write(root.join("c.txt"), "").unwrap();

        let pdbs = rglob(root, "*.pdb");
        assert_eq!(pdbs.len(), 2);
        assert!(pdbs.iter().all(|p| p.extension().unwrap() == "pdb"));
        assert_eq!(rglob(root, "*confidence*").len(), 1);
        assert!(rglob(root, "*.cif").is_empty());
        // The root itself is never returned, even for a matching-everything pattern.
        assert!(!rglob(root, "*").iter().any(|p| p == root));
        assert!(rglob(&root.join("missing"), "*").is_empty());
    }

    #[test]
    fn chain_ids() {
        assert_eq!(chain_id(0), 'A');
        assert_eq!(chain_id(1), 'B');
        assert_eq!(chain_id(9), 'J');
    }

    #[test]
    fn job_id_is_eight_chars() {
        let id = new_job_id();
        assert_eq!(id.len(), 8);
        assert_ne!(id, new_job_id());
    }

    #[test]
    fn plddt_from_pdb() {
        let tmp = tempfile::tempdir().unwrap();
        let pdb = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 85.50           C\n\
                   ATOM      2  CB  ALA A   1       1.500   2.500   3.500  1.00 80.00           C\n\
                   ATOM      3  CA  GLY A   2       4.000   5.000   6.000  1.00 92.30           C\n\
                   ATOM      4  CA  VAL A   3       7.000   8.000   9.000  1.00 45.10           C\n\
                   END\n";
        let path = tmp.path().join("test.pdb");
        std::fs::write(&path, pdb).unwrap();
        let mean = parse_plddt_from_pdb(&path).unwrap();
        // (85.5 + 92.3 + 45.1) / 3 = 74.3
        assert!((mean - 74.3).abs() < 0.1);

        let no_ca = tmp.path().join("no_ca.pdb");
        std::fs::write(&no_ca, "HETATM    1  O   HOH A   1       1.000   2.000   3.000  1.00 85.50           O\n")
            .unwrap();
        assert_eq!(parse_plddt_from_pdb(&no_ca), None);
        assert_eq!(parse_plddt_from_pdb(&tmp.path().join("missing.pdb")), None);
    }

    #[test]
    fn which_and_python_detection() {
        assert!(which("sh").is_some());
        assert!(which("definitely-not-a-real-binary-xyz").is_none());
        assert!(!python_module_available("definitely_not_a_real_module_xyz"));
        // Must not panic regardless of what is installed.
        let _ = check_gpu();
    }

    #[tokio::test]
    async fn run_command_captures_status_and_stderr() {
        let tmp = tempfile::tempdir().unwrap();
        let cmd: Vec<String> = ["sh", "-c", "echo oops >&2; exit 3"].iter().map(|s| s.to_string()).collect();
        let (code, stderr) = run_command(&cmd, tmp.path()).await.unwrap();
        assert_eq!(code, 3);
        assert_eq!(stderr, "oops\n");

        let ok: Vec<String> = ["sh", "-c", "pwd"].iter().map(|s| s.to_string()).collect();
        assert_eq!(run_command(&ok, tmp.path()).await.unwrap().0, 0);
        assert!(run_command(&["/definitely/missing/binary".to_string()], tmp.path()).await.is_err());
        assert!(run_command(&[], tmp.path()).await.is_err());
    }

    #[test]
    fn json_suffix_detection() {
        assert!(has_json_suffix(Path::new("a/confidence.json")));
        assert!(!has_json_suffix(Path::new("a/confidence.txt")));
        assert!(!has_json_suffix(Path::new("a/.json")));
    }

    #[test]
    fn plddt_mean_rules() {
        assert_eq!(plddt_mean(&json!([85.0, 90.0, 70.0]), false), Some(81.7));
        assert_eq!(plddt_mean(&json!(85.0), false), None);
        assert_eq!(plddt_mean(&json!(85.0), true), Some(85.0));
        assert_eq!(plddt_mean(&json!([]), true), None);
        assert_eq!(plddt_mean(&json!(["x"]), true), None);
    }
}
