//! Helpers shared by the local prediction backends (boltz2, chai1, openfold3, protenix).
use std::path::{Path, PathBuf};

use anyhow::Result;

/// Path of an executable on PATH (`shutil.which`).
pub fn which(name: &str) -> Option<String> {
    let _ = name;
    todo!()
}

/// A Python interpreter on PATH (`python3`, then `python`).
pub fn python_exe() -> Option<String> {
    todo!()
}

/// Whether `module` is importable by the Python interpreter on PATH.
pub fn python_module_available(module: &str) -> bool {
    let _ = module;
    todo!()
}

/// Whether a CUDA/ROCm GPU is available (replacement for `torch.cuda.is_available()`).
pub fn check_gpu() -> bool {
    todo!()
}

/// 8-character job id (`str(uuid.uuid4())[:8]`).
pub fn new_job_id() -> String {
    todo!()
}

/// All files/dirs under `dir` (recursive, sorted by path) whose file name matches a glob
/// like `*.pdb` or `*confidence*` (only `*` wildcards).
pub fn rglob(dir: &Path, pattern: &str) -> Vec<PathBuf> {
    let _ = (dir, pattern);
    todo!()
}

/// Mean pLDDT (rounded to 1) of CA B-factors in a PDB file; None if no CA atoms.
pub fn parse_plddt_from_pdb(pdb_path: &Path) -> Option<f64> {
    let _ = pdb_path;
    todo!()
}

/// Run a command in `cwd`, capturing output. Returns (exit code, stderr text).
pub async fn run_command(cmd: &[String], cwd: &Path) -> Result<(i32, String)> {
    let _ = (cmd, cwd);
    todo!()
}

/// Chain id for index i: 'A', 'B', ... (`chr(65 + i)`).
pub fn chain_id(i: usize) -> char {
    let _ = i;
    todo!()
}
