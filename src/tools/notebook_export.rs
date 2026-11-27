//! Notebook export (port of `tools/notebook_export.py`).
use serde_json::{Value, json};

use crate::util::py;

/// Python `_make_cell` for a list source: the lines are used as given.
fn make_cell(cell_type: &str, source: Vec<String>) -> Value {
    let mut cell = serde_json::Map::new();
    cell.insert("cell_type".into(), json!(cell_type));
    cell.insert("metadata".into(), json!({}));
    cell.insert("source".into(), json!(source));
    if cell_type == "code" {
        cell.insert("outputs".into(), json!([]));
        cell.insert("execution_count".into(), Value::Null);
    }
    Value::Object(cell)
}

/// Python `_make_cell` for a str source: split with `splitlines(keepends=True)`.
fn make_cell_text(cell_type: &str, text: &str) -> Value {
    make_cell(cell_type, lines_of(text))
}

fn lines_of(text: &str) -> Vec<String> {
    py::splitlines_keepends(text)
        .into_iter()
        .map(String::from)
        .collect()
}

fn strings(items: &[&str]) -> Vec<String> {
    items.iter().map(|s| s.to_string()).collect()
}

fn utc_now() -> String {
    chrono::Utc::now().format("%Y-%m-%d %H:%M UTC").to_string()
}

fn kernelspec() -> Value {
    json!({
        "display_name": "Python 3",
        "language": "python",
        "name": "python3",
    })
}

/// Export a confidence assessment as a reproducible Jupyter notebook (nbformat v4).
pub fn export_confidence_notebook(uniprot_id: &str, confidence_report: &Value) -> Value {
    let cells = vec![
        make_cell(
            "markdown",
            strings(&[
                &format!("# FoldCopilot Confidence Assessment: {uniprot_id}\n"),
                "\n",
                &format!("Generated: {}\n", utc_now()),
                "\n",
                "This notebook reproduces the FoldCopilot confidence analysis.\n",
                "Run all cells to regenerate results.\n",
            ]),
        ),
        make_cell(
            "code",
            strings(&[
                "# Install dependencies\n",
                "# !pip install foldcopilot httpx numpy matplotlib\n",
            ]),
        ),
        make_cell(
            "code",
            strings(&[
                "import json\n",
                "import httpx\n",
                "import numpy as np\n",
                "\n",
                &format!("UNIPROT_ID = \"{uniprot_id}\"\n"),
            ]),
        ),
        make_cell_text("markdown", "## 1. Fetch pLDDT scores from AlphaFold DB\n"),
        make_cell(
            "code",
            strings(&[
                "url = f\"https://alphafold.ebi.ac.uk/api/prediction/{UNIPROT_ID}\"\n",
                "resp = httpx.get(url)\n",
                "resp.raise_for_status()\n",
                "metadata = resp.json()[0]\n",
                "print(f\"Model: {metadata.get(\\\"modelCreatedDate\\\", \\\"unknown\\\")}\")\n",
                "print(f\"Gene: {metadata.get(\\\"gene\\\", \\\"unknown\\\")}\")\n",
            ]),
        ),
        make_cell(
            "code",
            strings(&[
                "# Fetch PDB and extract pLDDT from B-factors\n",
                "pdb_url = metadata['pdbUrl']\n",
                "pdb_text = httpx.get(pdb_url).text\n",
                "\n",
                "plddt_scores = []\n",
                "for line in pdb_text.splitlines():\n",
                "    if line.startswith('ATOM') and line[12:16].strip() == 'CA':\n",
                "        plddt_scores.append(float(line[60:66]))\n",
                "\n",
                "print(f'Residues: {len(plddt_scores)}')\n",
                "print(f'Mean pLDDT: {np.mean(plddt_scores):.1f}')\n",
            ]),
        ),
        make_cell_text("markdown", "## 2. pLDDT Distribution\n"),
        make_cell(
            "code",
            strings(&[
                "import matplotlib.pyplot as plt\n",
                "\n",
                "fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))\n",
                "\n",
                "# Per-residue plot\n",
                "ax1.plot(range(1, len(plddt_scores)+1), plddt_scores, linewidth=0.5)\n",
                "ax1.axhline(y=90, color='green', linestyle='--', alpha=0.5, label='>90: very high')\n",
                "ax1.axhline(y=70, color='orange', linestyle='--', alpha=0.5, label='>70: high')\n",
                "ax1.axhline(y=50, color='red', linestyle='--', alpha=0.5, label='>50: low')\n",
                "ax1.set_xlabel('Residue')\n",
                "ax1.set_ylabel('pLDDT')\n",
                &format!("ax1.set_title(f'Per-residue pLDDT \u{2014} {{UNIPROT_ID}}')\n"),
                "ax1.legend()\n",
                "\n",
                "# Histogram\n",
                "ax2.hist(plddt_scores, bins=50, edgecolor='black', alpha=0.7)\n",
                "ax2.set_xlabel('pLDDT')\n",
                "ax2.set_ylabel('Count')\n",
                "ax2.set_title('pLDDT Distribution')\n",
                "plt.tight_layout()\n",
                "plt.show()\n",
            ]),
        ),
        make_cell_text("markdown", "## 3. Original FoldCopilot Report\n"),
        make_cell(
            "code",
            strings(&[
                "# FoldCopilot confidence report (cached from original analysis)\n",
                &format!("report = {}\n", py::json_dumps_indent2(confidence_report)),
                "print(json.dumps(report, indent=2))\n",
            ]),
        ),
        make_cell(
            "markdown",
            strings(&[
                "## Citation\n",
                "\n",
                "If you use this analysis, please cite:\n",
                "- FoldCopilot (https://github.com/adarsh/FoldCopilot)\n",
                "- Jumper et al., Nature 596, 583\u{2013}589 (2021) \u{2014} AlphaFold\n",
            ]),
        ),
    ];

    let notebook = json!({
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "kernelspec": kernelspec(),
            "language_info": {"name": "python", "version": "3.11.0"},
            "foldcopilot": {
                "version": crate::VERSION,
                "uniprot_id": uniprot_id,
                "generated_utc": crate::models::prediction::now_ts(),
            },
        },
        "cells": cells,
    });

    json!({
        "notebook": notebook,
        "filename": format!("foldcopilot_{uniprot_id}_confidence.ipynb"),
        "format": "nbformat_v4",
    })
}

/// Export benchmark results as a reproducible notebook.
pub fn export_benchmark_notebook(
    batch_results: &Value,
    dataset_name: &str,
    backend_name: &str,
) -> Value {
    let cells = vec![
        make_cell(
            "markdown",
            strings(&[
                &format!("# FoldCopilot Benchmark Report: {dataset_name}\n"),
                "\n",
                &format!("Backend: {backend_name}\n"),
                &format!("Generated: {}\n", utc_now()),
            ]),
        ),
        make_cell(
            "code",
            strings(&[
                "import json\n",
                "import numpy as np\n",
                "import matplotlib.pyplot as plt\n",
                "\n",
                &format!("results = {}\n", py::json_dumps_indent2(batch_results)),
            ]),
        ),
        make_cell_text("markdown", "## Summary Statistics\n"),
        make_cell(
            "code",
            strings(&[
                "summary = results['summary']\n",
                "for k, v in summary.items():\n",
                "    print(f'{k}: {v}')\n",
            ]),
        ),
        make_cell_text("markdown", "## Per-Target Results\n"),
        make_cell(
            "code",
            strings(&[
                "per_target = results.get('per_target', [])\n",
                "valid = [t for t in per_target if 'error' not in t]\n",
                "if valid:\n",
                "    rmsds = [t['ca_rmsd'] for t in valid]\n",
                "    gdts = [t['gdt_ts'] for t in valid]\n",
                "    names = [t['target'] for t in valid]\n",
                "\n",
                "    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))\n",
                "    ax1.bar(names, rmsds)\n",
                "    ax1.set_ylabel('CA-RMSD (\u{c5})')\n",
                "    ax1.set_title('Per-target RMSD')\n",
                "    ax1.tick_params(axis='x', rotation=45)\n",
                "\n",
                "    ax2.bar(names, gdts)\n",
                "    ax2.set_ylabel('GDT-TS')\n",
                "    ax2.set_title('Per-target GDT-TS')\n",
                "    ax2.tick_params(axis='x', rotation=45)\n",
                "    plt.tight_layout()\n",
                "    plt.show()\n",
            ]),
        ),
    ];

    let notebook = json!({
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "kernelspec": kernelspec(),
            "language_info": {"name": "python", "version": "3.11.0"},
        },
        "cells": cells,
    });

    json!({
        "notebook": notebook,
        "filename": format!("foldcopilot_benchmark_{dataset_name}_{backend_name}.ipynb"),
        "format": "nbformat_v4",
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cells_of(v: &Value) -> Vec<Value> {
        v["notebook"]["cells"].as_array().unwrap().clone()
    }

    fn cell_type_count(cells: &[Value], t: &str) -> usize {
        cells.iter().filter(|c| c["cell_type"] == t).count()
    }

    #[test]
    fn confidence_basic_structure() {
        let report = json!({"overall_mean_plddt": 85.0, "hallucination_warnings": []});
        let result = export_confidence_notebook("P04637", &report);
        assert_eq!(result["format"], "nbformat_v4");
        assert!(result["filename"].as_str().unwrap().contains("P04637"));
        assert_eq!(result["filename"], "foldcopilot_P04637_confidence.ipynb");
        assert_eq!(result["notebook"]["nbformat"], 4);
        assert!(!cells_of(&result).is_empty());
    }

    #[test]
    fn confidence_has_code_cells() {
        let result = export_confidence_notebook("P00520", &json!({"overall_mean_plddt": 85.0}));
        let cells = cells_of(&result);
        assert!(cell_type_count(&cells, "code") >= 3);
    }

    #[test]
    fn confidence_has_markdown_cells() {
        let result = export_confidence_notebook("P00520", &json!({}));
        let cells = cells_of(&result);
        assert!(cell_type_count(&cells, "markdown") >= 2);
    }

    #[test]
    fn confidence_metadata() {
        let result = export_confidence_notebook("P04637", &json!({}));
        let meta = &result["notebook"]["metadata"];
        assert_eq!(meta["foldcopilot"]["uniprot_id"], "P04637");
        assert_eq!(meta["foldcopilot"]["version"], crate::VERSION);
        assert!(meta["foldcopilot"]["generated_utc"].as_f64().unwrap() > 0.0);
    }

    #[test]
    fn confidence_cell_shapes() {
        let result = export_confidence_notebook("P04637", &json!({}));
        let cells = cells_of(&result);
        // Markdown cells carry no outputs; code cells carry outputs and execution_count.
        let md = cells.iter().find(|c| c["cell_type"] == "markdown").unwrap();
        assert!(md.get("outputs").is_none());
        let code = cells.iter().find(|c| c["cell_type"] == "code").unwrap();
        assert_eq!(code["outputs"], json!([]));
        assert!(code["execution_count"].is_null());
        assert_eq!(code["metadata"], json!({}));
    }

    #[test]
    fn confidence_embeds_report_as_single_source_element() {
        let report = json!({"overall_mean_plddt": 85.0, "caveats": ["é"]});
        let result = export_confidence_notebook("P04637", &report);
        let cells = cells_of(&result);
        let report_cell = cells
            .iter()
            .find(|c| {
                c["source"][0]
                    == "# FoldCopilot confidence report (cached from original analysis)\n"
            })
            .unwrap();
        // List-form source: the multi-line JSON stays one element (not split on newlines).
        assert_eq!(report_cell["source"].as_array().unwrap().len(), 3);
        assert_eq!(
            report_cell["source"][1],
            "report = {\n  \"overall_mean_plddt\": 85.0,\n  \"caveats\": [\n    \"\\u00e9\"\n  ]\n}\n"
        );
    }

    #[test]
    fn confidence_exact_code_cell_lines() {
        let result = export_confidence_notebook("P04637", &json!({}));
        let cells = cells_of(&result);
        let fetch = cells
            .iter()
            .find(|c| {
                c["source"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|l| l.as_str().unwrap().contains("modelCreatedDate"))
            })
            .unwrap();
        assert_eq!(
            fetch["source"][4],
            "print(f\"Model: {metadata.get(\\\"modelCreatedDate\\\", \\\"unknown\\\")}\")\n"
        );
        assert_eq!(
            fetch["source"][5],
            "print(f\"Gene: {metadata.get(\\\"gene\\\", \\\"unknown\\\")}\")\n"
        );
    }

    #[test]
    fn benchmark_basic_structure() {
        let batch = json!({
            "summary": {"total_targets": 2, "mean_rmsd": 1.5},
            "per_target": [
                {"target": "t1", "ca_rmsd": 1.0, "gdt_ts": 0.9},
                {"target": "t2", "ca_rmsd": 2.0, "gdt_ts": 0.8},
            ],
        });
        let result = export_benchmark_notebook(&batch, "casp16", "boltz2");
        assert!(result["filename"].as_str().unwrap().contains("casp16"));
        assert!(result["filename"].as_str().unwrap().contains("boltz2"));
        assert_eq!(
            result["filename"],
            "foldcopilot_benchmark_casp16_boltz2.ipynb"
        );
        assert_eq!(result["notebook"]["nbformat"], 4);
        assert!(result["notebook"]["metadata"].get("foldcopilot").is_none());
    }

    #[test]
    fn benchmark_has_cells() {
        let result = export_benchmark_notebook(
            &json!({"summary": {}, "per_target": []}),
            "custom",
            "unknown",
        );
        assert!(cells_of(&result).len() >= 3);
        assert_eq!(
            result["filename"],
            "foldcopilot_benchmark_custom_unknown.ipynb"
        );
    }
}
