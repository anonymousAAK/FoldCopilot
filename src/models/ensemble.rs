//! Data models for cross-model ensemble comparison and disagreement detection.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AgreementLevel {
    /// Both confident, structures match
    StrongAgree,
    /// One confident, structures match
    ModerateAgree,
    /// Both confident, structures differ
    Disagree,
    /// Neither model confident
    BothUncertain,
    /// Only one model available
    SingleModel,
}

impl AgreementLevel {
    pub const ALL: [AgreementLevel; 5] = [
        Self::StrongAgree,
        Self::ModerateAgree,
        Self::Disagree,
        Self::BothUncertain,
        Self::SingleModel,
    ];

    pub fn as_str(&self) -> &'static str {
        match self {
            Self::StrongAgree => "strong_agree",
            Self::ModerateAgree => "moderate_agree",
            Self::Disagree => "disagree",
            Self::BothUncertain => "both_uncertain",
            Self::SingleModel => "single_model",
        }
    }
}

/// Per-residue disagreement between two models.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ResidueDisagreement {
    /// 1-indexed
    pub residue_index: i64,
    pub residue_name: Option<String>,
    pub model_a: String,
    pub model_b: String,
    pub plddt_a: f64,
    pub plddt_b: f64,
    /// Angstroms between CA atoms
    pub ca_distance: Option<f64>,
    pub agreement: AgreementLevel,
}

/// Contiguous region of (dis)agreement between models.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DisagreementSpan {
    /// 1-indexed
    pub start: i64,
    /// 1-indexed, inclusive
    pub end: i64,
    pub length: i64,
    pub mean_ca_distance: Option<f64>,
    pub mean_plddt_a: f64,
    pub mean_plddt_b: f64,
    pub agreement: AgreementLevel,
    pub interpretation: String,
}

/// Summary of a single model's prediction in ensemble context.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ModelSummary {
    pub model_name: String,
    pub mean_plddt: f64,
    pub median_plddt: f64,
    pub residue_count: i64,
    pub pdb_path: Option<String>,
}

/// Cross-model comparison report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EnsembleReport {
    pub models: Vec<ModelSummary>,
    pub residue_count: i64,
    pub mean_ca_rmsd: Option<f64>,
    pub plddt_correlation: Option<f64>,
    /// Fraction of residues where models agree
    pub agreement_fraction: f64,
    pub strong_agree_fraction: f64,
    pub moderate_agree_fraction: f64,
    pub disagree_fraction: f64,
    pub both_uncertain_fraction: f64,
    #[serde(default)]
    pub disagreement_spans: Vec<DisagreementSpan>,
    #[serde(default)]
    pub high_confidence_consensus_spans: Vec<DisagreementSpan>,
    pub interpretation: String,
    #[serde(default)]
    pub caveats: Vec<String>,
}

impl EnsembleReport {
    pub fn add_standard_caveats(&mut self) {
        self.caveats.extend(
            [
                "Cross-model agreement increases confidence but does not guarantee \
                 correctness — models share training data biases.",
                "Disagreement regions warrant experimental validation. Both models \
                 may be wrong in the same way for some fold classes.",
                "RMSD comparison assumes aligned sequences. Insertions/deletions \
                 inflate RMSD at boundaries.",
                "This assessment is for research use only.",
            ]
            .map(String::from),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_caveats() {
        let mut r = EnsembleReport {
            models: vec![],
            residue_count: 100,
            mean_ca_rmsd: None,
            plddt_correlation: None,
            agreement_fraction: 0.9,
            strong_agree_fraction: 0.7,
            moderate_agree_fraction: 0.2,
            disagree_fraction: 0.05,
            both_uncertain_fraction: 0.05,
            disagreement_spans: vec![],
            high_confidence_consensus_spans: vec![],
            interpretation: "test".into(),
            caveats: vec![],
        };
        r.add_standard_caveats();
        assert_eq!(r.caveats.len(), 4);
        assert!(r.caveats.iter().any(|c| c.contains("training data")));
    }
}
