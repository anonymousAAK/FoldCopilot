//! Data models for confidence reports and structure assessment.

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::util::py::Dict;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConfidenceBucket {
    /// pLDDT > 90
    VeryHigh,
    /// 70 < pLDDT <= 90
    High,
    /// 50 < pLDDT <= 70
    Low,
    /// pLDDT <= 50
    VeryLow,
}

impl ConfidenceBucket {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::VeryHigh => "very_high",
            Self::High => "high",
            Self::Low => "low",
            Self::VeryLow => "very_low",
        }
    }

    /// Bucket a pLDDT score (thresholds are exclusive on the lower bound).
    pub fn from_plddt(plddt: f64) -> Self {
        if plddt > 90.0 {
            Self::VeryHigh
        } else if plddt > 70.0 {
            Self::High
        } else if plddt > 50.0 {
            Self::Low
        } else {
            Self::VeryLow
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LowConfidenceSpan {
    pub start: i64,
    pub end: i64,
    pub mean_plddt: f64,
    pub bucket: ConfidenceBucket,
    pub length: i64,
}

/// A region flagged as intrinsically disordered by DisProt/MobiDB.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IdrFlag {
    /// "disprot" or "mobidb"
    pub source: String,
    pub start: i64,
    pub end: i64,
    pub annotation: Option<String>,
}

/// Region where AF predicts order but IDR databases say disorder.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HallucinationWarning {
    pub start: i64,
    pub end: i64,
    pub af_mean_plddt: f64,
    pub idr_source: String,
    pub idr_annotation: Option<String>,
    /// "high" if pLDDT > 70 on a known IDR, else "moderate"
    pub severity: String,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct PaeSummary {
    pub mean_pae: Option<f64>,
    pub median_pae: Option<f64>,
    pub interface_pae: Option<f64>,
    /// Fraction of pairs with PAE > 10.
    pub high_error_fraction: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChainConfidenceSummary {
    pub chain_id: Option<String>,
    pub mean_plddt: f64,
    pub median_plddt: f64,
    /// bucket -> fraction of residues (keys in order very_high, high, low, very_low)
    pub bucket_distribution: Dict,
    pub low_confidence_spans: Vec<LowConfidenceSpan>,
    pub residue_count: i64,
}

/// Structured confidence assessment for a protein structure.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConfidenceReport {
    pub uniprot_id: Option<String>,
    /// "afdb", "prediction", ...
    pub source: String,
    pub model_version: Option<String>,
    pub chain_summaries: Vec<ChainConfidenceSummary>,
    pub overall_mean_plddt: f64,
    pub overall_median_plddt: f64,
    pub pae_summary: Option<PaeSummary>,
    #[serde(default)]
    pub idr_flags: Vec<IdrFlag>,
    #[serde(default)]
    pub hallucination_warnings: Vec<HallucinationWarning>,
    #[serde(default)]
    pub caveats: Vec<String>,
    pub af2_disorder_regions: Option<Vec<Value>>,
    pub idr_strategy_note: Option<String>,
    pub confidence_interpretation_note: Option<String>,
}

impl ConfidenceReport {
    /// Report with the required fields set and everything else empty.
    pub fn new(source: &str, chain_summaries: Vec<ChainConfidenceSummary>, mean: f64, median: f64) -> Self {
        Self {
            uniprot_id: None,
            source: source.to_string(),
            model_version: None,
            chain_summaries,
            overall_mean_plddt: mean,
            overall_median_plddt: median,
            pae_summary: None,
            idr_flags: Vec::new(),
            hallucination_warnings: Vec::new(),
            caveats: Vec::new(),
            af2_disorder_regions: None,
            idr_strategy_note: None,
            confidence_interpretation_note: None,
        }
    }

    pub fn add_standard_caveats(&mut self) {
        self.caveats.extend(
            [
                "pLDDT > 70 does not guarantee correctness; it indicates the model's \
                 own confidence. Always validate critical regions experimentally.",
                "AlphaFold can hallucinate ordered structure in intrinsically disordered \
                 regions (IDRs). ~22% of IDR residues may be falsely predicted as ordered \
                 (arXiv 2510.15939).",
                "PAE values indicate predicted alignment error between residue pairs. \
                 High PAE (>10 A) at interfaces suggests unreliable domain/chain positioning.",
                "This assessment is for research use only. Do not use for clinical decisions.",
            ]
            .map(String::from),
        );
    }

    /// Field names, in serialisation order.
    pub const FIELDS: [&'static str; 13] = [
        "uniprot_id",
        "source",
        "model_version",
        "chain_summaries",
        "overall_mean_plddt",
        "overall_median_plddt",
        "pae_summary",
        "idr_flags",
        "hallucination_warnings",
        "caveats",
        "af2_disorder_regions",
        "idr_strategy_note",
        "confidence_interpretation_note",
    ];
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_caveats() {
        let mut r = ConfidenceReport::new("afdb", vec![], 80.0, 82.0);
        r.add_standard_caveats();
        assert_eq!(r.caveats.len(), 4);
        assert!(r.caveats.iter().any(|c| c.contains("hallucinate")));
        assert!(r.caveats.iter().any(|c| c.contains("research use only")));
    }

    #[test]
    fn report_fields() {
        let v = serde_json::to_value(ConfidenceReport::new("afdb", vec![], 1.0, 1.0)).unwrap();
        let keys: Vec<&str> = v.as_object().unwrap().keys().map(|k| k.as_str()).collect();
        assert_eq!(keys, ConfidenceReport::FIELDS);
    }

    #[test]
    fn buckets() {
        assert_eq!(ConfidenceBucket::from_plddt(95.0), ConfidenceBucket::VeryHigh);
        assert_eq!(ConfidenceBucket::from_plddt(90.0), ConfidenceBucket::High);
        assert_eq!(ConfidenceBucket::from_plddt(90.1), ConfidenceBucket::VeryHigh);
        assert_eq!(ConfidenceBucket::from_plddt(70.0), ConfidenceBucket::Low);
        assert_eq!(ConfidenceBucket::from_plddt(50.0), ConfidenceBucket::VeryLow);
    }
}
