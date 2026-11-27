//! Input validation at system boundaries: user-provided sequences, UniProt IDs, PDB content.

use std::collections::BTreeSet;

use super::py::{char_len, isalnum, repr_str, splitlines, strip};

/// Standard amino acid one-letter codes plus ambiguous codes (BJOUXZ).
const AMINO_ACIDS_EXTENDED: &str = "ACDEFGHIKLMNPQRSTVWYBJOUXZ";

/// Raised when input validation fails.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ValidationError(pub String);

impl std::fmt::Display for ValidationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ValidationError {}

type VResult<T> = Result<T, ValidationError>;

fn err<T>(msg: String) -> VResult<T> {
    Err(ValidationError(msg))
}

/// Validate and normalise a protein sequence (uppercase, all whitespace removed).
pub fn validate_sequence(sequence: &str, max_length: usize) -> VResult<String> {
    if strip(sequence).is_empty() {
        return err("Sequence cannot be empty.".into());
    }
    let cleaned: String = sequence.to_uppercase().chars().filter(|c| !c.is_whitespace()).collect();
    let n = char_len(&cleaned);
    if n < 10 {
        return err(format!(
            "Sequence too short ({n} residues). Minimum 10 residues required for meaningful prediction."
        ));
    }
    if n > max_length {
        return err(format!(
            "Sequence too long ({n} residues). Maximum {max_length} residues. Split into domains or use a chunking strategy."
        ));
    }
    let invalid: BTreeSet<char> = cleaned.chars().filter(|c| !AMINO_ACIDS_EXTENDED.contains(*c)).collect();
    if !invalid.is_empty() {
        let list = invalid.iter().map(|c| repr_str(&c.to_string())).collect::<Vec<_>>().join(", ");
        return err(format!(
            "Invalid characters in sequence: [{list}]. Expected standard amino acid one-letter codes."
        ));
    }
    Ok(cleaned)
}

/// Default maximum sequence length.
pub const DEFAULT_MAX_LENGTH: usize = 5000;

/// Validate a list of protein sequences for multi-chain prediction.
pub fn validate_sequences(sequences: &[String], max_chains: usize) -> VResult<Vec<String>> {
    if sequences.is_empty() {
        return err("At least one sequence is required.".into());
    }
    if sequences.len() > max_chains {
        return err(format!("Too many chains ({}). Maximum {max_chains}.", sequences.len()));
    }
    sequences.iter().map(|s| validate_sequence(s, DEFAULT_MAX_LENGTH)).collect()
}

/// Validate a UniProt accession (P12345, A0A0A0MRZ7) or entry name (P53_HUMAN).
pub fn validate_uniprot_id(uniprot_id: &str) -> VResult<String> {
    if strip(uniprot_id).is_empty() {
        return err("UniProt ID cannot be empty.".into());
    }
    let cleaned = strip(uniprot_id).to_uppercase();

    if cleaned.contains('_') {
        let parts: Vec<&str> = cleaned.split('_').collect();
        if parts.len() == 2 && parts.iter().all(|p| isalnum(p)) {
            return Ok(cleaned);
        }
    }

    if !isalnum(&cleaned) {
        return err(format!(
            "Invalid UniProt ID: {}. Expected alphanumeric accession (e.g., P04637, A0A0A0MRZ7).",
            repr_str(uniprot_id)
        ));
    }
    let n = char_len(&cleaned);
    if !(6..=10).contains(&n) {
        return err(format!(
            "Invalid UniProt ID length: {}. Expected 6-10 characters.",
            repr_str(uniprot_id)
        ));
    }
    Ok(cleaned)
}

/// Basic validation of PDB content (must contain ATOM/HETATM records). Returns it unchanged.
pub fn validate_pdb_content(pdb_content: &str) -> VResult<String> {
    if strip(pdb_content).is_empty() {
        return err("PDB content cannot be empty.".into());
    }
    let has_atoms = splitlines(strip(pdb_content))
        .iter()
        .any(|l| l.starts_with("ATOM") || l.starts_with("HETATM"));
    if !has_atoms {
        return err("No ATOM or HETATM records found in PDB content. Expected standard PDB format.".into());
    }
    Ok(pdb_content.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seq(s: &str) -> VResult<String> {
        validate_sequence(s, DEFAULT_MAX_LENGTH)
    }

    #[test]
    fn sequences() {
        assert_eq!(seq("MKFLILLFNILCLFPVLAAD").unwrap(), "MKFLILLFNILCLFPVLAAD");
        assert_eq!(seq("mkflillfnilclfpvlaad").unwrap(), "MKFLILLFNILCLFPVLAAD");
        assert_eq!(seq("MKFL ILLF\nNILC LFPV LAAD").unwrap(), "MKFLILLFNILCLFPVLAAD");
        assert!(seq("").unwrap_err().0.contains("empty"));
        assert!(seq("MKFL").unwrap_err().0.contains("too short"));
        assert!(seq(&"A".repeat(6000)).unwrap_err().0.contains("too long"));
        assert!(validate_sequence(&"A".repeat(100), 50).unwrap_err().0.contains("too long"));
        let e = seq("MKFL123ABCDE").unwrap_err().0;
        assert!(e.contains("Invalid characters"), "{e}");
        assert!(e.contains("['1', '2', '3']"), "{e}");
        assert!(seq("MKFLXBZOUJAAA").unwrap().contains('X'));
    }

    #[test]
    fn sequence_lists() {
        assert_eq!(validate_sequences(&["A".repeat(20), "G".repeat(30)], 10).unwrap().len(), 2);
        assert!(validate_sequences(&[], 10).unwrap_err().0.contains("At least one"));
        assert!(validate_sequences(&vec!["A".repeat(20); 15], 10).unwrap_err().0.contains("Too many"));
    }

    #[test]
    fn uniprot_ids() {
        assert_eq!(validate_uniprot_id("P04637").unwrap(), "P04637");
        assert_eq!(validate_uniprot_id("A0A0A0MRZ7").unwrap(), "A0A0A0MRZ7");
        assert_eq!(validate_uniprot_id("P53_HUMAN").unwrap(), "P53_HUMAN");
        assert_eq!(validate_uniprot_id("p04637").unwrap(), "P04637");
        assert!(validate_uniprot_id("").unwrap_err().0.contains("empty"));
        assert!(validate_uniprot_id("P04").unwrap_err().0.contains("length"));
        assert!(validate_uniprot_id("P046@7").unwrap_err().0.contains("Invalid"));
    }

    #[test]
    fn pdb_content() {
        let pdb = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 85.50           C\nEND";
        assert!(validate_pdb_content(pdb).unwrap().contains("ATOM"));
        assert!(validate_pdb_content("").unwrap_err().0.contains("empty"));
        assert!(validate_pdb_content("HEADER test\nEND\n").unwrap_err().0.contains("No ATOM"));
    }
}
