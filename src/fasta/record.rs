//! FASTA record representation and normalisation rules.
//!
//! Normalisation policy (documented, identical for database and query inputs):
//!
//! * ASCII letters are upper-cased.
//! * All whitespace, `-` (gap) and `.` (pseudo-gap) are **removed**.
//! * Every other byte is kept verbatim. `X`, `B`, `Z`, `J`, `U`, `O` and `*`
//!   are breakpoints: they never enter a k-mer and never receive an R5 class.
//!
//! Keeping breakpoints in the stored sequence is required so that the reported
//! sequence length stays the real residue count and so that R5/R5-DF statistics
//! can count them as non-standard residues.

use std::path::Path;

/// One FASTA record.
#[derive(Debug, Clone)]
pub struct FastaRecord {
    /// First whitespace-delimited token of the header (stable protein identifier).
    pub id: String,
    /// Complete header line without the leading `>`.
    pub header: String,
    /// Normalised sequence bytes (uppercase, no whitespace, no `-`/`.`).
    pub sequence: Vec<u8>,
    /// Number of residues that are not one of the 20 standard amino acids.
    pub nonstandard_residues: u32,
    /// Basename of the file the record came from.
    pub source_file: String,
}

impl FastaRecord {
    /// Build a record from a header and a raw (possibly multi-line) sequence body.
    pub fn from_raw(header: &str, raw_sequence: &[u8], source_file: &str) -> Self {
        let header = header.trim().to_string();
        let id = header.split_whitespace().next().unwrap_or("").to_string();
        let mut sequence = Vec::with_capacity(raw_sequence.len());
        let mut nonstandard = 0u32;
        for &b in raw_sequence {
            match b {
                b' ' | b'\t' | b'\r' | b'\n' | b'-' | b'.' => continue,
                _ => {
                    let up = b.to_ascii_uppercase();
                    if crate::alphabet::aa20::encode(up).is_none() {
                        nonstandard += 1;
                    }
                    sequence.push(up);
                }
            }
        }
        FastaRecord {
            id,
            header,
            sequence,
            nonstandard_residues: nonstandard,
            source_file: source_file.to_string(),
        }
    }

    /// Sequence length in residues.
    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    /// True when the record contains at least one standard residue.
    pub fn has_standard_residues(&self) -> bool {
        self.sequence
            .iter()
            .any(|&b| crate::alphabet::aa20::encode(b).is_some())
    }
}

/// How the species label is extracted from a FASTA header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpeciesRule {
    /// Try `OS=` (UniProt style) first, then a trailing `[Genus species]` tag.
    Auto,
    /// Always report `unknown`.
    None,
}

impl SpeciesRule {
    pub fn parse(value: &str) -> Result<Self, String> {
        match value.to_ascii_lowercase().as_str() {
            "auto" => Ok(SpeciesRule::Auto),
            "none" => Ok(SpeciesRule::None),
            other => Err(format!(
                "unknown species rule '{other}' (expected 'auto' or 'none')"
            )),
        }
    }
}

impl std::fmt::Display for SpeciesRule {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SpeciesRule::Auto => write!(f, "auto"),
            SpeciesRule::None => write!(f, "none"),
        }
    }
}

/// Extract an optional species label from a header using a simple rule set.
///
/// This never guesses taxonomy: if no explicit tag is present the label is
/// `unknown`.
pub fn extract_species(header: &str, rule: SpeciesRule) -> String {
    if rule == SpeciesRule::None {
        return "unknown".to_string();
    }
    // UniProt style: "... OS=Homo sapiens OX=9606 GN=... PE=1 SV=1"
    if let Some(pos) = header.find("OS=") {
        let rest = &header[pos + 3..];
        let end = [" OX=", " GN=", " PE=", " SV="]
            .iter()
            .filter_map(|marker| rest.find(marker))
            .min()
            .unwrap_or(rest.len());
        let candidate = rest[..end].trim().trim_end_matches(';').trim();
        if !candidate.is_empty() {
            return candidate.to_string();
        }
    }
    // NCBI style: "... [Homo sapiens]"
    if header.ends_with(']') {
        if let Some(open) = header.rfind('[') {
            let candidate = header[open + 1..header.len() - 1].trim();
            if !candidate.is_empty() && !candidate.contains('=') {
                return candidate.to_string();
            }
        }
    }
    "unknown".to_string()
}

/// Basename of a path, used as default source label.
pub fn source_label(path: &Path) -> String {
    path.file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string_lossy().into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalisation_strips_gaps_and_whitespace() {
        let record = FastaRecord::from_raw("sp|P1|X protein", b"acde fg\nhi-.kL", "db.faa");
        assert_eq!(record.id, "sp|P1|X");
        assert_eq!(record.header, "sp|P1|X protein");
        assert_eq!(record.sequence, b"ACDEFGHIKL");
        assert_eq!(record.nonstandard_residues, 0);
        assert_eq!(record.len(), 10);
    }

    #[test]
    fn breakpoints_are_kept_and_counted() {
        let record = FastaRecord::from_raw("p1", b"ACDXBZJUO*AC", "db.faa");
        assert_eq!(record.sequence, b"ACDXBZJUO*AC");
        assert_eq!(record.nonstandard_residues, 7);
    }

    #[test]
    fn species_from_uniprot_header() {
        let header = "sp|P12345|ABC_HUMAN Some protein OS=Homo sapiens OX=9606 GN=ABC PE=1 SV=2";
        assert_eq!(extract_species(header, SpeciesRule::Auto), "Homo sapiens");
    }

    #[test]
    fn species_from_bracketed_header() {
        let header = "XP_001.1 PREDICTED: something [Mus musculus]";
        assert_eq!(extract_species(header, SpeciesRule::Auto), "Mus musculus");
    }

    #[test]
    fn species_unknown_when_absent() {
        assert_eq!(
            extract_species("plain header", SpeciesRule::Auto),
            "unknown"
        );
        assert_eq!(
            extract_species("OS=Homo sapiens", SpeciesRule::None),
            "unknown"
        );
    }

    #[test]
    fn source_label_is_basename() {
        let path = Path::new("/data/db/proteins.faa");
        assert_eq!(source_label(path), "proteins.faa");
    }
}
