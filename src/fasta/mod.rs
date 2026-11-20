//! FASTA input handling (`.faa`, `.fa`, `.fasta`, case-insensitive extensions).

pub mod reader;
pub mod record;

pub use reader::{for_each_record, load_records, FastaStats, FastaStream};
pub use record::{extract_species, source_label, FastaRecord, SpeciesRule};

/// Accepted protein FASTA extensions (compared case-insensitively).
pub const FASTA_EXTENSIONS: [&str; 3] = ["faa", "fa", "fasta"];

/// True when the path looks like a protein FASTA file.
pub fn has_fasta_extension(path: &std::path::Path) -> bool {
    path.extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| {
            let lower = ext.to_ascii_lowercase();
            FASTA_EXTENSIONS.contains(&lower.as_str())
        })
        .unwrap_or(false)
}
