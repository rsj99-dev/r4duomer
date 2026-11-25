//! Shared helpers for the integration tests.

#![allow(dead_code)]

use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use r4duomer::fasta::FastaRecord;
use r4duomer::index::{build_index, BuildParams, BuildReport, DuplicatePolicy, IndexReader};
use r4duomer::minimizer::MinimizerParams;

static COUNTER: AtomicU64 = AtomicU64::new(0);

/// Create a unique temporary directory for one test.
pub fn temp_dir(label: &str) -> PathBuf {
    let unique = COUNTER.fetch_add(1, Ordering::SeqCst);
    let path = std::env::temp_dir().join(format!(
        "r4duomer_it_{}_{}_{}",
        std::process::id(),
        label,
        unique
    ));
    std::fs::create_dir_all(&path).expect("create temp dir");
    path
}

/// Write a FASTA file from `(header, sequence)` pairs.
pub fn write_fasta(path: &Path, records: &[(&str, &str)]) -> PathBuf {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).expect("create fasta parent");
    }
    let mut file = File::create(path).expect("create fasta");
    for (header, sequence) in records {
        writeln!(file, ">{header}").expect("write header");
        for chunk in sequence.as_bytes().chunks(60) {
            file.write_all(chunk).expect("write sequence");
            file.write_all(b"\n").expect("write newline");
        }
    }
    path.to_path_buf()
}

/// Deterministic pseudo-random protein sequence (xorshift64*).
pub fn random_protein(seed: u64, length: usize) -> String {
    const ALPHABET: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    let mut out = String::with_capacity(length);
    for _ in 0..length {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        let value = state.wrapping_mul(0x2545_F491_4F6C_DD1D);
        out.push(ALPHABET[(value % ALPHABET.len() as u64) as usize] as char);
    }
    out
}

/// Replace every `every`-th residue by a fixed different residue.
pub fn mutate_every(sequence: &str, every: usize) -> String {
    let bytes: Vec<u8> = sequence
        .bytes()
        .enumerate()
        .map(|(index, byte)| {
            if index % every == 0 {
                if byte == b'A' {
                    b'C'
                } else {
                    b'A'
                }
            } else {
                byte
            }
        })
        .collect();
    String::from_utf8(bytes).expect("mutated sequence")
}

/// Swap residues inside the same R4 class (should keep the R4 k-mer profile).
pub fn swap_within_r5_class(sequence: &str) -> String {
    swap_prefix_within_r5_class(sequence, sequence.len())
}

/// Swap residues inside the same R4 class for the first `prefix_len` residues.
///
/// The R4 symbol string stays identical, while the raw amino-acid k-mers inside
/// the swapped prefix change (useful for Layer 1 recall experiments).
pub fn swap_prefix_within_r5_class(sequence: &str, prefix_len: usize) -> String {
    let bytes: Vec<u8> = sequence
        .bytes()
        .enumerate()
        .map(|(index, byte)| {
            if index >= prefix_len {
                return byte;
            }
            match byte {
                b'D' => b'E',
                b'E' => b'D',
                b'K' => b'R',
                b'R' => b'K',
                b'H' => b'C',
                b'C' => b'H',
                b'A' => b'L',
                b'L' => b'A',
                b'M' => b'Q',
                b'Q' => b'M',
                b'V' => b'I',
                b'I' => b'V',
                b'F' => b'W',
                b'W' => b'F',
                b'Y' => b'T',
                b'T' => b'Y',
                b'N' => b'G',
                b'G' => b'S',
                b'S' => b'N',
                other => other,
            }
        })
        .collect();
    String::from_utf8(bytes).expect("swapped sequence")
}

pub struct TestIndex {
    pub dir: PathBuf,
    pub index_path: PathBuf,
    pub report: BuildReport,
}

/// Build a test index with explicit parameters.
pub fn build_test_index(
    label: &str,
    records: &[(&str, &str)],
    minimizer: MinimizerParams,
    r5_k: u32,
) -> TestIndex {
    let dir = temp_dir(label);
    let fasta = write_fasta(&dir.join("db.faa"), records);
    let index_path = dir.join("db.r5o");
    let params = BuildParams {
        minimizer,
        r5_k,
        species_rule: r4duomer::fasta::SpeciesRule::Auto,
        duplicate_policy: DuplicatePolicy::Error,
    };
    let report = build_index(&[fasta], &index_path, &params).expect("build index");
    TestIndex {
        dir,
        index_path,
        report,
    }
}

pub fn open_index(path: &Path) -> IndexReader {
    IndexReader::open(path).expect("open index")
}

/// Load all records of a FASTA file.
pub fn load_fasta(path: &Path) -> Vec<FastaRecord> {
    r4duomer::fasta::load_records(path).expect("load fasta")
}
