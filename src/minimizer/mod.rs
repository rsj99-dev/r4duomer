//! Layer 1: raw 20-amino-acid minimizer seed extraction.

pub mod encode;
pub mod select;

pub use encode::{encode_kmers, hash_kmer, mix64};
pub use select::{extract, MinimizerExtraction, MinimizerParams};

/// Hard limits accepted by the CLI (documented in `--help`).
pub const MIN_K: u32 = 3;
pub const MAX_K: u32 = 12;
pub const MIN_W: u32 = 1;
pub const MAX_W: u32 = 64;
