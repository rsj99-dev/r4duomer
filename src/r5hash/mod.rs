//! Layer 2: single-channel R4 dense k-mer hashing.
//!
//! There is exactly one Layer 2 channel (`R5`); no raw 20-AA dense channel exists
//! and no positional information is stored or scored.

pub mod frequency;
pub mod kmer;
pub mod matched;
pub mod query_table;

pub use kmer::{count_kmers, KmerScanStats, MAX_R5_K, MIN_R5_K};
pub use query_table::QueryR5Table;
