//! R4duomer: two-layer protein candidate retrieval.
//!
//! * **Layer 1** – sparse raw 20-amino-acid minimizer inverted index (recall).
//! * **Layer 2** – single-channel R4 reduced-alphabet dense k-mer frequency
//!   similarity with IDF weighting and TF saturation (ranking).
//!
//! The crate deliberately separates retrieval from scoring: Layer 1 never sees
//! R4 data, Layer 2 only processes Layer 1 candidates, and no alignment
//! statistics (E-value, bit score, identity) are produced anywhere.

pub mod alphabet;
pub mod candidate;
pub mod cli;
pub mod commands;
pub mod error;
pub mod fasta;
pub mod index;
pub mod minimizer;
pub mod r5hash;
pub mod result;
pub mod scoring;
pub mod search;
pub mod util;

/// CLI / report tool name.
pub const TOOL_NAME: &str = "r4duomer";

/// Crate version taken from `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
