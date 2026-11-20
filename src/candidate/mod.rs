//! Layer 1 candidate retrieval (minimizer posting lists only).

pub mod retrieve;

pub use retrieve::{
    full_scan_candidates, retrieve, CandidateHit, HighFrequencyPolicy, Layer1Params,
    RetrievalResult, RetrievalStats,
};

/// Default candidate budget (Layer 1).
pub const DEFAULT_MAX_CANDIDATES: usize = 1000;
/// Default minimum number of shared minimizer keys.
pub const DEFAULT_MIN_SHARED_MINIMIZERS: u32 = 2;
/// Default high-frequency seed ratio.
pub const DEFAULT_MAX_SEED_DF_RATIO: f64 = 0.05;
/// Default safety threshold for one posting list.
pub const DEFAULT_MAX_POSTING_LEN: u64 = 2_000_000;
