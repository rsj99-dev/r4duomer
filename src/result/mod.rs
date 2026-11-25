//! Result types and output writers.

pub mod summary;
pub mod tsv;

use std::time::Duration;

use crate::candidate::RetrievalStats;
use crate::scoring::Similarity;

/// Status for candidates that were retrieved and successfully scored.
pub const STATUS_RETRIEVED: &str = "retrieved_candidate";
/// Status for candidates without a valid R4 k-mer vector (never a high score).
pub const STATUS_UNSCORED: &str = "unscored_invalid_sequence";

/// One scored candidate row.
#[derive(Debug, Clone)]
pub struct ScoredCandidate {
    pub protein_id: u32,
    /// Layer 1 shared distinct minimizer count.
    pub layer1_shared_minimizers: u32,
    /// Layer 1 IDF-normalised seed score (recall ranking only).
    pub layer1_minimizer_score: f64,
    /// 1-based rank of the candidate in the Layer 1 pre-sort.
    pub layer1_candidate_rank: u32,
    pub similarity: Similarity,
    /// 1-based final rank by R4 similarity (stable secondary keys).
    pub similarity_rank: u32,
}

impl ScoredCandidate {
    pub fn status(&self) -> &'static str {
        if self.similarity.valid {
            STATUS_RETRIEVED
        } else {
            STATUS_UNSCORED
        }
    }
}

/// Everything produced for one query.
#[derive(Debug, Clone)]
pub struct QueryResult {
    pub query_id: String,
    pub query_length: usize,
    pub query_minimizers: usize,
    pub query_valid_kmers: u64,
    pub retrieval: RetrievalStats,
    pub rows: Vec<ScoredCandidate>,
    pub scored_count: usize,
    pub unscored_count: usize,
    pub elapsed: Duration,
}

impl QueryResult {
    /// Top ranked candidate with a valid score (rows are already sorted).
    pub fn top_scored(&self) -> Option<&ScoredCandidate> {
        self.rows.iter().find(|row| row.similarity.valid)
    }
}
