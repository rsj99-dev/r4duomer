//! Run-level and per-query summaries (JSON).
//!
//! The JSON summary carries the complete algorithm parameter set, the database
//! fingerprint, timing, peak RSS (when obtainable) and per-query diagnostics.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use serde::Serialize;

use crate::error::{IoContext, Result};
use crate::index::reader::IndexReader;
use crate::result::QueryResult;

/// Complete parameter snapshot of one run.
#[derive(Debug, Clone, Serialize)]
pub struct ParameterSummary {
    pub minimizer_k: u32,
    pub minimizer_w: u32,
    pub r5_k: u32,
    pub r5_mapping_version: u32,
    pub r5_frequency_weighting: String,
    pub tf_cap: String,
    pub max_candidates: usize,
    pub min_shared_minimizers: u32,
    pub max_seed_df_ratio: f64,
    pub high_frequency_policy: String,
    pub max_posting_len: u64,
    pub report_top: usize,
    pub threads: usize,
    pub exclude_self: bool,
    pub full_scan: bool,
}

/// Diagnostics for one query.
#[derive(Debug, Clone, Serialize)]
pub struct QuerySummary {
    pub query_id: String,
    pub query_length: usize,
    pub query_minimizers: usize,
    pub query_r5_kmers: u64,
    pub layer1_candidates: usize,
    pub layer1_truncated: bool,
    pub layer1_full_scan: bool,
    pub layer1_skipped_high_frequency: u32,
    pub layer1_skipped_oversized_postings: u32,
    pub layer2_scored: usize,
    pub layer2_unscored: usize,
    pub reported_candidates: usize,
    pub top_target_id: Option<String>,
    pub top_similarity_score: Option<f64>,
    pub elapsed_ms: u128,
}

impl QuerySummary {
    pub fn from_result(
        result: &QueryResult,
        index: &IndexReader,
        reported_candidates: usize,
    ) -> Result<Self> {
        let (top_target_id, top_similarity_score) = match result.top_scored() {
            Some(row) => (
                Some(index.protein(row.protein_id)?.id.to_string()),
                Some(row.similarity.jaccard),
            ),
            None => (None, None),
        };
        Ok(QuerySummary {
            query_id: result.query_id.clone(),
            query_length: result.query_length,
            query_minimizers: result.query_minimizers,
            query_r5_kmers: result.query_valid_kmers,
            layer1_candidates: result.retrieval.candidates_before_cutoff,
            layer1_truncated: result.retrieval.truncated,
            layer1_full_scan: result.retrieval.full_scan,
            layer1_skipped_high_frequency: result.retrieval.skipped_high_frequency,
            layer1_skipped_oversized_postings: result.retrieval.skipped_oversized_postings,
            layer2_scored: result.scored_count,
            layer2_unscored: result.unscored_count,
            reported_candidates,
            top_target_id,
            top_similarity_score,
            elapsed_ms: result.elapsed.as_millis(),
        })
    }
}

/// Complete JSON summary of one `search` / `all-vs-all` run.
#[derive(Debug, Clone, Serialize)]
pub struct RunSummary {
    pub tool: String,
    pub version: String,
    pub command: String,
    pub index_path: String,
    pub index_bytes: u64,
    pub database_fingerprint: String,
    pub database_proteins: u64,
    pub database_residues: u64,
    pub database_seeds: u64,
    pub database_r5_df_keys: u64,
    pub query_files: Vec<String>,
    pub query_count: usize,
    pub candidates_written: u64,
    pub elapsed_seconds: f64,
    pub peak_rss_mb: Option<f64>,
    pub parameters: ParameterSummary,
    pub queries: Vec<QuerySummary>,
    pub notes: Vec<String>,
}

impl RunSummary {
    pub fn write_json(&self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        let file = File::create(path).with_path(path)?;
        let mut writer = BufWriter::with_capacity(1 << 16, file);
        serde_json::to_writer_pretty(&mut writer, self).map_err(|error| {
            crate::error::R5Error::msg(format!("JSON serialisation failed: {error}"))
        })?;
        writer.write_all(b"\n").with_path(path)?;
        writer.flush().with_path(path)
    }
}

/// Standard disclaimers attached to every run summary.
pub fn standard_notes() -> Vec<String> {
    vec![
        "r5_similarity_score is the IDF-weighted Jaccard similarity of R5 k-mer frequency vectors, not an alignment statistic.".to_string(),
        "No E-value, bit score, percent identity or ortholog/paralog label is computed or implied by v1.0.".to_string(),
        "Candidates are retrieved by raw-amino-acid minimizers; Layer 2 scores only those candidates and never scans the whole database.".to_string(),
        "layer1_minimizer_score is used for recall ranking and the candidate budget only; it is not added to the Layer 2 score.".to_string(),
    ]
}
