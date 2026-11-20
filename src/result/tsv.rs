//! Streaming TSV writers for candidate results and per-query summaries.
//!
//! Rows are formatted into a reusable `String` buffer and flushed in chunks; the
//! whole result set is never held in memory.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::error::{IoContext, Result};
use crate::index::reader::IndexReader;
use crate::result::{QueryResult, ScoredCandidate};

/// Main result columns, in the documented order.
pub const CANDIDATE_COLUMNS: [&str; 19] = [
    "query_id",
    "target_id",
    "target_header",
    "source_file",
    "species_label",
    "layer1_shared_minimizers",
    "layer1_minimizer_score",
    "layer1_candidate_rank",
    "r5_k",
    "r5_shared_kmer_keys",
    "r5_intersection_weight",
    "r5_union_weight",
    "r5_weighted_jaccard",
    "r5_weighted_dice",
    "r5_query_containment",
    "r5_target_containment",
    "r5_similarity_score",
    "similarity_rank",
    "candidate_status",
];

/// Per-query summary columns.
pub const SUMMARY_COLUMNS: [&str; 13] = [
    "query_id",
    "query_length",
    "query_minimizers",
    "layer1_candidates",
    "layer1_truncated",
    "layer1_skipped_high_frequency",
    "layer1_skipped_oversized_postings",
    "layer2_scored",
    "layer2_unscored",
    "reported_candidates",
    "top_target_id",
    "top_similarity_score",
    "elapsed_ms",
];

fn push_sanitized(out: &mut String, text: &str) {
    for ch in text.chars() {
        match ch {
            '\t' | '\n' | '\r' => out.push(' '),
            other => out.push(other),
        }
    }
}

fn push_float(out: &mut String, value: f64) {
    if value.is_nan() {
        out.push_str("NA");
    } else {
        use std::fmt::Write as _;
        let _ = write!(out, "{value:.6}");
    }
}

fn push_integer(out: &mut String, value: u64) {
    use std::fmt::Write as _;
    let _ = write!(out, "{value}");
}

/// Buffered writer for the main candidate TSV.
pub struct CandidateTsv {
    writer: BufWriter<File>,
    path: PathBuf,
    line: String,
}

impl CandidateTsv {
    pub fn create(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let file = File::create(&path).with_path(&path)?;
        Ok(CandidateTsv {
            writer: BufWriter::with_capacity(1 << 20, file),
            path,
            line: String::with_capacity(512),
        })
    }

    pub fn write_header(&mut self) -> Result<()> {
        let header = CANDIDATE_COLUMNS.join("\t");
        self.writer
            .write_all(header.as_bytes())
            .with_path(&self.path)?;
        self.writer.write_all(b"\n").with_path(&self.path)?;
        Ok(())
    }

    /// Write one candidate row, resolving header/species/source from the index.
    pub fn write_row(
        &mut self,
        index: &IndexReader,
        query_id: &str,
        r5_k: u32,
        row: &ScoredCandidate,
    ) -> Result<()> {
        let target = index.protein(row.protein_id)?;
        let similarity = &row.similarity;
        self.line.clear();
        push_sanitized(&mut self.line, query_id);
        self.line.push('\t');
        push_sanitized(&mut self.line, target.id);
        self.line.push('\t');
        push_sanitized(&mut self.line, target.header);
        self.line.push('\t');
        push_sanitized(&mut self.line, target.source_file);
        self.line.push('\t');
        push_sanitized(&mut self.line, target.species);
        self.line.push('\t');
        push_integer(&mut self.line, row.layer1_shared_minimizers as u64);
        self.line.push('\t');
        push_float(&mut self.line, row.layer1_minimizer_score);
        self.line.push('\t');
        push_integer(&mut self.line, row.layer1_candidate_rank as u64);
        self.line.push('\t');
        push_integer(&mut self.line, r5_k as u64);
        self.line.push('\t');
        push_integer(&mut self.line, similarity.shared_keys as u64);
        self.line.push('\t');
        push_float(&mut self.line, similarity.intersection);
        self.line.push('\t');
        push_float(&mut self.line, similarity.union);
        self.line.push('\t');
        push_float(&mut self.line, similarity.jaccard);
        self.line.push('\t');
        push_float(&mut self.line, similarity.dice);
        self.line.push('\t');
        push_float(&mut self.line, similarity.query_containment);
        self.line.push('\t');
        push_float(&mut self.line, similarity.target_containment);
        self.line.push('\t');
        push_float(&mut self.line, similarity.jaccard);
        self.line.push('\t');
        push_integer(&mut self.line, row.similarity_rank as u64);
        self.line.push('\t');
        self.line.push_str(row.status());
        self.line.push('\n');
        self.writer
            .write_all(self.line.as_bytes())
            .with_path(&self.path)
    }

    pub fn flush(&mut self) -> Result<()> {
        self.writer.flush().with_path(&self.path)
    }
}

/// Buffered writer for the per-query summary TSV.
pub struct SummaryTsv {
    writer: BufWriter<File>,
    path: PathBuf,
    line: String,
}

impl SummaryTsv {
    pub fn create(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let file = File::create(&path).with_path(&path)?;
        Ok(SummaryTsv {
            writer: BufWriter::with_capacity(1 << 16, file),
            path,
            line: String::with_capacity(256),
        })
    }

    pub fn write_header(&mut self) -> Result<()> {
        let header = SUMMARY_COLUMNS.join("\t");
        self.writer
            .write_all(header.as_bytes())
            .with_path(&self.path)?;
        self.writer.write_all(b"\n").with_path(&self.path)?;
        Ok(())
    }

    pub fn write_query(
        &mut self,
        index: &IndexReader,
        result: &QueryResult,
        reported_count: usize,
    ) -> Result<()> {
        let (top_target, top_score) = match result.top_scored() {
            Some(row) => {
                let target = index.protein(row.protein_id)?;
                (Some(target.id.to_string()), Some(row.similarity.jaccard))
            }
            None => (None, None),
        };
        self.line.clear();
        push_sanitized(&mut self.line, &result.query_id);
        self.line.push('\t');
        push_integer(&mut self.line, result.query_length as u64);
        self.line.push('\t');
        push_integer(&mut self.line, result.query_minimizers as u64);
        self.line.push('\t');
        push_integer(
            &mut self.line,
            result.retrieval.candidates_before_cutoff as u64,
        );
        self.line.push('\t');
        self.line.push_str(if result.retrieval.truncated {
            "true"
        } else {
            "false"
        });
        self.line.push('\t');
        push_integer(
            &mut self.line,
            result.retrieval.skipped_high_frequency as u64,
        );
        self.line.push('\t');
        push_integer(
            &mut self.line,
            result.retrieval.skipped_oversized_postings as u64,
        );
        self.line.push('\t');
        push_integer(&mut self.line, result.scored_count as u64);
        self.line.push('\t');
        push_integer(&mut self.line, result.unscored_count as u64);
        self.line.push('\t');
        push_integer(&mut self.line, reported_count as u64);
        self.line.push('\t');
        match &top_target {
            Some(id) => push_sanitized(&mut self.line, id),
            None => self.line.push_str("NA"),
        }
        self.line.push('\t');
        match top_score {
            Some(score) => push_float(&mut self.line, score),
            None => self.line.push_str("NA"),
        }
        self.line.push('\t');
        push_integer(&mut self.line, result.elapsed.as_millis() as u64);
        self.line.push('\n');
        self.writer
            .write_all(self.line.as_bytes())
            .with_path(&self.path)
    }

    pub fn flush(&mut self) -> Result<()> {
        self.writer.flush().with_path(&self.path)
    }
}
