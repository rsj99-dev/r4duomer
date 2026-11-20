//! Command-line interface definitions.

use std::path::PathBuf;

use clap::{Args, Parser, Subcommand};

use crate::candidate::HighFrequencyPolicy;
use crate::fasta::SpeciesRule;
use crate::index::DuplicatePolicy;
use crate::r5hash::frequency::FrequencyWeighting;

/// R5 DuoMer: two-layer protein candidate retrieval and R5 similarity ranking.
#[derive(Debug, Parser)]
#[command(
    name = "r5duomer",
    version,
    about = "R5 DuoMer: sparse raw-AA minimizer retrieval + dense single-channel R5 k-mer similarity ranking",
    long_about = "R5 DuoMer (r5duomer) is a Rust protein search tool. \
Layer 1 retrieves candidates with sparse raw 20-AA minimizers; Layer 2 scores exactly \
those candidates with dense R5 reduced-alphabet k-mer frequencies (IDF weighting, \
TF saturation) and ranks them. Output scores are similarity metrics, not alignment \
statistics: no E-value, bit score or identity is produced."
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Debug, Subcommand)]
pub enum Command {
    /// Build a reusable index (.r5o) from one or more protein FASTA files
    Build(BuildArgs),
    /// Search query proteins against an existing index
    Search(SearchArgs),
    /// Build (or reuse) an index and search every database protein against it
    #[command(name = "all-vs-all")]
    AllVsAll(AllVsAllArgs),
    /// Print index metadata, parameters and database fingerprint
    Inspect(InspectArgs),
    /// Print R5 encoded sequences for inspection
    #[command(name = "r5-encode")]
    R5Encode(R5EncodeArgs),
}

/// Layer 1 retrieval parameters.
#[derive(Debug, Clone, Copy, Args)]
pub struct Layer1Args {
    /// Maximum number of Layer 1 candidates per query (0 = no count cut-off)
    #[arg(long, default_value_t = crate::candidate::DEFAULT_MAX_CANDIDATES, value_name = "N")]
    pub max_candidates: usize,

    /// Minimum number of shared distinct minimizer keys required for a candidate
    #[arg(
        long,
        default_value_t = crate::candidate::DEFAULT_MIN_SHARED_MINIMIZERS,
        value_name = "N"
    )]
    pub min_shared_minimizers: u32,

    /// Seeds with df/N above this ratio are reported (and skipped with --high-frequency-policy skip)
    #[arg(
        long,
        default_value_t = crate::candidate::DEFAULT_MAX_SEED_DF_RATIO,
        value_name = "RATIO"
    )]
    pub max_seed_df_ratio: f64,

    /// How very common seeds are handled: downweight (IDF only, default) or skip
    #[arg(
        long,
        default_value = "downweight",
        value_name = "downweight|skip",
        value_parser = parse_high_frequency_policy
    )]
    pub high_frequency_policy: HighFrequencyPolicy,

    /// Safety threshold: posting lists longer than this are skipped and reported
    #[arg(
        long,
        default_value_t = crate::candidate::DEFAULT_MAX_POSTING_LEN,
        value_name = "N"
    )]
    pub max_posting_len: u64,
}

/// Layer 2 scoring parameters.
#[derive(Debug, Clone, Args)]
pub struct Layer2Args {
    /// Per-protein cap for one R5 k-mer frequency (integer or 'unlimited')
    #[arg(long, default_value = "4", value_name = "N|unlimited")]
    pub tf_cap: String,

    /// R5 k-mer weighting: idf (database document frequency) or none (flat, ablation only)
    #[arg(
        long,
        default_value = "idf",
        value_name = "idf|none",
        value_parser = parse_frequency_weighting
    )]
    pub r5_frequency_weighting: FrequencyWeighting,

    /// Report only the first N ranked candidates per query (0 = report all)
    #[arg(long, default_value_t = 0, value_name = "N")]
    pub report_top: usize,
}

#[derive(Debug, Args)]
pub struct BuildArgs {
    /// Protein FASTA database file(s); .faa/.fa/.fasta, repeatable
    #[arg(long = "db", required = true, num_args = 1.., value_name = "FASTA")]
    pub db: Vec<PathBuf>,

    /// Output index path (recommended extension: .r5o)
    #[arg(long, value_name = "INDEX")]
    pub out: PathBuf,

    /// Layer 1 minimizer k-mer length in residues (3-12)
    #[arg(long, default_value_t = 5, value_name = "K")]
    pub minimizer_k: u32,

    /// Layer 1 minimizer window size in consecutive k-mers (1-64)
    #[arg(long, default_value_t = 4, value_name = "W")]
    pub minimizer_w: u32,

    /// R5 k-mer length used for the stored document-frequency table (4-10)
    #[arg(long, default_value_t = 7, value_name = "K")]
    pub r5_k: u32,

    /// Duplicate protein id policy: error (default) or rename
    #[arg(
        long,
        default_value = "error",
        value_name = "error|rename",
        value_parser = parse_duplicate_policy
    )]
    pub on_duplicate_id: DuplicatePolicy,

    /// Species label extraction from headers: auto (OS= or [..]) or none
    #[arg(
        long,
        default_value = "auto",
        value_name = "auto|none",
        value_parser = parse_species_rule
    )]
    pub species_rule: SpeciesRule,

    /// Worker threads (default: all logical cores)
    #[arg(long, value_name = "N")]
    pub threads: Option<usize>,

    /// Suppress progress messages on stderr
    #[arg(long)]
    pub quiet: bool,
}

#[derive(Debug, Args)]
pub struct SearchArgs {
    /// Query protein FASTA file(s); .faa/.fa/.fasta, repeatable
    #[arg(long = "query", required = true, num_args = 1.., value_name = "FASTA")]
    pub query: Vec<PathBuf>,

    /// Index file produced by `r5duomer build`
    #[arg(long, value_name = "INDEX")]
    pub index: PathBuf,

    /// Main TSV output (one row per reported candidate)
    #[arg(long, default_value = "results.tsv", value_name = "TSV")]
    pub out: PathBuf,

    /// Optional per-query summary TSV
    #[arg(long, value_name = "TSV")]
    pub summary: Option<PathBuf>,

    /// Optional run + per-query JSON summary (includes all parameters)
    #[arg(long = "summary-json", value_name = "JSON")]
    pub summary_json: Option<PathBuf>,

    /// Refuse to search unless the index database fingerprint matches this hex value
    #[arg(long = "expect-fingerprint", value_name = "HEX")]
    pub expect_fingerprint: Option<String>,

    #[command(flatten)]
    pub layer1: Layer1Args,

    #[command(flatten)]
    pub layer2: Layer2Args,

    /// Drop candidates whose target id equals the query id
    #[arg(long)]
    pub exclude_self: bool,

    /// Ablation D only: skip Layer 1 and score every database protein (slow)
    #[arg(long = "full-scan")]
    pub full_scan: bool,

    /// Worker threads (default: all logical cores)
    #[arg(long, value_name = "N")]
    pub threads: Option<usize>,

    /// Suppress progress messages on stderr
    #[arg(long)]
    pub quiet: bool,
}

#[derive(Debug, Args)]
pub struct AllVsAllArgs {
    /// Input FASTA file(s) or directories containing .faa/.fa/.fasta files
    #[arg(long = "input", required = true, num_args = 1.., value_name = "PATH")]
    pub input: Vec<PathBuf>,

    /// Output TSV for all candidate pairs
    #[arg(long, default_value = "all_vs_all.tsv", value_name = "TSV")]
    pub out: PathBuf,

    /// Reuse an existing index instead of building one
    #[arg(long, value_name = "INDEX")]
    pub index: Option<PathBuf>,

    /// Where to write the derived index (default: <out>.r5o)
    #[arg(long = "index-out", value_name = "INDEX")]
    pub index_out: Option<PathBuf>,

    /// Exclude self hits (same protein id on both sides)
    #[arg(long)]
    pub exclude_self: bool,

    /// Ablation D only: skip Layer 1 and score every database protein (slow)
    #[arg(long = "full-scan")]
    pub full_scan: bool,

    /// Layer 1 minimizer k-mer length (build only)
    #[arg(long, default_value_t = 5, value_name = "K")]
    pub minimizer_k: u32,

    /// Layer 1 minimizer window size (build only)
    #[arg(long, default_value_t = 4, value_name = "W")]
    pub minimizer_w: u32,

    /// R5 k-mer length (build only)
    #[arg(long, default_value_t = 7, value_name = "K")]
    pub r5_k: u32,

    /// Duplicate protein id policy for the derived index
    #[arg(
        long,
        default_value = "error",
        value_name = "error|rename",
        value_parser = parse_duplicate_policy
    )]
    pub on_duplicate_id: DuplicatePolicy,

    /// Species label extraction for the derived index
    #[arg(
        long,
        default_value = "auto",
        value_name = "auto|none",
        value_parser = parse_species_rule
    )]
    pub species_rule: SpeciesRule,

    /// Optional per-query summary TSV
    #[arg(long, value_name = "TSV")]
    pub summary: Option<PathBuf>,

    /// Optional JSON summary
    #[arg(long = "summary-json", value_name = "JSON")]
    pub summary_json: Option<PathBuf>,

    /// Refuse to reuse an index whose database fingerprint differs from this hex value
    #[arg(long = "expect-fingerprint", value_name = "HEX")]
    pub expect_fingerprint: Option<String>,

    #[command(flatten)]
    pub layer1: Layer1Args,

    #[command(flatten)]
    pub layer2: Layer2Args,

    /// Worker threads (default: all logical cores)
    #[arg(long, value_name = "N")]
    pub threads: Option<usize>,

    /// Suppress progress messages on stderr
    #[arg(long)]
    pub quiet: bool,
}

#[derive(Debug, Args)]
pub struct InspectArgs {
    /// Index file produced by `r5duomer build`
    #[arg(long, value_name = "INDEX")]
    pub index: PathBuf,
}

#[derive(Debug, Args)]
pub struct R5EncodeArgs {
    /// Protein FASTA input(s)
    #[arg(long = "input", required = true, num_args = 1.., value_name = "FASTA")]
    pub input: Vec<PathBuf>,

    /// Write to this file instead of stdout
    #[arg(long, value_name = "FILE")]
    pub out: Option<PathBuf>,

    /// Wrap encoded lines at this width (0 = no wrapping)
    #[arg(long, default_value_t = 80, value_name = "N")]
    pub line_width: usize,
}

fn parse_high_frequency_policy(value: &str) -> Result<HighFrequencyPolicy, String> {
    HighFrequencyPolicy::parse(value)
}

fn parse_frequency_weighting(value: &str) -> Result<FrequencyWeighting, String> {
    FrequencyWeighting::parse(value)
}

fn parse_duplicate_policy(value: &str) -> Result<DuplicatePolicy, String> {
    DuplicatePolicy::parse(value)
}

fn parse_species_rule(value: &str) -> Result<SpeciesRule, String> {
    SpeciesRule::parse(value)
}

/// `--tf-cap` parser: a positive integer or `unlimited`/`none`.
pub fn parse_tf_cap(value: &str) -> Result<crate::scoring::TfCap, String> {
    let trimmed = value.trim();
    if trimmed.eq_ignore_ascii_case("unlimited") || trimmed.eq_ignore_ascii_case("none") {
        return Ok(crate::scoring::TfCap::unlimited());
    }
    let parsed: u32 = trimmed.parse().map_err(|_| {
        format!("invalid --tf-cap '{value}' (expected an integer, 'unlimited' or 'none')")
    })?;
    if parsed == 0 {
        return Err("--tf-cap must be >= 1 or 'unlimited'".to_string());
    }
    Ok(crate::scoring::TfCap(Some(parsed)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tf_cap_parsing_accepts_numbers_and_unlimited() {
        assert_eq!(parse_tf_cap("4").unwrap(), crate::scoring::TfCap(Some(4)));
        assert_eq!(
            parse_tf_cap("unlimited").unwrap(),
            crate::scoring::TfCap::unlimited()
        );
        assert_eq!(
            parse_tf_cap("NONE").unwrap(),
            crate::scoring::TfCap::unlimited()
        );
        assert!(parse_tf_cap("0").is_err());
        assert!(parse_tf_cap("many").is_err());
    }
}
