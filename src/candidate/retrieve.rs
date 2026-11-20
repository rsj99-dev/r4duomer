//! Layer 1: retrieve candidates from the minimizer inverted index.
//!
//! Only shared **distinct minimizer keys** and their IDF weights are used.
//! Posting lists store protein ids without positions, and no collinear-chain or
//! diagonal-consistency score exists here.

use crate::error::Result;
use crate::index::reader::IndexReader;
use crate::r5hash::frequency::idf_from_df;
use crate::util::hash::FastMap;

/// Policy for seeds that are extremely common in the database.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HighFrequencyPolicy {
    /// Keep the seed but rely on IDF down-weighting (default).
    Downweight,
    /// Skip the seed entirely (performance experiment; recorded in the summary).
    Skip,
}

impl HighFrequencyPolicy {
    pub fn parse(value: &str) -> std::result::Result<Self, String> {
        match value.to_ascii_lowercase().as_str() {
            "downweight" => Ok(HighFrequencyPolicy::Downweight),
            "skip" => Ok(HighFrequencyPolicy::Skip),
            other => Err(format!(
                "unknown high-frequency policy '{other}' (expected 'downweight' or 'skip')"
            )),
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            HighFrequencyPolicy::Downweight => "downweight",
            HighFrequencyPolicy::Skip => "skip",
        }
    }
}

impl std::fmt::Display for HighFrequencyPolicy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.as_str())
    }
}

/// Layer 1 retrieval parameters.
#[derive(Debug, Clone, Copy)]
pub struct Layer1Params {
    pub max_candidates: usize,
    pub min_shared_minimizers: u32,
    pub max_seed_df_ratio: f64,
    pub high_frequency_policy: HighFrequencyPolicy,
    pub max_posting_len: u64,
}

impl Default for Layer1Params {
    fn default() -> Self {
        Layer1Params {
            max_candidates: crate::candidate::DEFAULT_MAX_CANDIDATES,
            min_shared_minimizers: crate::candidate::DEFAULT_MIN_SHARED_MINIMIZERS,
            max_seed_df_ratio: crate::candidate::DEFAULT_MAX_SEED_DF_RATIO,
            high_frequency_policy: HighFrequencyPolicy::Downweight,
            max_posting_len: crate::candidate::DEFAULT_MAX_POSTING_LEN,
        }
    }
}

/// One retrieved candidate with its Layer 1 evidence.
#[derive(Debug, Clone, Copy)]
pub struct CandidateHit {
    pub protein_id: u32,
    pub shared_minimizers: u32,
    pub shared_idf_weight: f64,
    /// `shared_idf_weight / query_total_idf_weight`, strictly in `[0, 1]`.
    pub layer1_score: f64,
}

/// Diagnostics of one Layer 1 lookup.
#[derive(Debug, Clone, Default)]
pub struct RetrievalStats {
    pub query_distinct_minimizers: usize,
    pub query_total_idf_weight: f64,
    pub effective_min_shared: u32,
    pub skipped_high_frequency: u32,
    pub skipped_oversized_postings: u32,
    pub candidates_before_cutoff: usize,
    pub truncated: bool,
    /// True when Layer 1 was bypassed for the ablation mode.
    pub full_scan: bool,
}

/// Result of one Layer 1 retrieval.
#[derive(Debug, Clone, Default)]
pub struct RetrievalResult {
    pub candidates: Vec<CandidateHit>,
    pub stats: RetrievalStats,
}

#[inline]
fn posting_df_as_u32(posting_count: u64) -> u32 {
    posting_count.min(u32::MAX as u64) as u32
}

/// Ablation mode D: return every database protein as a candidate.
///
/// This bypasses the minimizer index completely and exists only to measure the
/// Layer 1 speed-up (or to inspect what Layer 1 missed).  No shared-minimizer
/// evidence is produced, so `layer1_*` fields are zero.
pub fn full_scan_candidates(index: &IndexReader) -> Result<RetrievalResult> {
    let protein_count = index.protein_count();
    if protein_count > u32::MAX as u64 {
        return Err(crate::error::R5Error::InvalidParameter(
            "full scan requires fewer than 2^32 proteins".to_string(),
        ));
    }
    let mut candidates = Vec::with_capacity(protein_count as usize);
    for protein_id in 0..protein_count {
        candidates.push(CandidateHit {
            protein_id: protein_id as u32,
            shared_minimizers: 0,
            shared_idf_weight: 0.0,
            layer1_score: 0.0,
        });
    }
    let stats = RetrievalStats {
        candidates_before_cutoff: candidates.len(),
        full_scan: true,
        ..Default::default()
    };
    Ok(RetrievalResult { candidates, stats })
}

/// Retrieve candidates for one query given its distinct minimizer codes.
///
/// `query_codes` must be sorted and de-duplicated (see
/// [`crate::minimizer::select::extract`]), which makes the traversal and every
/// floating-point accumulation order deterministic.
pub fn retrieve(
    index: &IndexReader,
    query_codes: &[u64],
    params: &Layer1Params,
) -> Result<RetrievalResult> {
    let mut stats = RetrievalStats {
        query_distinct_minimizers: query_codes.len(),
        ..Default::default()
    };
    if query_codes.is_empty() {
        return Ok(RetrievalResult {
            candidates: Vec::new(),
            stats,
        });
    }

    let protein_count = index.protein_count();
    let protein_count_f = protein_count as f64;
    let effective_min = params
        .min_shared_minimizers
        .min(query_codes.len() as u32)
        .max(1);
    stats.effective_min_shared = effective_min;

    // Query-side total IDF weight: every distinct query seed, whether indexed or not.
    // Seed records are cached so the binary search runs only once per key.
    let mut total_idf = 0.0f64;
    let mut seeds: Vec<Option<crate::index::format::SeedRecord>> =
        Vec::with_capacity(query_codes.len());
    for &code in query_codes {
        let seed = index.seed_lookup(code)?;
        let df = seed
            .as_ref()
            .map(|record| posting_df_as_u32(record.posting_count))
            .unwrap_or(0);
        total_idf += idf_from_df(protein_count, df);
        seeds.push(seed);
    }
    stats.query_total_idf_weight = total_idf;
    let denominator = total_idf.max(f64::MIN_POSITIVE);

    // Accumulate shared-key counts and shared IDF weights per candidate.
    let mut accumulator: FastMap<u32, (u32, f64)> = FastMap::default();
    for seed in seeds.into_iter().flatten() {
        let df_ratio = if protein_count == 0 {
            0.0
        } else {
            seed.posting_count as f64 / protein_count_f
        };
        if params.high_frequency_policy == HighFrequencyPolicy::Skip
            && df_ratio > params.max_seed_df_ratio
        {
            stats.skipped_high_frequency += 1;
            continue;
        }
        if seed.posting_count > params.max_posting_len {
            stats.skipped_oversized_postings += 1;
            continue;
        }
        let weight = idf_from_df(protein_count, posting_df_as_u32(seed.posting_count));
        index.decode_postings(&seed, |protein_id| {
            let entry = accumulator.entry(protein_id).or_insert((0u32, 0.0));
            entry.0 += 1;
            entry.1 += weight;
        })?;
    }

    let mut hits: Vec<CandidateHit> = accumulator
        .into_iter()
        .filter(|(_, (shared, _))| *shared >= effective_min)
        .map(|(protein_id, (shared, weight))| CandidateHit {
            protein_id,
            shared_minimizers: shared,
            shared_idf_weight: weight,
            layer1_score: (weight / denominator).clamp(0.0, 1.0),
        })
        .collect();

    hits.sort_by(|left, right| {
        right
            .layer1_score
            .partial_cmp(&left.layer1_score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| right.shared_minimizers.cmp(&left.shared_minimizers))
            .then_with(|| left.protein_id.cmp(&right.protein_id))
    });
    stats.candidates_before_cutoff = hits.len();
    if params.max_candidates > 0 && hits.len() > params.max_candidates {
        hits.truncate(params.max_candidates);
        stats.truncated = true;
    }

    Ok(RetrievalResult {
        candidates: hits,
        stats,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_parameters_match_documented_values() {
        let params = Layer1Params::default();
        assert_eq!(params.max_candidates, 1000);
        assert_eq!(params.min_shared_minimizers, 2);
        assert!((params.max_seed_df_ratio - 0.05).abs() < 1e-12);
        assert_eq!(
            params.high_frequency_policy,
            HighFrequencyPolicy::Downweight
        );
    }

    #[test]
    fn policy_parsing_accepts_documented_values() {
        assert_eq!(
            HighFrequencyPolicy::parse("downweight").unwrap(),
            HighFrequencyPolicy::Downweight
        );
        assert_eq!(
            HighFrequencyPolicy::parse("SKIP").unwrap(),
            HighFrequencyPolicy::Skip
        );
        assert!(HighFrequencyPolicy::parse("drop").is_err());
    }
}
