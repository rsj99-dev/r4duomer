//! Per-query two-layer search pipeline.
//!
//! Layer 1 retrieves a bounded candidate list with raw-AA minimizers; Layer 2
//! scores exactly those candidates with the single R4 dense k-mer channel and
//! ranks them.  No other scoring signal is mixed in.

use std::time::Instant;

use rayon::prelude::*;

use crate::candidate::{full_scan_candidates, retrieve, Layer1Params};
use crate::error::Result;
use crate::fasta::FastaRecord;
use crate::index::reader::IndexReader;
use crate::minimizer::{select, MinimizerParams};
use crate::r5hash::frequency::{FrequencyWeighting, IdfWeights};
use crate::r5hash::matched::scan_target;
use crate::r5hash::query_table::QueryR5Table;
use crate::result::{QueryResult, ScoredCandidate};
use crate::scoring::{prepare_query_into, score_prepared, QueryWeights, TfCap};
use crate::util::hash::FastMap;

/// Layer 2 options.
#[derive(Debug, Clone, Copy)]
pub struct Layer2Params {
    pub tf_cap: TfCap,
    pub weighting: FrequencyWeighting,
    /// Report only the first N candidates per query (0 = all).
    pub report_top: usize,
}

impl Default for Layer2Params {
    fn default() -> Self {
        Layer2Params {
            tf_cap: TfCap(Some(4)),
            weighting: FrequencyWeighting::Idf,
            report_top: 0,
        }
    }
}

/// Complete search parameter set.
#[derive(Debug, Clone, Copy, Default)]
pub struct SearchParams {
    pub layer1: Layer1Params,
    pub layer2: Layer2Params,
    /// Drop candidates whose target id equals the query id.
    pub exclude_self: bool,
    /// Ablation mode D: score every database protein and bypass Layer 1.
    pub full_scan: bool,
}

/// Reusable per-thread scratch buffers (no per-candidate allocation).
#[derive(Default)]
pub struct SearchScratch {
    query_table: QueryR5Table,
    prepared: QueryWeights,
    target_counts: FastMap<u32, u32>,
}

/// Total order helper: `NaN` ranks below every valid score.
#[inline]
fn rank_key(value: f64) -> f64 {
    if value.is_nan() {
        f64::NEG_INFINITY
    } else {
        value
    }
}

/// Run Layer 1 + Layer 2 for one query.
pub fn search_one(
    index: &IndexReader,
    record: &FastaRecord,
    params: &SearchParams,
    scratch: &mut SearchScratch,
) -> Result<QueryResult> {
    let started = Instant::now();
    let minimizer_params = MinimizerParams {
        k: index.minimizer_k(),
        w: index.minimizer_w(),
    };
    let extraction = select::extract(&record.sequence, minimizer_params);
    let retrieval = if params.full_scan {
        full_scan_candidates(index)?
    } else {
        retrieve(index, &extraction.codes, &params.layer1)?
    };

    let r5_k = index.r5_k();
    scratch.query_table.refill(&record.sequence, r5_k);

    let idf = IdfWeights::new(index.protein_count(), params.layer2.weighting);
    let weight_of = |key: u32| idf.weight(index.r5_df(key));
    prepare_query_into(
        &scratch.query_table.counts,
        weight_of,
        params.layer2.tf_cap,
        &mut scratch.prepared,
    );

    let mut scored_count = 0usize;
    let mut unscored_count = 0usize;
    let mut keyed_rows: Vec<(&str, ScoredCandidate)> =
        Vec::with_capacity(retrieval.candidates.len());
    for (index_in_layer1, hit) in retrieval.candidates.iter().enumerate() {
        let view = index.protein(hit.protein_id)?;
        if params.exclude_self && view.id == record.id {
            continue;
        }
        scan_target(view.sequence, r5_k, &mut scratch.target_counts);
        let similarity = score_prepared(
            &scratch.prepared,
            &scratch.query_table.counts,
            &scratch.target_counts,
            weight_of,
            params.layer2.tf_cap,
        );
        if similarity.valid {
            scored_count += 1;
        } else {
            unscored_count += 1;
        }
        keyed_rows.push((
            view.id,
            ScoredCandidate {
                protein_id: hit.protein_id,
                layer1_shared_minimizers: hit.shared_minimizers,
                layer1_minimizer_score: hit.layer1_score,
                layer1_candidate_rank: (index_in_layer1 + 1) as u32,
                similarity,
                similarity_rank: 0,
            },
        ));
    }

    // Primary key: R4 weighted Jaccard; stable secondary keys as documented.
    keyed_rows.sort_by(|(left_id, left), (right_id, right)| {
        rank_key(right.similarity.jaccard)
            .total_cmp(&rank_key(left.similarity.jaccard))
            .then_with(|| {
                rank_key(right.similarity.query_containment)
                    .total_cmp(&rank_key(left.similarity.query_containment))
            })
            .then_with(|| {
                right
                    .similarity
                    .shared_keys
                    .cmp(&left.similarity.shared_keys)
            })
            .then_with(|| left_id.cmp(right_id))
    });

    let mut rows: Vec<ScoredCandidate> = keyed_rows
        .into_iter()
        .enumerate()
        .map(|(rank, (_, mut row))| {
            row.similarity_rank = (rank + 1) as u32;
            row
        })
        .collect();
    if params.layer2.report_top > 0 && rows.len() > params.layer2.report_top {
        rows.truncate(params.layer2.report_top);
    }

    Ok(QueryResult {
        query_id: record.id.clone(),
        query_length: record.len(),
        query_minimizers: extraction.codes.len(),
        query_valid_kmers: scratch.query_table.stats.valid_kmers,
        retrieval: retrieval.stats,
        rows,
        scored_count,
        unscored_count,
        elapsed: started.elapsed(),
    })
}

/// Search a batch of queries on the current Rayon thread pool.
///
/// Result order always matches the input order, independent of the thread count.
pub fn search_batch(
    index: &IndexReader,
    records: &[FastaRecord],
    params: &SearchParams,
) -> Result<Vec<QueryResult>> {
    records
        .par_iter()
        .map_init(SearchScratch::default, |scratch, record| {
            search_one(index, record, params, scratch)
        })
        .collect()
}
