//! End-to-end Layer 1 + Layer 2 behaviour on synthetic protein sets.

mod common;

use common::*;
use r5duomer::fasta::FastaRecord;
use r5duomer::index::IndexReader;
use r5duomer::minimizer::select::MinimizerParams;
use r5duomer::result::QueryResult;
use r5duomer::search::{search_batch, Layer2Params, SearchParams};

fn search_on_pool(
    threads: usize,
    index: &IndexReader,
    records: &[FastaRecord],
    params: &SearchParams,
) -> Vec<QueryResult> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("pool");
    pool.install(|| search_batch(index, records, params).expect("search"))
}

fn default_params() -> SearchParams {
    SearchParams {
        layer1: Default::default(),
        layer2: Layer2Params::default(),
        exclude_self: false,
        full_scan: false,
    }
}

struct Fixture {
    index_path: std::path::PathBuf,
    query: FastaRecord,
}

fn build_fixture(label: &str, length: usize) -> Fixture {
    let base = random_protein(7, length);
    let variants: Vec<(&'static str, String)> = vec![
        ("exact_copy", base.clone()),
        // Identical R5 symbol string, but the swapped prefix destroys raw 5-mers,
        // so it must still be retrievable through the untouched tail.
        (
            "same_r5_partial",
            swap_prefix_within_r5_class(&base, length * 3 / 5),
        ),
        ("few_substitutions", mutate_every(&base, 25)),
        ("short_fragment", base.chars().take(length / 2).collect()),
        ("many_substitutions", mutate_every(&base, 4)),
        ("unrelated", random_protein(99, length)),
        ("low_complexity", "A".repeat(length)),
    ];
    let records: Vec<(&str, &str)> = variants
        .iter()
        .map(|(name, sequence)| (*name, sequence.as_str()))
        .collect();
    let test_index = build_test_index(label, &records, MinimizerParams { k: 5, w: 4 }, 7);
    Fixture {
        index_path: test_index.index_path,
        query: FastaRecord::from_raw("query_protein", base.as_bytes(), "query.faa"),
    }
}

fn target_ids(index: &IndexReader, result: &QueryResult) -> Vec<String> {
    result
        .rows
        .iter()
        .map(|row| index.protein(row.protein_id).unwrap().id.to_string())
        .collect()
}

#[test]
fn exact_copy_ranks_first_with_score_one() {
    let fixture = build_fixture("e2e_rank", 260);
    let index = open_index(&fixture.index_path);
    let params = default_params();
    let results = search_on_pool(4, &index, std::slice::from_ref(&fixture.query), &params);
    let result = &results[0];
    assert!(
        result.scored_count >= 3,
        "expected several scored candidates"
    );
    assert_eq!(
        result.scored_count + result.unscored_count,
        result.rows.len()
    );

    let ids = target_ids(&index, result);
    assert_eq!(ids[0], "exact_copy", "ranking was {ids:?}");
    let top = &result.rows[0];
    assert!((top.similarity.jaccard - 1.0).abs() < 1e-9);
    assert_eq!(top.similarity_rank, 1);
    assert_eq!(top.status(), r5duomer::result::STATUS_RETRIEVED);

    // The partial class swap keeps the complete R5 string, so it also scores 1.0.
    // The documented id-based tie break puts "exact_copy" first.
    assert_eq!(ids[1], "same_r5_partial", "ranking was {ids:?}");
    assert!((result.rows[1].similarity.jaccard - 1.0).abs() < 1e-9);

    // Fewer substitutions must rank above a half-length fragment.
    let position = |name: &str| ids.iter().position(|id| id == name);
    let few = position("few_substitutions").expect("few_substitutions retrieved");
    let short = position("short_fragment").expect("short_fragment retrieved");
    assert!(few < short, "ranking was {ids:?}");
    if let Some(many) = position("many_substitutions") {
        assert!(few < many, "ranking was {ids:?}");
    }

    // Ranks are contiguous and scores non-increasing.
    for (idx, row) in result.rows.iter().enumerate() {
        assert_eq!(row.similarity_rank as usize, idx + 1);
    }
    for pair in result.rows.windows(2) {
        let left = pair[0].similarity.jaccard;
        let right = pair[1].similarity.jaccard;
        if right.is_nan() {
            continue;
        }
        assert!(left >= right - 1e-12, "{left} < {right}");
    }
}

#[test]
fn layer1_requires_exact_raw_minimizer_matches() {
    // A full within-class swap keeps the R5 string identical but changes every
    // raw amino acid, so Layer 1 (raw minimizers) cannot retrieve it.  This is a
    // documented recall property of the two-layer design, not a scoring bug.
    let base = random_protein(13, 220);
    let swapped = swap_within_r5_class(&base);
    let test_index = build_test_index(
        "e2e_layer1_limit",
        &[
            ("exact", base.as_str()),
            ("class_swapped", swapped.as_str()),
        ],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let index = open_index(&test_index.index_path);
    let query = FastaRecord::from_raw("query", base.as_bytes(), "q.faa");
    let results = search_on_pool(1, &index, &[query], &default_params());
    let ids = target_ids(&index, &results[0]);
    assert_eq!(ids, vec!["exact"]);
}

#[test]
fn full_scan_ablation_recovers_what_layer1_missed() {
    // The within-class swap has an identical R5 profile but no shared raw 5-mers.
    // Layer 1 cannot retrieve it, while the explicit full-scan ablation can.
    let base = random_protein(17, 220);
    let swapped = swap_within_r5_class(&base);
    let test_index = build_test_index(
        "e2e_full_scan",
        &[
            ("exact", base.as_str()),
            ("class_swapped", swapped.as_str()),
        ],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let index = open_index(&test_index.index_path);
    let query = FastaRecord::from_raw("query", base.as_bytes(), "q.faa");
    let mut params = default_params();
    params.full_scan = true;
    let results = search_on_pool(2, &index, &[query], &params);
    let result = &results[0];
    assert!(result.retrieval.full_scan);
    assert_eq!(result.retrieval.candidates_before_cutoff, 2);
    let ids = target_ids(&index, result);
    assert_eq!(ids.len(), 2, "full scan must return both proteins: {ids:?}");
    let swapped_row = result
        .rows
        .iter()
        .find(|row| index.protein(row.protein_id).unwrap().id == "class_swapped")
        .expect("class_swapped must be scored in full-scan mode");
    assert!(swapped_row.similarity.valid);
    assert!((swapped_row.similarity.jaccard - 1.0).abs() < 1e-9);
}

#[test]
fn results_are_identical_across_thread_counts() {
    let fixture = build_fixture("e2e_threads", 240);
    let index = open_index(&fixture.index_path);
    let params = default_params();
    let single = search_on_pool(1, &index, std::slice::from_ref(&fixture.query), &params);
    let many = search_on_pool(8, &index, std::slice::from_ref(&fixture.query), &params);
    assert_eq!(single.len(), many.len());
    for (left, right) in single.iter().zip(many.iter()) {
        assert_eq!(left.query_id, right.query_id);
        assert_eq!(left.rows.len(), right.rows.len());
        assert_eq!(
            left.retrieval.candidates_before_cutoff,
            right.retrieval.candidates_before_cutoff
        );
        for (left_row, right_row) in left.rows.iter().zip(right.rows.iter()) {
            assert_eq!(left_row.protein_id, right_row.protein_id);
            assert_eq!(left_row.similarity_rank, right_row.similarity_rank);
            assert_eq!(
                left_row.similarity.jaccard.to_bits(),
                right_row.similarity.jaccard.to_bits()
            );
            assert_eq!(
                left_row.similarity.dice.to_bits(),
                right_row.similarity.dice.to_bits()
            );
            assert_eq!(
                left_row.similarity.query_containment.to_bits(),
                right_row.similarity.query_containment.to_bits()
            );
        }
    }
}

#[test]
fn repeated_runs_are_bitwise_identical() {
    let fixture = build_fixture("e2e_repeat", 200);
    let index = open_index(&fixture.index_path);
    let params = default_params();
    let reference = search_on_pool(3, &index, std::slice::from_ref(&fixture.query), &params);
    for _ in 0..4 {
        let run = search_on_pool(3, &index, std::slice::from_ref(&fixture.query), &params);
        for (left, right) in reference.iter().zip(run.iter()) {
            for (left_row, right_row) in left.rows.iter().zip(right.rows.iter()) {
                assert_eq!(
                    left_row.similarity.jaccard.to_bits(),
                    right_row.similarity.jaccard.to_bits()
                );
                assert_eq!(left_row.protein_id, right_row.protein_id);
            }
        }
    }
}

#[test]
fn candidate_budget_truncation_is_reported() {
    let fixture = build_fixture("e2e_budget", 220);
    let index = open_index(&fixture.index_path);
    let mut params = default_params();
    params.layer1.max_candidates = 2;
    let results = search_on_pool(2, &index, std::slice::from_ref(&fixture.query), &params);
    let result = &results[0];
    assert!(result.retrieval.truncated);
    assert!(result.retrieval.candidates_before_cutoff > 2);
    assert_eq!(result.rows.len(), 2);
}

#[test]
fn report_top_limits_rows_but_not_counts() {
    let fixture = build_fixture("e2e_top", 220);
    let index = open_index(&fixture.index_path);
    let mut params = default_params();
    params.layer2.report_top = 1;
    let results = search_on_pool(2, &index, std::slice::from_ref(&fixture.query), &params);
    let result = &results[0];
    assert_eq!(result.rows.len(), 1);
    assert!(result.scored_count >= 2);
    assert_eq!(result.rows[0].similarity_rank, 1);
}

#[test]
fn short_query_without_minimizers_returns_no_candidates() {
    let fixture = build_fixture("e2e_short", 120);
    let index = open_index(&fixture.index_path);
    let params = default_params();
    let short_query = FastaRecord::from_raw("tiny", b"ACDE", "query.faa");
    let results = search_on_pool(1, &index, &[short_query], &params);
    let result = &results[0];
    assert_eq!(result.query_minimizers, 0);
    assert_eq!(result.retrieval.candidates_before_cutoff, 0);
    assert!(result.rows.is_empty());
    assert_eq!(result.scored_count, 0);
    assert_eq!(result.unscored_count, 0);
}

#[test]
fn exclude_self_drops_the_query_protein() {
    let fixture = build_fixture("e2e_self", 220);
    let index = open_index(&fixture.index_path);
    let mut params = default_params();
    params.exclude_self = true;
    // Query the exact_copy record itself under its database id.
    let query = FastaRecord::from_raw("exact_copy", &fixture.query.sequence, "query.faa");
    let results = search_on_pool(2, &index, &[query], &params);
    let ids = target_ids(&index, &results[0]);
    assert!(
        !ids.iter().any(|id| id == "exact_copy"),
        "ranking was {ids:?}"
    );
    assert!(params.exclude_self);
}

#[test]
fn low_complexity_queries_stay_bounded() {
    let fixture = build_fixture("e2e_lowcomplexity", 200);
    let index = open_index(&fixture.index_path);
    let params = default_params();
    let low_complexity_query = FastaRecord::from_raw("polyA", "A".repeat(200).as_bytes(), "q.faa");
    let results = search_on_pool(2, &index, &[low_complexity_query], &params);
    let result = &results[0];
    assert!(result.rows.len() <= 6);
    for row in &result.rows {
        assert!(row.similarity.jaccard.is_nan() || (0.0..=1.0).contains(&row.similarity.jaccard));
    }
}
