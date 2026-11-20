//! Weighted R5 similarity scoring tests.

use r5duomer::r5hash::frequency::{idf_from_df, FrequencyWeighting, IdfWeights};
use r5duomer::r5hash::kmer::count_kmers;
use r5duomer::scoring::{score_tables, Similarity, TfCap};
use r5duomer::util::hash::FastMap;

fn table(sequence: &[u8], k: u32) -> FastMap<u32, u32> {
    let mut map: FastMap<u32, u32> = FastMap::default();
    count_kmers(sequence, k, &mut map);
    map
}

fn manual(entries: &[(u32, u32)]) -> FastMap<u32, u32> {
    let mut map: FastMap<u32, u32> = FastMap::default();
    for &(key, count) in entries {
        map.insert(key, count);
    }
    map
}

fn flat(_: u32) -> f64 {
    1.0
}

fn assert_unit_interval(similarity: &Similarity) {
    for value in [
        similarity.jaccard,
        similarity.dice,
        similarity.query_containment,
        similarity.target_containment,
    ] {
        assert!(
            (0.0..=1.0).contains(&value),
            "score outside [0, 1]: {value}"
        );
        assert!(!value.is_nan());
    }
}

#[test]
fn identical_sequences_reach_similarity_one() {
    let sequence =
        b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR";
    let query = table(sequence, 7);
    let target = table(sequence, 7);
    let similarity = score_tables(&query, &target, flat, TfCap(Some(4)));
    assert!(similarity.valid);
    assert!((similarity.jaccard - 1.0).abs() < 1e-9);
    assert!((similarity.dice - 1.0).abs() < 1e-9);
    assert!((similarity.query_containment - 1.0).abs() < 1e-9);
    assert!((similarity.target_containment - 1.0).abs() < 1e-9);
    assert_eq!(similarity.union, similarity.intersection);
}

#[test]
fn same_kmer_multiset_in_another_order_scores_identically() {
    // Both sequences contain MAC, ACD and CDE exactly once (X separates blocks).
    let first = table(b"MACXACDXCDE", 3);
    let second = table(b"CDEXMACXACD", 3);
    let similarity = score_tables(&first, &second, flat, TfCap::unlimited());
    assert!(similarity.valid);
    assert_eq!(similarity.shared_keys, 3);
    assert!((similarity.jaccard - 1.0).abs() < 1e-9);
}

#[test]
fn unrelated_sequences_score_zero() {
    let query = table(b"ACDEFGHIKL", 7);
    let target = table(b"LMNPQRSTVWY", 7);
    let similarity = score_tables(&query, &target, flat, TfCap(Some(4)));
    assert!(similarity.valid);
    assert_eq!(similarity.shared_keys, 0);
    assert_eq!(similarity.jaccard, 0.0);
}

#[test]
fn tf_saturation_limits_repeat_domination() {
    let query = manual(&[(9, 100)]);
    let target = manual(&[(9, 1)]);
    let capped = score_tables(&query, &target, flat, TfCap(Some(4)));
    let unlimited = score_tables(&query, &target, flat, TfCap::unlimited());
    assert!((capped.query_containment - 0.25).abs() < 1e-9);
    assert!((unlimited.query_containment - 0.01).abs() < 1e-9);
    assert_unit_interval(&capped);
}

#[test]
fn idf_weights_downweight_common_kmers() {
    let query = manual(&[(1, 1), (2, 1)]);
    let weight_of = |key: u32| {
        let df = if key == 1 { 999 } else { 0 };
        idf_from_df(1000, df)
    };
    let common = score_tables(&query, &manual(&[(1, 1)]), weight_of, TfCap::unlimited());
    let rare = score_tables(&query, &manual(&[(2, 1)]), weight_of, TfCap::unlimited());
    assert!(rare.jaccard > common.jaccard);
    assert_unit_interval(&common);
    assert_unit_interval(&rare);
}

#[test]
fn flat_weighting_mode_is_explicit() {
    let weights = IdfWeights::new(500, FrequencyWeighting::None);
    assert_eq!(weights.weight(0), 1.0);
    assert_eq!(weights.weight(499), 1.0);
    let weighted = IdfWeights::new(500, FrequencyWeighting::Idf);
    assert!(weighted.weight(0) > weighted.weight(499));
}

#[test]
fn empty_frequency_vectors_are_unscored() {
    let empty: FastMap<u32, u32> = FastMap::default();
    let filled = manual(&[(1, 1)]);
    assert!(!score_tables(&empty, &filled, flat, TfCap(Some(4))).valid);
    assert!(!score_tables(&filled, &empty, flat, TfCap(Some(4))).valid);
    assert!(score_tables(&empty, &filled, flat, TfCap(Some(4)))
        .jaccard
        .is_nan());
}

#[test]
fn identical_low_complexity_sequences_score_one_but_stay_bounded() {
    let low_complexity = vec![b'A'; 300];
    let query = table(&low_complexity, 5);
    let similarity = score_tables(&query, &query, flat, TfCap(Some(4)));
    assert!((similarity.jaccard - 1.0).abs() < 1e-9);
    assert_unit_interval(&similarity);
    // Two different homopolymers share nothing.
    let other = table(&vec![b'C'; 300], 5);
    let disjoint = score_tables(&query, &other, flat, TfCap(Some(4)));
    assert_eq!(disjoint.jaccard, 0.0);
}

#[test]
fn scores_are_symmetric_in_jaccard_and_dice() {
    let first = table(b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 6);
    let second = table(b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAAAA", 6);
    let forward = score_tables(&first, &second, flat, TfCap(Some(3)));
    let backward = score_tables(&second, &first, flat, TfCap(Some(3)));
    assert!((forward.jaccard - backward.jaccard).abs() < 1e-12);
    assert!((forward.dice - backward.dice).abs() < 1e-12);
    assert!((forward.query_containment - backward.target_containment).abs() < 1e-12);
    assert_unit_interval(&forward);
}
