//! Layer 1 minimizer behaviour tests.

use r4duomer::minimizer::select::{extract, MinimizerParams};

fn params(k: u32, w: u32) -> MinimizerParams {
    MinimizerParams { k, w }
}

#[test]
fn sequence_shorter_than_k_has_no_seed() {
    let extraction = extract(b"ACD", params(5, 4));
    assert!(extraction.too_short);
    assert!(extraction.codes.is_empty());
}

#[test]
fn very_short_two_residue_protein_is_also_empty() {
    let extraction = extract(b"AC", params(4, 3));
    assert!(extraction.too_short);
    assert!(extraction.codes.is_empty());
}

#[test]
fn fewer_kmers_than_window_still_yields_one_seed() {
    let extraction = extract(b"ACDEFG", params(3, 8));
    assert!(!extraction.too_short);
    assert_eq!(extraction.codes.len(), 1);
    assert_eq!(extraction.valid_kmers, 4);
}

#[test]
fn seeds_are_deduplicated_and_sorted() {
    let sequence = b"ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY";
    let extraction = extract(sequence, params(5, 4));
    let mut sorted = extraction.codes.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted, extraction.codes);
    assert!(!extraction.codes.is_empty());
}

#[test]
fn breakpoints_split_the_sequence() {
    let extraction = extract(b"ACDEFGHIKLXACDEFGHIKL", params(5, 4));
    assert_eq!(extraction.segments, 2);
    let single = extract(b"ACDEFGHIKL", params(5, 4));
    assert_eq!(extraction.codes, single.codes);
}

#[test]
fn no_seed_crosses_a_breakpoint() {
    // "AAAA" + X + "AAAA" cannot contain a 5-mer.
    let extraction = extract(b"AAAAXAAAA", params(5, 1));
    assert!(extraction.too_short);
    assert!(extraction.codes.is_empty());
}

#[test]
fn selection_is_independent_of_repeated_runs() {
    let sequence =
        b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR";
    let reference = extract(sequence, params(5, 4));
    for _ in 0..16 {
        assert_eq!(extract(sequence, params(5, 4)).codes, reference.codes);
    }
}

#[test]
fn different_parameters_change_the_seed_set() {
    let sequence = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
    let k4 = extract(sequence, params(4, 4));
    let k5 = extract(sequence, params(5, 4));
    let k6 = extract(sequence, params(6, 4));
    assert_ne!(k4.codes, k5.codes);
    assert_ne!(k5.codes, k6.codes);
    assert!(!k4.codes.is_empty() && !k5.codes.is_empty() && !k6.codes.is_empty());
}

#[test]
fn low_complexity_sequences_produce_a_small_seed_set() {
    let sequence = vec![b'A'; 500];
    let extraction = extract(&sequence, params(5, 4));
    assert_eq!(extraction.codes.len(), 1, "one repeated k-mer -> one seed");
}
