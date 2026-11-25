//! Layer 2 dense R4 k-mer extraction tests.

use r4duomer::alphabet::r5::key_space;
use r4duomer::r5hash::kmer::{count_kmers, unique_keys, MAX_R5_K, MIN_R5_K};
use r4duomer::r5hash::query_table::QueryR5Table;
use r4duomer::util::hash::FastMap;

fn counts(sequence: &[u8], k: u32) -> Vec<(u32, u32)> {
    let mut map: FastMap<u32, u32> = FastMap::default();
    count_kmers(sequence, k, &mut map);
    let mut entries: Vec<(u32, u32)> = map.into_iter().collect();
    entries.sort_unstable();
    entries
}

#[test]
fn supported_range_matches_the_plan() {
    assert_eq!(MIN_R5_K, 4);
    assert_eq!(MAX_R5_K, 10);
    assert_eq!(key_space(7), 16_384);
    assert_eq!(key_space(8), 65_536);
}

#[test]
fn dense_extraction_counts_every_overlapping_window() {
    // R4 of "MACMAC" = bbabba; k=3 -> bba, bab, abb, bba
    let entries = counts(b"MACMAC", 3);
    assert_eq!(entries.iter().map(|(_, count)| count).sum::<u32>(), 4);
    assert_eq!(entries.len(), 3);
}

#[test]
fn repeated_low_complexity_windows_are_counted_exactly() {
    let sequence = vec![b'A'; 1000];
    let entries = counts(&sequence, 5);
    assert_eq!(entries.len(), 1);
    assert_eq!(entries[0].1, 996);
}

#[test]
fn breakpoints_split_windows() {
    let entries = counts(b"MACXMAC", 3);
    assert_eq!(entries.iter().map(|(_, count)| count).sum::<u32>(), 2);
}

#[test]
fn unique_keys_are_sorted_and_deduplicated() {
    let keys = unique_keys(b"MACMACMAC", 3);
    let mut sorted = keys.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(keys, sorted);
    assert_eq!(keys.len(), 3);
}

#[test]
fn all_r5_four_mers_map_to_distinct_keys() {
    let representatives = *b"DAVP";
    let mut seen = std::collections::HashSet::new();
    for first in 0..4 {
        for second in 0..4 {
            for third in 0..4 {
                for fourth in 0..4 {
                    let sequence = [
                        representatives[first],
                        representatives[second],
                        representatives[third],
                        representatives[fourth],
                    ];
                    let keys = unique_keys(&sequence, 4);
                    assert_eq!(keys.len(), 1);
                    assert!(seen.insert(keys[0]), "duplicate packed key");
                }
            }
        }
    }
    assert_eq!(seen.len(), 256);
}

#[test]
fn query_table_reports_valid_windows_and_validity() {
    let table = QueryR5Table::build(b"ACDEFGHIKL", 7);
    assert_eq!(table.stats.valid_kmers, 4);
    assert_eq!(table.distinct_keys(), 4);
    assert!(table.has_kmers());

    let empty = QueryR5Table::build(b"ACDEF", 7);
    assert_eq!(empty.stats.valid_kmers, 0);
    assert!(!empty.has_kmers());
}

#[test]
fn refill_reuses_the_table_and_clears_old_state() {
    let mut table = QueryR5Table::build(b"ACDEFGHIKL", 7);
    assert_eq!(table.stats.valid_kmers, 4);
    table.refill(b"ACD", 7);
    assert_eq!(table.stats.valid_kmers, 0);
    assert_eq!(table.distinct_keys(), 0);
}
