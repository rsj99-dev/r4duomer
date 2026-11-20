//! Dense R5 k-mer extraction (all overlapping windows, no sampling).
//!
//! Keys are produced by unambiguous bit packing, three bits per R5 symbol:
//!
//! ```text
//! key = (((r0 << 3) | r1) << 3 | r2) ...
//! ```
//!
//! For `k <= 10` the key fits into `u32` (30 bits), so distinct R5 k-mers always
//! map to distinct keys - a truncated hash is never used as identity.

use crate::alphabet::r5;
use crate::util::hash::FastMap;

/// Minimum supported R5 k-mer length.
pub const MIN_R5_K: u32 = 4;
/// Maximum supported R5 k-mer length for v1.0 (3 * 10 = 30 bits, fits `u32`).
pub const MAX_R5_K: u32 = 10;

/// Bit mask covering a packed R5 k-mer key of length `k`.
#[inline]
pub fn key_mask(k: u32) -> u32 {
    debug_assert!(k > 0 && k <= MAX_R5_K);
    (1u32 << (r5::BITS_PER_SYMBOL * k)) - 1
}

/// Statistics from one dense R5 k-mer scan.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct KmerScanStats {
    /// Number of valid overlapping k-mer windows.
    pub valid_kmers: u64,
    /// Number of contiguous valid segments.
    pub segments: u32,
}

/// Count all overlapping R5 k-mers of `sequence` into `counts`.
///
/// `counts` is cleared first, so the same buffer can be reused for every target.
/// Non-standard residues break the rolling window: no k-mer ever spans them.
pub fn count_kmers(seq: &[u8], k: u32, counts: &mut FastMap<u32, u32>) -> KmerScanStats {
    counts.clear();
    let mask = key_mask(k);
    let mut stats = KmerScanStats::default();
    let mut key: u32 = 0;
    let mut run: u32 = 0;
    for &byte in seq {
        let code = r5::R5_TABLE[byte as usize];
        if code == r5::R5_INVALID {
            key = 0;
            run = 0;
            continue;
        }
        key = ((key << r5::BITS_PER_SYMBOL) | code as u32) & mask;
        run += 1;
        if run >= k {
            stats.valid_kmers += 1;
            let counter = counts.entry(key).or_insert(0);
            *counter = counter.saturating_add(1);
        }
    }
    stats.segments = count_segments(seq);
    stats
}

fn count_segments(seq: &[u8]) -> u32 {
    let mut segments = 0u32;
    let mut in_segment = false;
    for &byte in seq {
        let valid = r5::R5_TABLE[byte as usize] != r5::R5_INVALID;
        if valid && !in_segment {
            segments += 1;
        }
        in_segment = valid;
    }
    segments
}

/// Extract the sorted, de-duplicated R5 k-mer keys of one sequence.
///
/// Used by the index builder to compute document frequencies; each protein
/// contributes at most one count per key.
pub fn unique_keys(seq: &[u8], k: u32) -> Vec<u32> {
    let mut counts: FastMap<u32, u32> = FastMap::default();
    count_kmers(seq, k, &mut counts);
    let mut keys: Vec<u32> = counts.keys().copied().collect();
    keys.sort_unstable();
    keys
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counts_of(seq: &[u8], k: u32) -> Vec<(u32, u32)> {
        let mut map: FastMap<u32, u32> = FastMap::default();
        count_kmers(seq, k, &mut map);
        let mut entries: Vec<(u32, u32)> = map.into_iter().collect();
        entries.sort_unstable();
        entries
    }

    #[test]
    fn identical_repeats_are_counted() {
        // R5 of "AAAA" is "bbbb"; k=2 -> "bb" three times, key = (1<<3)|1 = 9.
        let entries = counts_of(b"AAAA", 2);
        assert_eq!(entries, vec![(9, 3)]);
    }

    #[test]
    fn bit_packing_is_unambiguous() {
        // R5 of "MAC" is "bba": b=1, b=1, a=0 -> key = 1*64 + 1*8 + 0 = 72.
        let entries = counts_of(b"MAC", 3);
        assert_eq!(entries, vec![(72, 1)]);
    }

    #[test]
    fn different_r5_strings_never_collide() {
        // Enumerate all 5^4 = 625 R5 strings by mapping symbols back to residues.
        let letters = *b"DAVPN"; // one representative per R5 state
        let mut seen = std::collections::HashMap::new();
        for a in 0..5 {
            for b in 0..5 {
                for c in 0..5 {
                    for d in 0..5 {
                        let seq = [letters[a], letters[b], letters[c], letters[d]];
                        let keys = unique_keys(&seq, 4);
                        assert_eq!(keys.len(), 1);
                        let key = keys[0];
                        if let Some(previous) = seen.insert(key, (a, b, c, d)) {
                            panic!("collision: {previous:?} and {:?}", (a, b, c, d));
                        }
                    }
                }
            }
        }
        assert_eq!(seen.len(), 625);
    }

    #[test]
    fn breakpoints_interrupt_kmers() {
        // X splits the sequence, so no 3-mer exists over "AAXAA".
        let entries = counts_of(b"AAXAA", 3);
        assert!(entries.is_empty());
    }

    #[test]
    fn segment_count_matches_visible_blocks() {
        let mut map: FastMap<u32, u32> = FastMap::default();
        let stats = count_kmers(b"ACDE-X-FGHI", 2, &mut map);
        assert_eq!(stats.segments, 2);
        assert_eq!(stats.valid_kmers, 3 + 3);
    }

    #[test]
    fn low_complexity_counts_are_saturating_not_overflowing() {
        let seq = vec![b'A'; 1000];
        let entries = counts_of(&seq, 5);
        assert_eq!(entries.len(), 1);
        assert_eq!(entries[0].1, 996);
    }

    #[test]
    fn key_mask_is_three_bits_per_symbol() {
        assert_eq!(key_mask(4), 0xFFF);
        assert_eq!(key_mask(10), (1u32 << 30) - 1);
    }
}
