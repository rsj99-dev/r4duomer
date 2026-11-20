//! Minimizer selection (Layer 1 sparse seeds).
//!
//! Selection rules (see `docs/algorithm.md`):
//!
//! * windows contain `w` consecutive valid k-mers;
//! * the k-mer with the smallest 64-bit hash wins, ties resolved **leftmost**;
//! * identical positions selected by adjacent windows are emitted once;
//! * a valid segment with `0 < #kmers < w` still contributes exactly one seed
//!   (the minimum-hash k-mer) so short proteins are not silently invisible;
//! * a segment shorter than `k` contributes nothing;
//! * breakpoints (non-standard residues) split the sequence into independent
//!   segments; no k-mer ever crosses a breakpoint.

use crate::alphabet::aa20;
use crate::minimizer::encode::{encode_kmers, hash_kmer};

/// Layer 1 parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MinimizerParams {
    /// K-mer length in residues.
    pub k: u32,
    /// Number of consecutive k-mers per selection window.
    pub w: u32,
}

impl Default for MinimizerParams {
    fn default() -> Self {
        MinimizerParams { k: 5, w: 4 }
    }
}

/// Result of extracting Layer 1 seeds from one sequence.
#[derive(Debug, Clone, Default)]
pub struct MinimizerExtraction {
    /// Distinct minimizer k-mer codes, ascending.  One entry per seed key.
    pub codes: Vec<u64>,
    /// Number of valid k-mers that were considered (before minimizer selection).
    pub valid_kmers: u64,
    /// Number of contiguous valid segments.
    pub segments: u32,
    /// True when no valid segment reached length `k` (no seed can exist).
    pub too_short: bool,
}

impl MinimizerExtraction {
    pub fn is_empty(&self) -> bool {
        self.codes.is_empty()
    }
}

/// Split a sequence into maximal runs of standard amino acids.
fn valid_segments(seq: &[u8]) -> Vec<(usize, usize)> {
    let mut segments = Vec::new();
    let mut start: Option<usize> = None;
    for (i, &b) in seq.iter().enumerate() {
        let valid = aa20::AA20_TABLE[b as usize] != aa20::INVALID;
        match (valid, start) {
            (true, None) => start = Some(i),
            (false, Some(s)) => {
                segments.push((s, i));
                start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = start {
        segments.push((s, seq.len()));
    }
    segments
}

/// Index of the minimum element in `hashes[from..to]`, ties resolved leftmost.
fn argmin_leftmost(hashes: &[u64], from: usize, to: usize) -> usize {
    debug_assert!(from < to);
    let mut best = from;
    for idx in (from + 1)..to {
        if hashes[idx] < hashes[best] {
            best = idx;
        }
    }
    best
}

/// Positions selected by the minimizer scheme over one hash array.
///
/// Consecutive windows that select the same position only report it once.
fn select_positions(hashes: &[u64], w: usize) -> Vec<usize> {
    let n = hashes.len();
    if n == 0 {
        return Vec::new();
    }
    if n < w {
        return vec![argmin_leftmost(hashes, 0, n)];
    }
    let mut selected = Vec::new();
    let mut last: Option<usize> = None;
    for window_start in 0..=(n - w) {
        let idx = argmin_leftmost(hashes, window_start, window_start + w);
        if last != Some(idx) {
            selected.push(idx);
            last = Some(idx);
        }
    }
    selected
}

/// Extract minimizer seeds from a raw protein sequence.
///
/// The returned codes are sorted ascending and de-duplicated within the protein,
/// which matches the per-protein posting semantics of the index.
pub fn extract(seq: &[u8], params: MinimizerParams) -> MinimizerExtraction {
    let k = params.k.max(1);
    let w = params.w.max(1);
    let mut result = MinimizerExtraction {
        too_short: true,
        ..Default::default()
    };
    let mut codes = Vec::new();
    let mut hashes: Vec<u64> = Vec::new();
    let mut chosen: Vec<usize> = Vec::new();

    for (start, end) in valid_segments(seq) {
        let seg_len = end - start;
        result.segments += 1;
        if seg_len < k as usize {
            continue;
        }
        let segment = &seq[start..end];
        encode_kmers(segment, k, &mut codes);
        let kmer_count = codes.len();
        result.valid_kmers += kmer_count as u64;
        result.too_short = false;

        hashes.clear();
        hashes.extend(codes.iter().map(|&code| hash_kmer(code)));
        chosen.clear();
        chosen.extend(select_positions(&hashes, w as usize));

        for idx in chosen.iter() {
            result.codes.push(codes[*idx]);
        }
    }

    result.codes.sort_unstable();
    result.codes.dedup();
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_sequence_below_k_has_no_seeds() {
        let extraction = extract(b"ACDE", MinimizerParams { k: 5, w: 4 });
        assert!(extraction.too_short);
        assert!(extraction.codes.is_empty());
    }

    #[test]
    fn fewer_kmers_than_window_still_yields_one_seed() {
        // 6 residues, k=3 -> 4 k-mers, w=8 -> single seed.
        let extraction = extract(b"ACDEFG", MinimizerParams { k: 3, w: 8 });
        assert!(!extraction.too_short);
        assert_eq!(extraction.codes.len(), 1);
        assert_eq!(extraction.valid_kmers, 4);
    }

    #[test]
    fn breakpoints_split_segments() {
        let extraction = extract(b"ACDEFGHIKLXACDEFGHIKL", MinimizerParams { k: 5, w: 4 });
        assert_eq!(extraction.segments, 2);
        // Every seed must come from one of the two identical halves, so after
        // de-duplication both halves collapse into the same seed set.
        let single = extract(b"ACDEFGHIKL", MinimizerParams { k: 5, w: 4 });
        assert_eq!(extraction.codes, single.codes);
    }

    #[test]
    fn kmer_crossing_breakpoint_is_never_used() {
        // "AAAA" + X + "AAAA": with k=5 no k-mer exists at all.
        let extraction = extract(b"AAAAXAAAA", MinimizerParams { k: 5, w: 1 });
        assert!(extraction.too_short);
        assert!(extraction.codes.is_empty());
    }

    #[test]
    fn adjacent_windows_emit_repeated_position_once() {
        // Handcrafted hashes: window 0 and window 1 both select position 1.
        let hashes = [10u64, 1, 9, 2, 8];
        assert_eq!(select_positions(&hashes, 3), vec![1, 3]);
        // All identical hashes: every window picks its leftmost k-mer.
        let flat = [5u64; 6];
        assert_eq!(select_positions(&flat, 3), vec![0, 1, 2, 3]);
    }

    #[test]
    fn leftmost_tie_break_is_stable() {
        let hashes = [7u64, 3, 3, 9];
        assert_eq!(argmin_leftmost(&hashes, 0, 4), 1);
        assert_eq!(argmin_leftmost(&hashes, 1, 3), 1);
        assert_eq!(argmin_leftmost(&hashes, 2, 4), 2);
    }

    #[test]
    fn seeds_are_sorted_and_unique() {
        let extraction = extract(
            b"ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
            MinimizerParams { k: 5, w: 4 },
        );
        let mut sorted = extraction.codes.clone();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(sorted, extraction.codes);
        assert!(!extraction.codes.is_empty());
    }

    #[test]
    fn selection_is_deterministic() {
        let seq = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR";
        let params = MinimizerParams { k: 5, w: 4 };
        let first = extract(seq, params);
        for _ in 0..8 {
            assert_eq!(extract(seq, params).codes, first.codes);
        }
    }
}
