//! Query-side R4 k-mer frequency table.
//!
//! The table is built once per query and shared read-only by all candidate
//! comparisons of that query.  Only `key -> frequency` is stored; k-mer positions
//! are never kept, because the Layer 2 model is explicitly position-free.

use crate::r5hash::kmer::{count_kmers, KmerScanStats};
use crate::util::hash::FastMap;

/// Dense R4 k-mer frequencies of one query sequence.
#[derive(Debug, Clone, Default)]
pub struct QueryR5Table {
    pub k: u32,
    pub stats: KmerScanStats,
    pub counts: FastMap<u32, u32>,
}

impl QueryR5Table {
    pub fn build(seq: &[u8], k: u32) -> Self {
        let mut table = QueryR5Table::default();
        table.refill(seq, k);
        table
    }

    /// Recompute the table for a new sequence, reusing the allocated capacity.
    pub fn refill(&mut self, seq: &[u8], k: u32) {
        self.k = k;
        self.stats = count_kmers(seq, k, &mut self.counts);
    }

    /// Number of distinct R4 k-mer keys in the query.
    pub fn distinct_keys(&self) -> usize {
        self.counts.len()
    }

    /// True when the query produced at least one valid R4 k-mer.
    pub fn has_kmers(&self) -> bool {
        self.stats.valid_kmers > 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn query_table_counts_frequencies() {
        // R4 of "MACMAC" is "bbabba"; k=3 -> bba, bab, abb, bba.
        let table = QueryR5Table::build(b"MACMAC", 3);
        assert_eq!(table.k, 3);
        assert_eq!(table.distinct_keys(), 3);
        assert_eq!(table.stats.valid_kmers, 4);
        assert!(table.has_kmers());
    }

    #[test]
    fn query_without_valid_kmers_is_flagged() {
        let table = QueryR5Table::build(b"AXA", 4);
        assert!(!table.has_kmers());
        assert_eq!(table.distinct_keys(), 0);
    }
}
