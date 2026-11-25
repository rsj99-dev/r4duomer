//! Dense candidate-side scanning and table merging helpers.
//!
//! A candidate is scanned with the *same* dense R4 k-mer extraction as the query.
//! Only `key -> frequency` tables are compared; no positions, diagonals or chains
//! exist in this module by design.

use crate::r5hash::kmer::{count_kmers, KmerScanStats};
use crate::util::hash::FastMap;

/// Scan one candidate sequence into a reusable frequency table.
pub fn scan_target(seq: &[u8], k: u32, target: &mut FastMap<u32, u32>) -> KmerScanStats {
    count_kmers(seq, k, target)
}

/// Count distinct keys shared by two frequency tables.
pub fn shared_key_count(query: &FastMap<u32, u32>, target: &FastMap<u32, u32>) -> u32 {
    let (small, large) = if query.len() <= target.len() {
        (query, target)
    } else {
        (target, query)
    };
    let mut shared = 0u32;
    for key in small.keys() {
        if large.contains_key(key) {
            shared += 1;
        }
    }
    shared
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_keys_are_counted_symmetrically() {
        let query = QueryR5Helper::table(b"MACMAC", 3);
        let target = QueryR5Helper::table(b"MACDEF", 3);
        assert_eq!(
            shared_key_count(&query, &target),
            shared_key_count(&target, &query)
        );
        assert_eq!(shared_key_count(&query, &target), 1);
    }

    struct QueryR5Helper;

    impl QueryR5Helper {
        fn table(seq: &[u8], k: u32) -> FastMap<u32, u32> {
            let mut map: FastMap<u32, u32> = FastMap::default();
            scan_target(seq, k, &mut map);
            map
        }
    }
}
