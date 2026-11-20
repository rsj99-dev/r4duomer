//! Rolling k-mer encoding and deterministic 64-bit hashing for Layer 1.

use crate::alphabet::aa20;

/// Deterministic 64-bit mixer (splitmix64 finaliser).
///
/// The same function is used on every platform, so minimizer selection is fully
/// reproducible.  Hashes are only used to *rank* k-mers; index equality is always
/// verified against the exact packed k-mer code.
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= x >> 31;
    x
}

/// Hash used to order k-mers inside a window.
#[inline]
pub fn hash_kmer(code: u64) -> u64 {
    mix64(code ^ 0x9e37_79b9_7f4a_7c15)
}

/// Encode all overlapping k-mers of one contiguous valid segment.
///
/// `segment` must only contain standard amino-acid bytes.  The returned codes are
/// packed with 5 bits per residue and keep the local residue order.
pub fn encode_kmers(segment: &[u8], k: u32, out: &mut Vec<u64>) {
    out.clear();
    let k_usize = k as usize;
    if segment.len() < k_usize {
        return;
    }
    let mask = aa20::kmer_mask(k);
    let mut code: u64 = 0;
    for (i, &byte) in segment.iter().enumerate() {
        let aa = aa20::AA20_TABLE[byte as usize];
        debug_assert!(aa != aa20::INVALID, "segment contains a breakpoint");
        code = ((code << aa20::BITS_PER_RESIDUE) | aa as u64) & mask;
        if i + 1 >= k_usize {
            out.push(code);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kmer_codes_keep_residue_order() {
        let mut codes = Vec::new();
        encode_kmers(b"ACD", 2, &mut codes);
        assert_eq!(codes.len(), 2);
        // A=0, C=1, D=2 -> AC = 0*32+1 = 1 ; CD = 1*32+2 = 34
        assert_eq!(codes, vec![1, 34]);
    }

    #[test]
    fn rolling_encoding_matches_direct_encoding() {
        let seq = b"ACDEFGHIKLMNPQRSTVWY";
        let k = 6;
        let mut codes = Vec::new();
        encode_kmers(seq, k, &mut codes);
        assert_eq!(codes.len(), seq.len() - k as usize + 1);
        for (idx, &code) in codes.iter().enumerate() {
            let window = &seq[idx..idx + k as usize];
            let mut direct = 0u64;
            for &b in window {
                direct = (direct << 5) | aa20::AA20_TABLE[b as usize] as u64;
            }
            assert_eq!(code, direct, "window {idx} mismatch");
        }
    }

    #[test]
    fn hash_is_deterministic_and_spread() {
        assert_eq!(hash_kmer(42), hash_kmer(42));
        assert_ne!(hash_kmer(42), hash_kmer(43));
        let mut buckets = [0u32; 16];
        for code in 0..4096u64 {
            buckets[(hash_kmer(code) % 16) as usize] += 1;
        }
        // A decent mixer should not collapse everything into one bucket.
        assert!(buckets.iter().all(|&count| count > 100));
    }
}
