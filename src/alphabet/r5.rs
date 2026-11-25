//! Fixed R4 reduced amino-acid alphabet (Layer 2, single channel).
//!
//! The mapping is a **fixed project assumption** and must never be re-derived
//! from BLOSUM, physico-chemical properties or other literature.  Version 1:
//!
//! | R4 | code | original residues |
//! |----|------|-------------------|
//! | a  | 0    | D, E, K, R, H, C   |
//! | b  | 1    | A, L, M, Q         |
//! | c  | 2    | V, I, F, W, Y, T   |
//! | d  | 3    | P, N, G, S         |
//!
//! Any other byte (`X`, `B`, `Z`, `J`, `U`, `O`, `*`, digits, whitespace) is a
//! breakpoint: it never receives an R4 class and splits the valid segments.

/// Version of the R4 mapping. Written into the index metadata and checked on load.
pub const R5_MAPPING_VERSION: u32 = 2;

/// Number of states in the reduced alphabet.
pub const R5_STATES: u32 = 4;

/// Sentinel for a residue that does not belong to any R4 class.
pub const R5_INVALID: u8 = 0xFF;

/// Bits used per R4 symbol when packing k-mer keys.
pub const BITS_PER_SYMBOL: u32 = 3;

/// Lookup table: ASCII byte -> R4 code in `0..4` or [`R5_INVALID`].
pub const R5_TABLE: [u8; 256] = build_r5_table();

/// R4 letter for each numeric code.
pub const R5_SYMBOLS: [u8; 4] = *b"abcd";

const fn build_r5_table() -> [u8; 256] {
    let mut table = [R5_INVALID; 256];
    // a = 0 : D E K R H C
    table[b'D' as usize] = 0;
    table[b'E' as usize] = 0;
    table[b'K' as usize] = 0;
    table[b'R' as usize] = 0;
    table[b'H' as usize] = 0;
    table[b'C' as usize] = 0;
    // b = 1 : A L M Q
    table[b'A' as usize] = 1;
    table[b'L' as usize] = 1;
    table[b'M' as usize] = 1;
    table[b'Q' as usize] = 1;
    // c = 2 : V I F W Y T
    table[b'V' as usize] = 2;
    table[b'I' as usize] = 2;
    table[b'F' as usize] = 2;
    table[b'W' as usize] = 2;
    table[b'Y' as usize] = 2;
    table[b'T' as usize] = 2;
    // d = 3 : P N G S
    table[b'P' as usize] = 3;
    table[b'N' as usize] = 3;
    table[b'G' as usize] = 3;
    table[b'S' as usize] = 3;
    table
}

/// Map one original residue (uppercase ASCII) to its R4 code.
#[inline]
pub fn encode(byte: u8) -> Option<u8> {
    let code = R5_TABLE[byte as usize];
    if code == R5_INVALID {
        None
    } else {
        Some(code)
    }
}

/// R4 symbol for a numeric code, `?` when the code is not a valid R4 state.
pub fn symbol(code: u8) -> char {
    if (code as usize) < R5_SYMBOLS.len() {
        R5_SYMBOLS[code as usize] as char
    } else {
        '?'
    }
}

/// Convert a raw protein sequence into R4 symbols, using `-` for breakpoints.
///
/// This is intended for human-readable inspection (`r4-encode`); the scoring
/// pipeline works on packed numeric keys instead.
pub fn to_r5_string(seq: &[u8]) -> String {
    let mut out = String::with_capacity(seq.len());
    for &b in seq {
        match encode(b) {
            Some(code) => out.push(symbol(code)),
            None => out.push('-'),
        }
    }
    out
}

/// Packed k-mer mask for a given `k` (3 bits per R4 symbol).
#[inline]
pub fn kmer_mask(k: u32) -> u64 {
    debug_assert!(k > 0 && k <= 21, "3 bits * k must fit into u64");
    if k >= 21 {
        u64::MAX
    } else {
        (1u64 << (BITS_PER_SYMBOL * k)) - 1
    }
}

/// Number of possible packed keys for `k` (theoretical key space `4^k`).
pub fn key_space(k: u32) -> u64 {
    let mut space = 1u64;
    for _ in 0..k {
        space = space.saturating_mul(R5_STATES as u64);
    }
    space
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_standard_amino_acid_maps_exactly_once() {
        let expected: &[(u8, &[u8])] = &[
            (0, b"DEKRHC"),
            (1, b"ALMQ"),
            (2, b"VIFWYT"),
            (3, b"PNGS"),
        ];
        let mut total = 0;
        for &(code, letters) in expected {
            for &letter in letters {
                assert_eq!(
                    encode(letter),
                    Some(code),
                    "{} must map to {}",
                    letter as char,
                    code
                );
                total += 1;
            }
        }
        assert_eq!(total, 20, "R4 must cover exactly the 20 standard residues");
    }

    #[test]
    fn mapping_is_not_overwritten() {
        // Guard against accidental edits of the fixed grouping.
        assert_eq!(encode(b'C'), Some(0));
        assert_eq!(encode(b'H'), Some(0));
        assert_eq!(encode(b'W'), Some(2));
        assert_eq!(encode(b'S'), Some(3));
        assert_eq!(encode(b'G'), Some(3));
    }

    #[test]
    fn non_standard_residues_are_breakpoints() {
        for &b in b"XBZJUO*-.012 \t" {
            assert_eq!(encode(b), None, "{} must not be mapped", b as char);
        }
    }

    #[test]
    fn spec_example_converts_correctly() {
        let original = b"MVHAGLKPTNDERFY".to_vec();
        assert_eq!(to_r5_string(&original), "bcabdbadcdaaacc");
        let numeric: Vec<u8> = original.iter().filter_map(|&b| encode(b)).collect();
        assert_eq!(numeric, vec![1, 2, 0, 1, 3, 1, 0, 3, 2, 3, 0, 0, 0, 2, 2]);
    }

    #[test]
    fn key_space_matches_four_to_the_k() {
        assert_eq!(key_space(7), 16_384);
        assert_eq!(key_space(8), 65_536);
    }

    #[test]
    fn mask_covers_three_bits_per_symbol() {
        assert_eq!(kmer_mask(1), 0b111);
        assert_eq!(kmer_mask(10), (1u64 << 30) - 1);
    }
}
