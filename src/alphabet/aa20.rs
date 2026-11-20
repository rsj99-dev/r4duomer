//! Raw 20-amino-acid encoding used by Layer 1 (minimizer seeds).
//!
//! The encoding is fixed for the whole crate and its version is written into the
//! index header.  Every standard amino acid gets exactly one code in `0..20`:
//!
//! ```text
//! A=0  C=1  D=2  E=3  F=4
//! G=5  H=6  I=7  K=8  L=9
//! M=10 N=11 P=12 Q=13 R=14
//! S=15 T=16 V=17 W=18 Y=19
//! ```
//!
//! Non-standard residues (`X`, `B`, `Z`, `J`, `U`, `O`, `*`) are **not** encoded;
//! they are breakpoints and split the sequence into independent valid segments.

/// Version of the raw amino-acid encoding. Stored in the index metadata.
pub const AA_ENCODING_VERSION: u32 = 1;

/// `INVALID` marks a byte that is not one of the 20 standard amino-acid letters.
pub const INVALID: u8 = 0xFF;

/// Lookup table: ASCII byte -> 5-bit amino-acid code (`0..20`) or [`INVALID`].
pub const AA20_TABLE: [u8; 256] = build_aa20_table();

const fn build_aa20_table() -> [u8; 256] {
    let mut table = [INVALID; 256];
    table[b'A' as usize] = 0;
    table[b'C' as usize] = 1;
    table[b'D' as usize] = 2;
    table[b'E' as usize] = 3;
    table[b'F' as usize] = 4;
    table[b'G' as usize] = 5;
    table[b'H' as usize] = 6;
    table[b'I' as usize] = 7;
    table[b'K' as usize] = 8;
    table[b'L' as usize] = 9;
    table[b'M' as usize] = 10;
    table[b'N' as usize] = 11;
    table[b'P' as usize] = 12;
    table[b'Q' as usize] = 13;
    table[b'R' as usize] = 14;
    table[b'S' as usize] = 15;
    table[b'T' as usize] = 16;
    table[b'V' as usize] = 17;
    table[b'W' as usize] = 18;
    table[b'Y' as usize] = 19;
    table
}

/// Encode one residue. Returns `None` for anything that is not a standard amino acid.
#[inline]
pub fn encode(byte: u8) -> Option<u8> {
    let code = AA20_TABLE[byte as usize];
    if code == INVALID {
        None
    } else {
        Some(code)
    }
}

/// Encode a whole sequence, replacing non-standard residues with `255` sentinels.
pub fn encode_sequence(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&b| AA20_TABLE[b as usize]).collect()
}

/// Number of bits used per encoded residue in Layer 1 k-mers.
pub const BITS_PER_RESIDUE: u32 = 5;

/// Bit mask covering a full k-mer of `k` residues.
#[inline]
pub fn kmer_mask(k: u32) -> u64 {
    debug_assert!(k > 0 && k <= 12, "5 bits * k must fit into u64");
    (1u64 << (BITS_PER_RESIDUE * k)) - 1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_twenty_standard_amino_acids_have_unique_codes() {
        let letters = b"ACDEFGHIKLMNPQRSTVWY";
        let mut seen = [false; 20];
        for &letter in letters {
            let code = encode(letter).expect("standard letter must encode");
            assert!((code as usize) < 20);
            assert!(!seen[code as usize], "code {code} assigned twice");
            seen[code as usize] = true;
        }
        assert!(seen.iter().all(|&s| s));
    }

    #[test]
    fn encoding_matches_documented_table() {
        let expected = [
            (b'A', 0u8),
            (b'C', 1),
            (b'D', 2),
            (b'E', 3),
            (b'F', 4),
            (b'G', 5),
            (b'H', 6),
            (b'I', 7),
            (b'K', 8),
            (b'L', 9),
            (b'M', 10),
            (b'N', 11),
            (b'P', 12),
            (b'Q', 13),
            (b'R', 14),
            (b'S', 15),
            (b'T', 16),
            (b'V', 17),
            (b'W', 18),
            (b'Y', 19),
        ];
        for (letter, code) in expected {
            assert_eq!(encode(letter), Some(code));
        }
    }

    #[test]
    fn non_standard_residues_are_invalid() {
        for &b in b"XBZJUO*-. \n012" {
            assert_eq!(encode(b), None, "byte {} must not encode", b as char);
        }
        assert_eq!(
            encode(b'a'),
            None,
            "lowercase must be normalised before encoding"
        );
    }

    #[test]
    fn mask_matches_kmer_width() {
        assert_eq!(kmer_mask(5), (1u64 << 25) - 1);
        assert_eq!(kmer_mask(1), 0b11111);
    }
}
