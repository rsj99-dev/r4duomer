//! Fixed R4 mapping tests (the mapping must never drift).

use r4duomer::alphabet::r5::{self, R5_MAPPING_VERSION};

const EXPECTED_GROUPS: [(u8, &str); 4] = [
    (0, "DEKRHC"),
    (1, "ALMQ"),
    (2, "VIFWYT"),
    (3, "PNGS"),
];

#[test]
fn all_twenty_residues_map_to_the_documented_class() {
    let mut seen = 0;
    for (code, letters) in EXPECTED_GROUPS {
        for letter in letters.bytes() {
            assert_eq!(
                r5::encode(letter),
                Some(code),
                "{} must map to R4 '{}'",
                letter as char,
                r5::symbol(code)
            );
            seen += 1;
        }
    }
    assert_eq!(seen, 20);
    assert_eq!(R5_MAPPING_VERSION, 2);
}

#[test]
fn spec_example_is_encoded_exactly() {
    let original = b"MVHAGLKPTNDERFY";
    assert_eq!(r5::to_r5_string(original), "bcabdbadcdaaacc");
    let numeric: Vec<u8> = original.iter().filter_map(|&b| r5::encode(b)).collect();
    assert_eq!(numeric, vec![1, 2, 0, 1, 3, 1, 0, 3, 2, 3, 0, 0, 0, 2, 2]);
}

#[test]
fn ambiguous_and_non_standard_residues_stay_breakpoints() {
    for byte in b"XBZJUO*-. \t012".iter().copied() {
        assert_eq!(
            r5::encode(byte),
            None,
            "{} must not be mapped",
            byte as char
        );
    }
}

#[test]
fn breakpoints_render_as_dashes_for_inspection() {
    assert_eq!(r5::to_r5_string(b"AXB"), "b--");
}

#[test]
fn alphabet_has_exactly_four_states() {
    assert_eq!(r5::R5_STATES, 4);
    assert_eq!(r5::R5_SYMBOLS, *b"abcd");
}
