//! Fixed R5 mapping tests (the mapping must never drift).

use r5duomer::alphabet::r5::{self, R5_MAPPING_VERSION};

const EXPECTED_GROUPS: [(u8, &str); 5] = [
    (0, "DEKRHC"),
    (1, "ALMQ"),
    (2, "VIFWYT"),
    (3, "P"),
    (4, "NGS"),
];

#[test]
fn all_twenty_residues_map_to_the_documented_class() {
    let mut seen = 0;
    for (code, letters) in EXPECTED_GROUPS {
        for letter in letters.bytes() {
            assert_eq!(
                r5::encode(letter),
                Some(code),
                "{} must map to R5 '{}'",
                letter as char,
                r5::symbol(code)
            );
            seen += 1;
        }
    }
    assert_eq!(seen, 20);
    assert_eq!(R5_MAPPING_VERSION, 1);
}

#[test]
fn spec_example_is_encoded_exactly() {
    let original = b"MVHAGLKPTNDERFY";
    assert_eq!(r5::to_r5_string(original), "bcabebadceaaacc");
    let numeric: Vec<u8> = original.iter().filter_map(|&b| r5::encode(b)).collect();
    assert_eq!(numeric, vec![1, 2, 0, 1, 4, 1, 0, 3, 2, 4, 0, 0, 0, 2, 2]);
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
fn alphabet_has_exactly_five_states() {
    assert_eq!(r5::R5_STATES, 5);
    assert_eq!(r5::R5_SYMBOLS, *b"abcde");
}
