//! Index build / persistence / load / validation round-trip tests.

mod common;

use std::fs;

use common::*;
use r5duomer::index::{build_index, BuildParams, IndexReader};
use r5duomer::minimizer::select::{extract, MinimizerParams};
use r5duomer::r5hash::kmer::unique_keys;

fn sample_db() -> Vec<(&'static str, String)> {
    vec![
        (
            "sp|P1|ALPHA protein [Homo sapiens]",
            random_protein(11, 220),
        ),
        ("sp|P2|BETA protein [Mus musculus]", random_protein(22, 180)),
        ("sp|P3|GAMMA protein", random_protein(33, 240)),
        // short protein: no minimizer seeds, still present in the table
        ("sp|P4|SHORT", "ACDE".to_string()),
    ]
}

#[test]
fn index_roundtrip_preserves_metadata_and_sequences() {
    let db = sample_db();
    let records: Vec<(&str, &str)> = db
        .iter()
        .map(|(header, sequence)| (*header, sequence.as_str()))
        .collect();
    let test_index = build_test_index("roundtrip", &records, MinimizerParams { k: 5, w: 4 }, 7);
    let reader = open_index(&test_index.index_path);

    assert_eq!(reader.protein_count(), 4);
    assert_eq!(reader.minimizer_k(), 5);
    assert_eq!(reader.minimizer_w(), 4);
    assert_eq!(reader.r5_k(), 7);
    assert!(reader.seed_count() > 0);
    assert!(reader.r5_df_count() > 0);
    assert_eq!(reader.source_files(), &["db.faa".to_string()]);

    for (index, (header, sequence)) in records.iter().enumerate() {
        let view = reader.protein(index as u32).unwrap();
        assert_eq!(view.header, *header);
        assert_eq!(view.sequence, sequence.as_bytes());
        assert_eq!(view.id, header.split_whitespace().next().unwrap());
        assert_eq!(view.source_file, "db.faa");
    }
    assert_eq!(reader.protein(0).unwrap().species, "Homo sapiens");
    assert_eq!(reader.protein(1).unwrap().species, "Mus musculus");
    assert_eq!(reader.protein(2).unwrap().species, "unknown");

    // residues = sum of normalised lengths
    let expected_residues: u64 = records.iter().map(|(_, seq)| seq.len() as u64).sum();
    assert_eq!(reader.residue_count(), expected_residues);
    assert_eq!(test_index.report.short_proteins, 1);
}

#[test]
fn seed_directory_and_postings_roundtrip() {
    let db = sample_db();
    let records: Vec<(&str, &str)> = db
        .iter()
        .map(|(header, sequence)| (*header, sequence.as_str()))
        .collect();
    let test_index = build_test_index("seeds", &records, MinimizerParams { k: 5, w: 4 }, 7);
    let reader = open_index(&test_index.index_path);

    // Pick the first seed of the first protein and verify its posting list.
    let extraction = extract(records[0].1.as_bytes(), MinimizerParams { k: 5, w: 4 });
    let code = extraction.codes[0];
    let seed = reader
        .seed_lookup(code)
        .unwrap()
        .expect("seed must be present in the index");
    let mut ids = Vec::new();
    reader
        .decode_postings(&seed, |protein_id| ids.push(protein_id))
        .unwrap();
    assert!(!ids.is_empty());
    assert!(
        ids.windows(2).all(|pair| pair[0] < pair[1]),
        "ids ascending"
    );
    assert!(
        ids.contains(&0),
        "the source protein must be in its posting list"
    );
    assert_eq!(seed.posting_count as usize, ids.len());

    // A code that is guaranteed not to exist.
    assert!(reader.seed_lookup(u64::MAX).unwrap().is_none());
}

#[test]
fn r5_document_frequency_matches_the_database() {
    let db = sample_db();
    let records: Vec<(&str, &str)> = db
        .iter()
        .map(|(header, sequence)| (*header, sequence.as_str()))
        .collect();
    let r5_k = 7;
    let test_index = build_test_index("df", &records, MinimizerParams { k: 5, w: 4 }, r5_k);
    let reader = open_index(&test_index.index_path);

    for (_, sequence) in records.iter().take(3) {
        for key in unique_keys(sequence.as_bytes(), r5_k) {
            let expected = records
                .iter()
                .filter(|(_, other)| {
                    unique_keys(other.as_bytes(), r5_k)
                        .binary_search(&key)
                        .is_ok()
                })
                .count() as u32;
            assert_eq!(reader.r5_df(key), expected, "df mismatch for key {key}");
        }
    }
    // Unknown keys have df 0.
    assert_eq!(reader.r5_df(u32::MAX), 0);
}

#[test]
fn rebuilding_the_same_database_is_byte_identical() {
    let db = sample_db();
    let records: Vec<(&str, &str)> = db
        .iter()
        .map(|(header, sequence)| (*header, sequence.as_str()))
        .collect();
    let test_index = build_test_index("rebuild", &records, MinimizerParams { k: 5, w: 4 }, 7);
    let dir = &test_index.dir;
    let fasta = dir.join("db.faa");
    let second = dir.join("db_second.r5o");
    let params = BuildParams {
        minimizer: MinimizerParams { k: 5, w: 4 },
        r5_k: 7,
        species_rule: r5duomer::fasta::SpeciesRule::Auto,
        duplicate_policy: r5duomer::index::DuplicatePolicy::Error,
    };
    build_index(&[fasta], &second, &params).unwrap();
    let first_bytes = fs::read(&test_index.index_path).unwrap();
    let second_bytes = fs::read(&second).unwrap();
    assert_eq!(
        first_bytes, second_bytes,
        "index build must be deterministic"
    );
}

#[test]
fn corrupted_magic_is_rejected() {
    let test_index = build_test_index(
        "bad_magic",
        &[("p1", "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMN")],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let mut bytes = fs::read(&test_index.index_path).unwrap();
    bytes[0] = b'X';
    let broken = test_index.dir.join("bad_magic.r5o");
    fs::write(&broken, &bytes).unwrap();
    let error = IndexReader::open(&broken).unwrap_err();
    assert!(format!("{error}").contains("magic"));
}

#[test]
fn incompatible_index_version_is_rejected() {
    let test_index = build_test_index(
        "bad_version",
        &[("p1", "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMN")],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let mut bytes = fs::read(&test_index.index_path).unwrap();
    bytes[8..12].copy_from_slice(&99u32.to_le_bytes());
    let broken = test_index.dir.join("bad_version.r5o");
    fs::write(&broken, &bytes).unwrap();
    let error = IndexReader::open(&broken).unwrap_err();
    assert!(format!("{error}").contains("index version"));
}

#[test]
fn section_outside_the_file_is_rejected() {
    let test_index = build_test_index(
        "bad_section",
        &[("p1", "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMN")],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let mut bytes = fs::read(&test_index.index_path).unwrap();
    // protein section offset lives at byte 144
    bytes[144..152].copy_from_slice(&u64::MAX.to_le_bytes());
    let broken = test_index.dir.join("bad_section.r5o");
    fs::write(&broken, &bytes).unwrap();
    let error = IndexReader::open(&broken).unwrap_err();
    assert!(format!("{error}").contains("section"));
}

#[test]
fn truncated_index_is_rejected() {
    let test_index = build_test_index(
        "truncated",
        &[("p1", "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMN")],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let bytes = fs::read(&test_index.index_path).unwrap();
    let broken = test_index.dir.join("truncated.r5o");
    fs::write(&broken, &bytes[..100]).unwrap();
    assert!(IndexReader::open(&broken).is_err());
}

#[test]
fn r5_mapping_change_invalidates_the_index() {
    let test_index = build_test_index(
        "bad_mapping",
        &[("p1", "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMN")],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let mut bytes = fs::read(&test_index.index_path).unwrap();
    // R5 mapping version lives at byte 16
    bytes[16..20].copy_from_slice(&999u32.to_le_bytes());
    let broken = test_index.dir.join("bad_mapping.r5o");
    fs::write(&broken, &bytes).unwrap();
    let error = IndexReader::open(&broken).unwrap_err();
    assert!(format!("{error}").contains("R5 mapping version"));
}

#[test]
fn fingerprint_is_recorded_and_stable() {
    let test_index = build_test_index(
        "fingerprint",
        &[("p1", "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMN")],
        MinimizerParams { k: 5, w: 4 },
        7,
    );
    let reader = open_index(&test_index.index_path);
    assert_eq!(reader.fingerprint(), test_index.report.fingerprint);
    let hex = reader.fingerprint().to_hex();
    assert_eq!(hex.len(), 64);
    assert!(hex.chars().all(|ch| ch.is_ascii_hexdigit()));
}
