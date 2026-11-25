//! FASTA parsing / normalisation integration tests.

mod common;

use common::*;
use r4duomer::fasta::{extract_species, for_each_record, load_records, FastaRecord, SpeciesRule};
use r4duomer::index::build_index;

#[test]
fn normalises_case_gaps_and_whitespace() {
    let dir = temp_dir("fasta_norm");
    let path = write_fasta(
        &dir.join("mixed.faa"),
        &[("p1 description", "acde fghik\tlmnpqrstvwy")],
    );
    let records = load_records(&path).unwrap();
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].id, "p1");
    assert_eq!(records[0].header, "p1 description");
    assert_eq!(records[0].sequence, b"ACDEFGHIKLMNPQRSTVWY");
    assert_eq!(records[0].nonstandard_residues, 0);
    assert_eq!(records[0].source_file, "mixed.faa");
}

#[test]
fn breakpoints_are_kept_and_counted() {
    let dir = temp_dir("fasta_breakpoints");
    let path = write_fasta(&dir.join("breaks.faa"), &[("p1", "ACDXBZJUO*AC")]);
    let records = load_records(&path).unwrap();
    assert_eq!(records[0].sequence, b"ACDXBZJUO*AC");
    assert_eq!(records[0].nonstandard_residues, 7);
}

#[test]
fn multiple_files_keep_their_source_labels() {
    let dir = temp_dir("fasta_sources");
    let first = write_fasta(&dir.join("a.faa"), &[("a1", "ACDE")]);
    let second = write_fasta(&dir.join("b.fa"), &[("b1", "FGHI")]);
    let records = [
        load_records(&first).unwrap(),
        load_records(&second).unwrap(),
    ];
    assert_eq!(records[0][0].source_file, "a.faa");
    assert_eq!(records[1][0].source_file, "b.fa");
}

#[test]
fn empty_file_is_reported_as_zero_records() {
    let dir = temp_dir("fasta_empty");
    let path = write_fasta(&dir.join("empty.faa"), &[]);
    let stats = for_each_record(&path, |_| Ok(())).unwrap();
    assert_eq!(stats.records, 0);
}

#[test]
fn corrupt_sequence_before_header_is_an_error() {
    let dir = temp_dir("fasta_corrupt");
    let path = dir.join("corrupt.faa");
    std::fs::write(&path, b"ACDE\n>p1\nACDE\n").unwrap();
    let error = load_records(&path).unwrap_err();
    assert!(format!("{error}").contains("before the first"));
}

#[test]
fn duplicate_ids_are_rejected_by_default() {
    let dir = temp_dir("fasta_duplicate");
    let fasta = write_fasta(
        &dir.join("dup.faa"),
        &[("dup", "ACDEFGHIKL"), ("dup", "ACDEFGHIKL")],
    );
    let index = dir.join("dup.r5o");
    let params = r4duomer::index::BuildParams::default();
    let error = build_index(&[fasta], &index, &params).unwrap_err();
    let message = format!("{error}");
    assert!(message.contains("duplicate id"), "{message}");
}

#[test]
fn duplicate_ids_can_be_renamed() {
    let dir = temp_dir("fasta_rename");
    let fasta = write_fasta(
        &dir.join("dup.faa"),
        &[("dup", "ACDEFGHIKL"), ("dup", "ACDEFGHIKL")],
    );
    let index = dir.join("dup.r5o");
    let params = r4duomer::index::BuildParams {
        duplicate_policy: r4duomer::index::DuplicatePolicy::Rename,
        ..Default::default()
    };
    let report = build_index(&[fasta], &index, &params).unwrap();
    assert_eq!(report.renamed_duplicates, 1);
    let reader = open_index(&index);
    let ids: Vec<String> = (0..reader.protein_count())
        .map(|id| reader.protein(id as u32).unwrap().id.to_string())
        .collect();
    assert_eq!(ids, vec!["dup", "dup#2"]);
}

#[test]
fn empty_database_is_rejected() {
    let dir = temp_dir("fasta_nodb");
    let fasta = write_fasta(&dir.join("empty.faa"), &[]);
    let index = dir.join("empty.r5o");
    let params = r4duomer::index::BuildParams::default();
    let error = build_index(&[fasta], &index, &params).unwrap_err();
    assert!(format!("{error}").contains("no FASTA records"));
}

#[test]
fn header_normalisation_and_species_rules() {
    let record = FastaRecord::from_raw(
        "  tr|Q9|HUMAN protein OS=Homo sapiens OX=9606 GN=X  ",
        b"ACDE",
        "db.faa",
    );
    assert_eq!(record.id, "tr|Q9|HUMAN");
    assert_eq!(
        extract_species(&record.header, SpeciesRule::Auto),
        "Homo sapiens"
    );
    assert_eq!(
        extract_species(&record.header, SpeciesRule::None),
        "unknown"
    );
}
