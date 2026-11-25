//! CLI end-to-end tests (build / search / inspect / r4-encode / all-vs-all).

mod common;

use std::fs;
use std::process::{Command, Output};

use common::*;

fn run_cli(arguments: &[&std::ffi::OsStr]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_r4duomer"))
        .args(arguments)
        .output()
        .expect("spawn r4duomer")
}

fn s(value: &str) -> &std::ffi::OsStr {
    std::ffi::OsStr::new(value)
}

fn assert_success(output: &Output, what: &str) {
    assert!(
        output.status.success(),
        "{what} failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn prepare_project(
    label: &str,
) -> (
    std::path::PathBuf,
    std::path::PathBuf,
    std::path::PathBuf,
    String,
) {
    let dir = temp_dir(label);
    let base = random_protein(5, 240);
    let variant = mutate_every(&base, 30);
    let unrelated = random_protein(55, 240);
    let db_path = write_fasta(
        &dir.join("db.faa"),
        &[
            ("p_exact [Homo sapiens]", base.as_str()),
            ("p_variant [Homo sapiens]", variant.as_str()),
            ("p_unrelated", unrelated.as_str()),
        ],
    );
    let query_path = write_fasta(
        &dir.join("query.faa"),
        &[("q1 protein [Homo sapiens]", base.as_str())],
    );
    (dir, db_path, query_path, base)
}

#[test]
fn build_search_inspect_and_encode_work_end_to_end() {
    let (dir, db_path, query_path, base) = prepare_project("cli_e2e");
    let index = dir.join("db.r5o");

    let build = run_cli(&[
        s("build"),
        s("--db"),
        db_path.as_os_str(),
        s("--out"),
        index.as_os_str(),
        s("--threads"),
        s("2"),
    ]);
    assert_success(&build, "build");
    assert!(index.is_file(), "index file must exist");
    let build_text = String::from_utf8_lossy(&build.stdout);
    assert!(build_text.contains("proteins"));
    assert!(build_text.contains("database fingerprint"));

    let inspect = run_cli(&[s("inspect"), s("--index"), index.as_os_str()]);
    assert_success(&inspect, "inspect");
    let inspect_text = String::from_utf8_lossy(&inspect.stdout);
    assert!(inspect_text.contains("R4 mapping version"));
    assert!(inspect_text.contains("proteins"));

    let mut outputs = Vec::new();
    for (threads, name) in [("1", "a.tsv"), ("4", "b.tsv")] {
        let out = dir.join(name);
        let summary = dir.join(format!("{name}.summary.tsv"));
        let json = dir.join(format!("{name}.json"));
        let search = run_cli(&[
            s("search"),
            s("--query"),
            query_path.as_os_str(),
            s("--index"),
            index.as_os_str(),
            s("--out"),
            out.as_os_str(),
            s("--summary"),
            summary.as_os_str(),
            s("--summary-json"),
            json.as_os_str(),
            s("--threads"),
            s(threads),
        ]);
        assert_success(&search, "search");
        outputs.push(out);
    }

    let first = fs::read(&outputs[0]).unwrap();
    let second = fs::read(&outputs[1]).unwrap();
    assert_eq!(
        first, second,
        "TSV output must be identical across thread counts"
    );

    let text = String::from_utf8(first).unwrap();
    let mut lines = text.lines();
    let header = lines.next().expect("header");
    let expected_columns = [
        "query_id",
        "target_id",
        "target_header",
        "source_file",
        "species_label",
        "layer1_shared_minimizers",
        "layer1_minimizer_score",
        "layer1_candidate_rank",
        "r5_k",
        "r5_shared_kmer_keys",
        "r5_intersection_weight",
        "r5_union_weight",
        "r5_weighted_jaccard",
        "r5_weighted_dice",
        "r5_query_containment",
        "r5_target_containment",
        "r5_similarity_score",
        "similarity_rank",
        "candidate_status",
    ];
    assert_eq!(header.split('\t').collect::<Vec<_>>(), expected_columns);
    for forbidden in ["identity", "evalue", "bit_score"] {
        assert!(!header.to_ascii_lowercase().contains(forbidden));
    }

    let first_row: Vec<&str> = lines.next().expect("first row").split('\t').collect();
    assert_eq!(first_row[0], "q1");
    assert_eq!(first_row[1], "p_exact");
    assert_eq!(first_row[4], "Homo sapiens");
    assert_eq!(first_row[17], "1");
    assert_eq!(first_row[18], "retrieved_candidate");

    // All rows belong to the query and are ranked contiguously.
    for (expected_rank, line) in (1u32..).zip(text.lines().skip(1)) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns[0], "q1");
        assert_eq!(columns[17].parse::<u32>().unwrap(), expected_rank);
    }

    let summary_text = fs::read_to_string(dir.join("a.tsv.summary.tsv")).unwrap();
    let summary_header = summary_text.lines().next().unwrap();
    assert!(summary_header.starts_with("query_id\tquery_length\tquery_minimizers"));
    assert!(summary_text.lines().nth(1).unwrap().starts_with("q1\t"));

    let json = fs::read_to_string(dir.join("a.tsv.json")).unwrap();
    assert!(json.contains("\"database_fingerprint\""));
    assert!(json.contains("\"tf_cap\": \"4\""));
    assert!(json.contains("\"r5_frequency_weighting\": \"idf\""));
    assert!(json.contains("not an alignment statistic"));

    let encode = run_cli(&[
        s("r4-encode"),
        s("--input"),
        query_path.as_os_str(),
        s("--line-width"),
        s("0"),
    ]);
    assert_success(&encode, "r4-encode");
    let encoded = String::from_utf8(encode.stdout).unwrap();
    let encoded_lines: Vec<&str> = encoded.lines().collect();
    assert_eq!(encoded_lines[0], ">q1 protein [Homo sapiens]");
    assert_eq!(encoded_lines[1].len(), base.len());
    assert!(encoded_lines[1]
        .chars()
        .all(|ch| matches!(ch, 'a' | 'b' | 'c' | 'd' | 'e' | '-')));

    let help = run_cli(&[s("--help")]);
    assert_success(&help, "--help");
    let search_help = run_cli(&[s("search"), s("--help")]);
    assert_success(&search_help, "search --help");
    let search_help_text = String::from_utf8_lossy(&search_help.stdout);
    assert!(search_help_text.contains("--tf-cap"));
    assert!(search_help_text.contains("--max-candidates"));
    assert!(search_help_text.contains("--high-frequency-policy"));
}

#[test]
fn all_vs_all_accepts_a_directory_and_can_exclude_self_hits() {
    let dir = temp_dir("cli_all_vs_all");
    let first = random_protein(3, 180);
    let second = random_protein(4, 200);
    let inputs = dir.join("proteomes");
    write_fasta(
        &inputs.join("sp1.faa"),
        &[("sp1_a", first.as_str()), ("sp1_b", second.as_str())],
    );
    write_fasta(
        &inputs.join("sp2.faa"),
        &[
            ("sp2_a", mutate_every(&first, 40).as_str()),
            ("sp2_c", random_protein(8, 190).as_str()),
        ],
    );
    let out = dir.join("all.tsv");
    let all = run_cli(&[
        s("all-vs-all"),
        s("--input"),
        inputs.as_os_str(),
        s("--out"),
        out.as_os_str(),
        s("--exclude-self"),
        s("--threads"),
        s("2"),
        s("--report-top"),
        s("2"),
    ]);
    assert_success(&all, "all-vs-all");
    assert!(out.is_file());
    assert!(
        dir.join("all.r5o").is_file(),
        "derived index should be kept"
    );

    let text = fs::read_to_string(&out).unwrap();
    let mut queries = 0u32;
    for line in text.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        queries += 1;
        assert_ne!(columns[0], columns[1], "self hit must be excluded");
    }
    assert!(queries > 0, "all-vs-all produced no candidate rows");

    // Reusing the derived index produces the same TSV.
    let reused = dir.join("reused.tsv");
    let rerun = run_cli(&[
        s("all-vs-all"),
        s("--input"),
        inputs.as_os_str(),
        s("--out"),
        reused.as_os_str(),
        s("--index"),
        dir.join("all.r5o").as_os_str(),
        s("--exclude-self"),
        s("--threads"),
        s("2"),
        s("--report-top"),
        s("2"),
    ]);
    assert_success(&rerun, "all-vs-all with reuse");
    assert_eq!(fs::read(&out).unwrap(), fs::read(&reused).unwrap());
}

#[test]
fn fingerprint_guard_rejects_a_mismatched_index() {
    let (dir, db_path, query_path, _base) = prepare_project("cli_fingerprint");
    let index = dir.join("db.r5o");
    let build = run_cli(&[
        s("build"),
        s("--db"),
        db_path.as_os_str(),
        s("--out"),
        index.as_os_str(),
        s("--quiet"),
    ]);
    assert_success(&build, "build");

    let inspect = run_cli(&[s("inspect"), s("--index"), index.as_os_str()]);
    assert_success(&inspect, "inspect");
    let inspect_text = String::from_utf8_lossy(&inspect.stdout).to_string();
    let fingerprint = inspect_text
        .lines()
        .find(|line| line.contains("database fingerprint"))
        .and_then(|line| line.split(':').nth(1))
        .map(|value| value.trim().to_string())
        .expect("fingerprint line");
    assert_eq!(fingerprint.len(), 64);

    let out = dir.join("guarded.tsv");
    let good = run_cli(&[
        s("search"),
        s("--query"),
        query_path.as_os_str(),
        s("--index"),
        index.as_os_str(),
        s("--out"),
        out.as_os_str(),
        s("--expect-fingerprint"),
        s(&fingerprint),
        s("--quiet"),
    ]);
    assert_success(&good, "search with the correct fingerprint");

    let zeros = "0".repeat(64);
    let bad = run_cli(&[
        s("search"),
        s("--query"),
        query_path.as_os_str(),
        s("--index"),
        index.as_os_str(),
        s("--out"),
        dir.join("bad.tsv").as_os_str(),
        s("--expect-fingerprint"),
        s(&zeros),
        s("--quiet"),
    ]);
    assert!(!bad.status.success());
    let stderr = String::from_utf8_lossy(&bad.stderr);
    assert!(
        stderr.contains("fingerprint mismatch"),
        "stderr was: {stderr}"
    );
}

#[test]
fn duplicate_ids_abort_the_build_with_a_clear_message() {
    let dir = temp_dir("cli_duplicates");
    let fasta = write_fasta(
        &dir.join("dup.faa"),
        &[("dup", "ACDEFGHIKLMN"), ("dup", "ACDEFGHIKLMN")],
    );
    let index = dir.join("dup.r5o");
    let build = run_cli(&[
        s("build"),
        s("--db"),
        fasta.as_os_str(),
        s("--out"),
        index.as_os_str(),
        s("--quiet"),
    ]);
    assert!(!build.status.success());
    let stderr = String::from_utf8_lossy(&build.stderr);
    assert!(stderr.contains("duplicate id"), "stderr was: {stderr}");

    // With the rename policy the build succeeds.
    let renamed = run_cli(&[
        s("build"),
        s("--db"),
        fasta.as_os_str(),
        s("--out"),
        index.as_os_str(),
        s("--on-duplicate-id"),
        s("rename"),
        s("--quiet"),
    ]);
    assert_success(&renamed, "build --on-duplicate-id rename");
}

#[test]
fn invalid_parameters_are_rejected() {
    let (dir, db_path, _query_path, _base) = prepare_project("cli_badparams");
    let index = dir.join("db.r5o");

    let bad_k = run_cli(&[
        s("build"),
        s("--db"),
        db_path.as_os_str(),
        s("--out"),
        index.as_os_str(),
        s("--r4-k"),
        s("2"),
        s("--quiet"),
    ]);
    assert!(!bad_k.status.success(), "--r4-k 2 must be rejected");

    let bad_tf = run_cli(&[
        s("build"),
        s("--db"),
        db_path.as_os_str(),
        s("--out"),
        index.as_os_str(),
        s("--quiet"),
    ]);
    assert_success(&bad_tf, "build for tf-cap test");

    let search = run_cli(&[
        s("search"),
        s("--query"),
        db_path.as_os_str(),
        s("--index"),
        index.as_os_str(),
        s("--out"),
        dir.join("bad.tsv").as_os_str(),
        s("--tf-cap"),
        s("zero"),
    ]);
    assert!(!search.status.success(), "--tf-cap zero must be rejected");
}
