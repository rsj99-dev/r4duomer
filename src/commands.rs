//! Command implementations: build, search, all-vs-all, inspect, r5-encode.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use rayon::ThreadPool;

use crate::candidate::Layer1Params;
use crate::cli::{
    AllVsAllArgs, BuildArgs, Cli, Command, InspectArgs, Layer1Args, Layer2Args, R5EncodeArgs,
    SearchArgs,
};
use crate::error::{IoContext, R5Error, Result};
use crate::fasta::{has_fasta_extension, FastaRecord, FastaStream};
use crate::index::{build_index, BuildParams, BuildReport, IndexReader};
use crate::minimizer::MinimizerParams;
use crate::result::summary::{standard_notes, ParameterSummary, QuerySummary, RunSummary};
use crate::result::tsv::{CandidateTsv, SummaryTsv};
use crate::search::{search_batch, Layer2Params, SearchParams};
use crate::util::hash::FastSet;
use crate::util::meminfo;

/// Query records processed per parallel batch.
const QUERY_CHUNK_RECORDS: usize = 256;
/// Soft byte limit for one query batch.
const QUERY_CHUNK_BASES: usize = 64 * 1024 * 1024;

/// Entry point used by `main`.
pub fn run(cli: Cli) -> Result<()> {
    match cli.command {
        Command::Build(args) => run_build(args),
        Command::Search(args) => run_search(args),
        Command::AllVsAll(args) => run_all_vs_all(args),
        Command::Inspect(args) => run_inspect(args),
        Command::R5Encode(args) => run_r5_encode(args),
    }
}

fn make_pool(threads: Option<usize>) -> Result<ThreadPool> {
    let mut builder = rayon::ThreadPoolBuilder::new();
    if let Some(count) = threads {
        if count == 0 {
            return Err(R5Error::InvalidParameter(
                "--threads must be at least 1".to_string(),
            ));
        }
        builder = builder.num_threads(count);
    }
    builder
        .build()
        .map_err(|error| R5Error::msg(format!("failed to create the worker pool: {error}")))
}

fn format_bytes(bytes: u64) -> String {
    const UNITS: [&str; 4] = ["B", "KiB", "MiB", "GiB"];
    let mut value = bytes as f64;
    let mut unit = 0usize;
    while value >= 1024.0 && unit + 1 < UNITS.len() {
        value /= 1024.0;
        unit += 1;
    }
    if unit == 0 {
        format!("{bytes} B")
    } else {
        format!("{value:.2} {}", UNITS[unit])
    }
}

fn layer1_params(args: &Layer1Args) -> Result<Layer1Params> {
    if !(0.0..=1.0).contains(&args.max_seed_df_ratio) {
        return Err(R5Error::InvalidParameter(format!(
            "--max-seed-df-ratio must be within [0, 1] (got {})",
            args.max_seed_df_ratio
        )));
    }
    Ok(Layer1Params {
        max_candidates: args.max_candidates,
        min_shared_minimizers: args.min_shared_minimizers.max(1),
        max_seed_df_ratio: args.max_seed_df_ratio,
        high_frequency_policy: args.high_frequency_policy,
        max_posting_len: args.max_posting_len.max(1),
    })
}

fn layer2_params(args: &Layer2Args) -> Result<Layer2Params> {
    let tf_cap = crate::cli::parse_tf_cap(&args.tf_cap).map_err(R5Error::InvalidParameter)?;
    Ok(Layer2Params {
        tf_cap,
        weighting: args.r5_frequency_weighting,
        report_top: args.report_top,
    })
}

// ---------------------------------------------------------------------------
// build
// ---------------------------------------------------------------------------

fn print_build_report(report: &BuildReport) {
    println!("R5 DuoMer index built");
    println!(
        "  index file                        : {}",
        report.index_path.display()
    );
    println!(
        "  index size                        : {} ({} bytes)",
        format_bytes(report.index_bytes),
        report.index_bytes
    );
    println!("  proteins                          : {}", report.proteins);
    println!("  residues                          : {}", report.residues);
    println!(
        "  minimizer seeds                   : {} (k={}, w={})",
        report.seeds, report.params.minimizer.k, report.params.minimizer.w
    );
    println!("  postings                          : {}", report.postings);
    println!(
        "  R5 document-frequency keys        : {} (r5_k={})",
        report.r5_df_keys, report.params.r5_k
    );
    println!(
        "  source files                      : {}",
        report.source_files
    );
    println!(
        "  proteins without minimizer seeds  : {}",
        report.short_proteins
    );
    println!(
        "  proteins without R5 k-mers        : {}",
        report.no_r5_kmers
    );
    println!(
        "  non-standard residues (breakpoints): {}",
        report.nonstandard_residues
    );
    println!(
        "  empty sequences                   : {}",
        report.empty_records
    );
    println!(
        "  renamed duplicate ids             : {} (policy: {})",
        report.renamed_duplicates, report.params.duplicate_policy
    );
    println!(
        "  database fingerprint              : {}",
        report.fingerprint
    );
    println!(
        "  elapsed                           : {:.3} s",
        report.elapsed.as_secs_f64()
    );
    println!();
    println!(
        "Reuse this index with: r5duomer search --index {} --query queries.faa --out results.tsv",
        report.index_path.display()
    );
}

fn run_build(args: BuildArgs) -> Result<()> {
    let pool = make_pool(args.threads)?;
    let params = BuildParams {
        minimizer: MinimizerParams {
            k: args.minimizer_k,
            w: args.minimizer_w,
        },
        r5_k: args.r5_k,
        species_rule: args.species_rule,
        duplicate_policy: args.on_duplicate_id,
    };
    if !args.quiet {
        eprintln!(
            "[r5duomer] building index from {} FASTA file(s) with {} thread(s)",
            args.db.len(),
            pool.current_num_threads()
        );
    }
    let report = pool.install(|| build_index(&args.db, &args.out, &params))?;
    print_build_report(&report);
    Ok(())
}

// ---------------------------------------------------------------------------
// search (shared by `search` and `all-vs-all`)
// ---------------------------------------------------------------------------

struct SearchCounters {
    queries: u64,
    rows: u64,
    truncated_queries: u64,
}

struct SearchRunConfig<'a> {
    index: &'a IndexReader,
    query_paths: &'a [PathBuf],
    out: &'a Path,
    summary: Option<&'a Path>,
    summary_json: Option<&'a Path>,
    params: &'a SearchParams,
    pool: &'a ThreadPool,
    command: &'a str,
    quiet: bool,
}

struct ChunkContext<'a> {
    index: &'a IndexReader,
    params: &'a SearchParams,
    pool: &'a ThreadPool,
    writer: &'a mut CandidateTsv,
    summary_writer: &'a mut Option<SummaryTsv>,
    summaries: &'a mut Vec<QuerySummary>,
    counters: &'a mut SearchCounters,
    collect_summaries: bool,
}

fn flush_query_chunk(chunk: &mut Vec<FastaRecord>, context: &mut ChunkContext<'_>) -> Result<()> {
    if chunk.is_empty() {
        return Ok(());
    }
    let results = context
        .pool
        .install(|| search_batch(context.index, chunk, context.params))?;
    chunk.clear();
    for result in &results {
        for row in &result.rows {
            context
                .writer
                .write_row(context.index, &result.query_id, context.index.r5_k(), row)?;
            context.counters.rows += 1;
        }
        let reported = result.rows.len();
        if let Some(summary_writer) = context.summary_writer.as_mut() {
            summary_writer.write_query(context.index, result, reported)?;
        }
        if context.collect_summaries {
            context
                .summaries
                .push(QuerySummary::from_result(result, context.index, reported)?);
        }
        context.counters.queries += 1;
        if result.retrieval.truncated {
            context.counters.truncated_queries += 1;
        }
    }
    Ok(())
}

fn parameter_summary(
    index: &IndexReader,
    params: &SearchParams,
    threads: usize,
) -> ParameterSummary {
    ParameterSummary {
        minimizer_k: index.minimizer_k(),
        minimizer_w: index.minimizer_w(),
        r5_k: index.r5_k(),
        r5_mapping_version: crate::alphabet::r5::R5_MAPPING_VERSION,
        r5_frequency_weighting: params.layer2.weighting.to_string(),
        tf_cap: params.layer2.tf_cap.describe(),
        max_candidates: params.layer1.max_candidates,
        min_shared_minimizers: params.layer1.min_shared_minimizers,
        max_seed_df_ratio: params.layer1.max_seed_df_ratio,
        high_frequency_policy: params.layer1.high_frequency_policy.to_string(),
        max_posting_len: params.layer1.max_posting_len,
        report_top: params.layer2.report_top,
        threads,
        exclude_self: params.exclude_self,
        full_scan: params.full_scan,
    }
}

fn run_search_core(config: SearchRunConfig<'_>) -> Result<()> {
    let started = Instant::now();
    let mut writer = CandidateTsv::create(config.out)?;
    writer.write_header()?;
    let mut summary_writer = match config.summary {
        Some(path) => {
            let mut writer = SummaryTsv::create(path)?;
            writer.write_header()?;
            Some(writer)
        }
        None => None,
    };

    let mut summaries: Vec<QuerySummary> = Vec::new();
    let mut counters = SearchCounters {
        queries: 0,
        rows: 0,
        truncated_queries: 0,
    };
    let mut seen_ids: FastSet<String> = FastSet::default();
    let mut duplicate_query_ids = 0u64;
    let collect_summaries = config.summary_json.is_some();

    for path in config.query_paths {
        if !path.is_file() {
            return Err(R5Error::InvalidParameter(format!(
                "query input '{}' is not a file",
                path.display()
            )));
        }
        let mut stream = FastaStream::open(path)?;
        let mut chunk: Vec<FastaRecord> = Vec::new();
        let mut chunk_bases = 0usize;
        loop {
            match stream.next() {
                Some(Ok(record)) => {
                    if !seen_ids.insert(record.id.clone()) {
                        duplicate_query_ids += 1;
                    }
                    chunk_bases += record.sequence.len();
                    chunk.push(record);
                    if chunk.len() >= QUERY_CHUNK_RECORDS || chunk_bases >= QUERY_CHUNK_BASES {
                        let mut context = ChunkContext {
                            index: config.index,
                            params: config.params,
                            pool: config.pool,
                            writer: &mut writer,
                            summary_writer: &mut summary_writer,
                            summaries: &mut summaries,
                            counters: &mut counters,
                            collect_summaries,
                        };
                        flush_query_chunk(&mut chunk, &mut context)?;
                        chunk_bases = 0;
                        if !config.quiet && counters.queries % 1000 < QUERY_CHUNK_RECORDS as u64 {
                            eprintln!("[r5duomer] processed {} queries", counters.queries);
                        }
                    }
                }
                Some(Err(error)) => return Err(error),
                None => break,
            }
        }
        let mut context = ChunkContext {
            index: config.index,
            params: config.params,
            pool: config.pool,
            writer: &mut writer,
            summary_writer: &mut summary_writer,
            summaries: &mut summaries,
            counters: &mut counters,
            collect_summaries,
        };
        flush_query_chunk(&mut chunk, &mut context)?;
    }

    writer.flush()?;
    if let Some(summary_writer) = summary_writer.as_mut() {
        summary_writer.flush()?;
    }

    let elapsed = started.elapsed();
    let peak_rss = meminfo::peak_rss_bytes();
    let threads = config.pool.current_num_threads();
    let summary = RunSummary {
        tool: crate::TOOL_NAME.to_string(),
        version: crate::VERSION.to_string(),
        command: config.command.to_string(),
        index_path: config.index.path().display().to_string(),
        index_bytes: config.index.file_size(),
        database_fingerprint: config.index.fingerprint().to_hex(),
        database_proteins: config.index.protein_count(),
        database_residues: config.index.residue_count(),
        database_seeds: config.index.seed_count(),
        database_r5_df_keys: config.index.r5_df_count(),
        query_files: config
            .query_paths
            .iter()
            .map(|path| path.display().to_string())
            .collect(),
        query_count: counters.queries as usize,
        candidates_written: counters.rows,
        elapsed_seconds: elapsed.as_secs_f64(),
        peak_rss_mb: peak_rss.map(|bytes| bytes as f64 / (1024.0 * 1024.0)),
        parameters: parameter_summary(config.index, config.params, threads),
        queries: summaries,
        notes: standard_notes(),
    };
    if let Some(path) = config.summary_json {
        summary.write_json(path)?;
    }

    println!("R5 DuoMer search");
    println!(
        "  index                        : {} (fingerprint {})",
        config.index.path().display(),
        config.index.fingerprint()
    );
    println!(
        "  database                     : {} proteins, {} residues, {} minimizer seeds, {} R5 DF keys",
        config.index.protein_count(),
        config.index.residue_count(),
        config.index.seed_count(),
        config.index.r5_df_count()
    );
    println!("  queries                      : {}", counters.queries);
    println!("  candidates written           : {}", counters.rows);
    println!(
        "  queries with Layer 1 truncation: {}",
        counters.truncated_queries
    );
    println!(
        "  elapsed                      : {:.3} s ({:.1} queries/s)",
        elapsed.as_secs_f64(),
        if elapsed.as_secs_f64() > 0.0 {
            counters.queries as f64 / elapsed.as_secs_f64()
        } else {
            0.0
        }
    );
    println!(
        "  peak RSS                     : {} MB",
        meminfo::format_mb(peak_rss)
    );
    println!(
        "  parameters                   : minimizer k={} w={}, r5_k={}, tf_cap={}, weighting={}, max_candidates={}, min_shared={}, high_freq={}, report_top={}, full_scan={}, threads={}",
        config.index.minimizer_k(),
        config.index.minimizer_w(),
        config.index.r5_k(),
        config.params.layer2.tf_cap.describe(),
        config.params.layer2.weighting,
        if config.params.layer1.max_candidates == 0 {
            "unlimited".to_string()
        } else {
            config.params.layer1.max_candidates.to_string()
        },
        config.params.layer1.min_shared_minimizers,
        config.params.layer1.high_frequency_policy,
        if config.params.layer2.report_top == 0 {
            "all".to_string()
        } else {
            config.params.layer2.report_top.to_string()
        },
        config.params.full_scan,
        threads
    );
    println!("  results                      : {}", config.out.display());
    if let Some(path) = config.summary {
        println!("  query summary                : {}", path.display());
    }
    if let Some(path) = config.summary_json {
        println!("  JSON summary                 : {}", path.display());
    }
    if duplicate_query_ids > 0 {
        eprintln!(
            "[r5duomer] warning: {duplicate_query_ids} duplicate query id(s) were processed independently"
        );
    }
    println!();
    println!(
        "Note: r5_similarity_score is an R5 k-mer frequency similarity (weighted Jaccard), not an alignment statistic."
    );
    Ok(())
}

fn verify_fingerprint(index: &IndexReader, expected: Option<&str>) -> Result<()> {
    if let Some(expected) = expected {
        let actual = index.fingerprint().to_hex();
        if !actual.eq_ignore_ascii_case(expected.trim()) {
            return Err(R5Error::IndexIncompatible(format!(
                "database fingerprint mismatch: index is {actual}, expected {expected}"
            )));
        }
    }
    Ok(())
}

fn run_search(args: SearchArgs) -> Result<()> {
    let layer1 = layer1_params(&args.layer1)?;
    let layer2 = layer2_params(&args.layer2)?;
    let params = SearchParams {
        layer1,
        layer2,
        exclude_self: args.exclude_self,
        full_scan: args.full_scan,
    };
    let pool = make_pool(args.threads)?;
    let index = IndexReader::open(&args.index)?;
    verify_fingerprint(&index, args.expect_fingerprint.as_deref())?;
    if !args.quiet {
        eprintln!(
            "[r5duomer] searching {} query file(s) against {} protein(s) with {} thread(s)",
            args.query.len(),
            index.protein_count(),
            pool.current_num_threads()
        );
    }
    run_search_core(SearchRunConfig {
        index: &index,
        query_paths: &args.query,
        out: &args.out,
        summary: args.summary.as_deref(),
        summary_json: args.summary_json.as_deref(),
        params: &params,
        pool: &pool,
        command: "search",
        quiet: args.quiet,
    })
}

// ---------------------------------------------------------------------------
// all-vs-all
// ---------------------------------------------------------------------------

fn resolve_inputs(inputs: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut files: Vec<PathBuf> = Vec::new();
    for input in inputs {
        if input.is_dir() {
            let mut discovered: Vec<PathBuf> = std::fs::read_dir(input)
                .with_path(input)?
                .filter_map(|entry| entry.ok())
                .map(|entry| entry.path())
                .filter(|path| path.is_file() && has_fasta_extension(path))
                .collect();
            discovered.sort();
            if discovered.is_empty() {
                return Err(R5Error::InvalidParameter(format!(
                    "no .faa/.fa/.fasta files found in directory '{}'",
                    input.display()
                )));
            }
            files.extend(discovered);
        } else if input.is_file() {
            files.push(input.clone());
        } else {
            return Err(R5Error::InvalidParameter(format!(
                "input '{}' does not exist",
                input.display()
            )));
        }
    }
    let mut deduped: Vec<PathBuf> = Vec::new();
    for file in files {
        if !deduped.contains(&file) {
            deduped.push(file);
        }
    }
    if deduped.is_empty() {
        return Err(R5Error::InvalidParameter(
            "no input FASTA files were provided".to_string(),
        ));
    }
    Ok(deduped)
}

fn run_all_vs_all(args: AllVsAllArgs) -> Result<()> {
    let files = resolve_inputs(&args.input)?;
    let pool = make_pool(args.threads)?;

    let index_path: PathBuf = match args.index.clone() {
        Some(path) => path,
        None => args
            .index_out
            .clone()
            .unwrap_or_else(|| args.out.with_extension("r5o")),
    };

    if args.index.is_none() {
        let build_params = BuildParams {
            minimizer: MinimizerParams {
                k: args.minimizer_k,
                w: args.minimizer_w,
            },
            r5_k: args.r5_k,
            species_rule: args.species_rule,
            duplicate_policy: args.on_duplicate_id,
        };
        if !args.quiet {
            eprintln!(
                "[r5duomer] building derived index {} from {} file(s)",
                index_path.display(),
                files.len()
            );
        }
        let report = pool.install(|| build_index(&files, &index_path, &build_params))?;
        print_build_report(&report);
    }

    let index = IndexReader::open(&index_path)?;
    verify_fingerprint(&index, args.expect_fingerprint.as_deref())?;
    let layer1 = layer1_params(&args.layer1)?;
    let layer2 = layer2_params(&args.layer2)?;
    let params = SearchParams {
        layer1,
        layer2,
        exclude_self: args.exclude_self,
        full_scan: args.full_scan,
    };

    if !args.quiet {
        eprintln!(
            "[r5duomer] all-vs-all over {} protein(s) with {} thread(s)",
            index.protein_count(),
            pool.current_num_threads()
        );
    }
    run_search_core(SearchRunConfig {
        index: &index,
        query_paths: &files,
        out: &args.out,
        summary: args.summary.as_deref(),
        summary_json: args.summary_json.as_deref(),
        params: &params,
        pool: &pool,
        command: "all-vs-all",
        quiet: args.quiet,
    })
}

// ---------------------------------------------------------------------------
// inspect
// ---------------------------------------------------------------------------

fn run_inspect(args: InspectArgs) -> Result<()> {
    let index = IndexReader::open(&args.index)?;
    let header = index.header();
    println!("R5 DuoMer index");
    println!("  path                      : {}", index.path().display());
    println!(
        "  index size                : {} ({} bytes)",
        format_bytes(index.file_size()),
        index.file_size()
    );
    println!("  index schema version      : {}", header.index_version);
    println!(
        "  AA encoding version       : {}",
        header.aa_encoding_version
    );
    println!(
        "  R5 mapping version        : {}",
        header.r5_mapping_version
    );
    println!(
        "  minimizer k / w           : {} / {}",
        header.minimizer_k, header.minimizer_w
    );
    println!("  R5 k                      : {}", header.r5_k);
    println!(
        "  R5 key space (5^k)        : {}",
        crate::alphabet::r5::key_space(header.r5_k)
    );
    println!("  proteins                  : {}", header.protein_count);
    println!("  residues                  : {}", header.residue_count);
    println!("  minimizer seeds           : {}", header.seed_count);
    println!("  postings                  : {}", header.posting_count);
    println!("  R5 DF keys                : {}", header.r5_df_count);
    println!("  source files              : {}", header.source_file_count);
    for (index_number, label) in index.source_files().iter().enumerate() {
        println!("    [{index_number}] {label}");
    }
    println!("  database fingerprint      : {}", index.fingerprint());
    println!();
    println!(
        "This index can be reused by `r5duomer search`; changing --r5-k requires rebuilding it."
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// r5-encode
// ---------------------------------------------------------------------------

fn run_r5_encode(args: R5EncodeArgs) -> Result<()> {
    let mut writer: Box<dyn Write> = match &args.out {
        Some(path) => Box::new(BufWriter::with_capacity(
            1 << 20,
            File::create(path).with_path(path)?,
        )),
        None => Box::new(BufWriter::new(std::io::stdout())),
    };
    let mut records = 0u64;
    for path in &args.input {
        let stream = FastaStream::open(path)?;
        for record in stream {
            let record = record?;
            let encoded = crate::alphabet::r5::to_r5_string(&record.sequence);
            writeln!(writer, ">{}", record.header)
                .map_err(|error| R5Error::msg(format!("write failed: {error}")))?;
            if args.line_width == 0 || encoded.is_empty() {
                writeln!(writer, "{encoded}")
                    .map_err(|error| R5Error::msg(format!("write failed: {error}")))?;
            } else {
                for chunk in encoded.as_bytes().chunks(args.line_width) {
                    writer
                        .write_all(chunk)
                        .and_then(|_| writer.write_all(b"\n"))
                        .map_err(|error| R5Error::msg(format!("write failed: {error}")))?;
                }
            }
            records += 1;
        }
    }
    writer
        .flush()
        .map_err(|error| R5Error::msg(format!("write failed: {error}")))?;
    if let Some(path) = &args.out {
        eprintln!(
            "[r5duomer] wrote {records} R5-encoded record(s) to {}",
            path.display()
        );
    }
    Ok(())
}
