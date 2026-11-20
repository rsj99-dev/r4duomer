//! Index construction (`r5duomer build`).

use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use rayon::prelude::*;

use crate::error::{IoContext, R5Error, Result};
use crate::fasta::{extract_species, for_each_record, source_label, FastaRecord, SpeciesRule};
use crate::index::format::{
    align8, IndexHeader, ProteinRecord, SeedRecord, HEADER_SIZE, INDEX_VERSION,
    PROTEIN_RECORD_SIZE, R5_DF_RECORD_SIZE, SEED_RECORD_SIZE, SOURCE_FILE_RECORD_SIZE,
};
use crate::minimizer::{select, MinimizerParams};
use crate::r5hash::kmer::count_kmers;
use crate::util::compression::encode_delta_postings;
use crate::util::fingerprint::{DatabaseFingerprint, FingerprintBuilder};
use crate::util::hash::{FastMap, FastSet};

/// Duplicate protein-id policy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DuplicatePolicy {
    /// Abort the build with a clear error (default).
    Error,
    /// Rename with an `#N` suffix and record the mapping in the report.
    Rename,
}

impl DuplicatePolicy {
    pub fn parse(value: &str) -> std::result::Result<Self, String> {
        match value.to_ascii_lowercase().as_str() {
            "error" => Ok(DuplicatePolicy::Error),
            "rename" => Ok(DuplicatePolicy::Rename),
            other => Err(format!(
                "unknown duplicate-id policy '{other}' (expected 'error' or 'rename')"
            )),
        }
    }
}

impl std::fmt::Display for DuplicatePolicy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DuplicatePolicy::Error => write!(f, "error"),
            DuplicatePolicy::Rename => write!(f, "rename"),
        }
    }
}

/// Parameters fixed at build time and validated on every later load.
#[derive(Debug, Clone, Copy)]
pub struct BuildParams {
    pub minimizer: MinimizerParams,
    pub r5_k: u32,
    pub species_rule: SpeciesRule,
    pub duplicate_policy: DuplicatePolicy,
}

impl Default for BuildParams {
    fn default() -> Self {
        BuildParams {
            minimizer: MinimizerParams::default(),
            r5_k: 7,
            species_rule: SpeciesRule::Auto,
            duplicate_policy: DuplicatePolicy::Error,
        }
    }
}

/// Summary of one index build.
#[derive(Debug, Clone)]
pub struct BuildReport {
    pub index_path: PathBuf,
    pub index_bytes: u64,
    pub proteins: u64,
    pub residues: u64,
    pub seeds: u64,
    pub postings: u64,
    pub r5_df_keys: u64,
    pub source_files: u64,
    pub short_proteins: u64,
    pub no_r5_kmers: u64,
    pub nonstandard_residues: u64,
    pub empty_records: u64,
    pub renamed_duplicates: u64,
    pub fingerprint: DatabaseFingerprint,
    pub elapsed: Duration,
    pub params: BuildParams,
}

fn write_all_tracked<W: Write>(
    writer: &mut W,
    written: &mut u64,
    bytes: &[u8],
    path: &Path,
) -> Result<()> {
    writer.write_all(bytes).with_path(path)?;
    *written += bytes.len() as u64;
    Ok(())
}

fn pad_to<W: Write>(writer: &mut W, written: &mut u64, target: u64, path: &Path) -> Result<()> {
    const ZEROS: [u8; 64] = [0u8; 64];
    while *written < target {
        let remaining = (target - *written) as usize;
        let chunk = remaining.min(ZEROS.len());
        write_all_tracked(writer, written, &ZEROS[..chunk], path)?;
    }
    Ok(())
}

/// Records and statistics loaded from the input FASTA files.
struct LoadedDatabase {
    records: Vec<FastaRecord>,
    source_files: Vec<String>,
    residues: u64,
    nonstandard_residues: u64,
    empty_records: u64,
    renamed_duplicates: u64,
}

/// Load every input file into memory, applying the duplicate-id policy.
fn load_database(db_paths: &[PathBuf], policy: DuplicatePolicy) -> Result<LoadedDatabase> {
    if db_paths.is_empty() {
        return Err(R5Error::InvalidParameter(
            "at least one FASTA database file is required".to_string(),
        ));
    }
    let mut records: Vec<FastaRecord> = Vec::new();
    let mut source_files: Vec<String> = Vec::new();
    let mut residues = 0u64;
    let mut nonstandard = 0u64;
    let mut empty_records = 0u64;
    for path in db_paths {
        if !path.is_file() {
            return Err(R5Error::InvalidParameter(format!(
                "database input '{}' is not a file",
                path.display()
            )));
        }
        let label = source_label(path);
        if !source_files.iter().any(|existing| existing == &label) {
            source_files.push(label);
        }
        let stats = for_each_record(path, |record| {
            records.push(record);
            Ok(())
        })?;
        residues += stats.residues;
        nonstandard += stats.nonstandard_residues;
        empty_records += stats.empty_records;
    }
    if records.is_empty() {
        return Err(R5Error::InvalidParameter(
            "the database contains no FASTA records".to_string(),
        ));
    }

    // Detect (and optionally repair) duplicate protein ids.
    let mut used: FastSet<String> = FastSet::default();
    let mut renamed = 0u64;
    let mut duplicate_count = 0u64;
    let mut duplicate_examples: Vec<String> = Vec::new();
    for record in records.iter_mut() {
        if used.contains(&record.id) {
            match policy {
                DuplicatePolicy::Error => {
                    duplicate_count += 1;
                    if duplicate_examples.len() < 10 {
                        duplicate_examples.push(record.id.clone());
                    }
                    continue;
                }
                DuplicatePolicy::Rename => {
                    let base = record.id.clone();
                    let mut suffix = 2u32;
                    loop {
                        let candidate = format!("{base}#{suffix}");
                        if !used.contains(&candidate) {
                            // Replace the first header token so the renamed id is
                            // visible everywhere, and keep the original id on record.
                            let rest = record
                                .header
                                .split_once(char::is_whitespace)
                                .map(|(_, rest)| rest.trim())
                                .unwrap_or("");
                            record.header = if rest.is_empty() {
                                format!("{candidate} id_renamed={base}")
                            } else {
                                format!("{candidate} {rest} id_renamed={base}")
                            };
                            record.id = candidate;
                            renamed += 1;
                            break;
                        }
                        suffix += 1;
                    }
                }
            }
        }
        used.insert(record.id.clone());
    }
    if duplicate_count > 0 {
        return Err(R5Error::DuplicateId(format!(
            "{duplicate_count} duplicate id(s) detected, e.g. {}; use --on-duplicate-id rename to rename them",
            duplicate_examples.join(", ")
        )));
    }

    Ok(LoadedDatabase {
        records,
        source_files,
        residues,
        nonstandard_residues: nonstandard,
        empty_records,
        renamed_duplicates: renamed,
    })
}

/// Build an index file from one or more protein FASTA files.
pub fn build_index(db_paths: &[PathBuf], out: &Path, params: &BuildParams) -> Result<BuildReport> {
    let started = Instant::now();
    if !(crate::r5hash::kmer::MIN_R5_K..=crate::r5hash::kmer::MAX_R5_K).contains(&params.r5_k) {
        return Err(R5Error::InvalidParameter(format!(
            "--r5-k must be between {} and {} (got {})",
            crate::r5hash::kmer::MIN_R5_K,
            crate::r5hash::kmer::MAX_R5_K,
            params.r5_k
        )));
    }
    if params.minimizer.k < crate::minimizer::MIN_K || params.minimizer.k > crate::minimizer::MAX_K
    {
        return Err(R5Error::InvalidParameter(format!(
            "--minimizer-k must be between {} and {} (got {})",
            crate::minimizer::MIN_K,
            crate::minimizer::MAX_K,
            params.minimizer.k
        )));
    }
    if params.minimizer.w < crate::minimizer::MIN_W || params.minimizer.w > crate::minimizer::MAX_W
    {
        return Err(R5Error::InvalidParameter(format!(
            "--minimizer-w must be between {} and {} (got {})",
            crate::minimizer::MIN_W,
            crate::minimizer::MAX_W,
            params.minimizer.w
        )));
    }

    let loaded = load_database(db_paths, params.duplicate_policy)?;
    let LoadedDatabase {
        records,
        source_files,
        residues,
        nonstandard_residues: nonstandard,
        empty_records,
        renamed_duplicates,
    } = loaded;
    let protein_count = records.len() as u64;

    // Fingerprint the exact parameter set + ordered headers/sequences.
    let mut fingerprint_builder =
        FingerprintBuilder::new(params.minimizer.k, params.minimizer.w, params.r5_k);
    for record in &records {
        fingerprint_builder.push_record(record);
    }
    let fingerprint = fingerprint_builder.finish();

    // --- Layer 1: minimizer seeds -----------------------------------------
    let extractions: Vec<select::MinimizerExtraction> = records
        .par_iter()
        .map(|record| select::extract(&record.sequence, params.minimizer))
        .collect();
    let short_proteins = extractions.iter().filter(|e| e.too_short).count() as u64;
    let total_seed_keys: usize = extractions.iter().map(|e| e.codes.len()).sum();
    let mut pairs: Vec<(u64, u32)> = Vec::with_capacity(total_seed_keys);
    for (protein_id, extraction) in extractions.iter().enumerate() {
        for &code in &extraction.codes {
            pairs.push((code, protein_id as u32));
        }
    }
    drop(extractions);
    pairs.sort_unstable();

    let mut seed_records: Vec<SeedRecord> = Vec::new();
    let mut postings: Vec<u8> = Vec::new();
    let mut id_buffer: Vec<u32> = Vec::new();
    let mut index = 0usize;
    while index < pairs.len() {
        let code = pairs[index].0;
        id_buffer.clear();
        while index < pairs.len() && pairs[index].0 == code {
            id_buffer.push(pairs[index].1);
            index += 1;
        }
        let posting_offset = postings.len() as u64;
        encode_delta_postings(&id_buffer, &mut postings);
        seed_records.push(SeedRecord {
            code,
            posting_offset,
            posting_count: id_buffer.len() as u64,
        });
    }
    let posting_count = pairs.len() as u64;
    drop(pairs);
    drop(id_buffer);

    // --- Layer 2: R5 document frequencies ----------------------------------
    let r5_k = params.r5_k;
    let (df_map, _df_scratch, no_r5_kmers) = records
        .par_iter()
        .fold(
            || {
                (
                    FastMap::<u32, u32>::default(),
                    FastMap::<u32, u32>::default(),
                    0u64,
                )
            },
            |(mut accumulated, mut scratch, mut missing), record| {
                let stats = count_kmers(&record.sequence, r5_k, &mut scratch);
                if stats.valid_kmers == 0 {
                    missing += 1;
                }
                for key in scratch.keys() {
                    *accumulated.entry(*key).or_insert(0u32) += 1;
                }
                (accumulated, scratch, missing)
            },
        )
        .reduce(
            || {
                (
                    FastMap::<u32, u32>::default(),
                    FastMap::<u32, u32>::default(),
                    0u64,
                )
            },
            |(mut left, _left_scratch, left_missing), (mut right, right_scratch, right_missing)| {
                if left.len() < right.len() {
                    std::mem::swap(&mut left, &mut right);
                }
                for (key, count) in right {
                    *left.entry(key).or_insert(0u32) += count;
                }
                (left, right_scratch, left_missing + right_missing)
            },
        );
    let mut df_entries: Vec<(u32, u32)> = df_map.into_iter().collect();
    df_entries.sort_unstable_by_key(|entry| entry.0);

    // --- Strings section ---------------------------------------------------
    let mut strings: Vec<u8> = vec![0u8; source_files.len() * SOURCE_FILE_RECORD_SIZE];
    for (index, label) in source_files.iter().enumerate() {
        let base = index * SOURCE_FILE_RECORD_SIZE;
        let relative = strings.len() as u32;
        strings.extend_from_slice(label.as_bytes());
        crate::index::format::put_u32(&mut strings, base, relative);
        crate::index::format::put_u32(&mut strings, base + 4, label.len() as u32);
    }
    let source_index: FastMap<&str, u32> = source_files
        .iter()
        .enumerate()
        .map(|(index, label)| (label.as_str(), index as u32))
        .collect();
    let source_ids: Vec<u32> = records
        .iter()
        .map(|record| {
            source_index
                .get(record.source_file.as_str())
                .copied()
                .unwrap_or(0)
        })
        .collect();
    let mut header_rel: Vec<(u64, u32)> = Vec::with_capacity(records.len());
    let mut species_rel: Vec<(u64, u32)> = Vec::with_capacity(records.len());
    for record in &records {
        let relative = strings.len() as u64;
        strings.extend_from_slice(record.header.as_bytes());
        header_rel.push((relative, record.header.len() as u32));

        let species = extract_species(&record.header, params.species_rule);
        let relative = strings.len() as u64;
        strings.extend_from_slice(species.as_bytes());
        species_rel.push((relative, species.len() as u32));
    }

    // --- Section offsets ---------------------------------------------------
    let sequence_offsets: Vec<u64> = {
        let mut offsets = Vec::with_capacity(records.len());
        let mut cursor = 0u64;
        for record in &records {
            offsets.push(cursor);
            cursor += record.sequence.len() as u64;
        }
        offsets
    };
    let sequence_section_len: u64 = records.iter().map(|r| r.sequence.len() as u64).sum();
    let sequence_section_offset = HEADER_SIZE as u64;
    let string_section_offset = align8(sequence_section_offset + sequence_section_len);
    let string_section_len = strings.len() as u64;
    let protein_section_offset = align8(string_section_offset + string_section_len);
    let protein_section_len = protein_count * PROTEIN_RECORD_SIZE as u64;
    let seed_section_offset = align8(protein_section_offset + protein_section_len);
    let seed_section_len = seed_records.len() as u64 * SEED_RECORD_SIZE as u64;
    let posting_section_offset = align8(seed_section_offset + seed_section_len);
    let posting_section_len = postings.len() as u64;
    let r5_df_section_offset = align8(posting_section_offset + posting_section_len);
    let r5_df_section_len = df_entries.len() as u64 * R5_DF_RECORD_SIZE as u64;
    let file_len = r5_df_section_offset + r5_df_section_len;

    let protein_records: Vec<[u8; PROTEIN_RECORD_SIZE]> = (0..records.len())
        .map(|index| {
            ProteinRecord {
                sequence_offset: sequence_offsets[index],
                header_offset: string_section_offset + header_rel[index].0,
                species_offset: string_section_offset + species_rel[index].0,
                sequence_len: records[index].sequence.len() as u32,
                header_len: header_rel[index].1,
                species_len: species_rel[index].1,
                source_file_id: source_ids[index],
            }
            .encode()
        })
        .collect();

    // --- Write the file ----------------------------------------------------
    let file = File::create(out).with_path(out)?;
    let mut writer = BufWriter::with_capacity(8 * 1024 * 1024, file);
    let mut written = 0u64;
    write_all_tracked(&mut writer, &mut written, &[0u8; HEADER_SIZE], out)?;

    pad_to(&mut writer, &mut written, sequence_section_offset, out)?;
    for record in &records {
        write_all_tracked(&mut writer, &mut written, &record.sequence, out)?;
    }

    pad_to(&mut writer, &mut written, string_section_offset, out)?;
    write_all_tracked(&mut writer, &mut written, &strings, out)?;

    pad_to(&mut writer, &mut written, protein_section_offset, out)?;
    for record in &protein_records {
        write_all_tracked(&mut writer, &mut written, record, out)?;
    }

    pad_to(&mut writer, &mut written, seed_section_offset, out)?;
    for seed in &seed_records {
        write_all_tracked(&mut writer, &mut written, &seed.encode(), out)?;
    }

    pad_to(&mut writer, &mut written, posting_section_offset, out)?;
    write_all_tracked(&mut writer, &mut written, &postings, out)?;

    pad_to(&mut writer, &mut written, r5_df_section_offset, out)?;
    for (key, df) in &df_entries {
        let record = crate::index::format::R5DfRecord {
            key: *key as u64,
            document_frequency: *df,
        };
        write_all_tracked(&mut writer, &mut written, &record.encode(), out)?;
    }

    let header = IndexHeader {
        index_version: INDEX_VERSION,
        aa_encoding_version: crate::alphabet::aa20::AA_ENCODING_VERSION,
        r5_mapping_version: crate::alphabet::r5::R5_MAPPING_VERSION,
        r5_k: params.r5_k,
        minimizer_k: params.minimizer.k,
        minimizer_w: params.minimizer.w,
        protein_count,
        residue_count: residues,
        seed_count: seed_records.len() as u64,
        posting_count,
        r5_df_count: df_entries.len() as u64,
        source_file_count: source_files.len() as u64,
        database_fingerprint: fingerprint.0,
        sequence_section_offset,
        sequence_section_len,
        string_section_offset,
        string_section_len,
        protein_section_offset,
        protein_section_len,
        seed_section_offset,
        seed_section_len,
        posting_section_offset,
        posting_section_len,
        r5_df_section_offset,
        r5_df_section_len,
    };
    debug_assert_eq!(written, file_len);
    writer.flush().with_path(out)?;
    let mut file = writer
        .into_inner()
        .map_err(|error| R5Error::io(out, error.into_error()))?;
    file.seek(SeekFrom::Start(0)).with_path(out)?;
    file.write_all(&header.encode()).with_path(out)?;
    file.flush().with_path(out)?;
    drop(file);

    Ok(BuildReport {
        index_path: out.to_path_buf(),
        index_bytes: file_len,
        proteins: protein_count,
        residues,
        seeds: seed_records.len() as u64,
        postings: posting_count,
        r5_df_keys: df_entries.len() as u64,
        source_files: source_files.len() as u64,
        short_proteins,
        no_r5_kmers,
        nonstandard_residues: nonstandard,
        empty_records,
        renamed_duplicates,
        fingerprint,
        elapsed: started.elapsed(),
        params: *params,
    })
}
