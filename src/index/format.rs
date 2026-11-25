//! On-disk index layout (`.r5o`).
//!
//! The file is a fixed 256-byte header followed by aligned sections:
//!
//! ```text
//! header      : magic, versions, parameters, counts, fingerprint, section offsets
//! sequences   : concatenated normalised protein sequences
//! strings     : source-file table + FASTA headers + species labels
//! proteins    : fixed 48-byte records
//! seeds       : sorted (seed_code, posting_offset, posting_count) records
//! postings    : delta+varint protein-id lists
//! r5_df       : sorted (r5_kmer_key, document_frequency) records
//! ```
//!
//! All integers are little-endian.  The format is validated on load; parameter,
//! encoding or version changes are rejected instead of being silently reused.

use crate::error::{R5Error, Result};

/// File magic (version-independent).
pub const MAGIC: [u8; 8] = *b"R5ORTHO\0";
/// Current index schema version.
pub const INDEX_VERSION: u32 = 1;
/// Fixed header size in bytes.
pub const HEADER_SIZE: usize = 256;
/// Size of one protein table record.
pub const PROTEIN_RECORD_SIZE: usize = 48;
/// Size of one seed-directory record.
pub const SEED_RECORD_SIZE: usize = 24;
/// Size of one R4 document-frequency record.
pub const R5_DF_RECORD_SIZE: usize = 12;
/// Size of one source-file table entry (inside the strings section).
pub const SOURCE_FILE_RECORD_SIZE: usize = 12;

// ---------------------------------------------------------------------------
// Little-endian helpers
// ---------------------------------------------------------------------------

pub fn put_u32(buf: &mut [u8], offset: usize, value: u32) {
    buf[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
}

pub fn put_u64(buf: &mut [u8], offset: usize, value: u64) {
    buf[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
}

pub fn get_u32(bytes: &[u8], offset: usize) -> Result<u32> {
    let slice = bytes
        .get(offset..offset + 4)
        .ok_or_else(|| R5Error::IndexFormat(format!("u32 read out of bounds at {offset}")))?;
    Ok(u32::from_le_bytes(
        slice.try_into().expect("length checked"),
    ))
}

pub fn get_u64(bytes: &[u8], offset: usize) -> Result<u64> {
    let slice = bytes
        .get(offset..offset + 8)
        .ok_or_else(|| R5Error::IndexFormat(format!("u64 read out of bounds at {offset}")))?;
    Ok(u64::from_le_bytes(
        slice.try_into().expect("length checked"),
    ))
}

/// Round `value` up to the next multiple of 8.
pub fn align8(value: u64) -> u64 {
    (value + 7) & !7
}

// ---------------------------------------------------------------------------
// Header
// ---------------------------------------------------------------------------

/// Parsed index header.
#[derive(Debug, Clone)]
pub struct IndexHeader {
    pub index_version: u32,
    pub aa_encoding_version: u32,
    pub r5_mapping_version: u32,
    pub r5_k: u32,
    pub minimizer_k: u32,
    pub minimizer_w: u32,
    pub protein_count: u64,
    pub residue_count: u64,
    pub seed_count: u64,
    pub posting_count: u64,
    pub r5_df_count: u64,
    pub source_file_count: u64,
    pub database_fingerprint: [u8; 32],
    pub sequence_section_offset: u64,
    pub sequence_section_len: u64,
    pub string_section_offset: u64,
    pub string_section_len: u64,
    pub protein_section_offset: u64,
    pub protein_section_len: u64,
    pub seed_section_offset: u64,
    pub seed_section_len: u64,
    pub posting_section_offset: u64,
    pub posting_section_len: u64,
    pub r5_df_section_offset: u64,
    pub r5_df_section_len: u64,
}

impl IndexHeader {
    pub fn encode(&self) -> [u8; HEADER_SIZE] {
        let mut buf = [0u8; HEADER_SIZE];
        buf[0..8].copy_from_slice(&MAGIC);
        put_u32(&mut buf, 8, self.index_version);
        put_u32(&mut buf, 12, self.aa_encoding_version);
        put_u32(&mut buf, 16, self.r5_mapping_version);
        put_u32(&mut buf, 20, self.r5_k);
        put_u32(&mut buf, 24, self.minimizer_k);
        put_u32(&mut buf, 28, self.minimizer_w);
        put_u64(&mut buf, 32, self.protein_count);
        put_u64(&mut buf, 40, self.residue_count);
        put_u64(&mut buf, 48, self.seed_count);
        put_u64(&mut buf, 56, self.posting_count);
        put_u64(&mut buf, 64, self.r5_df_count);
        put_u64(&mut buf, 72, self.source_file_count);
        buf[80..112].copy_from_slice(&self.database_fingerprint);
        put_u64(&mut buf, 112, self.sequence_section_offset);
        put_u64(&mut buf, 120, self.sequence_section_len);
        put_u64(&mut buf, 128, self.string_section_offset);
        put_u64(&mut buf, 136, self.string_section_len);
        put_u64(&mut buf, 144, self.protein_section_offset);
        put_u64(&mut buf, 152, self.protein_section_len);
        put_u64(&mut buf, 160, self.seed_section_offset);
        put_u64(&mut buf, 168, self.seed_section_len);
        put_u64(&mut buf, 176, self.posting_section_offset);
        put_u64(&mut buf, 184, self.posting_section_len);
        put_u64(&mut buf, 192, self.r5_df_section_offset);
        put_u64(&mut buf, 200, self.r5_df_section_len);
        buf
    }

    /// Parse the fixed header without validating section bounds.
    pub fn decode(bytes: &[u8]) -> Result<Self> {
        if bytes.len() < HEADER_SIZE {
            return Err(R5Error::IndexFormat(format!(
                "file is smaller than the {HEADER_SIZE}-byte index header"
            )));
        }
        let magic = &bytes[0..8];
        if magic != MAGIC {
            return Err(R5Error::IndexFormat(
                "bad magic bytes: not an R4duomer index".to_string(),
            ));
        }
        let mut database_fingerprint = [0u8; 32];
        database_fingerprint.copy_from_slice(&bytes[80..112]);
        Ok(IndexHeader {
            index_version: get_u32(bytes, 8)?,
            aa_encoding_version: get_u32(bytes, 12)?,
            r5_mapping_version: get_u32(bytes, 16)?,
            r5_k: get_u32(bytes, 20)?,
            minimizer_k: get_u32(bytes, 24)?,
            minimizer_w: get_u32(bytes, 28)?,
            protein_count: get_u64(bytes, 32)?,
            residue_count: get_u64(bytes, 40)?,
            seed_count: get_u64(bytes, 48)?,
            posting_count: get_u64(bytes, 56)?,
            r5_df_count: get_u64(bytes, 64)?,
            source_file_count: get_u64(bytes, 72)?,
            database_fingerprint,
            sequence_section_offset: get_u64(bytes, 112)?,
            sequence_section_len: get_u64(bytes, 120)?,
            string_section_offset: get_u64(bytes, 128)?,
            string_section_len: get_u64(bytes, 136)?,
            protein_section_offset: get_u64(bytes, 144)?,
            protein_section_len: get_u64(bytes, 152)?,
            seed_section_offset: get_u64(bytes, 160)?,
            seed_section_len: get_u64(bytes, 168)?,
            posting_section_offset: get_u64(bytes, 176)?,
            posting_section_len: get_u64(bytes, 184)?,
            r5_df_section_offset: get_u64(bytes, 192)?,
            r5_df_section_len: get_u64(bytes, 200)?,
        })
    }

    /// Reject incompatible versions, parameters and out-of-range sections.
    pub fn validate(&self, file_len: u64) -> Result<()> {
        if self.index_version != INDEX_VERSION {
            return Err(R5Error::IndexIncompatible(format!(
                "index version {} is not supported (expected {INDEX_VERSION})",
                self.index_version
            )));
        }
        if self.aa_encoding_version != crate::alphabet::aa20::AA_ENCODING_VERSION {
            return Err(R5Error::IndexIncompatible(format!(
                "raw amino-acid encoding version {} differs from the current version {}",
                self.aa_encoding_version,
                crate::alphabet::aa20::AA_ENCODING_VERSION
            )));
        }
        if self.r5_mapping_version != crate::alphabet::r5::R5_MAPPING_VERSION {
            return Err(R5Error::IndexIncompatible(format!(
                "R4 mapping version {} differs from the current version {}",
                self.r5_mapping_version,
                crate::alphabet::r5::R5_MAPPING_VERSION
            )));
        }
        if !(crate::r5hash::kmer::MIN_R5_K..=crate::r5hash::kmer::MAX_R5_K).contains(&self.r5_k) {
            return Err(R5Error::IndexIncompatible(format!(
                "index r5_k={} is outside the supported range {}..={}",
                self.r5_k,
                crate::r5hash::kmer::MIN_R5_K,
                crate::r5hash::kmer::MAX_R5_K
            )));
        }
        if self.minimizer_k < crate::minimizer::MIN_K
            || self.minimizer_k > crate::minimizer::MAX_K
            || self.minimizer_w < crate::minimizer::MIN_W
            || self.minimizer_w > crate::minimizer::MAX_W
        {
            return Err(R5Error::IndexIncompatible(format!(
                "unsupported minimizer parameters k={} w={}",
                self.minimizer_k, self.minimizer_w
            )));
        }
        let sections = [
            (
                "sequence",
                self.sequence_section_offset,
                self.sequence_section_len,
            ),
            (
                "string",
                self.string_section_offset,
                self.string_section_len,
            ),
            (
                "protein",
                self.protein_section_offset,
                self.protein_section_len,
            ),
            ("seed", self.seed_section_offset, self.seed_section_len),
            (
                "posting",
                self.posting_section_offset,
                self.posting_section_len,
            ),
            ("r5_df", self.r5_df_section_offset, self.r5_df_section_len),
        ];
        for (name, offset, len) in sections {
            let end = offset
                .checked_add(len)
                .ok_or_else(|| R5Error::IndexFormat(format!("{name} section overflows")))?;
            if offset < HEADER_SIZE as u64 || end > file_len {
                return Err(R5Error::IndexFormat(format!(
                    "{name} section [{offset}, {end}) is outside the file (len {file_len})"
                )));
            }
        }
        if self.protein_section_len != self.protein_count * PROTEIN_RECORD_SIZE as u64 {
            return Err(R5Error::IndexFormat(
                "protein section size does not match protein_count".to_string(),
            ));
        }
        if self.seed_section_len != self.seed_count * SEED_RECORD_SIZE as u64 {
            return Err(R5Error::IndexFormat(
                "seed section size does not match seed_count".to_string(),
            ));
        }
        if self.r5_df_section_len != self.r5_df_count * R5_DF_RECORD_SIZE as u64 {
            return Err(R5Error::IndexFormat(
                "R4 DF section size does not match r5_df_count".to_string(),
            ));
        }
        if (self.source_file_count as usize) * SOURCE_FILE_RECORD_SIZE
            > self.string_section_len as usize
        {
            return Err(R5Error::IndexFormat(
                "source-file table does not fit into the strings section".to_string(),
            ));
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Table records
// ---------------------------------------------------------------------------

/// One protein table record.
#[derive(Debug, Clone, Copy, Default)]
pub struct ProteinRecord {
    pub sequence_offset: u64,
    pub header_offset: u64,
    pub species_offset: u64,
    pub sequence_len: u32,
    pub header_len: u32,
    pub species_len: u32,
    pub source_file_id: u32,
}

impl ProteinRecord {
    pub fn encode(&self) -> [u8; PROTEIN_RECORD_SIZE] {
        let mut buf = [0u8; PROTEIN_RECORD_SIZE];
        put_u64(&mut buf, 0, self.sequence_offset);
        put_u64(&mut buf, 8, self.header_offset);
        put_u64(&mut buf, 16, self.species_offset);
        put_u32(&mut buf, 24, self.sequence_len);
        put_u32(&mut buf, 28, self.header_len);
        put_u32(&mut buf, 32, self.species_len);
        put_u32(&mut buf, 36, self.source_file_id);
        buf
    }

    pub fn decode(bytes: &[u8]) -> Result<Self> {
        if bytes.len() < PROTEIN_RECORD_SIZE {
            return Err(R5Error::IndexFormat("truncated protein record".to_string()));
        }
        Ok(ProteinRecord {
            sequence_offset: get_u64(bytes, 0)?,
            header_offset: get_u64(bytes, 8)?,
            species_offset: get_u64(bytes, 16)?,
            sequence_len: get_u32(bytes, 24)?,
            header_len: get_u32(bytes, 28)?,
            species_len: get_u32(bytes, 32)?,
            source_file_id: get_u32(bytes, 36)?,
        })
    }
}

/// One seed-directory record (sorted by `code`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SeedRecord {
    /// Full 5-bit-packed 20-AA k-mer code (exact, not a truncated hash).
    pub code: u64,
    /// Byte offset of the posting list inside the posting section.
    pub posting_offset: u64,
    /// Number of protein ids in the posting list (= document frequency).
    pub posting_count: u64,
}

impl SeedRecord {
    pub fn encode(&self) -> [u8; SEED_RECORD_SIZE] {
        let mut buf = [0u8; SEED_RECORD_SIZE];
        put_u64(&mut buf, 0, self.code);
        put_u64(&mut buf, 8, self.posting_offset);
        put_u64(&mut buf, 16, self.posting_count);
        buf
    }

    pub fn decode(bytes: &[u8]) -> Result<Self> {
        if bytes.len() < SEED_RECORD_SIZE {
            return Err(R5Error::IndexFormat("truncated seed record".to_string()));
        }
        Ok(SeedRecord {
            code: get_u64(bytes, 0)?,
            posting_offset: get_u64(bytes, 8)?,
            posting_count: get_u64(bytes, 16)?,
        })
    }
}

/// One R4 document-frequency record (sorted by `key`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct R5DfRecord {
    pub key: u64,
    pub document_frequency: u32,
}

impl R5DfRecord {
    pub fn encode(&self) -> [u8; R5_DF_RECORD_SIZE] {
        let mut buf = [0u8; R5_DF_RECORD_SIZE];
        put_u64(&mut buf, 0, self.key);
        put_u32(&mut buf, 8, self.document_frequency);
        buf
    }

    pub fn decode(bytes: &[u8]) -> Result<Self> {
        if bytes.len() < R5_DF_RECORD_SIZE {
            return Err(R5Error::IndexFormat("truncated R4 DF record".to_string()));
        }
        Ok(R5DfRecord {
            key: get_u64(bytes, 0)?,
            document_frequency: get_u32(bytes, 8)?,
        })
    }
}
