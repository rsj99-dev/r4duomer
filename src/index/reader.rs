//! Memory-mapped index reader.

use std::fs::File;
use std::path::{Path, PathBuf};

use memmap2::Mmap;

use crate::error::{IoContext, R5Error, Result};
use crate::index::format::{
    get_u32, IndexHeader, ProteinRecord, SeedRecord, HEADER_SIZE, PROTEIN_RECORD_SIZE,
    R5_DF_RECORD_SIZE, SEED_RECORD_SIZE, SOURCE_FILE_RECORD_SIZE,
};
use crate::index::posting::PostingSection;
use crate::util::fingerprint::DatabaseFingerprint;

/// Borrowed view of one protein inside the index.
#[derive(Debug, Clone, Copy)]
pub struct ProteinView<'a> {
    pub id: &'a str,
    pub header: &'a str,
    pub species: &'a str,
    pub source_file: &'a str,
    pub sequence: &'a [u8],
}

impl<'a> ProteinView<'a> {
    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }
}

/// Read-only, memory-mapped index.
pub struct IndexReader {
    path: PathBuf,
    mmap: Mmap,
    header: IndexHeader,
    source_files: Vec<String>,
    file_len: u64,
}

impl std::fmt::Debug for IndexReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("IndexReader")
            .field("path", &self.path)
            .field("proteins", &self.header.protein_count)
            .field("seeds", &self.header.seed_count)
            .field("r5_k", &self.header.r5_k)
            .finish()
    }
}

impl IndexReader {
    /// Open and validate an index file.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let file = File::open(&path).with_path(&path)?;
        let file_len = file.metadata().with_path(&path)?.len();
        if file_len < HEADER_SIZE as u64 {
            return Err(R5Error::IndexFormat(format!(
                "'{}' is too small to be an R5 DuoMer index",
                path.display()
            )));
        }
        // SAFETY: the mapping is read-only and the file is kept alive by the OS
        // handle for the lifetime of the reader; we never mutate through it.
        let mmap = unsafe { Mmap::map(&file) }.with_path(&path)?;
        let header = IndexHeader::decode(&mmap[..HEADER_SIZE])?;
        header.validate(file_len)?;

        let mut source_files = Vec::with_capacity(header.source_file_count as usize);
        let strings_start = header.string_section_offset as usize;
        let strings_end = strings_start + header.string_section_len as usize;
        let strings = mmap.get(strings_start..strings_end).ok_or_else(|| {
            R5Error::IndexFormat("strings section is outside the mapped file".to_string())
        })?;
        for index in 0..header.source_file_count as usize {
            let base = index * SOURCE_FILE_RECORD_SIZE;
            let offset = get_u32(strings, base)? as usize;
            let len = get_u32(strings, base + 4)? as usize;
            let bytes = strings.get(offset..offset + len).ok_or_else(|| {
                R5Error::IndexFormat("source-file label is outside the strings section".to_string())
            })?;
            source_files.push(
                std::str::from_utf8(bytes)
                    .map_err(|_| {
                        R5Error::IndexFormat("source-file label is not valid UTF-8".to_string())
                    })?
                    .to_string(),
            );
        }

        Ok(IndexReader {
            path,
            mmap,
            header,
            source_files,
            file_len,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn header(&self) -> &IndexHeader {
        &self.header
    }

    pub fn file_size(&self) -> u64 {
        self.file_len
    }

    pub fn protein_count(&self) -> u64 {
        self.header.protein_count
    }

    pub fn residue_count(&self) -> u64 {
        self.header.residue_count
    }

    pub fn seed_count(&self) -> u64 {
        self.header.seed_count
    }

    pub fn posting_count(&self) -> u64 {
        self.header.posting_count
    }

    pub fn r5_df_count(&self) -> u64 {
        self.header.r5_df_count
    }

    pub fn minimizer_k(&self) -> u32 {
        self.header.minimizer_k
    }

    pub fn minimizer_w(&self) -> u32 {
        self.header.minimizer_w
    }

    pub fn r5_k(&self) -> u32 {
        self.header.r5_k
    }

    pub fn fingerprint(&self) -> DatabaseFingerprint {
        DatabaseFingerprint::from_bytes(self.header.database_fingerprint)
    }

    pub fn source_files(&self) -> &[String] {
        &self.source_files
    }

    pub fn posting_section(&self) -> PostingSection<'_> {
        let start = self.header.posting_section_offset as usize;
        let end = start + self.header.posting_section_len as usize;
        PostingSection::new(&self.mmap[start..end])
    }

    fn protein_record(&self, protein_id: u32) -> Result<ProteinRecord> {
        if protein_id as u64 >= self.header.protein_count {
            return Err(R5Error::IndexFormat(format!(
                "protein id {protein_id} is out of range (protein_count={})",
                self.header.protein_count
            )));
        }
        let offset =
            self.header.protein_section_offset as usize + protein_id as usize * PROTEIN_RECORD_SIZE;
        let bytes = self
            .mmap
            .get(offset..offset + PROTEIN_RECORD_SIZE)
            .ok_or_else(|| R5Error::IndexFormat("protein record outside file".to_string()))?;
        ProteinRecord::decode(bytes)
    }

    fn str_at(&self, offset: u64, len: u32) -> Result<&str> {
        let start = offset as usize;
        let end = start + len as usize;
        let bytes = self
            .mmap
            .get(start..end)
            .ok_or_else(|| R5Error::IndexFormat("string outside file".to_string()))?;
        std::str::from_utf8(bytes)
            .map_err(|_| R5Error::IndexFormat("index contains invalid UTF-8".to_string()))
    }

    /// Fetch one protein by its stable numeric id.
    pub fn protein(&self, protein_id: u32) -> Result<ProteinView<'_>> {
        let record = self.protein_record(protein_id)?;
        let header = self.str_at(record.header_offset, record.header_len)?;
        let species = self.str_at(record.species_offset, record.species_len)?;
        let source_file = self
            .source_files
            .get(record.source_file_id as usize)
            .map(|s| s.as_str())
            .ok_or_else(|| {
                R5Error::IndexFormat(format!(
                    "protein {protein_id} references missing source file {}",
                    record.source_file_id
                ))
            })?;
        let start = self.header.sequence_section_offset as usize + record.sequence_offset as usize;
        let end = start + record.sequence_len as usize;
        let sequence = self
            .mmap
            .get(start..end)
            .ok_or_else(|| R5Error::IndexFormat("sequence outside file".to_string()))?;
        let id = header.split_whitespace().next().unwrap_or(header);
        Ok(ProteinView {
            id,
            header,
            species,
            source_file,
            sequence,
        })
    }

    fn seed_record_at(&self, index: u64) -> Result<SeedRecord> {
        let offset = self.header.seed_section_offset as usize + index as usize * SEED_RECORD_SIZE;
        let bytes = self
            .mmap
            .get(offset..offset + SEED_RECORD_SIZE)
            .ok_or_else(|| R5Error::IndexFormat("seed record outside file".to_string()))?;
        SeedRecord::decode(bytes)
    }

    /// Binary search the seed directory for an exact k-mer code.
    pub fn seed_lookup(&self, code: u64) -> Result<Option<SeedRecord>> {
        let mut lo = 0u64;
        let mut hi = self.header.seed_count;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let record = self.seed_record_at(mid)?;
            if record.code < code {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        if lo < self.header.seed_count {
            let record = self.seed_record_at(lo)?;
            if record.code == code {
                return Ok(Some(record));
            }
        }
        Ok(None)
    }

    /// Decode one posting list into ascending protein ids.
    pub fn decode_postings(&self, seed: &SeedRecord, sink: impl FnMut(u32)) -> Result<()> {
        self.posting_section()
            .decode(seed.posting_offset, seed.posting_count, sink)
    }

    fn r5_df_record_at(&self, index: u64) -> Result<(u64, u32)> {
        let offset = self.header.r5_df_section_offset as usize + index as usize * R5_DF_RECORD_SIZE;
        let bytes = self
            .mmap
            .get(offset..offset + R5_DF_RECORD_SIZE)
            .ok_or_else(|| R5Error::IndexFormat("R5 DF record outside file".to_string()))?;
        Ok((crate::index::format::get_u64(bytes, 0)?, get_u32(bytes, 8)?))
    }

    /// Document frequency of one R5 k-mer key (0 when the key never occurs).
    pub fn r5_df(&self, key: u32) -> u32 {
        let mut lo = 0u64;
        let mut hi = self.header.r5_df_count;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let Ok((stored_key, df)) = self.r5_df_record_at(mid) else {
                return 0;
            };
            if stored_key < key as u64 {
                lo = mid + 1;
            } else if stored_key > key as u64 {
                hi = mid;
            } else {
                return df;
            }
        }
        0
    }
}
