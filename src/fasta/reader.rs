//! Streaming FASTA reader.
//!
//! [`FastaStream`] is a pull-based iterator over records; it keeps only one line
//! and one record body in memory.  [`for_each_record`] wraps the same state
//! machine for callback style use.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use crate::error::{IoContext, R5Error, Result};
use crate::fasta::record::{source_label, FastaRecord};

/// Aggregate statistics for one parsed FASTA file.
#[derive(Debug, Clone, Default)]
pub struct FastaStats {
    pub records: u64,
    pub residues: u64,
    pub nonstandard_residues: u64,
    /// Records whose sequence body was empty (reported, never indexed).
    pub empty_records: u64,
}

fn strip_line_ending(buf: &mut Vec<u8>) {
    while let Some(&last) = buf.last() {
        if last == b'\n' || last == b'\r' {
            buf.pop();
        } else {
            break;
        }
    }
}

/// Pull-based FASTA record iterator.
pub struct FastaStream {
    reader: BufReader<File>,
    path: PathBuf,
    source: String,
    pending_header: Option<String>,
    body: Vec<u8>,
    line: Vec<u8>,
    first_line: bool,
    line_number: u64,
    finished: bool,
}

impl FastaStream {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let source = source_label(&path);
        let file = File::open(&path).with_path(&path)?;
        Ok(FastaStream {
            reader: BufReader::with_capacity(1 << 20, file),
            path,
            source,
            pending_header: None,
            body: Vec::new(),
            line: Vec::new(),
            first_line: true,
            line_number: 0,
            finished: false,
        })
    }

    fn build_record(&mut self, header: String) -> Result<FastaRecord> {
        let record = FastaRecord::from_raw(&header, &self.body, &self.source);
        self.body.clear();
        if record.id.is_empty() {
            return Err(R5Error::fasta(
                &self.path,
                format!("FASTA record without a usable id: '{header}'"),
            ));
        }
        Ok(record)
    }

    fn next_record(&mut self) -> Result<Option<FastaRecord>> {
        if self.finished {
            return Ok(None);
        }
        loop {
            self.line.clear();
            let bytes = self
                .reader
                .read_until(b'\n', &mut self.line)
                .with_path(&self.path)?;
            if bytes == 0 {
                self.finished = true;
                if let Some(header) = self.pending_header.take() {
                    return Ok(Some(self.build_record(header)?));
                }
                return Ok(None);
            }
            self.line_number += 1;
            strip_line_ending(&mut self.line);
            if self.first_line {
                self.first_line = false;
                if self.line.starts_with(&[0xEF, 0xBB, 0xBF]) {
                    self.line.drain(0..3);
                }
            }
            if self.line.is_empty() {
                continue;
            }
            if self.line[0] == b'>' {
                let header_text = String::from_utf8_lossy(&self.line[1..]).trim().to_string();
                if header_text.is_empty() {
                    return Err(R5Error::fasta(
                        &self.path,
                        format!("empty FASTA header at line {}", self.line_number),
                    ));
                }
                if let Some(previous) = self.pending_header.replace(header_text) {
                    return Ok(Some(self.build_record(previous)?));
                }
            } else {
                if self.pending_header.is_none() {
                    return Err(R5Error::fasta(
                        &self.path,
                        format!(
                            "sequence data before the first '>' header at line {}",
                            self.line_number
                        ),
                    ));
                }
                self.body.extend_from_slice(&self.line);
            }
        }
    }
}

impl Iterator for FastaStream {
    type Item = Result<FastaRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.next_record() {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => None,
            Err(error) => {
                self.finished = true;
                Some(Err(error))
            }
        }
    }
}

/// Parse one FASTA file, invoking `sink` for every record in file order.
pub fn for_each_record<F>(path: impl AsRef<Path>, mut sink: F) -> Result<FastaStats>
where
    F: FnMut(FastaRecord) -> Result<()>,
{
    let stream = FastaStream::open(path)?;
    let mut stats = FastaStats::default();
    for record in stream {
        let record = record?;
        stats.records += 1;
        stats.residues += record.len() as u64;
        stats.nonstandard_residues += record.nonstandard_residues as u64;
        if record.is_empty() {
            stats.empty_records += 1;
        }
        sink(record)?;
    }
    Ok(stats)
}

/// Convenience helper that loads every record of a file into memory.
pub fn load_records(path: impl AsRef<Path>) -> Result<Vec<FastaRecord>> {
    let mut records = Vec::new();
    for_each_record(path, |record| {
        records.push(record);
        Ok(())
    })?;
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn write_temp(name: &str, content: &[u8]) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join("r4duomer_fasta_tests");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(name);
        let mut file = File::create(&path).unwrap();
        file.write_all(content).unwrap();
        path
    }

    #[test]
    fn parses_multiple_records_and_wrapped_lines() {
        let path = write_temp("multi.faa", b">p1 first\nACDE\nFGHI\n>p2 second\nKLMN\n");
        let records = load_records(&path).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].id, "p1");
        assert_eq!(records[0].sequence, b"ACDEFGHI");
        assert_eq!(records[1].sequence, b"KLMN");
        assert_eq!(records[1].source_file, "multi.faa");
    }

    #[test]
    fn handles_crlf_and_missing_final_newline() {
        let path = write_temp("crlf.faa", b">p1\r\nACDE\r\n>p2\r\nFG");
        let records = load_records(&path).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].sequence, b"ACDE");
        assert_eq!(records[1].sequence, b"FG");
    }

    #[test]
    fn empty_file_yields_no_records() {
        let path = write_temp("empty.faa", b"");
        let stats = for_each_record(&path, |_| Ok(())).unwrap();
        assert_eq!(stats.records, 0);
    }

    #[test]
    fn sequence_before_header_is_an_error() {
        let path = write_temp("bad.faa", b"ACDE\n>p1\nACDE\n");
        let error = for_each_record(&path, |_| Ok(())).unwrap_err();
        assert!(format!("{error}").contains("before the first"));
    }

    #[test]
    fn empty_header_is_an_error() {
        let path = write_temp("bad_header.faa", b">\nACDE\n");
        let error = for_each_record(&path, |_| Ok(())).unwrap_err();
        assert!(format!("{error}").contains("empty FASTA header"));
    }

    #[test]
    fn empty_sequence_is_counted() {
        let path = write_temp("empty_seq.faa", b">p1\n>p2\nACDE\n");
        let stats = for_each_record(&path, |_| Ok(())).unwrap();
        assert_eq!(stats.records, 2);
        assert_eq!(stats.empty_records, 1);
    }

    #[test]
    fn stream_yields_records_incrementally() {
        let path = write_temp("stream.faa", b">a\nACD\n>b\nEFG\n>c\nHIJ\n");
        let mut stream = FastaStream::open(&path).unwrap();
        let first = stream.next().unwrap().unwrap();
        assert_eq!(first.id, "a");
        let second = stream.next().unwrap().unwrap();
        assert_eq!(second.id, "b");
        let third = stream.next().unwrap().unwrap();
        assert_eq!(third.id, "c");
        assert!(stream.next().is_none());
    }
}
