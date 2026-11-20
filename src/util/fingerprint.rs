//! Database fingerprint helpers.
//!
//! The fingerprint binds an index file to the exact parameter set and the exact
//! protein headers/sequences it was built from.  `inspect` prints it so that a
//! stale index is easy to spot; `search` reports it in the run summary.

use crate::fasta::FastaRecord;

const FINGERPRINT_DOMAIN: &[u8] = b"R5DUOMER-DB-FINGERPRINT-v1";

/// 256-bit BLAKE3 database fingerprint.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DatabaseFingerprint(pub [u8; 32]);

impl DatabaseFingerprint {
    /// Lowercase hexadecimal representation.
    pub fn to_hex(&self) -> String {
        let mut out = String::with_capacity(64);
        for byte in self.0 {
            out.push_str(&format!("{byte:02x}"));
        }
        out
    }

    pub fn from_bytes(bytes: [u8; 32]) -> Self {
        DatabaseFingerprint(bytes)
    }
}

impl std::fmt::Display for DatabaseFingerprint {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.to_hex())
    }
}

/// Incremental fingerprint builder used during `build`.
pub struct FingerprintBuilder {
    hasher: blake3::Hasher,
}

impl FingerprintBuilder {
    pub fn new(minimizer_k: u32, minimizer_w: u32, r5_k: u32) -> Self {
        let mut hasher = blake3::Hasher::new();
        hasher.update(FINGERPRINT_DOMAIN);
        hasher.update(&minimizer_k.to_le_bytes());
        hasher.update(&minimizer_w.to_le_bytes());
        hasher.update(&r5_k.to_le_bytes());
        hasher.update(&crate::alphabet::aa20::AA_ENCODING_VERSION.to_le_bytes());
        hasher.update(&crate::alphabet::r5::R5_MAPPING_VERSION.to_le_bytes());
        FingerprintBuilder { hasher }
    }

    /// Feed one record (id + header + sequence) into the fingerprint.
    pub fn push_record(&mut self, record: &FastaRecord) {
        let id = record.id.as_bytes();
        self.hasher.update(&(id.len() as u64).to_le_bytes());
        self.hasher.update(id);
        let header = record.header.as_bytes();
        self.hasher.update(&(header.len() as u64).to_le_bytes());
        self.hasher.update(header);
        let seq = &record.sequence;
        self.hasher.update(&(seq.len() as u64).to_le_bytes());
        self.hasher.update(seq);
    }

    pub fn finish(self) -> DatabaseFingerprint {
        DatabaseFingerprint(*self.hasher.finalize().as_bytes())
    }
}

/// Compute a fingerprint directly from an ordered record slice.
pub fn fingerprint_records(
    records: &[FastaRecord],
    minimizer_k: u32,
    minimizer_w: u32,
    r5_k: u32,
) -> DatabaseFingerprint {
    let mut builder = FingerprintBuilder::new(minimizer_k, minimizer_w, r5_k);
    for record in records {
        builder.push_record(record);
    }
    builder.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fingerprint_is_stable_and_sensitive() {
        let a = FastaRecord::from_raw("p1", b"ACDEFG", "db.faa");
        let b = FastaRecord::from_raw("p2", b"ACDEFG", "db.faa");
        let first = fingerprint_records(std::slice::from_ref(&a), 5, 4, 7);
        let second = fingerprint_records(std::slice::from_ref(&a), 5, 4, 7);
        assert_eq!(first, second);

        let different_seq = fingerprint_records(std::slice::from_ref(&b), 5, 4, 7);
        assert_ne!(first, different_seq);

        let different_k = fingerprint_records(std::slice::from_ref(&a), 5, 4, 8);
        assert_ne!(first, different_k);
    }

    #[test]
    fn hex_encoding_has_64_chars() {
        let fp = fingerprint_records(&[], 5, 4, 7);
        assert_eq!(fp.to_hex().len(), 64);
    }
}
