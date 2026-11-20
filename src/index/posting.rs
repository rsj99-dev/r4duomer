//! Posting-list access on top of the compressed posting section.

use crate::error::{R5Error, Result};
use crate::util::compression::decode_delta_postings;

/// Read-only view over the posting section of an index.
#[derive(Debug, Clone, Copy)]
pub struct PostingSection<'a> {
    bytes: &'a [u8],
}

impl<'a> PostingSection<'a> {
    pub fn new(bytes: &'a [u8]) -> Self {
        PostingSection { bytes }
    }

    pub fn len(&self) -> usize {
        self.bytes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.bytes.is_empty()
    }

    /// Decode one posting list, calling `sink` for every protein id (ascending).
    pub fn decode(&self, offset: u64, count: u64, sink: impl FnMut(u32)) -> Result<()> {
        let start = usize::try_from(offset)
            .map_err(|_| R5Error::IndexFormat("posting offset does not fit usize".to_string()))?;
        if start > self.bytes.len() {
            return Err(R5Error::IndexFormat(format!(
                "posting offset {start} is outside the posting section (len {})",
                self.bytes.len()
            )));
        }
        let count = usize::try_from(count)
            .map_err(|_| R5Error::IndexFormat("posting count does not fit usize".to_string()))?;
        decode_delta_postings(&self.bytes[start..], count, sink)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::compression::encode_delta_postings;

    #[test]
    fn decodes_from_an_offset() {
        let mut bytes = Vec::new();
        encode_delta_postings(&[3, 9, 27], &mut bytes);
        encode_delta_postings(&[100, 200], &mut bytes);
        let section = PostingSection::new(&bytes);
        let mut ids = Vec::new();
        section
            .decode(offset_of_second_list(&bytes), 2, |id| ids.push(id))
            .unwrap();
        assert_eq!(ids, vec![100, 200]);
    }

    fn offset_of_second_list(bytes: &[u8]) -> u64 {
        // First list [3, 9, 27] encodes as 3, 6, 18 -> three one-byte varints.
        assert_eq!(bytes[0], 3);
        assert_eq!(bytes[1], 6);
        assert_eq!(bytes[2], 18);
        3
    }

    #[test]
    fn offset_outside_section_is_an_error() {
        let section = PostingSection::new(&[1, 2, 3]);
        assert!(section.decode(10, 1, |_| {}).is_err());
    }
}
