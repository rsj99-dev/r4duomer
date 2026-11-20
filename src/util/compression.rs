//! LEB128 varint + delta encoding for posting lists.
//!
//! Posting lists store strictly increasing protein ids.  Each list is encoded as
//! the first id followed by the gaps (`id[i] - id[i-1]`), all as unsigned LEB128
//! varints.  This keeps the index compact while allowing mmap-friendly sequential
//! decoding.

use crate::error::{R5Error, Result};

/// Append one unsigned LEB128 varint to `out`.
pub fn write_varint(out: &mut Vec<u8>, mut value: u64) {
    loop {
        let byte = (value & 0x7F) as u8;
        value >>= 7;
        if value == 0 {
            out.push(byte);
            break;
        }
        out.push(byte | 0x80);
    }
}

/// Read one unsigned LEB128 varint from `bytes`, advancing `pos`.
pub fn read_varint(bytes: &[u8], pos: &mut usize) -> Result<u64> {
    let mut result: u64 = 0;
    let mut shift: u32 = 0;
    loop {
        let byte = *bytes
            .get(*pos)
            .ok_or_else(|| R5Error::IndexFormat("truncated varint in posting list".to_string()))?;
        *pos += 1;
        if shift >= 64 {
            return Err(R5Error::IndexFormat(
                "varint overflow in posting list".to_string(),
            ));
        }
        result |= ((byte & 0x7F) as u64) << shift;
        if byte & 0x80 == 0 {
            return Ok(result);
        }
        shift += 7;
    }
}

/// Encode a strictly increasing id list with delta + varint.
pub fn encode_delta_postings(ids: &[u32], out: &mut Vec<u8>) {
    let mut previous: u64 = 0;
    for (idx, &id) in ids.iter().enumerate() {
        let value = if idx == 0 {
            id as u64
        } else {
            debug_assert!(id as u64 >= previous, "posting ids must be sorted");
            id as u64 - previous
        };
        previous = id as u64;
        write_varint(out, value);
    }
}

/// Decode `count` delta-encoded ids from `bytes`, calling `sink` for each.
pub fn decode_delta_postings(bytes: &[u8], count: usize, mut sink: impl FnMut(u32)) -> Result<()> {
    let mut pos = 0usize;
    let mut current: u64 = 0;
    for idx in 0..count {
        let delta = read_varint(bytes, &mut pos)?;
        if idx == 0 {
            current = delta;
        } else {
            current = current
                .checked_add(delta)
                .ok_or_else(|| R5Error::IndexFormat("posting id overflow".to_string()))?;
        }
        if current > u32::MAX as u64 {
            return Err(R5Error::IndexFormat(
                "posting id exceeds u32 range".to_string(),
            ));
        }
        sink(current as u32);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn varint_roundtrip() {
        let values = [
            0u64,
            1,
            2,
            63,
            127,
            128,
            255,
            16_383,
            16_384,
            u32::MAX as u64,
            u64::MAX,
        ];
        for value in values {
            let mut buf = Vec::new();
            write_varint(&mut buf, value);
            let mut pos = 0;
            assert_eq!(read_varint(&buf, &mut pos).unwrap(), value);
            assert_eq!(pos, buf.len());
        }
    }

    #[test]
    fn truncated_varint_is_an_error() {
        let buf = vec![0x80u8];
        let mut pos = 0;
        assert!(read_varint(&buf, &mut pos).is_err());
    }

    #[test]
    fn delta_postings_roundtrip() {
        let ids = vec![0u32, 1, 2, 10, 11, 40_000, 1_000_000];
        let mut buf = Vec::new();
        encode_delta_postings(&ids, &mut buf);
        let mut decoded = Vec::new();
        decode_delta_postings(&buf, ids.len(), |id| decoded.push(id)).unwrap();
        assert_eq!(decoded, ids);
    }

    #[test]
    fn single_id_roundtrip() {
        let mut buf = Vec::new();
        encode_delta_postings(&[7], &mut buf);
        let mut decoded = Vec::new();
        decode_delta_postings(&buf, 1, |id| decoded.push(id)).unwrap();
        assert_eq!(decoded, vec![7]);
    }

    #[test]
    fn empty_posting_roundtrip() {
        let mut buf = Vec::new();
        encode_delta_postings(&[], &mut buf);
        let mut decoded: Vec<u32> = Vec::new();
        decode_delta_postings(&buf, 0, |id| decoded.push(id)).unwrap();
        assert!(decoded.is_empty());
        assert!(buf.is_empty());
    }

    #[test]
    fn truncation_is_detected() {
        let mut buf = Vec::new();
        encode_delta_postings(&[1, 200, 300], &mut buf);
        buf.truncate(buf.len() - 1);
        let mut decoded = Vec::new();
        assert!(decode_delta_postings(&buf, 3, |id| decoded.push(id)).is_err());
    }
}
