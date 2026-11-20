//! Deterministic, seed-free hashing for the internal hash maps.
//!
//! Reproducibility requirement: identical inputs and parameters must produce
//! bit-identical scores and rankings on every run and with every thread count.
//! Floating-point accumulation is order dependent, therefore the iteration order
//! of the counting maps must be deterministic too.  `std`'s default hasher is
//! randomly seeded, so R5 DuoMer uses this fixed hasher instead.

use std::hash::{BuildHasherDefault, Hasher};

use crate::minimizer::encode::mix64;

const SEED: u64 = 0xcbf2_9ce4_8422_2325;

/// Fixed-seed 64-bit hasher.
#[derive(Debug, Clone, Copy)]
pub struct DeterministicHasher(u64);

impl Default for DeterministicHasher {
    fn default() -> Self {
        DeterministicHasher(SEED)
    }
}

impl Hasher for DeterministicHasher {
    #[inline]
    fn finish(&self) -> u64 {
        mix64(self.0)
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut state = self.0;
        for chunk in bytes.chunks(8) {
            let mut buf = [0u8; 8];
            buf[..chunk.len()].copy_from_slice(chunk);
            state = mix64(state ^ u64::from_le_bytes(buf));
        }
        self.0 = state;
    }

    #[inline]
    fn write_u8(&mut self, value: u8) {
        self.0 = mix64(self.0 ^ value as u64);
    }

    #[inline]
    fn write_u32(&mut self, value: u32) {
        self.0 = mix64(self.0 ^ (value as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    }

    #[inline]
    fn write_u64(&mut self, value: u64) {
        self.0 = mix64(self.0 ^ value);
    }

    #[inline]
    fn write_usize(&mut self, value: usize) {
        self.write_u64(value as u64);
    }
}

/// Deterministic hash map alias.
pub type FastMap<K, V> = hashbrown::HashMap<K, V, BuildHasherDefault<DeterministicHasher>>;

/// Deterministic hash set alias.
pub type FastSet<K> = hashbrown::HashSet<K, BuildHasherDefault<DeterministicHasher>>;

/// Create an empty deterministic map.
pub fn new_map<K, V>() -> FastMap<K, V> {
    hashbrown::HashMap::default()
}

/// Create an empty deterministic map with capacity.
pub fn map_with_capacity<K, V>(capacity: usize) -> FastMap<K, V> {
    hashbrown::HashMap::with_capacity_and_hasher(capacity, BuildHasherDefault::default())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hashing_is_stable_across_calls() {
        let mut first = DeterministicHasher::default();
        first.write_u32(12345);
        let mut second = DeterministicHasher::default();
        second.write_u32(12345);
        assert_eq!(first.finish(), second.finish());
    }

    #[test]
    fn map_iteration_order_is_deterministic() {
        let build = || {
            let mut map: FastMap<u32, u32> = new_map();
            for key in [7u32, 3, 11, 42, 5, 99, 1] {
                map.insert(key, key * 2);
            }
            map.keys().copied().collect::<Vec<_>>()
        };
        let first = build();
        for _ in 0..16 {
            assert_eq!(build(), first);
        }
    }
}
