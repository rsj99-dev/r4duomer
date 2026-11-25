//! Weighted Jaccard / Dice / containment over R4 k-mer frequency vectors.
//!
//! Definitions (exactly as specified):
//!
//! ```text
//! q(key) = min(tf_Q(key), tf_cap)
//! t(key) = min(tf_T(key), tf_cap)
//! q_weight      = Σ w(key) * q(key)
//! t_weight      = Σ w(key) * t(key)
//! intersection  = Σ w(key) * min(q(key), t(key))
//! union         = Σ w(key) * max(q(key), t(key))
//!
//! jaccard           = intersection / (union + eps)
//! dice              = 2 * intersection / (q_weight + t_weight + eps)
//! query_containment = intersection / (q_weight + eps)
//! target_containment= intersection / (t_weight + eps)
//! ```
//!
//! These are R4 k-mer frequency similarity metrics, **not** alignment statistics.
//! They are never named `identity`, `bit_score` or `evalue`.

use crate::util::hash::FastMap;

/// Numerical guard for the denominators.
pub const EPSILON: f64 = 1e-12;

/// Upper bound applied to a single k-mer frequency inside one protein.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TfCap(pub Option<u32>);

impl TfCap {
    /// `None` means "unlimited".
    pub fn unlimited() -> Self {
        TfCap(None)
    }

    #[inline]
    pub fn saturate(&self, count: u32) -> u32 {
        match self.0 {
            Some(cap) => count.min(cap.max(1)),
            None => count,
        }
    }

    pub fn describe(&self) -> String {
        match self.0 {
            Some(cap) => cap.to_string(),
            None => "unlimited".to_string(),
        }
    }
}

/// Pre-computed query side of the comparison (IDF and saturation applied once).
#[derive(Debug, Clone, Default)]
pub struct QueryWeights {
    /// `(key, saturated tf, weight)` in deterministic hash-map order.
    pub entries: Vec<(u32, u32, f64)>,
    /// `Q_weight` = Σ w * q.
    pub total: f64,
}

impl QueryWeights {
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}

/// Result of comparing one query with one candidate.
#[derive(Debug, Clone, Copy)]
pub struct Similarity {
    /// True only when both sides have a positive weighted k-mer total.
    pub valid: bool,
    pub shared_keys: u32,
    pub q_weight: f64,
    pub t_weight: f64,
    pub intersection: f64,
    pub union: f64,
    pub jaccard: f64,
    pub dice: f64,
    pub query_containment: f64,
    pub target_containment: f64,
}

impl Similarity {
    /// Placeholder for a candidate that cannot be scored (empty frequency vector).
    pub fn invalid(shared_keys: u32) -> Self {
        Similarity {
            valid: false,
            shared_keys,
            q_weight: f64::NAN,
            t_weight: f64::NAN,
            intersection: f64::NAN,
            union: f64::NAN,
            jaccard: f64::NAN,
            dice: f64::NAN,
            query_containment: f64::NAN,
            target_containment: f64::NAN,
        }
    }
}

/// Apply saturation and weighting to the query frequency table.
pub fn prepare_query(
    query: &FastMap<u32, u32>,
    weight_of: impl Fn(u32) -> f64,
    cap: TfCap,
) -> QueryWeights {
    let mut prepared = QueryWeights::default();
    prepare_query_into(query, weight_of, cap, &mut prepared);
    prepared
}

/// Same as [`prepare_query`] but reuses the entry buffer of `out`.
pub fn prepare_query_into(
    query: &FastMap<u32, u32>,
    weight_of: impl Fn(u32) -> f64,
    cap: TfCap,
    out: &mut QueryWeights,
) {
    out.entries.clear();
    let mut total = 0.0;
    for (&key, &count) in query.iter() {
        let weight = weight_of(key);
        let saturated = cap.saturate(count);
        total += weight * saturated as f64;
        out.entries.push((key, saturated, weight));
    }
    out.total = total;
}

/// Compare a prepared query against one candidate frequency table.
pub fn score_prepared(
    prepared: &QueryWeights,
    query: &FastMap<u32, u32>,
    target: &FastMap<u32, u32>,
    weight_of: impl Fn(u32) -> f64,
    cap: TfCap,
) -> Similarity {
    // Target-only keys contribute to T_weight and to the union.
    let mut t_weight = 0.0;
    let mut union = 0.0;
    for (&key, &count) in target.iter() {
        if query.contains_key(&key) {
            continue;
        }
        let weight = weight_of(key);
        let contribution = weight * cap.saturate(count) as f64;
        t_weight += contribution;
        union += contribution;
    }

    let mut intersection = 0.0;
    let mut shared_keys = 0u32;
    for &(key, q_tf, weight) in &prepared.entries {
        let t_tf = target.get(&key).map(|&c| cap.saturate(c)).unwrap_or(0);
        if t_tf > 0 {
            shared_keys += 1;
        }
        // Keys present only on the query side contribute to T_weight via 0.
        if t_tf > 0 {
            t_weight += weight * t_tf as f64;
        }
        intersection += weight * q_tf.min(t_tf) as f64;
        union += weight * q_tf.max(t_tf) as f64;
    }

    let q_weight = prepared.total;
    let valid = q_weight > 0.0 && t_weight > 0.0;
    if !valid {
        let mut similarity = Similarity::invalid(shared_keys);
        similarity.intersection = intersection;
        similarity.union = union;
        return similarity;
    }

    let jaccard = (intersection / (union + EPSILON)).clamp(0.0, 1.0);
    let dice = (2.0 * intersection / (q_weight + t_weight + EPSILON)).clamp(0.0, 1.0);
    let query_containment = (intersection / (q_weight + EPSILON)).clamp(0.0, 1.0);
    let target_containment = (intersection / (t_weight + EPSILON)).clamp(0.0, 1.0);

    Similarity {
        valid: true,
        shared_keys,
        q_weight,
        t_weight,
        intersection,
        union,
        jaccard,
        dice,
        query_containment,
        target_containment,
    }
}

/// Convenience wrapper: prepare + score in one call (used by tests and tools).
pub fn score_tables(
    query: &FastMap<u32, u32>,
    target: &FastMap<u32, u32>,
    weight_of: impl Fn(u32) -> f64 + Copy,
    cap: TfCap,
) -> Similarity {
    let prepared = prepare_query(query, weight_of, cap);
    score_prepared(&prepared, query, target, weight_of, cap)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::r5hash::kmer::count_kmers;
    use crate::util::hash::FastMap;

    fn table(seq: &[u8], k: u32) -> FastMap<u32, u32> {
        let mut map: FastMap<u32, u32> = FastMap::default();
        count_kmers(seq, k, &mut map);
        map
    }

    fn manual(entries: &[(u32, u32)]) -> FastMap<u32, u32> {
        let mut map: FastMap<u32, u32> = FastMap::default();
        for &(key, count) in entries {
            map.insert(key, count);
        }
        map
    }

    fn flat(_: u32) -> f64 {
        1.0
    }

    #[test]
    fn identical_sequences_score_near_one() {
        let seq = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR";
        let q = table(seq, 7);
        let t = table(seq, 7);
        let sim = score_tables(&q, &t, flat, TfCap(Some(4)));
        assert!(sim.valid);
        assert!((sim.jaccard - 1.0).abs() < 1e-9, "jaccard={}", sim.jaccard);
        assert!((sim.dice - 1.0).abs() < 1e-9, "dice={}", sim.dice);
        assert!((sim.query_containment - 1.0).abs() < 1e-9);
        assert!((sim.target_containment - 1.0).abs() < 1e-9);
    }

    #[test]
    fn hand_computed_partial_overlap() {
        let q = manual(&[(1, 1), (2, 1)]);
        let t = manual(&[(1, 1), (3, 1)]);
        let sim = score_tables(&q, &t, flat, TfCap::unlimited());
        assert!(sim.valid);
        assert_eq!(sim.shared_keys, 1);
        assert!((sim.intersection - 1.0).abs() < 1e-12);
        // union = max per key: key1 1, key2 (q only) 1, key3 (t only) 1 -> 3
        assert!((sim.union - 3.0).abs() < 1e-12);
        assert!((sim.jaccard - 1.0 / 3.0).abs() < 1e-9);
        assert!((sim.dice - 0.5).abs() < 1e-9);
        assert!((sim.query_containment - 0.5).abs() < 1e-9);
        assert!((sim.target_containment - 0.5).abs() < 1e-9);
    }

    #[test]
    fn disjoint_tables_score_zero() {
        let q = manual(&[(1, 2)]);
        let t = manual(&[(2, 3)]);
        let sim = score_tables(&q, &t, flat, TfCap::unlimited());
        assert!(sim.valid);
        assert_eq!(sim.shared_keys, 0);
        assert_eq!(sim.jaccard, 0.0);
        assert_eq!(sim.dice, 0.0);
        assert_eq!(sim.query_containment, 0.0);
        assert_eq!(sim.target_containment, 0.0);
    }

    #[test]
    fn tf_cap_prevents_repeat_inflation() {
        let q = manual(&[(7, 100)]);
        let t = manual(&[(7, 1)]);
        let capped = score_tables(&q, &t, flat, TfCap(Some(4)));
        assert!((capped.query_containment - 0.25).abs() < 1e-9, "{capped:?}");
        let unlimited = score_tables(&q, &t, flat, TfCap::unlimited());
        assert!(
            (unlimited.query_containment - 0.01).abs() < 1e-9,
            "{unlimited:?}"
        );
        assert!(capped.query_containment > unlimited.query_containment);
    }

    #[test]
    fn idf_downweights_common_keys() {
        let q = manual(&[(1, 1), (2, 1)]);
        let t_common = manual(&[(1, 1)]);
        let t_rare = manual(&[(2, 1)]);
        // key 1 is present in every protein (df=999), key 2 is rare (df=0).
        let weight_of = |key: u32| {
            let df = if key == 1 { 999 } else { 0 };
            crate::r5hash::frequency::idf_from_df(1000, df)
        };
        let common = score_tables(&q, &t_common, weight_of, TfCap::unlimited());
        let rare = score_tables(&q, &t_rare, weight_of, TfCap::unlimited());
        assert!(rare.jaccard > common.jaccard);
    }

    #[test]
    fn arrangement_independence() {
        // Same three k-mers (MAC, ACD, CDE) in different block order, k = 3.
        let first = table(b"MACXACDXCDE", 3);
        let second = table(b"CDEXMACXACD", 3);
        assert_eq!(first.len(), second.len());
        let sim = score_tables(&first, &second, flat, TfCap::unlimited());
        assert!(sim.valid);
        assert!((sim.jaccard - 1.0).abs() < 1e-9);
        assert_eq!(sim.shared_keys, 3);
    }

    #[test]
    fn empty_vectors_are_invalid_not_high_scores() {
        let empty: FastMap<u32, u32> = FastMap::default();
        let non_empty = manual(&[(1, 1)]);
        let sim = score_tables(&empty, &non_empty, flat, TfCap(Some(4)));
        assert!(!sim.valid);
        assert!(sim.jaccard.is_nan());
        let sim = score_tables(&non_empty, &empty, flat, TfCap(Some(4)));
        assert!(!sim.valid);
        assert!(sim.jaccard.is_nan());
    }

    #[test]
    fn scores_stay_inside_unit_interval() {
        let q = table(b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 5);
        let t = table(b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAAAA", 5);
        let sim = score_tables(&q, &t, flat, TfCap(Some(2)));
        for value in [
            sim.jaccard,
            sim.dice,
            sim.query_containment,
            sim.target_containment,
        ] {
            assert!((0.0..=1.0).contains(&value), "{value}");
        }
    }

    #[test]
    fn low_complexity_is_not_dominated_by_repeats() {
        let repeat = table(&[b'A'; 200], 5);
        let other = table(&[b'C'; 200], 5);
        let sim = score_tables(&repeat, &other, flat, TfCap(Some(4)));
        assert_eq!(sim.jaccard, 0.0);
        let self_sim = score_tables(&repeat, &repeat, flat, TfCap(Some(4)));
        assert!((self_sim.jaccard - 1.0).abs() < 1e-9);
    }
}
