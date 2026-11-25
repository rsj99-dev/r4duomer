//! Database document-frequency weighting for R4 k-mers.
//!
//! ```text
//! IDF(key) = ln((N + 1) / (df(key) + 1)) + 1
//! ```
//!
//! * `N` is the number of proteins in the database.
//! * `df(key)` is the number of *different* proteins containing `key` at least
//!   once (computed at build time, one contribution per protein).
//!
//! When the user selects `--r5-frequency-weighting none`, every weight is `1.0`.
//! The run summary always records which mode was used; uncomputed frequencies are
//! never presented as IDF.

/// How R4 k-mer weights are computed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FrequencyWeighting {
    /// Use database document frequencies (recommended, default).
    Idf,
    /// Flat weights (ablation / performance experiments only).
    None,
}

impl FrequencyWeighting {
    pub fn parse(value: &str) -> Result<Self, String> {
        match value.to_ascii_lowercase().as_str() {
            "idf" => Ok(FrequencyWeighting::Idf),
            "none" => Ok(FrequencyWeighting::None),
            other => Err(format!(
                "unknown frequency weighting '{other}' (expected 'idf' or 'none')"
            )),
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            FrequencyWeighting::Idf => "idf",
            FrequencyWeighting::None => "none",
        }
    }
}

impl std::fmt::Display for FrequencyWeighting {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.as_str())
    }
}

/// Smoothed inverse document frequency.
#[inline]
pub fn idf_from_df(n_proteins: u64, df: u32) -> f64 {
    ((n_proteins as f64 + 1.0) / (df as f64 + 1.0)).ln() + 1.0
}

/// Weight provider bound to one index + weighting mode.
#[derive(Debug, Clone, Copy)]
pub struct IdfWeights {
    pub n_proteins: u64,
    pub mode: FrequencyWeighting,
}

impl IdfWeights {
    pub fn new(n_proteins: u64, mode: FrequencyWeighting) -> Self {
        IdfWeights { n_proteins, mode }
    }

    #[inline]
    pub fn weight(&self, df: u32) -> f64 {
        match self.mode {
            FrequencyWeighting::Idf => idf_from_df(self.n_proteins, df),
            FrequencyWeighting::None => 1.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn idf_matches_formula() {
        let n = 100u64;
        assert!((idf_from_df(n, 0) - (((n as f64 + 1.0) / 1.0).ln() + 1.0)).abs() < 1e-12);
        assert!((idf_from_df(n, 99) - (((n as f64 + 1.0) / 100.0).ln() + 1.0)).abs() < 1e-12);
    }

    #[test]
    fn idf_decreases_with_document_frequency() {
        let n = 1000u64;
        let mut previous = f64::INFINITY;
        for df in [0u32, 1, 2, 5, 10, 100, 999] {
            let value = idf_from_df(n, df);
            assert!(value > 0.0);
            assert!(value < previous, "IDF must decrease with df");
            previous = value;
        }
    }

    #[test]
    fn none_mode_returns_flat_weights() {
        let weights = IdfWeights::new(1000, FrequencyWeighting::None);
        assert_eq!(weights.weight(0), 1.0);
        assert_eq!(weights.weight(500), 1.0);
    }

    #[test]
    fn parse_accepts_documented_values() {
        assert_eq!(
            FrequencyWeighting::parse("idf").unwrap(),
            FrequencyWeighting::Idf
        );
        assert_eq!(
            FrequencyWeighting::parse("NONE").unwrap(),
            FrequencyWeighting::None
        );
        assert!(FrequencyWeighting::parse("tfidf").is_err());
    }
}
