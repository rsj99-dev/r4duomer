//! Layer 2 scoring: weighted R5 k-mer frequency similarity.
//!
//! This is the only candidate scoring mechanism of v1.0.  It compares two
//! position-free frequency vectors; there is no collinear chaining, diagonal
//! consistency, seed pairing or dynamic programming anywhere in this module.

pub mod weighted_similarity;

pub use weighted_similarity::{
    prepare_query, prepare_query_into, score_prepared, score_tables, QueryWeights, Similarity,
    TfCap, EPSILON,
};
