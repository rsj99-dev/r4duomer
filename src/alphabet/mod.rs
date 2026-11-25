//! Amino-acid alphabets.
//!
//! * [`aa20`] – the raw 20 standard amino acids, 5 bits per residue, used by Layer 1.
//! * [`r5`] – the fixed project-specific four-state reduced alphabet, 3 bits per
//!   residue, used by Layer 2 (single channel).

pub mod aa20;
pub mod r5;
