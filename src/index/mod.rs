//! On-disk seed index: builder, format, mmap reader and posting codec.

pub mod builder;
pub mod format;
pub mod posting;
pub mod reader;

pub use builder::{build_index, BuildParams, BuildReport, DuplicatePolicy};
pub use format::IndexHeader;
pub use reader::{IndexReader, ProteinView};
