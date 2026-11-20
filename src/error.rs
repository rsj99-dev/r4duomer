//! Error types shared by all R5 DuoMer modules.

use std::path::{Path, PathBuf};

/// Crate-wide error type.
#[derive(Debug, thiserror::Error)]
pub enum R5Error {
    #[error("I/O error on '{path}': {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("FASTA parse error in '{path}': {message}")]
    Fasta { path: PathBuf, message: String },

    #[error("invalid index format: {0}")]
    IndexFormat(String),

    #[error("incompatible index: {0}")]
    IndexIncompatible(String),

    #[error("invalid parameter: {0}")]
    InvalidParameter(String),

    #[error("duplicate protein id detected: {0}")]
    DuplicateId(String),

    #[error("{0}")]
    Message(String),
}

impl R5Error {
    /// Wrap an I/O error with the path that produced it.
    pub fn io(path: impl AsRef<Path>, source: std::io::Error) -> Self {
        R5Error::Io {
            path: path.as_ref().to_path_buf(),
            source,
        }
    }

    pub fn fasta(path: impl AsRef<Path>, message: impl Into<String>) -> Self {
        R5Error::Fasta {
            path: path.as_ref().to_path_buf(),
            message: message.into(),
        }
    }

    pub fn msg(message: impl Into<String>) -> Self {
        R5Error::Message(message.into())
    }
}

/// Crate-wide result alias.
pub type Result<T> = std::result::Result<T, R5Error>;

/// Convenience extension trait to attach a path to `io::Result`.
pub trait IoContext<T> {
    fn with_path(self, path: impl AsRef<Path>) -> Result<T>;
}

impl<T> IoContext<T> for std::io::Result<T> {
    fn with_path(self, path: impl AsRef<Path>) -> Result<T> {
        self.map_err(|e| R5Error::io(path, e))
    }
}
