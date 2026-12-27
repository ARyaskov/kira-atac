//! Tools for processing and analyzing chromatin accessibility fragments.
//!
//! ```
//! use kira_atac::fragment::FragmentReader;
//!
//! let data = b"chr1\t100\t200\tACGT-1\t3\n";
//! let rows = FragmentReader::new(data.as_slice())?
//!     .collect::<kira_atac::Result<Vec<_>>>()?;
//! assert_eq!((rows[0].start, rows[0].end, rows[0].support), (100, 200, 3));
//! # Ok::<(), kira_atac::Error>(())
//! ```

pub mod alignment;
pub mod annotation;
pub mod barcode;
pub mod cache;
pub mod coverage;
pub mod differential;
pub mod external_sort;
pub mod fragment;
pub mod gene_activity;
mod hardware;
pub mod indexed;
pub mod interchange;
pub mod matrix;
pub mod motifs;
pub mod multi_sample;
pub mod normalization;
pub mod peaks;
pub mod projection;
pub mod provenance;
pub mod pseudobulk;
pub mod qc;
pub mod reference;
mod resampling;
#[doc(hidden)]
pub mod resources;
pub mod tenx;

pub use hardware::{Backend, Hardware};
use std::{fmt, io};

/// Failures encountered while processing accessibility data.
#[derive(Debug)]
#[non_exhaustive]
pub enum Error {
    UnsupportedHardware,
    Invalid(String),
    Io(io::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedHardware => formatter.write_str(
                "this application requires x86_64 with AVX2 and OS support or aarch64 with Advanced SIMD",
            ),
            Self::Invalid(message) => formatter.write_str(message),
            Self::Io(error) => error.fmt(formatter),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            _ => None,
        }
    }
}

impl From<io::Error> for Error {
    fn from(error: io::Error) -> Self {
        Self::Io(error)
    }
}

pub type Result<T> = std::result::Result<T, Error>;
