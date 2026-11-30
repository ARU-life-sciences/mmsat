//! # satin: fast satellite (tandem-repeat array) detection
//!
//! Finds tandem arrays in genome assemblies and describes their structure:
//! monomer consensus and period, per-copy identity, higher-order repeats
//! (HORs) and families of related arrays across sequences.
//!
//! The engine never builds a multiple alignment or calls out to another
//! tool:
//!
//! 1. **scan** — one pass per sequence records, for each position, the
//!    distance back to the last occurrence of its k-mer ([`kmer`]); windows
//!    where many k-mers recur nearby are candidate regions ([`scan`]).
//! 2. **arrays** — per region, windows whose distances cluster at one period
//!    form rough arrays; their distance histograms give the period and any
//!    HOR multiple ([`period`]); a de Bruijn cycle seeds the monomer
//!    consensus, star-alignment voting polishes it ([`consensus`]);
//!    wraparound DP cuts the array into monomer copies ([`wrap`]) and
//!    maximal scoring segments of copies set the array ends ([`segment`]).
//! 3. **structure** — HOR period and extent from k-mer containment between
//!    monomers ([`hor`]); families by circular, strand-free alignment of
//!    consensuses ([`family`]).
//!
//! ```no_run
//! use satin::{Params, Sequence, find_arrays};
//! let seqs = vec![Sequence::from_ascii("chr1", b"ACGT...")];
//! let report = find_arrays(&seqs, &Params::default());
//! for a in &report.arrays {
//!     println!("{}:{}-{} period {}", seqs[a.seq].name, a.start, a.end, a.period());
//! }
//! ```

pub mod align;
pub mod array;
pub mod consensus;
pub mod engine;
pub mod family;
pub mod fx;
pub mod hor;
pub mod kmer;
pub mod period;
pub mod report;
pub mod scan;
pub mod segment;
pub mod seq;
pub mod wrap;

pub use array::{Array, MonomerCopy};
pub use engine::{Engine, Params, Report, SeqInfo, Timings, find_arrays};
pub use family::Family;
pub use hor::Hor;
pub use seq::Sequence;
