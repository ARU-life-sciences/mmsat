#![warn(missing_docs)]
//! Fast tandem-repeat detection for genome assemblies, from microsatellites
//! to satellites with higher-order structure.
//!
//! mmsat finds tandem arrays of every period, 1 bp to 10 kb, and describes
//! their structure:
//! - the monomer consensus and period;
//! - each monomer copy and its identity to the consensus;
//! - higher-order repeats (HORs);
//! - families of related arrays across sequences.
//!
//! It builds no multiple alignment, calls no other tool, and depends only on rayon.
//!
//! # Use
//!
//! [`find_arrays`] runs everything on a slice of [`Sequence`]s. [`Engine`]
//! does the same in batches (push, then finish), so only one batch of
//! sequence is held in memory. Both return a [`Report`]:
//! - [`SeqInfo`] for every sequence;
//! - the [`Array`]s, with their [`MonomerCopy`] lists and [`Hor`] structure;
//! - the [`Family`]s.
//!
//! [`report`] writes these as TSV. With [`Params::keep_copies`] off, each
//! array keeps only its copies' count, period and identities after its
//! batch ([`CopySummary`]), which saves memory on large genomes.
//!
//! ```no_run
//! use mmsat::{Params, Sequence, find_arrays};
//!
//! let seqs = vec![Sequence::from_ascii("chr1", b"ACGT...")];
//! let report = find_arrays(&seqs, &Params::default());
//! for a in &report.arrays {
//!     println!(
//!         "{}:{}-{} family {} period {} x{} identity {:.3} HOR {:?}",
//!         report.seqs[a.seq].name,
//!         a.start,
//!         a.end,
//!         a.family,
//!         a.period(),
//!         a.n_copies(),
//!         a.identity(),
//!         a.hor.as_ref().map(|h| (h.mult, h.unit_bp)),
//!     );
//! }
//! ```
//!
//! Sequences are held as one code a base ([`seq::encode`]; A=0, C=1, G=2,
//! T=3, other 4), and consensuses come back the same way ([`seq::decode`]).
//! Coordinates are 0-based, half-open.
//!
//! # Method
//!
//! 1. **Scan** ([`kmer`], [`scan`]): one pass records, for each position,
//!    the distance back to the last occurrence of its k-mer. Windows where
//!    many k-mers recur nearby are candidate regions.
//! 2. **Arrays** ([`array`](mod@array)):
//!    - Windows whose distances cluster at one period form rough arrays.
//!    - Their distance histograms give the period and any HOR multiple
//!      ([`period`]).
//!    - A de Bruijn cycle seeds the monomer consensus, and star-alignment
//!      voting polishes it ([`consensus`]). A consensus that is a tandem of
//!      diverged monomers is split.
//!    - Bit-parallel wraparound DP cuts the array into copies ([`wrap`]).
//!    - Maximal scoring segments of copies set the array ends ([`segment`]).
//!    - Long stretches left uncovered get a consensus of their own.
//! 3. **Structure**:
//!    - HORs come from k-mer containment between monomer i and i+h ([`hor`]).
//! 4. **Diverged arrays** ([`diverged`]): arrays of a few copies, or of
//!    copies 15–30% diverged, which the k-mer scan misses, are found by
//!    aligning each copy with its neighbour from 8-mer seed distances,
//!    outside the arrays already found.
//! 5. **Short periods** ([`short`]): periods 1 to 50 by a bit-parallel
//!    filter and wraparound alignment with TRF's scores; a short array the
//!    satellite engine already reports at the same unit gives way to it.
//! 6. **Families** ([`family`]): circular, strand-free alignment of
//!    consensuses, each family named by its least rotation over both
//!    strands; diverged arrays find their candidate families through a
//!    k-mer index, short arrays by their canonical unit.
//!
//! The smaller pieces are public for reuse:
//! - [`align::search`], a bit-parallel semi-global edit distance;
//! - [`segment::max_segments`], the Ruzzo–Tompa maximal scoring
//!   subsequences;
//! - [`kmer::PrevScanner`].

pub mod align;
pub mod array;
pub mod consensus;
pub mod diverged;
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
pub mod short;
pub mod wrap;

pub use array::{AlnStats, Array, CopySummary, Detector, MonomerCopy};
pub use diverged::DivergedParams;
pub use engine::{Engine, Params, Report, SeqInfo, Timings, find_arrays};
pub use family::Family;
pub use hor::Hor;
pub use seq::Sequence;
pub use short::ShortParams;

// compile the README's examples as doctests
#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
