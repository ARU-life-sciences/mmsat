#![warn(missing_docs)]
//! Fast tandem-repeat detection for genome assemblies, from microsatellites
//! to satellites with higher-order structure.
//!
//! mmsat finds tandem arrays of every period, 1 bp to 10 kb, in one run, and
//! describes each one:
//! - the monomer consensus and period;
//! - each monomer copy and its identity to the consensus;
//! - higher-order repeats (HORs);
//! - the family it shares with related arrays anywhere in the input.
//!
//! The library depends only on rayon; reading files (feature `fasta`, on by
//! default) adds mmft. The `mmsat` command writes the same results as
//! tables, described column by column in
//! [docs/output.md](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md).
//!
//! # Quick start
//!
//! A file, all in one call ([`find_file`]; FASTA, FASTQ or GenBank, plain,
//! gzip or BGZF):
//!
//! ```no_run
//! # #[cfg(feature = "fasta")] {
//! let report = mmsat::find_file("genome.fa.gz", &mmsat::Params::default())?;
//! for a in &report.arrays {
//!     println!(
//!         "{}\t{}\t{}\tperiod {}\t{} copies\tidentity {:.3}\t{}",
//!         report.seq_name(a),
//!         a.start,
//!         a.end,
//!         a.period(),
//!         a.n_copies(),
//!         a.identity(),
//!         a.detector.as_str(),
//!     );
//! }
//! println!("{:?}", report.summary());
//! # }
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! Sequences already in memory ([`find_arrays`]):
//!
//! ```
//! use mmsat::{Params, Sequence, find_arrays};
//!
//! // forty copies of a 171 bp monomer between random flanks
//! let mut x = 7u64;
//! let mut base = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b"ACGT"[(x % 4) as usize] };
//! let monomer: Vec<u8> = (0..171).map(|_| base()).collect();
//! let mut s: Vec<u8> = (0..5_000).map(|_| base()).collect();
//! for _ in 0..40 {
//!     s.extend_from_slice(&monomer);
//! }
//! s.extend((0..5_000).map(|_| base()));
//!
//! let report = find_arrays(&[Sequence::from_ascii("chr1", &s)], &Params::default());
//! let a = &report.arrays[0];
//! assert_eq!((a.start, a.end, a.period()), (5_000, 11_840, 171));
//! // copies are cut where the consensus starts, so the 40 planted monomers
//! // come back as 39 whole copies and a partial one at each end
//! assert_eq!(a.n_copies(), 41);
//! ```
//!
//! Many sequences in batches, holding one batch at a time ([`Engine`]):
//!
//! ```no_run
//! # let batches: Vec<Vec<mmsat::Sequence>> = Vec::new();
//! let mut e = mmsat::Engine::new(mmsat::Params::default());
//! for batch in batches {
//!     e.push_owned(batch); // worked on while the next batch is read
//! }
//! let report = e.finish();
//! ```
//!
//! [`input::read_into`] fills an [`Engine`] from a file in such batches.
//!
//! # What a report holds
//!
//! A [`Report`] has:
//! - `seqs`: a [`SeqInfo`] (name, length) for every input sequence, in
//!   input order;
//! - `arrays`: the [`Array`]s, sorted by sequence and start;
//! - `families`: the [`Family`]s, largest (by total length) first.
//!
//! An array's `seq` indexes `seqs` and its `family` indexes `families`
//! ([`Report::seq_name`] and [`Report::family_of`] look them up). Its
//! `detector` ([`Detector`]) says which detector found it, and so what is
//! filled in:
//!
//! | | `Satellite` | `Short` | `Diverged` |
//! |---|---|---|---|
//! | periods | up to `max_period` (10 kb) | 1 to 50 bp | 20 bp to 10 kb |
//! | `copies` | [`MonomerCopy`] list | yes | yes |
//! | `hor` | [`Hor`] when present | `None` | `None` |
//! | `stats` | `None` | [`AlnStats`] | [`AlnStats`] |
//! | `score` | sum of copy scores | alignment score (+2/−7) | alignment score (+2/−3) |
//!
//! Arrays from one detector never overlap; arrays from different detectors
//! can (a microsatellite inside a satellite monomer, say).
//! [`Report::summary`] counts arrays per detector and the bases they cover.
//!
//! Conventions:
//! - Coordinates are 0-based and half-open, as in BED.
//! - Sequences and consensuses are held as one code a base (A=0, C=1, G=2,
//!   T=3, anything else 4; [`seq::encode`]). [`Array::consensus_seq`],
//!   [`Array::consensus_family_seq`] and [`Family::consensus_seq`] give
//!   bases.
//! - A family's consensus is canonical (its least rotation over both
//!   strands), so the same satellite reads the same in every genome. Its
//!   arrays carry `strand` (`true` = as the family consensus) and
//!   `consensus_family`, their consensus turned to the family's strand and
//!   phase.
//! - Results are deterministic, and do not depend on the thread count or on
//!   how sequences are split into batches.
//!
//! # Analyses
//!
//! Four analyses run once the families are known, each only when asked for
//! in [`Params::analyses`] ([`Analyses`]). They never change the arrays or
//! families, and fill fields of the [`Report`] that are `None` otherwise:
//! - `family_divergence`: each copy aligned once more, to its family's
//!   consensus in the array's strand and phase ([`Report::divergence`]: an
//!   [`ArrayDivergence`] per array, with each copy's edits);
//! - `templates` ([`TemplateParams`]): each family named after the known
//!   repeat its consensus is closest to, by exact circular edit distance
//!   over every rotation and both strands ([`Report::templates`],
//!   [`Report::template_of`]); [`read_templates`] reads them from a FASTA;
//! - `hor_pairs` ([`HorPairParams`]): runs of monomers that match another
//!   run one to one, in the same order on the same strand or in reverse
//!   order on the other (an inversion), within and between arrays and
//!   sequences ([`Report::hor_pairs`]: [`HorPairs`], read as [`HorPair`]s,
//!   or by array pair and shift with [`HorPairs::summary`]);
//! - `superfamilies` ([`SuperfamilyParams`]): families that are one
//!   satellite at another length, a higher-order repeat unit of k monomers
//!   or an array called at a fraction of a monomer, linked to the largest
//!   family of the satellite by the rule of `mmsat compare`'s multiples
//!   ([`Report::superfamilies`]: a [`Superfamily`] per family that is in
//!   one).
//!
//! ```
//! use mmsat::{Analyses, HorPairParams, Params, SuperfamilyParams, Template, TemplateParams};
//!
//! let p = Params {
//!     analyses: Analyses {
//!         family_divergence: true,
//!         templates: Some(TemplateParams {
//!             // or mmsat::read_templates("templates.fa")?
//!             templates: vec![Template::from_ascii("sat1", b"ACGTTGCAAGTCCATGGATCCATTGCA")],
//!             ..TemplateParams::default()
//!         }),
//!         hor_pairs: Some(HorPairParams::default()),
//!         superfamilies: Some(SuperfamilyParams::default()),
//!     },
//!     ..Params::default()
//! };
//! # let _ = p;
//! ```
//!
//! [docs/output.md](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md#analyses)
//! defines what each reports. The idea of the first three comes from TRASH_2 (MIT
//! licence, © 2024 TRASH); the methods are mmsat's own.
//!
//! # Comparing genomes
//!
//! [`compare::Comparer`] runs the engine on several inputs (genomes,
//! haplotypes, or subgenomes of one assembly), matches their families, and
//! for every satellite family that two groups share measures diversity
//! within and divergence between them, and calls the pair homogenised,
//! separate, taken over or partial; [`compare`] describes the method.
//!
//! # Recipes
//!
//! **The satellite engine alone, as mmsat 0.1** (for cdet, or tables
//! comparable with 0.1's): [`Params::satellites_only`].
//!
//! **Tables as the `mmsat` command writes them**: [`report::write_bed`],
//! [`report::write_arrays`], [`report::write_families`] and
//! [`report::write_monomers`] take any [`std::io::Write`]; with the
//! analyses, [`report::write_divergence`], [`report::write_templates`],
//! [`report::write_hor_pairs`], [`report::write_hor_summary`],
//! [`report::write_superfamilies`] and [`report::write_monomers_family`].
//!
//! **Only some arrays**: [`Report::arrays_by`] (one detector),
//! [`Report::arrays_on`] (one sequence), or filter `arrays` directly, for
//! instance on `a.hor.is_some()` for arrays with higher-order structure.
//!
//! **Fewer threads**: everything runs on rayon's current pool, so run it in
//! a pool of your own:
//!
//! ```no_run
//! # let seqs: Vec<mmsat::Sequence> = Vec::new();
//! let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
//! let report = pool.install(|| mmsat::find_arrays(&seqs, &mmsat::Params::default()));
//! ```
//!
//! **Less memory**: [`ReadOptions::batch_bp`] sets how much sequence is held
//! at once (100 Mb by default), and `keep_copies: false` in [`Params`] drops
//! each array's copy list once its batch is done, keeping their count,
//! period and identities ([`CopySummary`]).
//!
//! **Other thresholds**: start from a preset and change fields, so that
//! fields added in later versions take their defaults:
//!
//! ```
//! let p = mmsat::Params { min_len: 500, min_identity: 0.7, ..mmsat::Params::default() };
//! ```
//!
//! # Parameters
//!
//! [`Params`] holds every threshold; the defaults are those of the `mmsat`
//! command. The ones most worth changing:
//! - `min_len` (1000 bp) and `min_copies` (3): the smallest satellite
//!   array reported;
//! - `max_period` (10,000 bp): the longest satellite period looked for;
//! - `min_identity` (0.65): copies less alike than this to the consensus
//!   count against a satellite array;
//! - `family_identity` (0.7): the consensus identity for two arrays to
//!   share a family;
//! - `short` ([`ShortParams`]) and `diverged` ([`DivergedParams`]): the
//!   other two detectors' settings, `None` to turn one off.
//!
//! # Features
//!
//! - `fasta`: [`find_file`], [`find_file_with`] and the [`input`] module
//!   (adds mmft and anyhow).
//! - `cli` (default; implies `fasta`): the `mmsat` command (adds clap).
//!
//! A library user who reads files wants
//! `mmsat = { version = "0.4", default-features = false, features = ["fasta"] }`,
//! and one who has sequences in memory `default-features = false` alone.
//!
//! # Stability
//!
//! The items re-exported at the crate root, the fields of [`Params`],
//! [`Array`], [`Family`], [`Hor`], [`Report`] and the analyses' types, and
//! the table formats in [`report`] are the interface: while mmsat is 0.x, they change only in a
//! minor release (0.4 → 0.5), with a note in the changelog. New `Params`
//! fields come with defaults, so build `Params` from a preset with `..`.
//! The modules below are public as building blocks, and may change in any
//! release.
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
//! 7. **Analyses**, when asked for ([`analyses`]): copies against their
//!    family's consensus with a bit-parallel aligner ([`align::Profile`]);
//!    template names by exact circular edit distance ([`templates`]); HOR
//!    pairs on monomers packed as bit-planes, compared by XOR and popcount
//!    among candidates from pigeonhole bands ([`hor_pairs`]); superfamilies
//!    by fits to the consensus repeated, or of arrays read as a longer
//!    consensus ([`superfamilies`], with the code of [`compare`]'s multiples).
//!
//! # Building blocks
//!
//! The smaller pieces are public for reuse:
//! - [`align::search`], a bit-parallel semi-global edit distance, and
//!   [`align::search_within`], the same with a cost cut-off;
//! - [`align::Profile`], bit-parallel global or end-free alignment with a
//!   traceback, and [`align::circular_start`], an exact circular alignment;
//! - [`templates::circular_distance`], the exact least edit distance over
//!   rotations;
//! - [`hor_pairs::MonomerSet::nearest`], the nearest of many bit-plane
//!   monomers to one, counting differences at positions known in both
//!   ([`hor_pairs::MonomerSet::mismatches_known`]), and
//!   [`hor_pairs::find_runs_between`], runs of paired
//!   monomers between blocks of a set only;
//! - [`hor_pairs::find_runs`], runs of paired monomers in a
//!   [`hor_pairs::MonomerSet`];
//! - [`segment::max_segments`], the Ruzzo–Tompa maximal scoring
//!   subsequences;
//! - [`kmer::PrevScanner`], previous-occurrence distances of k-mers;
//! - [`seq`]: encoding, reverse complements and canonical rotations.

pub mod align;
pub mod analyses;
pub mod array;
pub mod compare;
pub mod compare_traces;
pub mod consensus;
pub mod diverged;
pub mod engine;
pub mod family;
pub mod fx;
pub mod hor;
pub mod hor_pairs;
#[cfg(feature = "fasta")]
pub mod input;
pub mod kmer;
pub mod mask;
mod multiples;
pub mod packed;
pub mod period;
pub mod report;
pub mod rmout;
pub mod scan;
pub mod segment;
pub mod seq;
pub mod short;
pub mod superfamilies;
pub mod templates;
mod timing;
pub mod trf;
pub mod wrap;

pub use analyses::{Analyses, ArrayDivergence, Block, HorPair, HorPairSummary, HorPairs};
pub use array::{AlnStats, Array, CopySummary, Detector, MonomerCopy};
pub use diverged::DivergedParams;
pub use engine::{Engine, Params, Report, SeqInfo, Summary, Timings, find_arrays};
pub use family::Family;
pub use hor::Hor;
pub use hor_pairs::HorPairParams;
#[cfg(feature = "fasta")]
pub use input::{ReadOptions, find_file, find_file_with, read_templates};
pub use seq::Sequence;
pub use short::ShortParams;
pub use superfamilies::{Superfamily, SuperfamilyParams};
pub use templates::{Template, TemplateHit, TemplateParams};
pub use trf::TandemStats;

// compile the README's examples as doctests
#[doc = include_str!("../README.md")]
#[cfg(all(doctest, feature = "fasta"))]
pub struct ReadmeDoctests;
