//! Tandem repeats compared across genomes, haplotypes or subgenomes.
//!
//! The sequences compared are put in **groups**: a genome, a haplotype, a
//! subgenome. [`Comparer`] runs the engine on each input in turn (the same
//! engine and settings as `mmsat find`) and keeps its families, and the
//! copies and bases of the arrays it may analyse; [`Comparer::finish`] then
//! answers, for every satellite family, which groups have it and how much,
//! and, for every family that two groups share, whether their copies have
//! stayed apart, mixed into one pool, or been taken over by one group's
//! type. The result is a [`Comparison`]; the `write_*` functions write its
//! tables (columns in
//! [docs/output.md](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md#mmsat-compare)).
//!
//! **Families across inputs** ([`CrossFamily`]). Each input's families are
//! matched by the rule of `--templates` ([`crate::templates`]): the exact
//! circular edit distance over every rotation and both strands, identity
//! 1 − distance / longer length at least [`CompareParams::min_identity`]
//! (0.7, the identity at which arrays share a family), lengths within
//! [`CompareParams::max_len_diff`] (15%). Greedy, largest family (by bases
//! in groups) first: a family joins the cross-input family whose founder's
//! consensus it matches best, or founds one. Candidates come from shared
//! k-mers (the most sharing at most 32 founders, as `find`'s diverged
//! arrays find theirs); the decision is the exact distance. Families
//! shorter than [`CompareParams::min_unit`] (50 bp: microsatellites and
//! short satellites) match only by identical canonical unit, as `find`
//! groups short arrays. Families go in blocks of 256 on all threads; the
//! result does not depend on the thread count or the order of the inputs
//! (only ties do).
//!
//! **Copies on one consensus.** Every family of [`CompareParams::min_unit`]
//! to [`CompareParams::max_unit`] bp found in two groups or more is
//! *analysed*. Each copy of each of its arrays is aligned to the shared
//! consensus, in the array's strand and phase, and projected onto its
//! positions as `--family-divergence` and `--hor-pairs` do
//! ([`crate::analyses`]): a base, a deletion or unknown at each position,
//! the monomers cut where the shared consensus starts. Every array's copies
//! then read in the same coordinates, whatever genome they come from.
//!
//! **Within and between groups** ([`PairStats`]). From symbol counts at
//! each position, per sequence and per group, without comparing any two
//! monomers. A satellite array is a clonal expansion: copies of one array,
//! or of arrays on one sequence, are near-copies of each other whatever the
//! groups. So diversity within a group is measured between monomers on
//! *different* sequences, as between groups:
//! - diversity π, the mean differences per position between two monomers of
//!   one group on different sequences (Nei's nucleotide diversity; a
//!   deletion is a fifth state, unknown positions are left out); and,
//!   apart, the same between two monomers of one sequence;
//! - d_xy, the mean differences per position between a monomer of each
//!   group;
//! - F_ST = 1 − mean(π₁, π₂) / d_xy, summed over positions first (Hudson,
//!   Slatkin & Maddison 1992, as recommended by Bhatia et al. 2013): about
//!   0 for one pool, towards 1 for groups apart;
//! - each group's consensus (the most common symbol at each position) and
//!   the identity of two groups' consensuses.
//!
//! **Nearest neighbours.** For up to [`CompareParams::sample`] monomers of
//! each group (evenly spaced), the fewest differences to any monomer of
//! each other group (`between`), and to any monomer of their own group on
//! another sequence (`within`): again, its own sequence is left out.
//! Differences are counted at the positions known in both monomers
//! ([`MonomerSet::mismatches_known`]): a position unknown in either (a
//! partial copy, at most [`CompareParams::max_unknown`] of them) is left
//! out, not counted against home and away alike. A
//! monomer is *private* to its group when its nearest relative in the
//! other group is clearly farther than at home: at least
//! [`CompareParams::private_ratio`] (1.25) times the differences, plus
//! [`CompareParams::private_add`] (3). `private` is that share of a group's
//! monomers. (The margin was chosen on simulations, 50 replicates each of
//! one pool, two groups apart and a takeover, with 4 or 8 chromosomes per
//! group and chromosomes 3% or 6% apart within a type, types 12% apart:
//! the call was right in 1,380 of 1,400; 1.5 times plus 2 gave 1,371,
//! 1 times plus 4 gave 1,350. Of the 20 wrong calls, 16 were groups drawn
//! at random from one pool of two types, 14 of them with 4 chromosomes per
//! group, where a group draws one type alone 1 time in 8: the pattern of a
//! takeover.)
//! `mixing` is the share of a group's monomers nearer the other group than
//! their own, over the share expected if the two groups' monomers were one
//! pool (the other group's share of the monomers): about 1 for one pool, 0
//! for groups apart (after Hudson's 2000 nearest-neighbour statistic
//! S_nn). The cost is the sampled monomers times all monomers of the
//! family, one XOR/popcount each.
//!
//! **Call** ([`Call`]), in order, from the two groups' private shares:
//! 1. `few`: a group has fewer than 20 monomers with a known base at
//!    90% of positions or more, or has them all on one sequence;
//! 2. `separate`: both private shares are 0.5 or more: most monomers of
//!    each group have their nearest relatives at home;
//! 3. `homogenised`: both are under 0.2: one pool;
//! 4. `takeover`: one group's share is under 0.2 and the other's 0.2 to
//!    0.5: the first group's type (the `donor`'s) is found throughout the
//!    second, which keeps a remnant of its own;
//! 5. `partial`: anything else (each keeps much of its own, or one has
//!    taken in some of the other's type but is mostly its own).
//!
//! A takeover that left nothing of the replaced type is one pool, and reads
//! as `homogenised`: only a third group (the replaced type's source, say a
//! diploid progenitor) tells the two apart, as `separate` from it.
//!
//! **Exchange.** Runs of monomers that pair one to one between arrays of two
//! groups ([`crate::hor_pairs::find_runs_between`]: at most
//! [`HorPairParams::max_div`] of the positions differ in each pair, at least
//! [`HorPairParams::min_run`] pairs): stretches copied between the groups
//! too recently for the copies to have diverged. Only pairs between groups
//! are compared.

use crate::align::{Profile, max_cost};
use crate::analyses::{self, Analyses, ArrayDivergence};
use crate::array::{Array, Detector};
use crate::engine::{Engine, Params, Report};
use crate::hor_pairs::{self, DELETED, HorPairParams, MonomerSet, UNKNOWN};
use crate::packed::Packed;
use crate::seq::{Sequence, decode, revcomp};
use crate::templates::circular_distance_with;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::{self, Write};
use std::time::Instant;

/// Settings for [`Comparer`] beyond the engine's ([`Params`]).
#[derive(Clone, Debug)]
pub struct CompareParams {
    /// Lowest identity, 1 − circular edit distance / longer length, for
    /// two inputs' families to be one (default 0.7).
    pub min_identity: f64,
    /// Largest difference in length between a family's consensus and the
    /// founder's of the family it joins, as a fraction of the founder's
    /// (default 0.15).
    pub max_len_diff: f64,
    /// Families with shorter consensuses match only by identical canonical
    /// unit and are not analysed (default 50 bp).
    pub min_unit: usize,
    /// Families with longer consensuses are matched but not analysed
    /// (default 5,000 bp).
    pub max_unit: usize,
    /// Monomers with a larger fraction of unknown positions are left out of
    /// the nearest neighbours (default 0.1).
    pub max_unknown: f64,
    /// Monomers of each group and family whose nearest neighbours are
    /// looked for (default 500).
    pub sample: usize,
    /// A monomer is private to its group when its nearest relative in the
    /// other group has at least this many times the differences of its
    /// nearest at home on another sequence ...
    pub private_ratio: f64,
    /// ... plus this many (defaults 1.25 and 3).
    pub private_add: u32,
    /// Runs of paired monomers between groups, in every analysed family;
    /// `None` skips them. Its `max_div` and `min_run` are used; its
    /// `min_unit` and `max_unit` are not ([`CompareParams::min_unit`] and
    /// [`CompareParams::max_unit`] decide which families are analysed).
    pub exchange: Option<HorPairParams>,
}

impl Default for CompareParams {
    fn default() -> Self {
        Self {
            min_identity: 0.7,
            max_len_diff: 0.15,
            min_unit: 50,
            max_unit: 5_000,
            max_unknown: 0.1,
            sample: 500,
            private_ratio: 1.25,
            private_add: 3,
            exchange: Some(HorPairParams::default()),
        }
    }
}

/// Arrays, copies and bases of a family in one group.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupCount {
    /// Arrays.
    pub arrays: usize,
    /// Monomer copies in them.
    pub copies: usize,
    /// Their total length (bp).
    pub bp: usize,
}

impl GroupCount {
    fn add(&mut self, o: &GroupCount) {
        self.arrays += o.arrays;
        self.copies += o.copies;
        self.bp += o.bp;
    }
}

/// An input's family in a [`CrossFamily`].
#[derive(Clone, Debug, PartialEq)]
pub struct Member {
    /// Index into [`Comparison::inputs`].
    pub input: usize,
    /// The family's index in that input's run (its `F` number − 1).
    pub family: usize,
    /// True when its consensus matches the cross family's on the same
    /// strand.
    pub strand: bool,
    /// Identity of the two consensuses (1 for the founder).
    pub identity: f64,
    /// Length of its consensus.
    pub cons_len: usize,
}

/// A family across inputs: input families matched to one founder.
#[derive(Clone, Debug)]
pub struct CrossFamily {
    /// The founder's consensus (codes), canonical: its least rotation over
    /// both strands, as in `families.tsv`.
    pub consensus: Vec<u8>,
    /// The input families in it, founder first.
    pub members: Vec<Member>,
    /// Arrays, copies and bases in each group (indexed as
    /// [`Comparison::groups`]).
    pub groups: Vec<GroupCount>,
    /// Analysed: within the length range and in two groups or more.
    pub analysed: bool,
}

impl CrossFamily {
    /// The consensus as bases.
    pub fn consensus_seq(&self) -> String {
        decode(&self.consensus)
    }

    /// Counts over all groups.
    pub fn total(&self) -> GroupCount {
        let mut t = GroupCount::default();
        for g in &self.groups {
            t.add(g);
        }
        t
    }

    /// Groups with at least one array.
    pub fn n_groups(&self) -> usize {
        self.groups.iter().filter(|g| g.arrays > 0).count()
    }
}

/// One input: its name and sequences.
#[derive(Clone, Debug)]
pub struct InputInfo {
    /// The name given to [`Comparer::add_sequences`] or
    /// [`Comparer::add_file`].
    pub name: String,
    /// Its sequences' names, in input order.
    pub seq_names: Vec<String>,
    /// Each sequence's group (index into [`Comparison::groups`]); `None`
    /// for sequences left out.
    pub seq_groups: Vec<Option<usize>>,
    /// Total length (bp).
    pub bp: usize,
    /// Length of the sequences in a group (bp).
    pub grouped_bp: usize,
    /// Arrays found on sequences in a group.
    pub arrays: usize,
    /// Families of the input's own run.
    pub families: usize,
    /// Wall-clock seconds of the engine on it.
    pub seconds: f64,
}

/// An array of an analysed family, against the family's shared consensus.
#[derive(Clone, Debug)]
pub struct CrossArray {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// Its group.
    pub group: usize,
    /// Its input.
    pub input: usize,
    /// Its sequence (index into the input's [`InputInfo::seq_names`]).
    pub seq: usize,
    /// Start (0-based).
    pub start: usize,
    /// End (exclusive).
    pub end: usize,
    /// True when on the strand of the shared consensus.
    pub strand: bool,
    /// Monomer copies.
    pub copies: usize,
    /// Length-weighted mean copy identity to the array's own consensus.
    pub identity: f64,
    /// The same to the shared consensus
    /// ([`ArrayDivergence::identity`]).
    pub family_identity: f64,
    /// Median over interior copies, to the shared consensus.
    pub family_identity_median: f64,
    /// Identity of the array's consensus to the shared one (circular).
    pub consensus_identity: f64,
    /// The detector that found it.
    pub detector: Detector,
}

/// An analysed family in one group.
#[derive(Clone, Debug)]
pub struct GroupStats {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// Index into [`Comparison::groups`].
    pub group: usize,
    /// Arrays.
    pub arrays: usize,
    /// Monomers on the shared consensus (copies, cut again where it
    /// starts).
    pub monomers: usize,
    /// Monomers with known bases at 1 − [`CompareParams::max_unknown`] of
    /// the positions or more (used for nearest neighbours).
    pub eligible: usize,
    /// Sequences with arrays of the family.
    pub sequences: usize,
    /// Bases in the arrays.
    pub bp: usize,
    /// π: mean differences per position between two of the group's
    /// monomers on different sequences, over positions where there are such
    /// pairs; NaN when all are on one sequence.
    pub diversity: f64,
    /// The same between two monomers of one sequence.
    pub array_diversity: f64,
    /// Length-weighted mean copy identity to the shared consensus.
    pub family_identity: f64,
    /// The group's consensus on the shared consensus's positions: the most
    /// common symbol at each (0–3 a base, [`DELETED`], or [`UNKNOWN`] where
    /// no monomer has one).
    pub consensus: Vec<u8>,
    /// Positions where the group's consensus equals the shared one, over
    /// positions it knows.
    pub consensus_identity: f64,
}

impl GroupStats {
    /// The group's consensus as bases: deletions left out, unknown
    /// positions as N.
    pub fn consensus_seq(&self) -> String {
        self.consensus.iter().filter(|&&s| s != DELETED).map(|&s| if s < 4 { b"ACGT"[s as usize] as char } else { 'N' }).collect()
    }
}

/// The reading of a pair of groups in a family ([`PairStats::call`]); the
/// rules are in the [module notes](self).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Call {
    /// One pool: few monomers of either group are private to it.
    Homogenised,
    /// Apart: most monomers of each group are private to it.
    Separate,
    /// One group's type (the donor's) is found throughout the other, which
    /// keeps a remnant of its own (a fifth to a half of its monomers
    /// private).
    Takeover,
    /// Anything between.
    Partial,
    /// Too few monomers, or sequences, to say.
    Few,
}

impl Call {
    /// Lower-case name, as in the pairs table.
    pub fn as_str(self) -> &'static str {
        match self {
            Call::Homogenised => "homogenised",
            Call::Separate => "separate",
            Call::Takeover => "takeover",
            Call::Partial => "partial",
            Call::Few => "few",
        }
    }
}

/// Two groups in an analysed family. Fields in pairs are for
/// `groups[0]` and `groups[1]`; NaN where nothing was there to measure.
#[derive(Clone, Debug)]
pub struct PairStats {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// The two groups, in the order of [`Comparison::groups`].
    pub groups: [usize; 2],
    /// The shared consensus's length.
    pub unit_len: usize,
    /// Eligible monomers ([`GroupStats::eligible`]).
    pub monomers: [usize; 2],
    /// Positions with pairs of monomers on different sequences in each
    /// group.
    pub sites: usize,
    /// π of each group over those positions ([`GroupStats::diversity`]).
    pub diversity: [f64; 2],
    /// Mean differences per position between a monomer of each group.
    pub dxy: f64,
    /// 1 − mean(π) / d_xy, from sums over positions (Hudson's F_ST).
    pub fst: f64,
    /// Positions where the two groups' consensuses agree, over those both
    /// know.
    pub consensus_identity: f64,
    /// Monomers sampled for nearest neighbours.
    pub sampled: [usize; 2],
    /// Median differences per consensus position from a sampled monomer
    /// to the nearest of its own group on another sequence (differences at
    /// positions known in both monomers).
    pub nn_within: [f64; 2],
    /// Median differences per consensus position from a sampled monomer
    /// to the nearest of the other group (as `nn_within`).
    pub nn_between: [f64; 2],
    /// The share of sampled monomers nearer the other group than their own
    /// (ties count a half), over that expected of one pool.
    pub mixing: [f64; 2],
    /// The share of sampled monomers private to their group: their nearest
    /// in the other group has at least [`CompareParams::private_ratio`]
    /// times the differences of their nearest at home, plus
    /// [`CompareParams::private_add`].
    pub private: [f64; 2],
    /// The reading.
    pub call: Call,
    /// For [`Call::Takeover`]: the group whose type is found in both (the
    /// one with fewer private monomers).
    pub donor: Option<usize>,
    /// Runs of paired monomers between the groups.
    pub runs: usize,
    /// Monomer pairs in them.
    pub run_monomers: usize,
    /// Pairs in the longest.
    pub longest: usize,
    /// Differences summed over the pairs.
    pub run_mismatches: u64,
}

impl PairStats {
    /// d_xy − mean(π): Nei's net divergence.
    pub fn net_divergence(&self) -> f64 {
        self.dxy - (self.diversity[0] + self.diversity[1]) / 2.0
    }

    /// Differences per position compared in the runs.
    pub fn run_divergence(&self) -> f64 {
        if self.run_monomers == 0 { f64::NAN } else { self.run_mismatches as f64 / (self.run_monomers * self.unit_len) as f64 }
    }
}

/// Runs of paired monomers between two arrays of different groups.
#[derive(Clone, Debug, PartialEq)]
pub struct Exchange {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// The two arrays (indices into [`Comparison::arrays`]), the first in
    /// the earlier group.
    pub arrays: [usize; 2],
    /// Runs.
    pub runs: usize,
    /// Of which inverted (opposite strands of the shared consensus).
    pub inverted: usize,
    /// Monomer pairs in them.
    pub monomers: usize,
    /// Pairs in the longest.
    pub longest: usize,
    /// Differences summed over the pairs of the longest (the fewest among
    /// runs as long).
    pub longest_mismatches: u64,
    /// Differences summed over all the pairs.
    pub mismatches: u64,
    /// The shared consensus's length.
    pub unit_len: usize,
}

impl Exchange {
    /// Differences per position compared, over all runs.
    pub fn divergence(&self) -> f64 {
        self.mismatches as f64 / (self.monomers * self.unit_len).max(1) as f64
    }

    /// Differences per position in the longest run.
    pub fn longest_divergence(&self) -> f64 {
        self.longest_mismatches as f64 / (self.longest * self.unit_len).max(1) as f64
    }
}

/// Wall-clock seconds per stage of a comparison.
#[derive(Clone, Debug, Default)]
pub struct CompareTimings {
    /// The engine on every input.
    pub find_s: f64,
    /// Families matched across inputs.
    pub match_s: f64,
    /// Copies aligned to the shared consensuses.
    pub project_s: f64,
    /// Diversity, d_xy, F_ST and consensuses.
    pub stats_s: f64,
    /// Nearest neighbours.
    pub nearest_s: f64,
    /// Runs between groups.
    pub exchange_s: f64,
}

/// Everything [`Comparer::finish`] found.
#[derive(Clone, Debug)]
pub struct Comparison {
    /// The inputs, in the order added.
    pub inputs: Vec<InputInfo>,
    /// Group names, in order of first appearance.
    pub groups: Vec<String>,
    /// Families across inputs, largest (bases in groups) first.
    pub families: Vec<CrossFamily>,
    /// Each analysed family in each group that has it, by family then
    /// group.
    pub group_stats: Vec<GroupStats>,
    /// Each analysed family and pair of groups that both have it, by
    /// family, then first group, then second.
    pub pairs: Vec<PairStats>,
    /// The arrays of the analysed families, by family, then group, input,
    /// sequence and start.
    pub arrays: Vec<CrossArray>,
    /// Array pairs with runs between groups, by family, then first array,
    /// then second.
    pub exchange: Vec<Exchange>,
    /// Stage times.
    pub timings: CompareTimings,
}

/// What [`Comparer`] keeps of an input.
struct Input {
    info: InputInfo,
    /// per family of the input's run
    fams: Vec<InFamily>,
    /// arrays of families it may analyse, on sequences in a group
    kept: Vec<Kept>,
    /// indices into `kept` by input family
    by_fam: Vec<Vec<u32>>,
}

struct InFamily {
    consensus: Vec<u8>,
    /// (group, counts), by group
    groups: Vec<(usize, GroupCount)>,
    /// bases in groups
    bp: usize,
}

struct Kept {
    a: Array,
    group: usize,
    bases: Packed,
}

/// Compares tandem repeats across inputs: add each input, then
/// [`Comparer::finish`].
///
/// ```
/// use mmsat::compare::{CompareParams, Comparer};
/// use mmsat::{Params, Sequence};
///
/// # let mut x = 3u64;
/// # let mut base = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b"ACGT"[(x % 4) as usize] };
/// # let mono: Vec<u8> = (0..171).map(|_| base()).collect();
/// # let genome = |base: &mut dyn FnMut() -> u8| -> Vec<u8> {
/// #     let mut s: Vec<u8> = (0..3000).map(|_| base()).collect();
/// #     for _ in 0..30 { s.extend(mono.iter().map(|&b| if base() == b'A' && base() == b'C' { base() } else { b })); }
/// #     s.extend((0..3000).map(|_| base()));
/// #     s
/// # };
/// # let (s1, s2) = (genome(&mut base), genome(&mut base));
/// let mut c = Comparer::new(Params::default(), CompareParams::default());
/// // one group per input, named after it
/// c.add_sequences("a", &[Sequence::from_ascii("chr1", &s1)], |_| Some("a".to_string()));
/// c.add_sequences("b", &[Sequence::from_ascii("chr1", &s2)], |_| Some("b".to_string()));
/// let r = c.finish();
/// assert_eq!(r.groups, ["a", "b"]);
/// let f = &r.families[0];
/// assert_eq!(f.n_groups(), 2);
/// ```
pub struct Comparer {
    p: Params,
    cp: CompareParams,
    groups: Vec<String>,
    group_index: HashMap<String, usize>,
    inputs: Vec<Input>,
}

impl Comparer {
    /// A comparer running the engine with `p` (its analyses and TRF's
    /// statistics are turned off, and copies dropped where not needed) and
    /// comparing with `cp`.
    pub fn new(p: Params, cp: CompareParams) -> Self {
        let p = Params { analyses: Analyses::default(), keep_copies: false, tandem_stats: false, ..p };
        Self { p, cp, groups: Vec::new(), group_index: HashMap::new(), inputs: Vec::new() }
    }

    /// The groups seen so far.
    pub fn groups(&self) -> &[String] {
        &self.groups
    }

    /// Consensus lengths of arrays whose bases are kept: those of any
    /// family within reach of the analysed range (a family's arrays lie
    /// within 1.3 times its consensus's length).
    fn kept_range(&self) -> (usize, usize) {
        let f = (1.0 + self.cp.max_len_diff) * 1.3;
        ((self.cp.min_unit as f64 / f).floor() as usize, (self.cp.max_unit as f64 * f).ceil() as usize)
    }

    fn engine(&self) -> Engine {
        let mut e = Engine::new(self.p.clone());
        let (lo, hi) = self.kept_range();
        e.keep_bases(lo, hi);
        e
    }

    /// Runs the engine on sequences in memory, as input `name`; `group`
    /// gives each sequence's group by name (`None` leaves it out).
    pub fn add_sequences(&mut self, name: &str, seqs: &[Sequence], group: impl Fn(&str) -> Option<String>) {
        let t0 = Instant::now();
        let mut e = self.engine();
        e.push(seqs);
        let (r, bases) = e.finish_with_bases();
        self.take(name, r, bases, group, t0.elapsed().as_secs_f64());
    }

    /// Runs the engine on a file (as [`crate::input::read_into`] reads it),
    /// as input `name`; `group` gives each sequence's group by name (`None`
    /// leaves it out).
    ///
    /// # Errors
    /// As [`crate::find_file`].
    #[cfg(feature = "fasta")]
    pub fn add_file(
        &mut self,
        name: &str,
        path: impl AsRef<std::path::Path>,
        o: &crate::ReadOptions,
        group: impl Fn(&str) -> Option<String>,
    ) -> io::Result<()> {
        let t0 = Instant::now();
        let mut e = self.engine();
        crate::input::read_into(path, &mut e, o)?;
        let (r, bases) = e.finish_with_bases();
        self.take(name, r, bases, group, t0.elapsed().as_secs_f64());
        Ok(())
    }

    fn group_id(&mut self, g: String) -> usize {
        if let Some(&i) = self.group_index.get(&g) {
            return i;
        }
        self.groups.push(g.clone());
        self.group_index.insert(g, self.groups.len() - 1);
        self.groups.len() - 1
    }

    /// Keeps what the comparison needs of an input's run.
    fn take(&mut self, name: &str, r: Report, mut bases: Vec<Packed>, group: impl Fn(&str) -> Option<String>, secs: f64) {
        let seq_groups: Vec<Option<usize>> = r.seqs.iter().map(|s| group(&s.name).map(|g| self.group_id(g))).collect();
        let grouped_bp = r.seqs.iter().zip(&seq_groups).filter(|x| x.1.is_some()).map(|x| x.0.len).sum();
        let mut fams: Vec<InFamily> =
            r.families.iter().map(|f| InFamily { consensus: f.consensus.clone(), groups: Vec::new(), bp: 0 }).collect();
        let mut n_arrays = 0;
        for a in &r.arrays {
            let Some(g) = seq_groups[a.seq] else { continue };
            n_arrays += 1;
            let f = &mut fams[a.family];
            let c = match f.groups.iter_mut().find(|x| x.0 == g) {
                Some(x) => &mut x.1,
                None => {
                    f.groups.push((g, GroupCount::default()));
                    &mut f.groups.last_mut().expect("just pushed").1
                }
            };
            c.add(&GroupCount { arrays: 1, copies: a.n_copies(), bp: a.len() });
            f.bp += a.len();
        }
        for f in fams.iter_mut() {
            f.groups.sort_unstable_by_key(|x| x.0);
        }
        // the input families within reach of the analysed range
        let m = 1.0 + self.cp.max_len_diff;
        let (lo, hi) = ((self.cp.min_unit as f64 / m).floor() as usize, (self.cp.max_unit as f64 * m).ceil() as usize);
        let mut kept = Vec::new();
        let mut by_fam = vec![Vec::new(); fams.len()];
        for (i, a) in r.arrays.into_iter().enumerate() {
            let Some(g) = seq_groups[a.seq] else { continue };
            if !(lo..=hi).contains(&fams[a.family].consensus.len()) || a.copies.is_empty() {
                continue;
            }
            let Some(b) = bases.get_mut(i).map(std::mem::take) else { continue };
            if b.len() != a.len() {
                continue;
            }
            by_fam[a.family].push(kept.len() as u32);
            kept.push(Kept { a, group: g, bases: b });
        }
        let info = InputInfo {
            name: name.to_string(),
            seq_names: r.seqs.iter().map(|s| s.name.clone()).collect(),
            seq_groups,
            bp: r.seqs.iter().map(|s| s.len).sum(),
            grouped_bp,
            arrays: n_arrays,
            families: r.families.len(),
            seconds: secs,
        };
        self.inputs.push(Input { info, fams, kept, by_fam });
    }

    /// Matches the families across inputs and analyses the shared ones.
    pub fn finish(self) -> Comparison {
        let Comparer { cp, groups, mut inputs, .. } = self;
        let ng = groups.len();
        let mut t = CompareTimings { find_s: inputs.iter().map(|x| x.info.seconds).sum(), ..CompareTimings::default() };
        let timing = std::env::var_os("MMSAT_TIMING").is_some();
        let t0 = Instant::now();
        let mut families = match_families(&inputs, &cp, ng);
        t.match_s = t0.elapsed().as_secs_f64();
        if timing {
            eprintln!("compare: {} families across inputs in {:.2}s{}", families.len(), t.match_s, mem());
        }
        // analysed: in range, kept arrays in two groups or more
        for f in families.iter_mut() {
            let mut gs: Vec<usize> = f
                .members
                .iter()
                .flat_map(|m| inputs[m.input].by_fam[m.family].iter().map(move |&k| (m.input, k)))
                .map(|(i, k)| inputs[i].kept[k as usize].group)
                .collect();
            gs.sort_unstable();
            gs.dedup();
            f.analysed = (cp.min_unit..=cp.max_unit).contains(&f.consensus.len()) && gs.len() >= 2;
        }
        let analysed: Vec<usize> = (0..families.len()).filter(|&i| families[i].analysed).collect();

        // copies onto the shared consensuses
        let t1 = Instant::now();
        let mut works: Vec<FamWork> = analysed.par_iter().with_max_len(1).map(|&fi| project_family(fi, &families[fi], &inputs, &cp)).collect();
        t.project_s = t1.elapsed().as_secs_f64();
        for inp in inputs.iter_mut() {
            inp.kept = Vec::new();
        }
        if timing {
            let n: usize = works.iter().map(|w| w.set.len()).sum();
            eprintln!("compare: {} families analysed, {n} monomers projected in {:.2}s{}", works.len(), t.project_s, mem());
        }

        let t2 = Instant::now();
        works.par_iter_mut().with_max_len(1).for_each(|w| w.site_stats());
        t.stats_s = t2.elapsed().as_secs_f64();
        let t3 = Instant::now();
        works.par_iter_mut().with_max_len(1).for_each(|w| w.nearest(&cp));
        t.nearest_s = t3.elapsed().as_secs_f64();
        let t5 = Instant::now();
        if let Some(hp) = &cp.exchange {
            works.par_iter_mut().with_max_len(1).for_each(|w| w.exchange(hp));
        }
        t.exchange_s = t5.elapsed().as_secs_f64();
        if timing {
            eprintln!(
                "compare: stats {:.2}s, nearest {:.2}s, exchange {:.2}s{}",
                t.stats_s,
                t.nearest_s,
                t.exchange_s,
                mem()
            );
        }

        let mut out = Comparison {
            inputs: inputs.into_iter().map(|x| x.info).collect(),
            groups,
            families,
            group_stats: Vec::new(),
            pairs: Vec::new(),
            arrays: Vec::new(),
            exchange: Vec::new(),
            timings: t,
        };
        for mut w in works {
            let base = out.arrays.len();
            for mut x in w.exch.drain(..) {
                x.arrays = [x.arrays[0] + base, x.arrays[1] + base];
                out.exchange.push(x);
            }
            for p in w.pairs.iter_mut() {
                p.call = call(p);
                if p.call == Call::Takeover {
                    // the donor's monomers all have relatives in the other group
                    p.donor = Some(if p.private[0] <= p.private[1] { p.groups[0] } else { p.groups[1] });
                }
            }
            out.arrays.append(&mut w.arrays);
            out.group_stats.append(&mut w.gstats);
            out.pairs.append(&mut w.pairs);
        }
        out
    }
}

/// With MMSAT_TIMING: the process's resident and peak memory.
fn mem() -> String {
    let Ok(s) = std::fs::read_to_string("/proc/self/status") else { return String::new() };
    let get = |k: &str| s.lines().find(|l| l.starts_with(k)).and_then(|l| l.split_whitespace().nth(1)).unwrap_or("?").to_string();
    format!(" (RSS {} kB, peak {} kB)", get("VmRSS:"), get("VmHWM:"))
}

// ---------------------------------------------------------------------
// Matching families across inputs

/// Families sharing a block are matched on all threads.
const BLOCK: usize = 256;
/// Candidate founders aligned per family.
const MAX_CAND: usize = 32;
/// Longest k-mer posting list followed.
const MAX_POST: usize = 5_000;

fn index_k(len: usize) -> usize {
    match len {
        0..64 => 6,
        64..512 => 8,
        _ => 10,
    }
}

/// Distinct circular k-mers (none over N), sorted.
fn circ_kmers(c: &[u8], k: usize) -> Vec<u32> {
    let n = c.len();
    if n < k {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(n);
    'pos: for i in 0..n {
        let mut x = 0u32;
        for t in 0..k {
            let b = c[(i + t) % n];
            if b > 3 {
                continue 'pos;
            }
            x = (x << 2) | b as u32;
        }
        out.push(x);
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// The fewest shared k-mers for a candidate: half those two consensuses
/// 70% alike share, but no more than twice those two random ones share.
fn kmer_floor(la: usize, lb: usize, k: usize) -> u32 {
    let expect = 0.7f64.powi(k as i32) * la.min(lb) as f64;
    let random = la as f64 * lb as f64 / 4f64.powi(k as i32);
    (0.5 * expect).floor().min((2.0 * random + 1.0).ceil()).max(1.0) as u32
}

/// A family consensus prepared for matching.
struct Query {
    len: usize,
    k: usize,
    kf: Vec<u32>,
    kr: Vec<u32>,
    pf: Profile,
    prf: Profile,
    pr: Profile,
    prr: Profile,
}

impl Query {
    fn new(c: &[u8]) -> Self {
        let rc = revcomp(c);
        let k = index_k(c.len());
        let rev = |s: &[u8]| -> Vec<u8> { s.iter().rev().copied().collect() };
        Self {
            len: c.len(),
            k,
            kf: circ_kmers(c, k),
            kr: circ_kmers(&rc, k),
            pf: Profile::new(c),
            prf: Profile::new(&rev(c)),
            pr: Profile::new(&rc),
            prr: Profile::new(&rev(&rc)),
        }
    }
}

/// A founder: its consensus and k-mers for the tables it is in.
struct Rep {
    cons: Vec<u8>,
    /// (k, sorted k-mers)
    kmers: Vec<(usize, Vec<u32>)>,
}

/// Scratch for [`circular_distance_with`].
type Scratch = (Vec<u32>, Vec<(u32, usize)>);

/// A query's best fit so far: (cost, longer length).
type Best = Option<(u32, usize)>;

/// Identity and strand of the best match of query `q` to founder `r`, at
/// or above the threshold and within the length window; with `best`, only
/// when it ties or beats that.
fn fit(q: &Query, r: &[u8], cp: &CompareParams, sc: &mut Scratch, best: Best) -> Option<(f64, bool)> {
    let (lq, lr) = (q.len, r.len());
    if lr == 0 || lq.abs_diff(lr) as f64 > cp.max_len_diff * lr as f64 + 1e-9 {
        return None;
    }
    #[cfg(test)]
    let t0 = Instant::now();
    let out = fit_in_window(q, r, cp, sc, best);
    #[cfg(test)]
    tests::fit_cost(lq.max(lr), out.is_some(), t0.elapsed());
    out
}

fn fit_in_window(q: &Query, r: &[u8], cp: &CompareParams, sc: &mut Scratch, best: Best) -> Option<(f64, bool)> {
    let (lq, lr) = (q.len, r.len());
    let mut k = max_cost(lq, lr, cp.min_identity)?;
    // cost / longer length <= bc / bl
    if let Some((bc, bl)) = best {
        k = k.min((bc as u64 * lq.max(lr) as u64 / bl as u64) as u32);
    }
    let f = circular_distance_with(&q.pf, &q.prf, r, k, &mut sc.0, &mut sc.1).map(|x| x.0);
    // the reverse strand only when strictly better
    let b = match f {
        Some(0) => None,
        Some(c) => circular_distance_with(&q.pr, &q.prr, r, c - 1, &mut sc.0, &mut sc.1).map(|x| x.0),
        None => circular_distance_with(&q.pr, &q.prr, r, k, &mut sc.0, &mut sc.1).map(|x| x.0),
    };
    let (cost, strand) = match (f, b) {
        (_, Some(c)) => (c, false),
        (Some(c), None) => (c, true),
        (None, None) => return None,
    };
    Some((1.0 - cost as f64 / lq.max(lr) as f64, strand))
}

/// Founders' k-mer posting lists, by k.
struct Index {
    p6: Vec<Vec<u32>>,
    p8: Vec<Vec<u32>>,
    p10: HashMap<u32, Vec<u32>>,
}

impl Index {
    fn new() -> Self {
        Self { p6: vec![Vec::new(); 1 << 12], p8: vec![Vec::new(); 1 << 16], p10: HashMap::new() }
    }

    fn list(&self, k: usize, x: u32) -> Option<&Vec<u32>> {
        match k {
            6 => Some(&self.p6[x as usize]),
            8 => Some(&self.p8[x as usize]),
            _ => self.p10.get(&x),
        }
    }

    fn add(&mut self, ri: usize, rep: &Rep) {
        for (k, km) in &rep.kmers {
            for &x in km {
                let v = match k {
                    6 => &mut self.p6[x as usize],
                    8 => &mut self.p8[x as usize],
                    _ => self.p10.entry(x).or_default(),
                };
                v.push(ri as u32);
            }
        }
    }

    /// A k-mer whose list is too long to follow.
    fn crowded(&self, k: usize, x: u32) -> bool {
        self.list(k, x).is_some_and(|v| v.len() > MAX_POST)
    }
}

/// The tables a founder of length `l` goes in: the k of every query length
/// within the window.
fn rep_kmers(cons: &[u8], cp: &CompareParams) -> Vec<(usize, Vec<u32>)> {
    let l = cons.len() as f64;
    let lo = (l * (1.0 - cp.max_len_diff)).floor().max(1.0) as usize;
    let hi = (l * (1.0 + cp.max_len_diff)).ceil() as usize;
    let mut ks = vec![index_k(lo), index_k(hi)];
    if index_k(lo) < 8 && index_k(hi) > 8 {
        ks.push(8);
    }
    ks.sort_unstable();
    ks.dedup();
    ks.into_iter().map(|k| (k, circ_kmers(cons, k))).collect()
}

/// A candidate: (shared k-mers, founder, fit when worked out).
type Cand = (u32, usize, Option<Option<(f64, bool)>>);

fn cand_order(a: &Cand, b: &Cand) -> std::cmp::Ordering {
    b.0.cmp(&a.0).then(a.1.cmp(&b.1))
}

/// Candidates among the founders in the index, most shared k-mers first,
/// at most [`MAX_CAND`], each with its fit.
fn candidates(q: &Query, reps: &[Rep], index: &Index, counts: &mut Vec<u32>, touched: &mut Vec<u32>, cp: &CompareParams, sc: &mut Scratch) -> Vec<Cand> {
    if counts.len() < reps.len() {
        counts.resize(reps.len(), 0);
    }
    let mut best: HashMap<u32, u32> = HashMap::new();
    for km in [&q.kf, &q.kr] {
        for &x in km.iter() {
            let Some(v) = index.list(q.k, x) else { continue };
            if v.len() > MAX_POST {
                continue;
            }
            for &r in v {
                let n = &mut counts[r as usize];
                if *n == 0 {
                    touched.push(r);
                }
                *n += 1;
            }
        }
        for &r in touched.iter() {
            let n = std::mem::take(&mut counts[r as usize]);
            let e = best.entry(r).or_insert(0);
            *e = (*e).max(n);
        }
        touched.clear();
    }
    let mut out: Vec<Cand> = best
        .into_iter()
        .filter(|&(r, n)| {
            let lr = reps[r as usize].cons.len();
            q.len.abs_diff(lr) as f64 <= cp.max_len_diff * lr as f64 + 1e-9 && n >= kmer_floor(q.len, lr, q.k)
        })
        .map(|(r, n)| (n, r as usize, None))
        .collect();
    out.sort_unstable_by(cand_order);
    out.truncate(MAX_CAND);
    fit_cands(q, &mut out, reps, cp, sc);
    out
}

/// Shared k-mers between query `q` and a founder not yet in the index
/// (lists crowded in the index are skipped, as there).
fn shared_with(q: &Query, rep: &Rep, index: &Index) -> u32 {
    let Some((_, rk)) = rep.kmers.iter().find(|x| x.0 == q.k) else { return 0 };
    let count = |a: &[u32]| -> u32 {
        let (mut i, mut j, mut n) = (0, 0, 0);
        while i < a.len() && j < rk.len() {
            match a[i].cmp(&rk[j]) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => {
                    if !index.crowded(q.k, a[i]) {
                        n += 1;
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        n
    };
    count(&q.kf).max(count(&q.kr))
}

/// Works out the fits of `cands` (in candidate order) not known yet, each
/// only as far as it could tie or beat the best fit before it, and returns
/// how many. Candidates are only ever dropped from the end, with every one
/// after them, so one that cannot tie a fit before it is never chosen.
fn fit_cands(q: &Query, cands: &mut [Cand], reps: &[Rep], cp: &CompareParams, sc: &mut Scratch) -> usize {
    let mut best: Best = None;
    let mut n = 0;
    for c in cands.iter_mut() {
        let r = &reps[c.1].cons;
        if c.2.is_none() {
            c.2 = Some(fit(q, r, cp, sc, best));
            n += 1;
        }
        if let Some(Some((identity, _))) = c.2 {
            let ml = q.len.max(r.len());
            let cost = ((1.0 - identity) * ml as f64).round() as u32;
            if best.is_none_or(|(bc, bl)| cost as u64 * (bl as u64) < bc as u64 * ml as u64) {
                best = Some((cost, ml));
            }
        }
    }
    n
}

/// The best fit among candidates: highest identity, ties to the earlier
/// founder.
fn best_of(cands: &[Cand]) -> Option<(usize, f64, bool)> {
    cands
        .iter()
        .filter_map(|c| c.2.flatten().map(|(id, st)| (c.1, id, st)))
        .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
}

/// Cross-input families: input families with arrays in a group, matched
/// greedily, largest first; numbered by bases in groups.
fn match_families(inputs: &[Input], cp: &CompareParams, ng: usize) -> Vec<CrossFamily> {
    // (input, family of its run)
    type Key = (usize, usize);
    let mut order: Vec<Key> = inputs
        .iter()
        .enumerate()
        .flat_map(|(ii, inp)| inp.fams.iter().enumerate().filter(|x| x.1.bp > 0).map(move |(fi, _)| (ii, fi)))
        .collect();
    let fam = |x: &Key| &inputs[x.0].fams[x.1];
    order.sort_by(|a, b| fam(b).bp.cmp(&fam(a).bp).then(a.cmp(b)));
    let (long, short): (Vec<Key>, Vec<Key>) = order.into_iter().partition(|x| fam(x).consensus.len() >= cp.min_unit);

    let mut cross: Vec<CrossFamily> = Vec::new();
    let new_family = |cons: &[u8], m: Member| CrossFamily { consensus: cons.to_vec(), members: vec![m], groups: vec![GroupCount::default(); ng], analysed: false };

    // by identity, in blocks
    let timing = std::env::var_os("MMSAT_TIMING").is_some();
    let (mut t_index, mut t_serial, mut serial_fits) = (0f64, 0f64, 0usize);
    let mut reps: Vec<Rep> = Vec::new();
    let mut rep_family: Vec<usize> = Vec::new();
    let mut index = Index::new();
    for blk in long.chunks(BLOCK) {
        let nr0 = reps.len();
        let t0 = Instant::now();
        // each member: as a query, its candidates among the founders in the
        // index (with their fits), and itself as a founder
        let pre: Vec<(Query, Vec<Cand>, Rep)> = blk
            .par_iter()
            .map_init(
                || (Vec::new(), Vec::new(), (Vec::new(), Vec::new())),
                |(counts, touched, sc), x| {
                    let cons = &fam(x).consensus;
                    let q = Query::new(cons);
                    let c = candidates(&q, &reps, &index, counts, touched, cp, sc);
                    (q, c, Rep { kmers: rep_kmers(cons, cp), cons: cons.clone() })
                },
            )
            .collect();
        let t1 = Instant::now();
        let mut sc: Scratch = (Vec::new(), Vec::new());
        for (x, (q, mut cands, rep)) in blk.iter().zip(pre) {
            // founders of this block, not yet indexed
            if reps.len() > nr0 {
                let new: Vec<Cand> = (nr0..reps.len())
                    .into_par_iter()
                    .filter_map(|r| {
                        let lr = reps[r].cons.len();
                        if q.len.abs_diff(lr) as f64 > cp.max_len_diff * lr as f64 + 1e-9 {
                            return None;
                        }
                        let n = shared_with(&q, &reps[r], &index);
                        (n >= kmer_floor(q.len, lr, q.k)).then_some((n, r, None))
                    })
                    .collect();
                cands.extend(new);
                cands.sort_by(cand_order);
                cands.truncate(MAX_CAND);
                serial_fits += fit_cands(&q, &mut cands, &reps, cp, &mut sc);
            }
            match best_of(&cands) {
                Some((r, identity, strand)) => {
                    cross[rep_family[r]].members.push(Member { input: x.0, family: x.1, strand, identity, cons_len: q.len });
                }
                None => {
                    rep_family.push(cross.len());
                    cross.push(new_family(&rep.cons, Member { input: x.0, family: x.1, strand: true, identity: 1.0, cons_len: q.len }));
                    reps.push(rep);
                }
            }
        }
        for (r, rep) in reps.iter().enumerate().skip(nr0) {
            index.add(r, rep);
        }
        t_index += (t1 - t0).as_secs_f64();
        t_serial += t1.elapsed().as_secs_f64();
    }
    if timing {
        eprintln!(
            "compare: match {} families of {}+ bp in {} blocks: candidates {t_index:.2}s, in order {t_serial:.2}s ({serial_fits} fits); {} founders",
            long.len(),
            cp.min_unit,
            long.len().div_ceil(BLOCK),
            reps.len()
        );
    }
    // short units: identical canonical consensus
    let mut by_unit: HashMap<&[u8], usize> = HashMap::new();
    for x in &short {
        let cons = &fam(x).consensus;
        let m = Member { input: x.0, family: x.1, strand: true, identity: 1.0, cons_len: cons.len() };
        match by_unit.get(cons.as_slice()) {
            Some(&ci) => cross[ci].members.push(m),
            None => {
                by_unit.insert(cons, cross.len());
                cross.push(new_family(cons, m));
            }
        }
    }
    for c in cross.iter_mut() {
        for m in &c.members {
            for (g, n) in &inputs[m.input].fams[m.family].groups {
                c.groups[*g].add(n);
            }
        }
    }
    // largest first, ties in founding order
    let mut idx: Vec<usize> = (0..cross.len()).collect();
    idx.sort_by(|&a, &b| cross[b].total().bp.cmp(&cross[a].total().bp).then(a.cmp(&b)));
    let mut slots: Vec<Option<CrossFamily>> = cross.into_iter().map(Some).collect();
    idx.into_iter().map(|i| slots[i].take().expect("each family once")).collect()
}

// ---------------------------------------------------------------------
// Analysing a shared family

/// Symbol counts at one position: A, C, G, T, deleted.
type Counts = [u32; 5];

/// An analysed family while its stages run.
struct FamWork {
    family: usize,
    cons: Vec<u8>,
    /// monomers of every array, in array order
    set: MonomerSet,
    /// per array (in `arrays` order): its monomers and those of its
    /// sequence, as ranges of `set`
    mono: Vec<(usize, usize)>,
    seq_mono: Vec<(usize, usize)>,
    /// groups present, with their monomers' range in `set`
    present: Vec<(usize, usize, usize)>,
    divs: Vec<ArrayDivergence>,
    arrays: Vec<CrossArray>,
    /// per present group: its sequences' monomers, as ranges of `set`
    seqs: Vec<Vec<(usize, usize)>>,
    /// per present group: counts at each position
    sites: Vec<Sites>,
    /// per present group: its eligible monomers
    eligible: Vec<Vec<u32>>,
    gstats: Vec<GroupStats>,
    pairs: Vec<PairStats>,
    exch: Vec<Exchange>,
}

/// Aligns every copy of a family's arrays to its shared consensus.
fn project_family(fi: usize, f: &CrossFamily, inputs: &[Input], cp: &CompareParams) -> FamWork {
    // (group, input, seq, start, kept index, strand on the shared consensus)
    let mut arr: Vec<(usize, usize, usize, usize, usize, bool)> = Vec::new();
    for m in &f.members {
        let inp = &inputs[m.input];
        for &k in &inp.by_fam[m.family] {
            let kp = &inp.kept[k as usize];
            arr.push((kp.group, m.input, kp.a.seq, kp.a.start, k as usize, kp.a.strand == m.strand));
        }
    }
    arr.sort_unstable();
    let per: Vec<(ArrayDivergence, analyses::Projected)> = arr
        .par_iter()
        .enumerate()
        .map(|(t, x)| {
            let kp = &inputs[x.1].kept[x.4];
            let (d, p) = analyses::project(&kp.a, x.5, &f.consensus, &kp.bases, false, true, t as u32);
            (d, p.expect("projected"))
        })
        .collect();
    let l = f.consensus.len();
    let mut set = MonomerSet::new(l);
    let mut mono = Vec::with_capacity(per.len());
    let mut divs = Vec::with_capacity(per.len());
    for (d, (s, _)) in per {
        let at = set.len();
        set.append(&s);
        mono.push((at, set.len()));
        divs.push(d);
    }
    // each array's sequence's monomers: arrays of one sequence are adjacent
    let mut seq_mono = vec![(0, 0); arr.len()];
    let mut s = 0;
    while s < arr.len() {
        let mut e = s + 1;
        while e < arr.len() && (arr[e].1, arr[e].2) == (arr[s].1, arr[s].2) {
            e += 1;
        }
        for x in seq_mono.iter_mut().take(e).skip(s) {
            *x = (mono[s].0, mono[e - 1].1);
        }
        s = e;
    }
    let mut present: Vec<(usize, usize, usize)> = Vec::new();
    for (k, x) in arr.iter().enumerate() {
        match present.last_mut() {
            Some(p) if p.0 == x.0 => p.2 = mono[k].1,
            _ => present.push((x.0, mono[k].0, mono[k].1)),
        }
    }
    let mut seqs: Vec<Vec<(usize, usize)>> = vec![Vec::new(); present.len()];
    let mut gi = 0;
    for (k, x) in arr.iter().enumerate() {
        while present[gi].0 != x.0 {
            gi += 1;
        }
        if seqs[gi].last() != Some(&seq_mono[k]) {
            seqs[gi].push(seq_mono[k]);
        }
    }
    let arrays: Vec<CrossArray> = arr
        .iter()
        .zip(&divs)
        .map(|(x, d)| {
            let a = &inputs[x.1].kept[x.4].a;
            CrossArray {
                family: fi,
                group: x.0,
                input: x.1,
                seq: x.2,
                start: a.start,
                end: a.end,
                strand: x.5,
                copies: a.n_copies(),
                identity: a.identity(),
                family_identity: d.identity,
                family_identity_median: d.identity_median,
                consensus_identity: d.consensus_identity,
                detector: a.detector,
            }
        })
        .collect();
    let max_unk = (cp.max_unknown * l as f64 + 1e-9).floor() as u32;
    let eligible = present.iter().map(|&(_, s, e)| (s..e).filter(|&i| set.unknown(i) <= max_unk).map(|i| i as u32).collect()).collect();
    FamWork {
        family: fi,
        cons: f.consensus.clone(),
        set,
        mono,
        seq_mono,
        present,
        divs,
        arrays,
        seqs,
        sites: Vec::new(),
        eligible,
        gstats: Vec::new(),
        pairs: Vec::new(),
        exch: Vec::new(),
    }
}

/// Ordered pairs of distinct monomers with a symbol in counts `c`, and how
/// many of them agree.
fn pairs(c: &Counts) -> (u64, u64) {
    let n: u64 = c.iter().map(|&x| x as u64).sum();
    (n * n.saturating_sub(1), c.iter().map(|&x| x as u64 * (x as u64).saturating_sub(1)).sum())
}

/// Mean differences between a monomer of counts `a` and one of `b`.
fn dxy(a: &Counts, b: &Counts) -> Option<f64> {
    let (na, nb): (u64, u64) = (a.iter().map(|&x| x as u64).sum(), b.iter().map(|&x| x as u64).sum());
    if na == 0 || nb == 0 {
        return None;
    }
    let agree: u64 = a.iter().zip(b).map(|(&x, &y)| x as u64 * y as u64).sum();
    Some(1.0 - agree as f64 / (na * nb) as f64)
}

/// A group's symbol counts at each position, and its pairs of monomers of
/// one sequence: all and agreeing (exact integers, so sums in any order
/// agree).
struct Sites {
    counts: Vec<Counts>,
    wpairs: Vec<u64>,
    wagree: Vec<u64>,
}

impl Sites {
    fn new(l: usize) -> Self {
        Self { counts: vec![[0; 5]; l], wpairs: vec![0; l], wagree: vec![0; l] }
    }

    fn add(mut self, o: Sites) -> Self {
        for (x, y) in self.counts.iter_mut().zip(&o.counts) {
            for k in 0..5 {
                x[k] += y[k];
            }
        }
        for (x, y) in self.wpairs.iter_mut().zip(&o.wpairs) {
            *x += y;
        }
        for (x, y) in self.wagree.iter_mut().zip(&o.wagree) {
            *x += y;
        }
        self
    }

    /// Adds the monomers `r` of one sequence; `buf` is scratch.
    fn add_seq(mut self, set: &MonomerSet, r: (usize, usize), buf: &mut Vec<Counts>) -> Self {
        buf.clear();
        buf.resize(self.counts.len(), [0; 5]);
        for i in r.0..r.1 {
            for (p, x) in buf.iter_mut().enumerate() {
                match set.symbol(i, p) {
                    s @ 0..=3 => x[s as usize] += 1,
                    DELETED => x[4] += 1,
                    _ => {}
                }
            }
        }
        for (p, c) in buf.iter().enumerate() {
            let (n, a) = pairs(c);
            self.wpairs[p] += n;
            self.wagree[p] += a;
            for k in 0..5 {
                self.counts[p][k] += c[k];
            }
        }
        self
    }

    /// Mean differences at position p between two monomers on different
    /// sequences.
    fn between(&self, p: usize) -> Option<f64> {
        let (n, a) = pairs(&self.counts[p]);
        let (n, a) = (n - self.wpairs[p], a - self.wagree[p]);
        (n > 0).then(|| 1.0 - a as f64 / n as f64)
    }

    /// The same between two monomers of one sequence.
    fn within(&self, p: usize) -> Option<f64> {
        (self.wpairs[p] > 0).then(|| 1.0 - self.wagree[p] as f64 / self.wpairs[p] as f64)
    }
}

/// The most common symbol (0–3, [`DELETED`]), ties to the first;
/// [`UNKNOWN`] when there is none.
fn top(c: &Counts) -> u8 {
    let (mut best, mut n) = (UNKNOWN, 0);
    for (s, &x) in c.iter().enumerate() {
        if x > n {
            (best, n) = (if s == 4 { DELETED } else { s as u8 }, x);
        }
    }
    best
}

/// Upper median (NaN for none).
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v.get(v.len() / 2).copied().unwrap_or(f64::NAN)
}

/// Mean (NaN for none), summed in order.
fn mean(v: impl Iterator<Item = f64>) -> f64 {
    let (mut s, mut n) = (0f64, 0usize);
    for x in v {
        s += x;
        n += 1;
    }
    if n == 0 { f64::NAN } else { s / n as f64 }
}

/// `n` items of `v`, evenly spaced (all when there are fewer).
fn spaced(v: &[u32], n: usize) -> Vec<u32> {
    if v.len() <= n {
        return v.to_vec();
    }
    (0..n).map(|k| v[k * v.len() / n]).collect()
}

/// A monomer is private to its group when its nearest in the other group
/// (`oth` differences) is at least `ratio` times as far as its nearest at
/// home (`own`), plus `add`.
fn is_private(own: u32, oth: u32, ratio: f64, add: u32) -> bool {
    oth as f64 >= ratio * own as f64 + add as f64
}

impl FamWork {
    fn unit(&self) -> usize {
        self.cons.len()
    }

    /// Group statistics and the site statistics of every pair.
    fn site_stats(&mut self) {
        let l = self.unit();
        let set = &self.set;
        self.sites = self
            .seqs
            .iter()
            .map(|ss| {
                ss.par_iter()
                    .fold(|| (Sites::new(l), Vec::new()), |(acc, mut buf), &r| (acc.add_seq(set, r, &mut buf), buf))
                    .map(|x| x.0)
                    .reduce(|| Sites::new(l), Sites::add)
            })
            .collect();
        for (k, &(g, s, e)) in self.present.iter().enumerate() {
            let st = &self.sites[k];
            let consensus: Vec<u8> = st.counts.iter().map(top).collect();
            let known: Vec<(u8, u8)> = consensus.iter().zip(&self.cons).filter(|x| *x.0 != UNKNOWN).map(|(&a, &b)| (a, b)).collect();
            let arrays: Vec<usize> = (0..self.arrays.len()).filter(|&i| self.mono[i].0 >= s && self.mono[i].1 <= e && self.arrays[i].group == g).collect();
            let (mut w, mut fid) = (0f64, 0f64);
            for &i in &arrays {
                let len = (self.arrays[i].end - self.arrays[i].start) as f64;
                w += len;
                fid += len * self.divs[i].identity;
            }
            self.gstats.push(GroupStats {
                family: self.family,
                group: g,
                arrays: arrays.len(),
                monomers: e - s,
                eligible: self.eligible[k].len(),
                sequences: self.seqs[k].len(),
                bp: arrays.iter().map(|&i| self.arrays[i].end - self.arrays[i].start).sum(),
                diversity: mean((0..l).filter_map(|p| st.between(p))),
                array_diversity: mean((0..l).filter_map(|p| st.within(p))),
                family_identity: if w > 0.0 { fid / w } else { f64::NAN },
                consensus_identity: if known.is_empty() {
                    f64::NAN
                } else {
                    known.iter().filter(|x| x.0 == x.1).count() as f64 / known.len() as f64
                },
                consensus,
            });
        }
        let np = self.present.len();
        for a in 0..np {
            for b in a + 1..np {
                let (sa, sb) = (&self.sites[a], &self.sites[b]);
                let (mut sites, mut pa, mut pb, mut d) = (0usize, 0f64, 0f64, 0f64);
                for p in 0..l {
                    let (Some(x), Some(y), Some(z)) = (sa.between(p), sb.between(p), dxy(&sa.counts[p], &sb.counts[p])) else {
                        continue;
                    };
                    sites += 1;
                    pa += x;
                    pb += y;
                    d += z;
                }
                let n = sites.max(1) as f64;
                let (ga, gb) = (&self.gstats[a].consensus, &self.gstats[b].consensus);
                let both: Vec<(u8, u8)> = ga.iter().zip(gb).filter(|x| *x.0 != UNKNOWN && *x.1 != UNKNOWN).map(|(&x, &y)| (x, y)).collect();
                self.pairs.push(PairStats {
                    family: self.family,
                    groups: [self.present[a].0, self.present[b].0],
                    unit_len: l,
                    monomers: [self.eligible[a].len(), self.eligible[b].len()],
                    sites,
                    diversity: if sites > 0 { [pa / n, pb / n] } else { [f64::NAN; 2] },
                    dxy: if sites > 0 { d / n } else { f64::NAN },
                    fst: if d > 0.0 { 1.0 - (pa + pb) / 2.0 / d } else { f64::NAN },
                    consensus_identity: if both.is_empty() {
                        f64::NAN
                    } else {
                        both.iter().filter(|x| x.0 == x.1).count() as f64 / both.len() as f64
                    },
                    sampled: [0; 2],
                    nn_within: [f64::NAN; 2],
                    nn_between: [f64::NAN; 2],
                    mixing: [f64::NAN; 2],
                    private: [f64::NAN; 2],
                    call: Call::Few,
                    donor: None,
                    runs: 0,
                    run_monomers: 0,
                    longest: 0,
                    run_mismatches: 0,
                });
            }
        }
    }

    /// The pair of present groups `(a, b)` (indices into `present`) as an
    /// index into `pairs`.
    fn pair_index(&self, a: usize, b: usize) -> usize {
        let np = self.present.len();
        // pairs (0,1), (0,2), …, (1,2), …
        a * np - a * (a + 1) / 2 + (b - a - 1)
    }

    /// Nearest neighbours of sampled monomers, and the pairs' mixing and
    /// private shares.
    fn nearest(&mut self, cp: &CompareParams) {
        let np = self.present.len();
        let l = self.unit() as f64;
        let set = &self.set;
        let samples: Vec<(usize, u32)> =
            self.eligible.iter().enumerate().flat_map(|(k, v)| spaced(v, cp.sample).into_iter().map(move |i| (k, i))).collect();
        // eligible monomers per sequence range: prefix counts over the set
        let mut pre = vec![0u32; set.len() + 1];
        for v in &self.eligible {
            for &i in v {
                pre[i as usize + 1] = 1;
            }
        }
        for i in 0..set.len() {
            pre[i + 1] += pre[i];
        }
        // per sample: (own group, fewest differences to each group, its own
        // leaving out its sequence; eligible monomers on its sequence);
        // tracks are array indices
        let res: Vec<(usize, Vec<u32>, u32)> = samples
            .par_iter()
            .map(|&(k, q)| {
                let q = q as usize;
                let (s0, s1) = self.seq_mono[set.track(q) as usize];
                let d: Vec<u32> = (0..np).map(|h| set.nearest(q, &self.eligible[h], if h == k { s0..s1 } else { 0..0 })).collect();
                (k, d, pre[s1] - pre[s0])
            })
            .collect();
        for a in 0..np {
            for b in a + 1..np {
                let pi = self.pair_index(a, b);
                for (side, (x, y)) in [(a, b), (b, a)].into_iter().enumerate() {
                    let mine: Vec<&(usize, Vec<u32>, u32)> = res.iter().filter(|r| r.0 == x).collect();
                    let (nx, ny) = (self.eligible[x].len() as f64, self.eligible[y].len() as f64);
                    let within: Vec<f64> = mine.iter().filter(|r| r.1[x] != u32::MAX).map(|r| r.1[x] as f64 / l).collect();
                    let between: Vec<f64> = mine.iter().filter(|r| r.1[y] != u32::MAX).map(|r| r.1[y] as f64 / l).collect();
                    let (mut obs, mut exp, mut n, mut private) = (0f64, 0f64, 0usize, 0usize);
                    for r in &mine {
                        let (own, oth) = (r.1[x], r.1[y]);
                        if own == u32::MAX || oth == u32::MAX {
                            continue;
                        }
                        obs += match oth.cmp(&own) {
                            std::cmp::Ordering::Less => 1.0,
                            std::cmp::Ordering::Equal => 0.5,
                            std::cmp::Ordering::Greater => 0.0,
                        };
                        exp += ny / (ny + nx - r.2 as f64);
                        n += 1;
                        private += usize::from(is_private(own, oth, cp.private_ratio, cp.private_add));
                    }
                    let p = &mut self.pairs[pi];
                    p.sampled[side] = mine.len();
                    p.nn_within[side] = median(within);
                    p.nn_between[side] = median(between);
                    p.mixing[side] = if n > 0 && exp > 0.0 { obs / exp } else { f64::NAN };
                    p.private[side] = if n > 0 { private as f64 / n as f64 } else { f64::NAN };
                }
            }
        }
    }

    /// Runs between groups, summed by pair of groups and by array pair.
    /// Every analysed family is searched: `hp`'s own unit range is not
    /// used (MS-14).
    fn exchange(&mut self, hp: &HorPairParams) {
        let l = self.unit();
        let starts: Vec<usize> = self.present.iter().map(|x| x.1).collect();
        let runs = hor_pairs::find_runs_between(&self.set, hp, &starts);
        let group_of = |i: usize| self.present.partition_point(|x| x.2 <= i);
        let mut by_arrays: HashMap<(u32, u32), Exchange> = HashMap::new();
        for r in &runs {
            let (i, j) = (r.i as usize, r.j as usize);
            let pi = self.pair_index(group_of(i), group_of(j));
            let p = &mut self.pairs[pi];
            p.runs += 1;
            p.run_monomers += r.len as usize;
            p.longest = p.longest.max(r.len as usize);
            p.run_mismatches += r.mismatches;
            let (ta, tb) = (self.set.track(i), self.set.track(j));
            let e = by_arrays.entry((ta, tb)).or_insert(Exchange {
                family: self.family,
                arrays: [ta as usize, tb as usize],
                runs: 0,
                inverted: 0,
                monomers: 0,
                longest: 0,
                longest_mismatches: 0,
                mismatches: 0,
                unit_len: l,
            });
            e.runs += 1;
            e.inverted += usize::from(r.inverted);
            e.monomers += r.len as usize;
            let len = r.len as usize;
            if len > e.longest || (len == e.longest && r.mismatches < e.longest_mismatches) {
                (e.longest, e.longest_mismatches) = (len, r.mismatches);
            }
            e.mismatches += r.mismatches;
        }
        let mut v: Vec<Exchange> = by_arrays.into_values().collect();
        v.sort_by_key(|x| x.arrays);
        self.exch = v;
    }
}

/// Thresholds of [`call`] ([module notes](self)).
const MIN_MONOMERS: usize = 20;
const HOMOGENISED: f64 = 0.2;
const SEPARATE: f64 = 0.5;

/// The reading of a pair, from its private shares ([module notes](self)).
fn call(p: &PairStats) -> Call {
    if p.monomers.iter().any(|&m| m < MIN_MONOMERS) || !p.private.iter().all(|x| x.is_finite()) {
        return Call::Few;
    }
    let (lo, hi) = (p.private[0].min(p.private[1]), p.private[0].max(p.private[1]));
    if lo >= SEPARATE {
        Call::Separate
    } else if hi < HOMOGENISED {
        Call::Homogenised
    } else if lo < HOMOGENISED && hi < SEPARATE {
        Call::Takeover
    } else {
        Call::Partial
    }
}

// ---------------------------------------------------------------------
// Tables

fn num(x: f64) -> String {
    if x.is_finite() { format!("{x:.4}") } else { "NA".to_string() }
}

/// Header of [`write_families`] before the per-group columns.
pub const FAMILIES_HEADER: &str = "#family\tcons_len\tgroups\tarrays\tcopies\tbp\tinputs\tanalysed\tconsensus";

/// One row per family across inputs, largest first: its consensus, the
/// groups and inputs that have it, totals, then `GROUP.arrays`,
/// `GROUP.copies` and `GROUP.bp` for each group in order.
pub fn write_families<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    write!(w, "{FAMILIES_HEADER}")?;
    for g in &c.groups {
        write!(w, "\t{g}.arrays\t{g}.copies\t{g}.bp")?;
    }
    writeln!(w)?;
    for (i, f) in c.families.iter().enumerate() {
        let t = f.total();
        let mut inputs: Vec<usize> = f.members.iter().map(|m| m.input).collect();
        inputs.sort_unstable();
        inputs.dedup();
        write!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            i + 1,
            f.consensus.len(),
            f.n_groups(),
            t.arrays,
            t.copies,
            t.bp,
            inputs.len(),
            if f.analysed { "yes" } else { "no" },
            f.consensus_seq()
        )?;
        for g in &f.groups {
            write!(w, "\t{}\t{}\t{}", g.arrays, g.copies, g.bp)?;
        }
        writeln!(w)?;
    }
    Ok(())
}

/// Header of [`write_members`].
pub const MEMBERS_HEADER: &str = "#family\tinput\tinput_family\tstrand\tidentity\tcons_len";

/// One row per input family: the family across inputs it joined, its own
/// number in that input's run (`F…`, as `mmsat find` with the same
/// settings numbers it), its strand and identity to the founder, and its
/// consensus length.
pub fn write_members<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{MEMBERS_HEADER}")?;
    for (i, f) in c.families.iter().enumerate() {
        for m in &f.members {
            writeln!(
                w,
                "X{}\t{}\tF{}\t{}\t{:.4}\t{}",
                i + 1,
                c.inputs[m.input].name,
                m.family + 1,
                if m.strand { '+' } else { '-' },
                m.identity,
                m.cons_len
            )?;
        }
    }
    Ok(())
}

/// Header of [`write_groups`].
pub const GROUPS_HEADER: &str =
    "#family\tgroup\tarrays\tsequences\tmonomers\teligible\tbp\tdiversity\tarray_diversity\tfamily_identity\tcons_identity\tconsensus";

/// One row per analysed family and group that has it.
pub fn write_groups<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{GROUPS_HEADER}")?;
    for s in &c.group_stats {
        writeln!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.family + 1,
            c.groups[s.group],
            s.arrays,
            s.sequences,
            s.monomers,
            s.eligible,
            s.bp,
            num(s.diversity),
            num(s.array_diversity),
            num(s.family_identity),
            num(s.consensus_identity),
            s.consensus_seq()
        )?;
    }
    Ok(())
}

/// Header of [`write_pairs`].
pub const PAIRS_HEADER: &str = "#family\tcons_len\tgroup1\tgroup2\tmonomers1\tmonomers2\tsites\tdiversity1\tdiversity2\tdxy\tnet_divergence\tfst\tcons_identity\tsampled1\tsampled2\tnn_within1\tnn_within2\tnn_between1\tnn_between2\tmixing1\tmixing2\tprivate1\tprivate2\tcall\tdonor\truns\trun_monomers\tlongest\trun_divergence";

/// One row per analysed family and pair of groups that both have it.
pub fn write_pairs<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{PAIRS_HEADER}")?;
    for p in &c.pairs {
        let [a, b] = p.groups;
        writeln!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            p.family + 1,
            p.unit_len,
            c.groups[a],
            c.groups[b],
            p.monomers[0],
            p.monomers[1],
            p.sites,
            num(p.diversity[0]),
            num(p.diversity[1]),
            num(p.dxy),
            num(p.net_divergence()),
            num(p.fst),
            num(p.consensus_identity),
            p.sampled[0],
            p.sampled[1],
            num(p.nn_within[0]),
            num(p.nn_within[1]),
            num(p.nn_between[0]),
            num(p.nn_between[1]),
            num(p.mixing[0]),
            num(p.mixing[1]),
            num(p.private[0]),
            num(p.private[1]),
            p.call.as_str(),
            p.donor.map_or("-", |g| c.groups[g].as_str()),
            p.runs,
            p.run_monomers,
            p.longest,
            num(p.run_divergence()),
        )?;
    }
    Ok(())
}

/// Header of [`write_arrays`].
pub const ARRAYS_HEADER: &str = "#family\tarray\tgroup\tinput\tseq\tstart\tend\tstrand\tcopies\tidentity\tfamily_identity\tfamily_identity_median\tcons_identity\tdetector";

/// One row per array of an analysed family, against the shared consensus.
pub fn write_arrays<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{ARRAYS_HEADER}")?;
    for (i, a) in c.arrays.iter().enumerate() {
        let inp = &c.inputs[a.input];
        writeln!(
            w,
            "X{}\tC{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}",
            a.family + 1,
            i + 1,
            c.groups[a.group],
            inp.name,
            inp.seq_names[a.seq],
            a.start,
            a.end,
            if a.strand { '+' } else { '-' },
            a.copies,
            a.identity,
            a.family_identity,
            a.family_identity_median,
            a.consensus_identity,
            a.detector.as_str()
        )?;
    }
    Ok(())
}

/// Header of [`write_exchange`].
pub const EXCHANGE_HEADER: &str = "#family\tarray1\tgroup1\tseq1\tstart1\tend1\tarray2\tgroup2\tseq2\tstart2\tend2\truns\tinverted\tmonomers\tlongest\tlongest_divergence\tmismatches\tdivergence";

/// One row per pair of arrays, of different groups, with runs between
/// them.
pub fn write_exchange<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{EXCHANGE_HEADER}")?;
    for x in &c.exchange {
        let (a, b) = (&c.arrays[x.arrays[0]], &c.arrays[x.arrays[1]]);
        let seq = |a: &CrossArray| c.inputs[a.input].seq_names[a.seq].as_str();
        writeln!(
            w,
            "X{}\tC{}\t{}\t{}\t{}\t{}\tC{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.4}",
            x.family + 1,
            x.arrays[0] + 1,
            c.groups[a.group],
            seq(a),
            a.start,
            a.end,
            x.arrays[1] + 1,
            c.groups[b.group],
            seq(b),
            b.start,
            b.end,
            x.runs,
            x.inverted,
            x.monomers,
            x.longest,
            x.longest_divergence(),
            x.mismatches,
            x.divergence()
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        /// a symbol from `base`, changed at `pct`% (to another base, a
        /// deletion or unknown)
        fn sym(&mut self, b: u8, pct: u64) -> u8 {
            if self.next() % 100 >= pct {
                return b;
            }
            match self.next() % 6 {
                0..=3 => (b + 1 + (self.next() % 3) as u8) % 4,
                4 => DELETED,
                _ => UNKNOWN,
            }
        }
    }

    /// MS-12: diversity within a group counted pairs of monomers of one
    /// array, near-clones of each other, so one pool of two groups read
    /// F_ST 0.107; diversity is now between sequences, and this checks
    /// every statistic against a pair-by-pair count that knows each
    /// monomer's sequence.
    #[test]
    fn site_statistics_match_pairwise_counts() {
        // diversity between and within sequences, and d_xy, from counts
        // equal the means over pairs of monomers
        let mut g = Rng(0x5173);
        let l = 40;
        let base: Vec<u8> = (0..l).map(|_| (g.next() % 4) as u8).collect();
        // two groups: sequences of 1 to 12 monomers
        let mut set = MonomerSet::new(l);
        let mut seqs: Vec<Vec<(usize, usize)>> = vec![Vec::new(), Vec::new()];
        let mut seq_of = Vec::new();
        for (k, (n_seq, pct)) in [(5, 10), (3, 25)].into_iter().enumerate() {
            for s in 0..n_seq {
                let fam: Vec<u8> = base.iter().map(|&b| g.sym(b, pct).min(3)).collect();
                let at = set.len();
                for _ in 0..1 + g.next() % 12 {
                    let m: Vec<u8> = fam.iter().map(|&b| g.sym(b, 8)).collect();
                    set.push(&m, (k * 100 + s) as u32, true);
                    seq_of.push((k, s));
                }
                seqs[k].push((at, set.len()));
            }
        }
        let sites: Vec<Sites> =
            seqs.iter().map(|ss| ss.iter().fold(Sites::new(l), |acc, &r| acc.add_seq(&set, r, &mut Vec::new()))).collect();
        let known = |s: u8| s != UNKNOWN;
        for p in 0..l {
            // (differing, pairs) by kind
            let (mut bt, mut wi, mut xy) = ([[0u64; 2]; 2], [[0u64; 2]; 2], [0u64; 2]);
            for i in 0..set.len() {
                for j in 0..set.len() {
                    let (si, sj) = (set.symbol(i, p), set.symbol(j, p));
                    if i == j || !known(si) || !known(sj) {
                        continue;
                    }
                    let (gi, gj) = (seq_of[i], seq_of[j]);
                    let d = u64::from(si != sj);
                    let c = if gi.0 != gj.0 {
                        &mut xy
                    } else if gi.1 != gj.1 {
                        &mut bt[gi.0]
                    } else {
                        &mut wi[gi.0]
                    };
                    c[0] += d;
                    c[1] += 1;
                }
            }
            let f = |c: [u64; 2]| (c[1] > 0).then(|| c[0] as f64 / c[1] as f64);
            let close = |a: Option<f64>, b: Option<f64>| match (a, b) {
                (Some(a), Some(b)) => (a - b).abs() < 1e-12,
                (None, None) => true,
                _ => false,
            };
            for k in 0..2 {
                assert!(close(sites[k].between(p), f(bt[k])), "{p} {k}");
                assert!(close(sites[k].within(p), f(wi[k])), "{p} {k}");
            }
            // ordered pairs both ways: half are (a, b)
            assert!(close(dxy(&sites[0].counts[p], &sites[1].counts[p]), f(xy)), "{p}");
        }
        // sums in any grouping agree
        let one = seqs[0].iter().fold(Sites::new(l), |acc, &r| acc.add_seq(&set, r, &mut Vec::new()));
        let two = Sites::new(l).add_seq(&set, seqs[0][0], &mut Vec::new()).add(seqs[0][1..].iter().fold(Sites::new(l), |acc, &r| acc.add_seq(&set, r, &mut Vec::new())));
        assert!(one.counts == two.counts && one.wpairs == two.wpairs && one.wagree == two.wagree);
    }

    /// MS-15: nearest neighbours counted a position unknown in either
    /// monomer as a difference, so a partial monomer (17 of 171 positions
    /// unknown, still eligible) had 17 more differences at home and away
    /// alike: 4 against 9, private, read as 21 against 26, not private.
    /// Unknown positions are now left out of the counts.
    #[test]
    fn a_partial_monomer_is_private_on_its_known_positions() {
        let mut g = 0x5eed_u64;
        let mut next = || {
            g ^= g << 13;
            g ^= g >> 7;
            g ^= g << 17;
            g
        };
        let m: Vec<u8> = (0..171).map(|_| (next() % 4) as u8).collect();
        let changed = |at: std::ops::Range<usize>| {
            let mut s = m.clone();
            for p in at {
                s[p] = (s[p] + 1) % 4;
            }
            s
        };
        let mut q = m.clone();
        q[..17].fill(UNKNOWN);
        let mut set = MonomerSet::new(171);
        set.push(&q, 0, true);
        set.push(&changed(20..24), 1, true);
        set.push(&changed(40..49), 2, true);
        let cp = CompareParams::default();
        assert!(set.unknown(0) <= (cp.max_unknown * 171.0 + 1e-9).floor() as u32, "eligible");
        let (own, oth) = (set.nearest(0, &[1], 0..0), set.nearest(0, &[2], 0..0));
        assert_eq!((own, oth), (4, 9));
        assert!(is_private(own, oth, cp.private_ratio, cp.private_add));
        // counted with the unknown positions, as before
        assert_eq!((set.mismatches(0, 1), set.mismatches(0, 2)), (21, 26));
        assert!(!is_private(21, 26, cp.private_ratio, cp.private_add));
    }

    #[test]
    fn private_needs_a_quarter_as_far_again_plus_three() {
        assert!(!is_private(0, 2, 1.25, 3) && is_private(0, 3, 1.25, 3));
        assert!(!is_private(10, 15, 1.25, 3) && is_private(10, 16, 1.25, 3));
    }

    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

    /// Fits worked out, by longer length (< 200, < 1,000, < 3,000, more)
    /// and outcome: (count, nanoseconds), for [`match_tables`].
    static FITS: [[(AtomicU64, AtomicU64); 2]; 4] = [const { [const { (AtomicU64::new(0), AtomicU64::new(0)) }; 2] }; 4];

    pub(super) fn fit_cost(len: usize, ok: bool, t: std::time::Duration) {
        let b = match len {
            0..200 => 0,
            200..1000 => 1,
            1000..3000 => 2,
            _ => 3,
        };
        let c = &FITS[b][usize::from(ok)];
        c.0.fetch_add(1, Relaxed);
        c.1.fetch_add(t.as_nanos() as u64, Relaxed);
    }

    /// Matching alone, from `find`'s families tables: the time it takes,
    /// what the fits cost, and every input family's place
    /// (`MMSAT_MATCH_TABLES=a.families.tsv,b.families.tsv`,
    /// `MMSAT_MATCH_OUT=members.tsv`). Run with `--ignored --nocapture`.
    #[test]
    #[ignore]
    fn match_tables() {
        let Ok(paths) = std::env::var("MMSAT_MATCH_TABLES") else { return };
        let inputs: Vec<Input> = paths
            .split(',')
            .enumerate()
            .map(|(i, p)| {
                let text = std::fs::read_to_string(p).expect("families table");
                let fams: Vec<InFamily> = text
                    .lines()
                    .skip(1)
                    .map(|l| {
                        let f: Vec<&str> = l.split('\t').collect();
                        let bp: usize = f[3].parse().expect("total_bp");
                        let arrays: usize = f[2].parse().expect("arrays");
                        InFamily { consensus: crate::seq::encode(f[9].as_bytes()), groups: vec![(i, GroupCount { arrays, copies: 0, bp })], bp }
                    })
                    .collect();
                let info = InputInfo { name: p.to_string(), seq_names: vec![], seq_groups: vec![], bp: 0, grouped_bp: 0, arrays: 0, families: fams.len(), seconds: 0.0 };
                Input { info, fams, kept: vec![], by_fam: vec![] }
            })
            .collect();
        let t = Instant::now();
        let cross = match_families(&inputs, &CompareParams::default(), inputs.len());
        eprintln!("matched {} input families into {} in {:.2}s", inputs.iter().map(|x| x.fams.len()).sum::<usize>(), cross.len(), t.elapsed().as_secs_f64());
        for (b, name) in ["<200", "200-999", "1000-2999", "3000+"].iter().enumerate() {
            let [no, ok] = &FITS[b];
            eprintln!(
                "fits {name}: {} found in {:.1}s, {} none in {:.1}s",
                ok.0.load(Relaxed),
                ok.1.load(Relaxed) as f64 * 1e-9,
                no.0.load(Relaxed),
                no.1.load(Relaxed) as f64 * 1e-9
            );
        }
        if let Ok(out) = std::env::var("MMSAT_MATCH_OUT") {
            let mut w = std::io::BufWriter::new(std::fs::File::create(out).expect("output"));
            for (x, c) in cross.iter().enumerate() {
                for m in &c.members {
                    writeln!(w, "X{}\t{}\tF{}\t{}\t{:.4}", x + 1, m.input, m.family + 1, if m.strand { '+' } else { '-' }, m.identity).expect("write");
                }
            }
        }
    }
}
