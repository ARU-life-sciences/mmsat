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
//! **Multiples and fractions** ([`CompareParams::multiples`]). `find`
//! calls a higher-order repeat array at its unit of k monomers when the
//! unit's monomer types are about 20% or more apart, and an array at half
//! a monomer when the monomer's halves are alike enough (its period is the
//! smallest one supported). Lengths within 15% do not match these to the
//! monomer's family. So, after the matching, largest first, a family of
//! [`CompareParams::min_unit`] to [`CompareParams::max_unit`] bp whose
//! consensus is k times a larger family's (k ≥ 2, within 15% of the
//! multiple) joins it when it matches that consensus repeated k times
//! (identity at least [`CompareParams::min_identity`]); one whose
//! consensus is 1/k of a larger family's joins it when its arrays read as
//! that consensus: of its members' eight largest arrays of their own unit
//! (within 15% of their consensus), those whose middle (4,000 bp, or two
//! lengths of the larger consensus if more) reads as it at that identity
//! and at least as well as the family's own must hold half their bases or
//! more. An array shorter than two of those lengths is not read: a short
//! repeat inside a longer unit matches part of its consensus. Nor is an
//! array of another unit, which a family may hold; and a family may hold
//! arrays of a related repeat of its own length besides arrays called at
//! part of a longer unit, so it goes with most of its bases. A fraction's consensus
//! blends the parts of the monomer its copies alternate between, so it is
//! not compared repeated. Candidates come from shared k-mers; a family
//! joins the candidate it fits best (multiples before fractions) that has
//! not itself joined another. Its members move with their own multiple
//! ([`Member::multiple`]), so units of 12 and 13 monomers, or of 7 and 8
//! (within 15% of each other, and matched as one family), are each read at
//! their own. In the analysis a copy of k monomers is aligned to the
//! shared consensus repeated k times and cut into k monomers; copies of
//! 1/k are joined k at a time, in the phase that fits best, and aligned as
//! one. The families table counts their copies in monomers.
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

use crate::align::{Ends, Profile, circular_within, max_cost};
use crate::analyses::{self, Analyses, ArrayDivergence};
use crate::array::{Array, Detector, MonomerCopy};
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
    /// After the matching, a family whose consensus is k times another's
    /// (k ≥ 2) joins it when it matches that consensus repeated k times,
    /// and one whose consensus is 1/k of another's when most of its largest
    /// arrays read as that consensus (default true; [module
    /// notes](self)).
    pub multiples: bool,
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
            multiples: true,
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
    /// Identity of the two consensuses (1 for the founder); for a member
    /// at a multiple, of its consensus to the founder's repeated k times;
    /// at a fraction, of its consensus repeated k times to the founder's
    /// (which may be below the matching identity: fractions join by their
    /// arrays).
    pub identity: f64,
    /// Length of its consensus.
    pub cons_len: usize,
    /// Its unit against the founder's consensus: the same, k times it (a
    /// higher-order repeat unit) or 1/k of it.
    pub multiple: Multiple,
}

/// The length of an input family's unit against its family's consensus
/// ([`Member::multiple`]): matched at the same length, or, after the
/// matching, at k times it or 1/k of it ([module notes](self)).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Multiple {
    /// k consensus lengths: 1 for the same length, k ≥ 2 for a unit of k
    /// monomers (a higher-order repeat unit).
    Times(u32),
    /// 1/k of the consensus (k ≥ 2): k copies make one monomer.
    Part(u32),
}

impl Multiple {
    /// The same length.
    pub const ONE: Multiple = Multiple::Times(1);

    /// `1`, `k` or `1/k`, as in the tables.
    pub fn as_string(self) -> String {
        match self {
            Multiple::Times(k) => k.to_string(),
            Multiple::Part(k) => format!("1/{k}"),
        }
    }

    /// `copies` of the unit in copies of the consensus: k times as many,
    /// or 1/k as many, rounded to the nearest (halves up).
    pub fn copies(self, copies: usize) -> usize {
        match self {
            Multiple::Times(k) => copies * k as usize,
            Multiple::Part(k) => (copies + k as usize / 2) / k as usize,
        }
    }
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
    /// Its family's unit against the shared consensus
    /// ([`Member::multiple`]).
    pub multiple: Multiple,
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
        if cp.multiples {
            let t4 = Instant::now();
            let joined;
            (families, joined) = match_multiples(&inputs, &cp, families);
            t.match_s += t4.elapsed().as_secs_f64();
            if timing {
                eprintln!("compare: {joined} families joined another at a multiple or fraction of its length in {:.2}s{}", t4.elapsed().as_secs_f64(), mem());
            }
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
                    cross[rep_family[r]].members.push(Member { input: x.0, family: x.1, strand, identity, cons_len: q.len, multiple: Multiple::ONE });
                }
                None => {
                    rep_family.push(cross.len());
                    cross.push(new_family(&rep.cons, Member { input: x.0, family: x.1, strand: true, identity: 1.0, cons_len: q.len, multiple: Multiple::ONE }));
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
        let m = Member { input: x.0, family: x.1, strand: true, identity: 1.0, cons_len: cons.len(), multiple: Multiple::ONE };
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
// Families at a multiple or a fraction of another's length

/// Longest k-mer list followed when looking for multiples.
const FOLD_POST: usize = 5_000;
/// Candidate families fitted per family.
const FOLD_CAND: usize = 32;

/// k-mer length for the shorter consensus of a pair of `len` bp: random
/// sequence of that length holds few of the longer's k-mers.
fn fold_k(len: usize) -> usize {
    match len {
        0..64 => 6,
        64..512 => 8,
        _ => 10,
    }
}

/// Circular k-mers of `c` at every position, in order (none over N).
fn kmers_at(c: &[u8], k: usize, out: &mut Vec<u32>) {
    out.clear();
    let n = c.len();
    if n < k {
        return;
    }
    let mask = (1u32 << (2 * k)) - 1;
    let (mut x, mut valid) = (0u32, 0usize);
    for i in 0..n + k - 1 {
        let b = c[i % n];
        if b > 3 {
            valid = 0;
            continue;
        }
        x = ((x << 2) | b as u32) & mask;
        valid += 1;
        if valid >= k {
            out.push(x);
        }
    }
}

/// The k ≥ 2 at which a consensus of `lj` bp may join one of `lh` bp,
/// nearest length first: `lj` within `d` of k·`lh` when it is the longer
/// (a unit of k monomers), k·`lj` within `d` of `lh` when it is the shorter
/// (1/k of a monomer). As in the matching, the window is a fraction of the
/// joined family's side: its consensus, or that repeated k times.
fn folds(lj: usize, lh: usize, d: f64) -> Vec<u32> {
    let (lo, hi) = (lj.min(lh), lj.max(lh));
    if lo == 0 || lo == hi {
        return Vec::new();
    }
    let host_short = lh < lj;
    let kmax = (hi as f64 / (lo as f64 * (1.0 - d))).ceil() as u32 + 1;
    let mut ks: Vec<u32> = (2..=kmax)
        .filter(|&k| {
            let kl = k as usize * lo;
            let r = if host_short { kl } else { hi };
            kl.abs_diff(hi) as f64 <= d * r as f64 + 1e-9
        })
        .collect();
    ks.sort_by_key(|&k| ((k as usize * lo).abs_diff(hi), k));
    ks
}

/// Positions of the longer consensus whose k-mer the shorter has, for a
/// pair to be fitted: half what two at the matching identity share, and
/// more than twice what random sequence shares. (The matching asks for
/// either; pairs of every length ratio would then be too many: on
/// *A. thaliana* Kew-1, 83,095 pairs and 32 s of fits, summed over
/// threads, against 54,235 pairs and 4 s, for one join fewer, at identity
/// 0.706.)
fn fold_floor(ls: usize, lg: usize, k: usize, min_identity: f64) -> u32 {
    let expect = min_identity.powi(k as i32) * lg as f64;
    let random = ls as f64 * lg as f64 / 4f64.powi(k as i32);
    (0.5 * expect).floor().max((2.0 * random + 1.0).ceil()).max(1.0) as u32
}

/// Short consensuses' distinct k-mers, by k (entries are ranks in length
/// order, so each list runs from short to long).
struct FoldIndex {
    p6: Vec<Vec<u32>>,
    p8: Vec<Vec<u32>>,
    p10: HashMap<u32, Vec<u32>>,
}

impl FoldIndex {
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

    fn list_mut(&mut self, k: usize, x: u32) -> &mut Vec<u32> {
        match k {
            6 => &mut self.p6[x as usize],
            8 => &mut self.p8[x as usize],
            _ => self.p10.entry(x).or_default(),
        }
    }
}

/// A consensus against another at a multiple or fraction ([`fold_fit`]).
#[derive(Clone, Copy, Debug)]
struct Fold {
    multiple: Multiple,
    cost: u32,
    /// length of the longer of the two sequences aligned
    len: usize,
    strand: bool,
}

impl Fold {
    fn identity(&self) -> f64 {
        1.0 - self.cost as f64 / self.len as f64
    }

    /// Fewer differences per base first.
    fn order(&self, o: &Fold) -> std::cmp::Ordering {
        (self.cost as u64 * o.len as u64).cmp(&(o.cost as u64 * self.len as u64))
    }
}

/// [`circular_distance_with`] for `b` made of a unit of length `period`
/// repeated: the same result, from the rotations of `b` before `period`
/// only (the others repeat them, so the least cost and the least rotation
/// giving it are among these).
fn circular_distance_periodic(
    pa: &Profile,
    pra: &Profile,
    b: &[u8],
    period: usize,
    k: u32,
    sc: &mut Vec<u32>,
    cand: &mut Vec<(u32, usize)>,
) -> Option<(u32, usize)> {
    let (la, l) = (pa.len(), b.len());
    if l == 0 {
        return (la as u32 <= k).then_some((la as u32, 0));
    }
    // bb = b + b[..l-1]: rotation r is bb[r..r + l]
    let mut bb = Vec::with_capacity(2 * l);
    bb.extend_from_slice(b);
    bb.extend_from_slice(&b[..l - 1]);
    // reversed a over reversed bb, free start: the score at reversed end
    // n - r is the least cost of a against bb[r..e] for any e, a lower
    // bound for rotation r
    let rb: Vec<u8> = bb.iter().rev().copied().collect();
    pra.scores(&rb, false, sc);
    let n = bb.len();
    let floor = la.abs_diff(l) as u32;
    cand.clear();
    for r in 0..period.min(l) {
        let lb = sc[n - r - 1].max(floor);
        if lb <= k {
            cand.push((lb, r));
        }
    }
    cand.sort_unstable();
    let mut best: Option<(u32, usize)> = None;
    for &(lb, r) in cand.iter() {
        if let Some((c, br)) = best {
            if lb > c {
                break;
            }
            if lb == c && r > br {
                continue;
            }
        }
        let c = pa.cost(&bb[r..r + l], Ends::Global);
        if c <= k && best.is_none_or(|(bc, br)| (c, r) < (bc, br)) {
            best = Some((c, r));
        }
    }
    best
}

/// Exact fit of consensus `q` to consensus `h` at each multiple in `ks`:
/// `q` against `h` repeated k times when `q` is the longer, `q` repeated k
/// times against `h` when it is the shorter; the least circular edit
/// distance over every rotation and both strands, at identity
/// `min_identity` or more ([`circular_distance_periodic`], as the matching).
/// The best k by differences per base; ties to the earlier in `ks`.
fn fold_fit_at(q: &[u8], h: &[u8], ks: &[u32], min_identity: f64, sc: &mut (Vec<u32>, Vec<(u32, usize)>)) -> Option<Fold> {
    let host_short = h.len() < q.len();
    let rev = |s: &[u8]| -> Vec<u8> { s.iter().rev().copied().collect() };
    let mut best: Option<Fold> = None;
    for &k in ks {
        let (a, b) = if host_short { (q.to_vec(), h.repeat(k as usize)) } else { (q.repeat(k as usize), h.to_vec()) };
        let l = a.len().max(b.len());
        let Some(mut cap) = max_cost(a.len(), b.len(), min_identity) else { continue };
        if let Some(f) = &best {
            // ties with the best so far are found, and lose to it
            cap = cap.min((f.cost as u64 * l as u64 / f.len as u64) as u32);
        }
        if a.len().abs_diff(b.len()) as u64 > cap as u64 {
            continue;
        }
        let f = circular_distance_periodic(&Profile::new(&a), &Profile::new(&rev(&a)), &b, h.len(), cap, &mut sc.0, &mut sc.1).map(|x| x.0);
        // the reverse strand only when strictly better
        let ra = revcomp(&a);
        let r = match f {
            Some(0) => None,
            Some(c) => circular_distance_periodic(&Profile::new(&ra), &Profile::new(&rev(&ra)), &b, h.len(), c - 1, &mut sc.0, &mut sc.1),
            None => circular_distance_periodic(&Profile::new(&ra), &Profile::new(&rev(&ra)), &b, h.len(), cap, &mut sc.0, &mut sc.1),
        }
        .map(|x| x.0);
        let (cost, strand) = match (f, r) {
            (_, Some(c)) => (c, false),
            (Some(c), None) => (c, true),
            (None, None) => continue,
        };
        let fit = Fold { multiple: if host_short { Multiple::Times(k) } else { Multiple::Part(k) }, cost, len: l, strand };
        if best.as_ref().is_none_or(|b| fit.order(b).is_lt()) {
            best = Some(fit);
        }
    }
    best
}

/// [`fold_fit_at`] over every multiple whose lengths fit.
fn fold_fit(q: &[u8], h: &[u8], cp: &CompareParams, sc: &mut (Vec<u32>, Vec<(u32, usize)>)) -> Option<Fold> {
    fold_fit_at(q, h, &folds(q.len(), h.len(), cp.max_len_diff), cp.min_identity, sc)
}

/// For each family of [`CompareParams::min_unit`] to
/// [`CompareParams::max_unit`] bp, the families before it (larger) whose
/// consensus may be a multiple or fraction of its own: lengths within a
/// window ([`folds`]) and, at the shorter's k-mer length, enough positions
/// of the longer whose k-mer the shorter has, on either strand
/// ([`fold_floor`]). At most [`FOLD_CAND`] per family, the largest share
/// of the longer's positions first, ties to the earlier family; families
/// in order.
fn fold_candidates(fams: &[CrossFamily], cp: &CompareParams) -> Vec<(usize, Vec<usize>)> {
    let d = cp.max_len_diff;
    let mut by_len: Vec<usize> = (0..fams.len()).filter(|&i| (cp.min_unit..=cp.max_unit).contains(&fams[i].consensus.len())).collect();
    by_len.sort_by_key(|&i| (fams[i].consensus.len(), i));
    let lens: Vec<usize> = by_len.iter().map(|&i| fams[i].consensus.len()).collect();
    // each as the shorter of a pair: its distinct k-mers
    let mut index = FoldIndex::new();
    let mut buf = Vec::new();
    for (r, &i) in by_len.iter().enumerate() {
        let k = fold_k(lens[r]);
        kmers_at(&fams[i].consensus, k, &mut buf);
        buf.sort_unstable();
        buf.dedup();
        for &x in &buf {
            index.list_mut(k, x).push(r as u32);
        }
    }
    // each family's best candidates so far, best first: (share of the
    // longer's positions, the larger family); a total order, so the lists
    // do not depend on the order pairs come in
    let tops: Vec<std::sync::Mutex<Vec<(f64, usize)>>> = (0..fams.len()).map(|_| std::sync::Mutex::new(Vec::new())).collect();
    let before = |a: &(f64, usize), b: &(f64, usize)| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1));
    let keep = |j: usize, x: (f64, usize)| {
        let mut t = tops[j].lock().expect("candidates");
        if t.len() == FOLD_CAND && t.last().is_some_and(|y| before(&x, y).is_ge()) {
            return;
        }
        let at = t.partition_point(|y| before(y, &x).is_lt());
        t.insert(at, x);
        t.truncate(FOLD_CAND);
    };
    // each as the longer: its k-mers at every position, on both strands,
    // counted against the consensuses short enough to fit twice or more
    (0..by_len.len()).into_par_iter().for_each_init(
        || (vec![[0u32; 2]; by_len.len()], Vec::new(), Vec::new()),
        |(cnt, touched, km), rg| {
            let (g, lg) = (by_len[rg], lens[rg]);
            let max_s = (lg as f64 / (2.0 * (1.0 - d))).max(lg as f64 * (1.0 + d) / 2.0).floor() as usize;
            let top = lens.partition_point(|&l| l <= max_s.min(lg.saturating_sub(1)));
            if top == 0 {
                return;
            }
            let cons = &fams[g].consensus;
            let rc = revcomp(cons);
            // the k-mer lengths of the consensuses short enough
            let (k_lo, k_hi) = (fold_k(lens[0]), fold_k(lens[top - 1]));
            for k in [6, 8, 10].into_iter().filter(|k| (k_lo..=k_hi).contains(k)) {
                for (s, c) in [cons, &rc].into_iter().enumerate() {
                    kmers_at(c, k, km);
                    for &x in km.iter() {
                        let Some(v) = index.list(k, x) else { continue };
                        if v.len() > FOLD_POST {
                            continue;
                        }
                        for &r in v {
                            if r as usize >= top {
                                break;
                            }
                            let e = &mut cnt[r as usize];
                            if e[0] == 0 && e[1] == 0 {
                                touched.push(r);
                            }
                            e[s] += 1;
                        }
                    }
                }
            }
            for &r in touched.iter() {
                let e = std::mem::take(&mut cnt[r as usize]);
                let ls = lens[r as usize];
                let n = e[0].max(e[1]);
                if n < fold_floor(ls, lg, fold_k(ls), cp.min_identity) {
                    continue;
                }
                let f = by_len[r as usize];
                let (j, h) = (f.max(g), f.min(g));
                if !folds(fams[j].consensus.len(), fams[h].consensus.len(), d).is_empty() {
                    keep(j, (n as f64 / lg as f64, h));
                }
            }
            touched.clear();
        },
    );
    tops.into_iter()
        .enumerate()
        .filter_map(|(j, t)| {
            let t = t.into_inner().expect("candidates");
            (!t.is_empty()).then(|| (j, t.into_iter().map(|x| x.1).collect()))
        })
        .collect()
}

/// Consensus `q` against `h` at multiple `k` on one strand, whatever the
/// identity ([`fold_fit_at`] without its floor).
fn fold_on(q: &[u8], h: &[u8], k: u32, strand: bool, sc: &mut (Vec<u32>, Vec<(u32, usize)>)) -> Fold {
    let host_short = h.len() < q.len();
    let (a, b) = if host_short { (q.to_vec(), h.repeat(k as usize)) } else { (q.repeat(k as usize), h.to_vec()) };
    let a = if strand { a } else { revcomp(&a) };
    let l = a.len().max(b.len());
    let ra: Vec<u8> = a.iter().rev().copied().collect();
    let cost = circular_distance_periodic(&Profile::new(&a), &Profile::new(&ra), &b, h.len(), l as u32, &mut sc.0, &mut sc.1).map_or(l as u32, |x| x.0);
    Fold { multiple: if host_short { Multiple::Times(k) } else { Multiple::Part(k) }, cost, len: l, strand }
}

/// Bases of an array read against a longer consensus in
/// [`fraction_by_arrays`]: the middle of the array, this many, or two
/// lengths of that consensus if more.
const STRETCH: usize = 4_000;

/// Arrays read for a fraction ([`fraction_by_vote`]): the largest of a
/// family's members' arrays of their own unit, this many.
const FRACTION_ARRAYS: usize = 8;

/// One of a family's arrays, for [`fraction_by_arrays`].
struct Stretch {
    /// the middle of the array: all of it, or as much as any reading takes
    bases: Vec<u8>,
    /// the array's length
    len: usize,
    /// the array's strand on the family's consensus
    strand: bool,
    /// by length read: the cost of the middle of the array against the
    /// family's consensus read circularly, on its better strand, when at
    /// most the cost allowed at that length (else above it)
    own: Vec<(usize, u32)>,
}

/// A family whose consensus `jc` is 1/k of `hc`'s, read on one of its
/// arrays, `s`: the middle of the array ([`STRETCH`] bases, or two
/// lengths of `hc` if more) aligned in full to `hc` read circularly, on
/// either strand ([`crate::align::circular`]). An array shorter than two
/// lengths of `hc` is not read: a short array may match a stretch inside
/// a longer consensus (a repeat within a longer unit) as well as its own
/// consensus, but not the rest of it. When the identity is `min_identity`
/// or more, and the cost no more than against `jc`, the cost, the stretch's
/// length, and the strand of `jc` against `hc`.
fn fraction_by_arrays(s: &mut Stretch, jc: &[u8], hc: &[u8], min_identity: f64) -> Option<(u32, usize, bool)> {
    let n = s.len;
    if n < 2 * hc.len() {
        return None;
    }
    let want = n.min(STRETCH.max(2 * hc.len()));
    let at = (s.bases.len() - want) / 2;
    let a = &s.bases[at..at + want];
    let cap = max_cost(want, want, min_identity)?;
    // costs above the cap come back as some cost above it
    let own = match s.own.iter().find(|x| x.0 == want) {
        Some(x) => x.1,
        None => {
            let c = circular_within(a, jc, cap).0.min(circular_within(a, &revcomp(jc), cap).0);
            s.own.push((want, c));
            c
        }
    };
    let k = cap.min(own);
    let f = circular_within(a, hc, k).0;
    let r = circular_within(a, &revcomp(hc), k).0;
    let (ch, sh) = if r < f { (r, false) } else { (f, true) };
    (ch <= k).then_some((ch, want, sh == s.strand))
}

/// A family whose consensus `jc` is 1/k of `hc`'s, read on its largest
/// arrays `ss`, largest first ([`fraction_by_arrays`] on each long enough
/// to read): it fits when those that read as `hc` hold half the bases of
/// those read or more. A family may hold arrays of a related repeat of
/// its own length as well as arrays called at part of a longer unit; it
/// goes with what most of its bases are. The costs and lengths read,
/// summed over the arrays that fit, and the strand of `jc` against `hc`
/// from the largest of them. Reading stops once the outcome is settled.
fn fraction_by_vote(ss: &mut [Stretch], jc: &[u8], hc: &[u8], min_identity: f64) -> Option<(u32, usize, bool)> {
    let mut rest: usize = ss.iter().filter(|s| s.len >= 2 * hc.len()).map(|s| s.len).sum();
    let total = rest;
    let (mut fit, mut cost, mut len, mut strand) = (0usize, 0u32, 0usize, None);
    for s in ss.iter_mut().filter(|s| s.len >= 2 * hc.len()) {
        if 2 * fit >= total || 2 * (fit + rest) < total {
            break;
        }
        rest -= s.len;
        if let Some((c, l, st)) = fraction_by_arrays(s, jc, hc, min_identity) {
            fit += s.len;
            cost += c;
            len += l;
            strand.get_or_insert(st);
        }
    }
    (total > 0 && 2 * fit >= total).then(|| (cost, len, strand.expect("an array that fits")))
}

/// A family's way into a larger one ([`match_multiples`]).
#[derive(Clone, Copy, Debug)]
struct Join {
    /// its founder's consensus against the larger family's
    fold: Fold,
    /// for a fraction, which joins by its arrays ([`fraction_by_arrays`]):
    /// the cost and length of the stretch read
    arrays: Option<(u32, usize)>,
}

impl Join {
    /// Multiples (by consensus) before fractions (by arrays), then fewer
    /// differences per base.
    fn order(&self, o: &Join) -> std::cmp::Ordering {
        match (self.arrays, o.arrays) {
            (None, None) => self.fold.order(&o.fold),
            (Some((c, l)), Some((oc, ol))) => (c as u64 * ol as u64).cmp(&(oc as u64 * l as u64)),
            (a, b) => a.is_some().cmp(&b.is_some()),
        }
    }
}

/// Families at a multiple or fraction of another's length
/// ([`CompareParams::multiples`]). In order, largest first, a family of
/// [`CompareParams::min_unit`] to [`CompareParams::max_unit`] bp joins the
/// larger family it fits best among its candidates ([`fold_candidates`])
/// that have not joined another: at a multiple by its consensus
/// ([`fold_fit`]), at a fraction by its largest arrays
/// ([`fraction_by_vote`]; the consensus of a fraction blends the parts
/// of the monomer its copies alternate between). Multiples come before
/// fractions, then fewer differences per base. Its members move to that
/// family, each with its own multiple, strand and identity against its
/// consensus: for a multiple, its best fit at the matching identity, else
/// the multiple nearest its length, on the strand its family's founder was
/// found on, whatever the identity; for a fraction (whose consensus,
/// repeated, says little), always the latter. Their counts
/// go with them, their copies in that consensus's units
/// ([`Multiple::copies`]). Returns the families, largest first (ties in
/// their order before), and how many joined.
fn match_multiples(inputs: &[Input], cp: &CompareParams, fams: Vec<CrossFamily>) -> (Vec<CrossFamily>, usize) {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    let timing = std::env::var_os("MMSAT_TIMING").is_some();
    let t0 = Instant::now();
    let cands = fold_candidates(&fams, cp);
    let (n_pairs, t_cands) = (cands.iter().map(|c| c.1.len()).sum::<usize>(), t0.elapsed().as_secs_f64());
    // pairs fitted by consensus and by arrays: how many, and nanoseconds
    let (n_cons, n_arrays) = ([AtomicU64::new(0), AtomicU64::new(0)], [AtomicU64::new(0), AtomicU64::new(0)]);
    let new_sc = || (Vec::new(), Vec::new());
    // the largest arrays of a family's members whose own unit is their
    // member's length (within the matching's window; a family may hold
    // arrays of another unit, which say nothing of its consensus), largest
    // first (ties to the earlier input, sequence and start), each on the
    // family's strand; only their middles are kept
    let wmax = STRETCH.max(2 * cp.max_unit);
    let stretches = |f: &CrossFamily| -> Vec<Stretch> {
        let mut v: Vec<(&Kept, usize, bool)> = Vec::new();
        for m in &f.members {
            let inp = &inputs[m.input];
            let lc = inp.fams[m.family].consensus.len();
            for &k in &inp.by_fam[m.family] {
                let kp = &inp.kept[k as usize];
                if kp.a.consensus.len().abs_diff(lc) as f64 <= cp.max_len_diff * lc as f64 + 1e-9 {
                    v.push((kp, m.input, kp.a.strand == m.strand));
                }
            }
        }
        v.sort_by(|a, b| b.0.a.len().cmp(&a.0.a.len()).then((a.1, a.0.a.seq, a.0.a.start).cmp(&(b.1, b.0.a.seq, b.0.a.start))));
        v.truncate(FRACTION_ARRAYS);
        v.into_iter()
            .map(|(kp, _, strand)| {
                let mut codes = Vec::new();
                kp.bases.unpack_into(&mut codes);
                let n = codes.len();
                let keep = n.min(wmax);
                codes.drain(..(n - keep) / 2);
                codes.truncate(keep);
                Stretch { bases: codes, len: n, strand, own: Vec::new() }
            })
            .collect()
    };
    // each candidate's way in, best first, ties to the earlier family
    let t1 = Instant::now();
    let fits: Vec<(usize, Vec<(usize, Join)>)> = cands
        .into_par_iter()
        .with_max_len(1)
        .map_init(new_sc, |sc, (j, hosts)| {
            let jc = &fams[j].consensus;
            let mut arr: Option<Vec<Stretch>> = None;
            let mut v: Vec<(usize, Join)> = Vec::new();
            for h in hosts {
                let hc = &fams[h].consensus;
                let t = Instant::now();
                if jc.len() > hc.len() {
                    if let Some(fold) = fold_fit(jc, hc, cp, sc) {
                        v.push((h, Join { fold, arrays: None }));
                    }
                    n_cons[0].fetch_add(1, Relaxed);
                    n_cons[1].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
                } else {
                    let ss = arr.get_or_insert_with(|| stretches(&fams[j]));
                    if let Some((cost, len, strand)) = fraction_by_vote(ss, jc, hc, cp.min_identity) {
                        let k = folds(jc.len(), hc.len(), cp.max_len_diff)[0];
                        v.push((h, Join { fold: fold_on(jc, hc, k, strand, sc), arrays: Some((cost, len)) }));
                    }
                    n_arrays[0].fetch_add(1, Relaxed);
                    n_arrays[1].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
                }
            }
            v.sort_by(|a, b| a.1.order(&b.1).then(a.0.cmp(&b.0)));
            (j, v)
        })
        .collect();
    let t_fits = t1.elapsed().as_secs_f64();
    // in order: the best family that has not joined another
    let mut host_of: Vec<Option<(usize, Join)>> = vec![None; fams.len()];
    for (j, v) in &fits {
        if let Some(&(h, f)) = v.iter().find(|x| host_of[x.0].is_none()) {
            host_of[*j] = Some((h, f));
        }
    }
    let joined: Vec<usize> = (0..fams.len()).filter(|&j| host_of[j].is_some()).collect();
    // each member against its new family's consensus
    let t2 = Instant::now();
    let moved: Vec<Vec<Member>> = joined
        .par_iter()
        .with_max_len(1)
        .map_init(new_sc, |sc, &j| {
            let (h, founder) = host_of[j].expect("joined");
            let hc = &fams[h].consensus;
            fams[j]
                .members
                .iter()
                .enumerate()
                .map(|(i, m)| {
                    let c = &inputs[m.input].fams[m.family].consensus;
                    // the multiple nearest its length, on the strand the
                    // founder was found on
                    let nearest = |sc: &mut (Vec<u32>, Vec<(u32, usize)>)| {
                        let (lo, hi) = (c.len().min(hc.len()), c.len().max(hc.len()));
                        let k = ((hi as f64 / lo as f64).round() as u32).max(2);
                        fold_on(c, hc, k, m.strand == founder.fold.strand, sc)
                    };
                    let f = if i == 0 {
                        founder.fold
                    } else if founder.arrays.is_some() {
                        nearest(sc)
                    } else {
                        fold_fit(c, hc, cp, sc).unwrap_or_else(|| nearest(sc))
                    };
                    Member { input: m.input, family: m.family, strand: f.strand, identity: f.identity(), cons_len: m.cons_len, multiple: f.multiple }
                })
                .collect()
        })
        .collect();
    let n_joined = joined.len();
    if timing {
        eprintln!(
            "compare: multiples: {n_pairs} candidate pairs in {t_cands:.2}s; fits in {t_fits:.2}s: {} by consensus ({:.2}s of threads), {} by arrays ({:.2}s); members in {:.2}s",
            n_cons[0].load(Relaxed),
            n_cons[1].load(Relaxed) as f64 * 1e-9,
            n_arrays[0].load(Relaxed),
            n_arrays[1].load(Relaxed) as f64 * 1e-9,
            t2.elapsed().as_secs_f64()
        );
    }
    let mut slots: Vec<Option<CrossFamily>> = fams.into_iter().map(Some).collect();
    for (j, ms) in joined.into_iter().zip(moved) {
        let (h, _) = host_of[j].expect("joined");
        slots[j] = None;
        let host = slots[h].as_mut().expect("a family that has not joined another");
        for m in &ms {
            for (g, n) in &inputs[m.input].fams[m.family].groups {
                host.groups[*g].add(&GroupCount { arrays: n.arrays, copies: m.multiple.copies(n.copies), bp: n.bp });
            }
        }
        host.members.extend(ms);
    }
    let mut keep: Vec<(usize, CrossFamily)> = slots.into_iter().enumerate().filter_map(|(i, f)| f.map(|f| (i, f))).collect();
    keep.sort_by(|a, b| b.1.total().bp.cmp(&a.1.total().bp).then(a.0.cmp(&b.0)));
    (keep.into_iter().map(|x| x.1).collect(), n_joined)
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

/// An array's copies on the shared consensus `cons`, its family's unit
/// being `mult` of it, the array on `strand` relative to it: its copies'
/// identities, and its monomers (track `track`) on `cons`'s positions.
///
/// At k times the consensus, the copies are aligned to the consensus
/// repeated k times and each monomer of that is cut into k, in sequence
/// order; pieces with no base (outside a partial copy, or a monomer the
/// copy lacks) are left out. At 1/k, the copies are joined k at a time,
/// starting at each of the first k copies in turn, and the joining whose
/// copies align to the consensus with the fewest edits is kept (ties to the
/// earliest start).
fn project_array(a: &Array, strand: bool, mult: Multiple, cons: &[u8], bases: &Packed, track: u32) -> (ArrayDivergence, MonomerSet) {
    match mult {
        Multiple::Times(k) if k > 1 => {
            let (d, p) = analyses::project(a, strand, &cons.repeat(k as usize), bases, false, true, track);
            (d, split_monomers(&p.expect("projected").0, cons.len(), k as usize))
        }
        Multiple::Part(k) if k > 1 => {
            let mut best: Option<(u64, ArrayDivergence, MonomerSet)> = None;
            for first in 0..(k as usize).min(a.copies.len().max(1)) {
                let joined = join_copies(a, k as usize, first);
                let (mut d, p) = analyses::project(&joined, strand, cons, bases, true, true, track);
                let cost: u64 = d.costs.iter().map(|&c| c as u64).sum();
                d.costs = Vec::new();
                if best.as_ref().is_none_or(|b| cost < b.0) {
                    best = Some((cost, d, p.expect("projected").0));
                }
            }
            let (_, d, s) = best.expect("one joining at least");
            (d, s)
        }
        _ => {
            let (d, p) = analyses::project(a, strand, cons, bases, false, true, track);
            (d, p.expect("projected").0)
        }
    }
}

/// Monomers on a consensus repeated `k` times cut into `k` monomers of
/// `l` positions each, in sequence order (from the last piece for a
/// monomer on the other strand); pieces with no base are left out.
fn split_monomers(set: &MonomerSet, l: usize, k: usize) -> MonomerSet {
    let mut out = MonomerSet::new(l);
    let mut syms = vec![UNKNOWN; l];
    for i in 0..set.len() {
        let strand = set.strand(i);
        for j in 0..k {
            let j = if strand { j } else { k - 1 - j };
            for (p, s) in syms.iter_mut().enumerate() {
                *s = set.symbol(i, j * l + p);
            }
            if syms.iter().any(|&s| s < 4) {
                out.push(&syms, set.track(i), strand);
            }
        }
    }
    out
}

/// Array `a` with its copies joined `k` at a time, the first group ending
/// before copy `first` (none when it is 0), and its consensus repeated `k`
/// times.
fn join_copies(a: &Array, k: usize, first: usize) -> Array {
    let mut copies = Vec::with_capacity(a.copies.len() / k + 2);
    let mut s = 0;
    let mut e = if first == 0 { k } else { first };
    while s < a.copies.len() {
        let e2 = e.min(a.copies.len());
        let g = &a.copies[s..e2];
        copies.push(MonomerCopy { start: g[0].start, end: g[g.len() - 1].end, cost: g.iter().map(|c| c.cost).sum() });
        s = e2;
        e = s + k;
    }
    Array { copies, consensus: a.consensus.repeat(k), ..a.clone() }
}

/// Aligns every copy of a family's arrays to its shared consensus.
fn project_family(fi: usize, f: &CrossFamily, inputs: &[Input], cp: &CompareParams) -> FamWork {
    // (group, input, seq, start, kept index, strand on the shared
    // consensus, its family's multiple)
    let mut arr: Vec<(usize, usize, usize, usize, usize, bool, Multiple)> = Vec::new();
    for m in &f.members {
        let inp = &inputs[m.input];
        for &k in &inp.by_fam[m.family] {
            let kp = &inp.kept[k as usize];
            arr.push((kp.group, m.input, kp.a.seq, kp.a.start, k as usize, kp.a.strand == m.strand, m.multiple));
        }
    }
    arr.sort_unstable();
    let per: Vec<(ArrayDivergence, MonomerSet)> = arr
        .par_iter()
        .enumerate()
        .map(|(t, x)| {
            let kp = &inputs[x.1].kept[x.4];
            project_array(&kp.a, x.5, x.6, &f.consensus, &kp.bases, t as u32)
        })
        .collect();
    let l = f.consensus.len();
    let mut set = MonomerSet::new(l);
    let mut mono = Vec::with_capacity(per.len());
    let mut divs = Vec::with_capacity(per.len());
    for (d, s) in per {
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
                multiple: x.6,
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
pub const MEMBERS_HEADER: &str = "#family\tinput\tinput_family\tstrand\tidentity\tcons_len\tmultiple";

/// One row per input family: the family across inputs it joined, its own
/// number in that input's run (`F…`, as `mmsat find` with the same
/// settings numbers it), its strand and identity to the founder, its
/// consensus length, and its unit against the founder's consensus (`1`,
/// `k` or `1/k`; [`Multiple`]).
pub fn write_members<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{MEMBERS_HEADER}")?;
    for (i, f) in c.families.iter().enumerate() {
        for m in &f.members {
            writeln!(
                w,
                "X{}\t{}\tF{}\t{}\t{:.4}\t{}\t{}",
                i + 1,
                c.inputs[m.input].name,
                m.family + 1,
                if m.strand { '+' } else { '-' },
                m.identity,
                m.cons_len,
                m.multiple.as_string()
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
pub const ARRAYS_HEADER: &str = "#family\tarray\tgroup\tinput\tseq\tstart\tend\tstrand\tcopies\tidentity\tfamily_identity\tfamily_identity_median\tcons_identity\tdetector\tmultiple";

/// One row per array of an analysed family, against the shared consensus.
pub fn write_arrays<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{ARRAYS_HEADER}")?;
    for (i, a) in c.arrays.iter().enumerate() {
        let inp = &c.inputs[a.input];
        writeln!(
            w,
            "X{}\tC{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}",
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
            a.detector.as_str(),
            a.multiple.as_string()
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

    #[test]
    fn multiples_fit_the_length_window_nearest_first() {
        let d = 0.15;
        assert_eq!(folds(342, 171, d), [2]);
        assert_eq!(folds(85, 171, d), [2]);
        assert_eq!(folds(2052, 171, d)[0], 12);
        // 7 and 8 monomers are within 15% of each other: both fit, the
        // nearer first
        assert_eq!(folds(1197, 171, d)[..2], [7, 8]);
        assert_eq!(folds(1368, 171, d)[..2], [8, 7]);
        assert!(folds(171, 171, d).is_empty() && folds(250, 171, d).is_empty());
        // a fraction's window is against the larger consensus
        assert_eq!(folds(57, 171, d), [3]);
        assert_eq!((Multiple::Times(12).as_string(), Multiple::Part(2).as_string(), Multiple::ONE.as_string()), ("12".into(), "1/2".into(), "1".into()));
        assert_eq!((Multiple::Times(12).copies(9), Multiple::Part(2).copies(7), Multiple::Part(3).copies(7)), (108, 4, 2));
    }

    /// A unit of k monomers aligned to the consensus repeated k times is
    /// cut into k monomers in sequence order: from the last piece on the
    /// other strand. Pieces with no base are left out.
    #[test]
    fn units_of_k_monomers_split_in_sequence_order() {
        let l = 5;
        let mut set = MonomerSet::new(3 * l);
        let unit: Vec<u8> = (0..3 * l).map(|p| (p / l) as u8).collect();
        // a partial first unit (its first piece unknown), then a whole one,
        // then one on the other strand with its middle piece deleted
        let mut first = unit.clone();
        first[..l].fill(UNKNOWN);
        set.push(&first, 0, true);
        set.push(&unit, 0, true);
        let mut other = unit.clone();
        other[l..2 * l].fill(DELETED);
        set.push(&other, 1, false);
        let s = split_monomers(&set, l, 3);
        let pieces: Vec<(u8, u32, bool)> = (0..s.len()).map(|i| (s.symbol(i, 0), s.track(i), s.strand(i))).collect();
        assert_eq!(pieces, [(1, 0, true), (2, 0, true), (0, 0, true), (1, 0, true), (2, 0, true), (2, 1, false), (0, 1, false)]);
    }

    /// Rotations of a repeated unit past the unit repeat the earlier ones:
    /// the search over the earlier ones finds what the full one finds.
    #[test]
    fn periodic_search_equals_the_full_circular_distance() {
        let mut g = Rng(0x9e71);
        let seq = |n: usize, g: &mut Rng| -> Vec<u8> { (0..n).map(|_| (g.next() % 4) as u8).collect() };
        let (mut s1, mut s2, mut s3, mut s4) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for t in 0..60 {
            let unit = seq(20 + (t % 7) * 9, &mut g);
            let k = 2 + t % 5;
            let b = unit.repeat(k);
            // a near b (some substitutions, rotated), or unrelated
            let mut a: Vec<u8> = if t % 3 == 2 { seq(b.len() + t % 11, &mut g) } else { b.iter().map(|&c| if g.next() % 6 == 5 { (g.next() % 4) as u8 } else { c }).collect() };
            let n = a.len();
            a.rotate_left(t % n);
            let ra: Vec<u8> = a.iter().rev().copied().collect();
            let (pa, pra) = (Profile::new(&a), Profile::new(&ra));
            for cap in [a.len() as u32, a.len() as u32 / 4] {
                let want = circular_distance_with(&pa, &pra, &b, cap, &mut s1, &mut s2);
                assert_eq!(circular_distance_periodic(&pa, &pra, &b, unit.len(), cap, &mut s3, &mut s4), want, "case {t}, cap {cap}");
            }
        }
    }

    /// An array of half a monomer reads as the monomer's consensus; a
    /// short repeat found inside a longer unit does not read as that unit,
    /// however long its array, and an array shorter than two of the
    /// longer's lengths is not read at all.
    #[test]
    fn a_fraction_reads_as_the_longer_consensus_only_over_two_lengths() {
        let mut g = Rng(0xf2ac);
        let mut seq = |n: usize| -> Vec<u8> { crate::seq::encode(&(0..n).map(|_| b"ACGT"[(g.next() % 4) as usize]).collect::<Vec<u8>>()) };
        let m = seq(171);
        let half = m[..85].to_vec();
        let (cost, len, strand) = fraction_by_arrays(&mut stretch(&m, 40), &half, &m, 0.7).expect("half of the monomer");
        assert_eq!((cost, len, strand), (0, STRETCH, true));
        let rc = revcomp(&m);
        assert!(!fraction_by_arrays(&mut stretch(&rc, 40), &half, &m, 0.7).expect("the other strand").2);
        // a 50 bp unit, six times inside a 900 bp unit
        let u = seq(50);
        let long = [seq(300), u.repeat(6), seq(300)].concat();
        assert_eq!(fraction_by_arrays(&mut stretch(&u, 30), &u, &long, 0.7), None, "1,500 bp, under two lengths");
        let mut s = stretch(&u, 100);
        assert_eq!(fraction_by_arrays(&mut s, &u, &long, 0.7), None, "5,000 bp read against the whole unit");
        assert_eq!(s.own, [(STRETCH, 0)]);
    }

    /// An array of `n` copies of `unit`, all kept.
    fn stretch(unit: &[u8], n: usize) -> Stretch {
        let b = unit.repeat(n);
        Stretch { len: b.len(), bases: b, strand: true, own: Vec::new() }
    }

    /// A family of half-monomer arrays and arrays of a related repeat of
    /// the same length (as on clover, where a 169 bp family held both
    /// halves of a 347 bp satellite's arrays and arrays of a repeat 25%
    /// from them) goes with what most of its bases are; arrays too short
    /// to read do not count.
    #[test]
    fn a_fraction_goes_with_most_of_its_arrays() {
        let mut g = Rng(0x5a7e);
        let base = |g: &mut Rng| b"ACGT"[(g.next() % 4) as usize];
        let m: Vec<u8> = crate::seq::encode(&(0..171).map(|_| base(&mut g)).collect::<Vec<u8>>());
        let half = m[..85].to_vec();
        // the related repeat: a quarter of the half's positions changed
        let other: Vec<u8> = half.iter().map(|&b| if g.next() % 4 == 3 { (b + 1 + (g.next() % 3) as u8) % 4 } else { b }).collect();
        let vote = |ss: &mut Vec<Stretch>| fraction_by_vote(ss, &half, &m, 0.7);
        let (cost, len, strand) = vote(&mut vec![stretch(&m, 40)]).expect("monomer arrays alone");
        assert_eq!((cost, len, strand), (0, STRETCH, true));
        assert!(vote(&mut vec![stretch(&other, 80)]).is_none(), "the related repeat alone");
        // 6,840 bp of the monomer against 5,100 and against 8,500 of the other
        assert!(vote(&mut vec![stretch(&m, 40), stretch(&other, 60)]).is_some());
        let mut ss = vec![stretch(&other, 100), stretch(&m, 40)];
        assert!(vote(&mut ss).is_none());
        // settled on the first array: the second is not read
        assert!(ss[1].own.is_empty() && !ss[0].own.is_empty());
        // too short to read (under two lengths of the monomer): not counted
        assert!(vote(&mut vec![stretch(&m, 40), stretch(&other, 3), stretch(&other, 2)]).is_some());
        assert!(vote(&mut vec![stretch(&other, 3)]).is_none());
    }

    #[test]
    fn copies_join_k_at_a_time_from_a_phase() {
        let mut a = test_array();
        a.copies = (0..5).map(|i| MonomerCopy { start: 10 * i, end: 10 * i + 10, cost: 1 }).collect();
        let spans = |a: &Array| a.copies.iter().map(|c| (c.start, c.end)).collect::<Vec<_>>();
        let j0 = join_copies(&a, 2, 0);
        assert_eq!(spans(&j0), [(0, 20), (20, 40), (40, 50)]);
        assert_eq!(j0.consensus.len(), 2 * a.consensus.len());
        assert_eq!(spans(&join_copies(&a, 2, 1)), [(0, 10), (10, 30), (30, 50)]);
        assert_eq!(spans(&join_copies(&a, 3, 2)), [(0, 20), (20, 50)]);
    }

    /// An array from `find` on a random 171 bp monomer's array.
    fn test_array() -> Array {
        let mut g = Rng(0x7e57);
        let m: Vec<u8> = (0..171).map(|_| b"ACGT"[(g.next() % 4) as usize]).collect();
        let mut s: Vec<u8> = (0..2000).map(|_| b"ACGT"[(g.next() % 4) as usize]).collect();
        for _ in 0..20 {
            s.extend(&m);
        }
        s.extend((0..2000).map(|_| b"ACGT"[(g.next() % 4) as usize]));
        crate::find_arrays(&[Sequence::from_ascii("t", &s)], &Params::default()).arrays.remove(0)
    }

    /// A family called at half its monomer (as `find` calls an array
    /// whose monomers have halves alike enough) joins the monomer's family
    /// by its arrays, which read as the monomer's consensus, and its copies
    /// are joined two at a time, in the phase that pairs each copy with its
    /// own other half.
    #[test]
    fn a_family_at_half_the_monomer_joins_by_its_arrays() {
        let mut g = Rng(0x4a1f);
        let seq = |g: &mut Rng, n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[(g.next() % 4) as usize]).collect() };
        let m = seq(&mut g, 171);
        let near = |g: &mut Rng, s: &[u8], pct: u64| -> Vec<u8> {
            s.iter().map(|&b| if g.next() % 100 < pct { b"ACGT"[(g.next() % 4) as usize] } else { b }).collect()
        };
        let chrom = |g: &mut Rng, n: usize| -> Vec<u8> {
            let v = near(g, &m, 3);
            let mut s = seq(g, 3000);
            for _ in 0..n {
                let c = near(g, &v, 2);
                s.extend(c);
            }
            s.extend(seq(g, 3000));
            s
        };
        // `recut`: the array recut too; else it keeps its monomer unit, an
        // array of another unit in a family of half that length
        let run = |g: &mut Rng, cp: CompareParams, recut: bool| {
            let mut c = Comparer::new(Params::default(), cp);
            for name in ["A", "B"] {
                let seqs: Vec<Sequence> = (0..3).map(|i| Sequence::from_ascii(format!("{name}{i}"), &chrom(g, 60))).collect();
                c.add_sequences(name, &seqs, |_| Some(name.to_string()));
            }
            // a third input, in group B: one array, which `find` called at
            // the monomer, recut as at half of it
            c.add_sequences("C", &[Sequence::from_ascii("C0", &chrom(g, 80))], |_| Some("B".to_string()));
            let inp = c.inputs.last_mut().expect("C");
            assert_eq!(inp.kept.len(), 1);
            let a = &mut inp.kept[0].a;
            if recut {
                a.consensus.truncate(a.consensus.len() / 2);
                a.copies = a
                    .copies
                    .iter()
                    .flat_map(|x| {
                        let mid = x.start + (x.end - x.start) / 2;
                        [MonomerCopy { start: x.start, end: mid, cost: x.cost / 2 }, MonomerCopy { start: mid, end: x.end, cost: x.cost - x.cost / 2 }]
                    })
                    .collect();
            }
            let f = &mut inp.fams[a.family];
            f.consensus.truncate(f.consensus.len() / 2);
            for x in f.groups.iter_mut() {
                x.1.copies *= 2;
            }
            c.finish()
        };
        let cp = CompareParams { exchange: None, ..CompareParams::default() };
        let r = run(&mut Rng(0x4a1f), cp.clone(), true);
        let x = &r.families[0];
        assert!((165..=177).contains(&x.consensus.len()), "{}", x.consensus.len());
        let half = x.members.iter().find(|m| r.inputs[m.input].name == "C").expect("C's family joined");
        assert_eq!(half.multiple, Multiple::Part(2), "{half:?}");
        let arr = r.arrays.iter().find(|a| a.family == 0 && a.input == 2).expect("C's array, analysed");
        assert!(arr.multiple == Multiple::Part(2) && arr.family_identity > 0.9, "{arr:?}");
        // one monomer a monomer's length (80 copies, the first and last
        // partial)
        let b = r.group_stats.iter().find(|s| s.family == 0 && r.groups[s.group] == "B").expect("B");
        let want: f64 = r.arrays.iter().filter(|a| a.family == 0 && a.group == b.group).map(|a| (a.end - a.start) as f64 / x.consensus.len() as f64).sum();
        assert!((b.monomers as f64 - want).abs() <= 1.5 * b.arrays as f64, "{} {want}", b.monomers);
        // counts: arrays and bases as they are, copies in monomers
        let c_bp = r.arrays.iter().filter(|a| a.input == 2).map(|a| a.end - a.start).sum::<usize>();
        let alone = run(&mut Rng(0x4a1f), CompareParams { multiples: false, ..cp.clone() }, true);
        let y = alone.families.iter().find(|f| f.members.iter().any(|m| alone.inputs[m.input].name == "C")).expect("C's family");
        assert_eq!((y.members.len(), y.total().bp), (1, c_bp));
        assert_eq!(x.total().bp, alone.families[0].total().bp + c_bp);
        assert_eq!(x.total().copies, alone.families[0].total().copies + Multiple::Part(2).copies(y.total().copies));
        // an array of another unit is not read: on clover, a 3.7 kb array
        // of a 171 bp family read as a 379 bp consensus at 0.71 and as its
        // own at 0.58, while the family's other arrays read as their own
        let other = run(&mut Rng(0x4a1f), cp, false);
        let c = other.families.iter().find(|f| f.members.iter().any(|m| other.inputs[m.input].name == "C")).expect("C's family");
        assert_eq!(c.members.len(), 1, "{:?}", c.members);
        assert!(other.families[0].members.iter().all(|m| m.multiple == Multiple::ONE));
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
