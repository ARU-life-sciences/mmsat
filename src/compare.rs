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
//! **Support** ([`PairStats::support`]). The independent units are the
//! sequences, not the monomers (copies of one array are near-clones). Each
//! of [`CompareParams::replicates`] bootstrap replicates (200) draws every
//! group's sequences again, as many as it has, with replacement, and calls
//! the pair again; `support` is the share of replicates giving the pair's
//! call, `alt_call` the call given most often otherwise. Replicates reuse
//! the nearest relatives found once: for each sampled monomer, its fewest
//! differences to each sequence of the family, nearest first (counted in
//! full for a group's eight nearest sequences so far; a further one only
//! when a replicate drew none of the nearer, about 1 in 3,000). In a
//! replicate, a sampled monomer whose sequence was drawn counts as many
//! times as it was drawn, its nearest relative at home is on the nearest
//! other sequence drawn and in the other group on the nearest sequence
//! drawn; a sequence drawn twice is one sequence (its copy is not *another*
//! sequence, which would give every monomer on it a relative at 0
//! differences). That equals finding the nearest relatives again among the
//! sequences drawn, keeping each sequence's sampled monomers instead of
//! sampling again, for a walk down a short list per monomer and replicate
//! (a sequence is left out of a replicate about 37% of the time) instead
//! of a pass over the family. Eligible monomers, for `few`, are counted
//! with the draws too, so a replicate that draws one sequence of a group
//! only (half of the replicates for a group of two sequences, 1 in 9 for
//! three, 1 in 64 for four) calls `few`. Draws are seeded
//! ([`CompareParams::seed`] and the family's index) and the same on any
//! thread count. Without replicates each group's nearest relative is found
//! in one pass over the group, as before.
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
    /// Bootstrap replicates for the support of each pair's call: each
    /// draws every group's sequences again, with replacement, and calls the
    /// pair again ([module notes](self); default 200, 0 turns it off).
    pub replicates: usize,
    /// Seed of the replicates' draws (default 1); with the family's index
    /// it fixes each family's draws, whatever the threads.
    pub seed: u64,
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
            replicates: 200,
            seed: 1,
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
    /// The share of bootstrap replicates ([`CompareParams::replicates`])
    /// giving `call`; NaN without replicates.
    pub support: f64,
    /// The call most replicates gave other than `call` (ties to the first
    /// in [`Call`]'s order); None when every replicate gave `call`, or
    /// without replicates.
    pub alt_call: Option<Call>,
    /// The share of replicates giving `alt_call` (0 when there is none);
    /// NaN without replicates.
    pub alt_support: f64,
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

/// Families sharing a block are matched on all threads; whether a k-mer's
/// posting list is too long to follow is decided as the block starts.
const BLOCK: usize = 256;
/// Candidate founders aligned per family.
const MAX_CAND: usize = 32;
/// Longest k-mer posting list followed.
const MAX_POST: usize = 5_000;
/// Fits a family may have, ahead of founding, on the families earlier in
/// its block that look like founding one ([`place`]).
const SPEC_FITS: usize = 4;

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

/// Whether a query of length `lq` may match a founder of length `lr`.
fn in_window(lq: usize, lr: usize, cp: &CompareParams) -> bool {
    lq.abs_diff(lr) as f64 <= cp.max_len_diff * lr as f64 + 1e-9
}

/// A family consensus prepared for matching.
struct Query {
    len: usize,
    k: usize,
    kf: Vec<u32>,
    kr: Vec<u32>,
    /// the consensus, its reverse, its reverse complement and that reversed
    pf: Pat,
    prf: Pat,
    pr: Pat,
    prr: Pat,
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
            pf: Pat::new(c),
            prf: Pat::new(&rev(c)),
            pr: Pat::new(&rc),
            prr: Pat::new(&rev(&rc)),
        }
    }
}

/// A founder: its consensus and k-mers for the tables it is in.
#[derive(Default)]
struct Rep {
    cons: Vec<u8>,
    /// (k, sorted k-mers)
    kmers: Vec<(usize, Vec<u32>)>,
}

impl Rep {
    fn new(cons: &[u8], cp: &CompareParams) -> Self {
        Self { kmers: rep_kmers(cons, cp), cons: cons.to_vec() }
    }
}

/// A pattern for bit-parallel unit-cost alignment (Myers 1999, in
/// Hyyrö's blocks of 64 rows) with Ukkonen's cut-off, as
/// [`crate::align::search_within`] has it: when only costs up to k matter,
/// each column works out the blocks down to the one holding the last row
/// within k (it moves down at most one row a column), and the rows below
/// stand in as rising by one a row. A cell within k comes out exact (the
/// path to it only crosses cells within k), any other above k. Anchored,
/// the blocks whose rows all lie more than k above the diagonal are
/// dropped too (a cell there costs at least its distance from the
/// diagonal, more as the columns go on), and the block below them reads
/// the row above as rising by one a column: no lower than it is, so again
/// a cell within k comes out exact.
struct Pat {
    m: usize,
    w: usize,
    /// match bits by code, A, C, G, T, then N (none)
    peq: Vec<u64>,
    high: u64,
}

impl Pat {
    fn new(p: &[u8]) -> Self {
        let m = p.len();
        let w = m.div_ceil(64).max(1);
        let mut peq = vec![0u64; 5 * w];
        for (i, &c) in p.iter().enumerate() {
            if c < 4 {
                peq[c as usize * w + i / 64] |= 1u64 << (i % 64);
            }
        }
        let high = if m == 0 { 1 } else { 1u64 << ((m - 1) % 64) };
        Self { m, w, peq, high }
    }

    /// All of the pattern against `text`, from its start (`anchored`) or
    /// from anywhere: `each(j, cost)` for each end j (0-based) in turn, the
    /// least cost when at most `k`, otherwise None; stops when `each`
    /// returns false, or when anchored and every row is above k (no later
    /// cell can come back within k).
    fn scan(&self, text: &[u8], k: u32, anchored: bool, cols: &mut Cols, mut each: impl FnMut(usize, Option<u32>) -> bool) {
        let (m, w) = (self.m, self.w);
        if m == 0 {
            for j in 0..text.len() {
                let c = if anchored { j as u32 + 1 } else { 0 };
                if !each(j, (c <= k).then_some(c)) {
                    return;
                }
            }
            return;
        }
        let rows = |b: usize| if b + 1 == w { m - 64 * b } else { 64 };
        let k = k as i64;
        let Cols { pv, mv, score } = cols;
        pv.clear();
        pv.resize(w, !0);
        mv.clear();
        mv.resize(w, 0);
        // the cost at each block's last row (column 0: the row's index)
        score.clear();
        score.extend((0..w).map(|b| (64 * b + rows(b)) as i64));
        // the blocks computed, from x to the one holding row min(k, m)
        let (mut x, mut y) = (0, ((k.min(m as i64).max(1) - 1) / 64) as usize);
        let hin0 = i32::from(anchored);
        for (j, &c) in text.iter().enumerate() {
            // the last row within k may move into the next block
            if y + 1 < w && score[y] <= k {
                y += 1;
                pv[y] = !0;
                mv[y] = 0;
                score[y] = score[y - 1] + rows(y) as i64;
            }
            let eq = &self.peq[c.min(4) as usize * w..];
            let mut hin = hin0;
            for b in x..=y {
                let e = eq[b];
                let (p, mm) = (pv[b], mv[b]);
                let xv = e | mm;
                let eh = if hin < 0 { e | 1 } else { e };
                let xh = ((eh & p).wrapping_add(p) ^ p) | eh;
                let mut ph = mm | !(xh | p);
                let mut mh = p & xh;
                let top = if b + 1 == w { self.high } else { 1u64 << 63 };
                let hout = if ph & top != 0 {
                    1
                } else if mh & top != 0 {
                    -1
                } else {
                    0
                };
                ph <<= 1;
                mh <<= 1;
                if hin > 0 {
                    ph |= 1;
                } else if hin < 0 {
                    mh |= 1;
                }
                pv[b] = mh | !(xv | ph);
                mv[b] = ph & xv;
                score[b] += hout as i64;
                hin = hout;
            }
            // drop the last block while all its rows are above k
            while y > x && score[y] - (rows(y) as i64 - 1) > k {
                y -= 1;
            }
            let cost = (y + 1 == w && score[y] <= k).then_some(score[y] as u32);
            if !each(j, cost) || (anchored && y == x && score[y] - (rows(y) as i64 - 1) > k) {
                return;
            }
            // anchored, drop the first block while its last row is more
            // than k above the diagonal of the next column
            while anchored && x < y && (64 * x + 64) as i64 + k < j as i64 + 1 {
                x += 1;
            }
        }
    }
}

/// Scratch for [`Pat::scan`] and [`circ_cost`].
#[derive(Default)]
struct Cols {
    pv: Vec<u64>,
    mv: Vec<u64>,
    score: Vec<i64>,
}

/// Scratch for [`fit`].
#[derive(Default)]
struct Scratch {
    cols: Cols,
    bb: Vec<u8>,
    rb: Vec<u8>,
    cand: Vec<(u32, usize)>,
    ends: Vec<u32>,
    near: Vec<u32>,
}

/// Least circular edit distance of `a` to `b` (`pa`, `pra`: `a` and its
/// reverse), min over rotations r of edit(a, rotate(b, r)), when at most
/// `k`: as [`crate::templates::circular_distance`] gives it, which also
/// finds the least such r. As there, a scan of the reversed `a` over the reversed doubled
/// `b` bounds every rotation from below (the least cost of `a` against
/// any stretch starting there), and rotations are aligned in order of
/// bound while it is under the best cost; here, when more than two
/// rotations are left, a scan of `a` over the doubled `b` bounds them from
/// the other end too (the least cost against any stretch ending where the
/// rotation ends), every scan stops at k or the best cost found so far
/// (plus some slack), and a rotation's cost also bounds its neighbours'.
fn circ_cost(pa: &Pat, pra: &Pat, b: &[u8], k: u32, sc: &mut Scratch) -> Option<u32> {
    let (la, l) = (pa.m, b.len());
    if l == 0 {
        return (la as u32 <= k).then_some(la as u32);
    }
    let floor = la.abs_diff(l) as u32;
    if floor > k {
        return None;
    }
    let Scratch { cols, bb, rb, cand, ends, near } = sc;
    // bb = b + b[..l-1]: every rotation is bb[r..r + l]
    bb.clear();
    bb.extend_from_slice(b);
    bb.extend_from_slice(&b[..l - 1]);
    rb.clear();
    rb.extend(bb.iter().rev());
    // the bound of rotation r: the cost at reversed end n - r
    let n = bb.len();
    cand.clear();
    pra.scan(rb, k, false, cols, |j, c| {
        if let Some(c) = c
            && j + 1 >= l
        {
            cand.push((c.max(floor), n - 1 - j));
        }
        true
    });
    if cand.len() > 2 {
        // a bound from the other end too: the cost of a to any piece of bb
        // that ends where rotation r ends
        ends.clear();
        ends.resize(l, u32::MAX);
        pa.scan(bb, k, false, cols, |j, c| {
            if let Some(c) = c
                && j + 1 >= l
            {
                ends[j + 1 - l] = c;
            }
            true
        });
        cand.retain_mut(|(lb, r)| {
            *lb = (*lb).max(ends[*r]);
            *lb <= k
        });
    }
    cand.sort_unstable();
    let global = |r: usize, t: u32, cols: &mut Cols| -> Option<u32> {
        let mut cost = None;
        pa.scan(&bb[r..r + l], t, true, cols, |j, c| {
            if j + 1 == l {
                cost = c;
            }
            true
        });
        cost
    };
    // Rotating by one step changes the cost by at most 2 (a base deleted
    // at one end and inserted at the other), so a rotation's cost v bounds
    // those d steps away from below by v - 2d. Each rotation is aligned up
    // to the cost that matters plus some slack, so that when its cost is
    // well above that, it rules out its neighbours too.
    let slack = |t: u32| (t / 8).clamp(32, 256);
    // the cost of rotation r: exact when at most u, else u + 1
    let cost_of = |r: usize, u: u32, cols: &mut Cols| global(r, u, cols).unwrap_or(u + 1);
    near.clear();
    near.resize(l, 0);
    let mut best: Option<u32> = None;
    for (i, &(lb, r)) in cand.iter().enumerate() {
        if best.is_some_and(|c| lb >= c) {
            break;
        }
        // the costs that matter: up to t
        let t = best.map_or(k, |c| c - 1);
        if near[r] > t {
            continue;
        }
        if i >= 2 && cand.len() - i > 8 && la * l >= 1 << 20 {
            // many long rotations left (repeats within the consensus): on
            // all threads, each up to the best cost found by any
            use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
            let bound = AtomicU32::new(best.unwrap_or(u32::MAX));
            let near: Vec<AtomicU32> = near.iter().map(|&x| AtomicU32::new(x)).collect();
            cand[i..].par_iter().with_max_len(1).for_each_init(Cols::default, |cols, &(lb, r)| {
                let cur = bound.load(Relaxed);
                if cur != u32::MAX && lb >= cur {
                    return;
                }
                let t = if cur == u32::MAX { k } else { cur - 1 };
                if near[r].load(Relaxed) > t {
                    return;
                }
                let v = cost_of(r, t + slack(t), cols);
                if v <= t {
                    bound.fetch_min(v, Relaxed);
                }
                for d in 1..=l / 2 {
                    let x = v.saturating_sub(2 * d as u32);
                    if x <= t {
                        break;
                    }
                    near[(r + d) % l].fetch_max(x, Relaxed);
                    near[(r + l - d) % l].fetch_max(x, Relaxed);
                }
            });
            let b = bound.into_inner();
            return (b != u32::MAX).then_some(b);
        }
        let v = cost_of(r, t + slack(t), cols);
        if v <= t {
            best = Some(v);
        }
        for d in 1..=l / 2 {
            let x = v.saturating_sub(2 * d as u32);
            if x <= t {
                break;
            }
            near[(r + d) % l] = near[(r + d) % l].max(x);
            near[(r + l - d) % l] = near[(r + l - d) % l].max(x);
        }
    }
    best
}

/// A query's best fit so far: (cost, longer length).
type Best = Option<(u32, usize)>;

/// Identity and strand of the best match of query `q` to founder `r`, at
/// or above the threshold and within the length window; with `best`, only
/// when it ties or beats that. The strand that shares more k-mers is
/// aligned first (`fwd_first`), and bounds the other.
fn fit(q: &Query, r: &[u8], cp: &CompareParams, sc: &mut Scratch, best: Best, fwd_first: bool) -> Option<(f64, bool)> {
    let (lq, lr) = (q.len, r.len());
    if lr == 0 || lq.abs_diff(lr) as f64 > cp.max_len_diff * lr as f64 + 1e-9 {
        return None;
    }
    #[cfg(test)]
    let t0 = Instant::now();
    let out = fit_in_window(q, r, cp, sc, best, fwd_first);
    #[cfg(test)]
    tests::fit_cost(lq.max(lr), out.is_some(), t0.elapsed());
    out
}

fn fit_in_window(q: &Query, r: &[u8], cp: &CompareParams, sc: &mut Scratch, best: Best, fwd_first: bool) -> Option<(f64, bool)> {
    let (lq, lr) = (q.len, r.len());
    let mut k = max_cost(lq, lr, cp.min_identity)?;
    // cost / longer length <= bc / bl
    if let Some((bc, bl)) = best {
        k = k.min((bc as u64 * lq.max(lr) as u64 / bl as u64) as u32);
    }
    // the reverse strand only when strictly better: worked out up to one
    // less than the forward strand's cost, or the forward strand up to the
    // reverse strand's
    let (f, b) = if fwd_first {
        let f = circ_cost(&q.pf, &q.prf, r, k, sc);
        let b = match f {
            Some(0) => None,
            Some(c) => circ_cost(&q.pr, &q.prr, r, c - 1, sc),
            None => circ_cost(&q.pr, &q.prr, r, k, sc),
        };
        (f, b)
    } else {
        let b = circ_cost(&q.pr, &q.prr, r, k, sc);
        (circ_cost(&q.pf, &q.prf, r, b.unwrap_or(k), sc), b)
    };
    let (cost, strand) = match (f, b) {
        (Some(cf), Some(cb)) if cb < cf => (cb, false),
        (Some(cf), _) => (cf, true),
        (None, Some(cb)) => (cb, false),
        (None, None) => return None,
    };
    Some((1.0 - cost as f64 / lq.max(lr) as f64, strand))
}

/// Founders' k-mer posting lists, by k.
struct Index {
    p6: Vec<Vec<u32>>,
    p8: Vec<Vec<u32>>,
    p10: crate::fx::FxHashMap<u32, Vec<u32>>,
    /// longest list followed
    max_post: usize,
}

impl Index {
    fn new(max_post: usize) -> Self {
        Self { p6: vec![Vec::new(); 1 << 12], p8: vec![Vec::new(); 1 << 16], p10: Default::default(), max_post }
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

/// A fit: identity and strand, or None (below the threshold, or worse than
/// a fit before it among the candidates).
type Fit = Option<(f64, bool)>;

/// A candidate: (shared k-mers, founder, fit when worked out, whether the
/// forward strand shares at least as many k-mers as the reverse).
type Cand = (u32, usize, Option<Fit>, bool);

fn cand_order(a: &Cand, b: &Cand) -> std::cmp::Ordering {
    b.0.cmp(&a.0).then(a.1.cmp(&b.1))
}

/// Shared k-mers counted per strand, for [`count_cands`]: forward in the
/// low half of each count, reverse in the high half.
#[derive(Default)]
struct Counter {
    n: Vec<u64>,
    touched: Vec<u32>,
}

/// What a hit adds to a [`Counter`]'s count, by strand.
const FWD: u64 = 1;
const REV: u64 = 1 << 32;

impl Counter {
    fn reserve(&mut self, n: usize) {
        if self.n.len() < n {
            self.n.resize(n, 0);
        }
    }

    fn hit(&mut self, r: u32, add: u64) {
        let c = &mut self.n[r as usize];
        if *c == 0 {
            self.touched.push(r);
        }
        *c += add;
    }

    /// (most shared on either strand, index, whether the forward strand
    /// shares at least as many) of each one hit, cleared.
    fn drain(&mut self) -> Vec<(u32, usize, bool)> {
        let out = self
            .touched
            .iter()
            .map(|&r| {
                let r = r as usize;
                let c = std::mem::take(&mut self.n[r]);
                let (f, b) = (c as u32, (c >> 32) as u32);
                (f.max(b), r, f >= b)
            })
            .collect();
        self.touched.clear();
        out
    }
}

/// An earlier member of a family's block that it shares enough k-mers
/// with: (shared, member, whether the forward strand shares at least as
/// many as the reverse).
type Share = (u32, u32, bool);

/// A block's members as founders: their k-mers by table, (k, sorted
/// (k-mer, member)).
fn block_tables(brs: &[Rep]) -> Vec<(usize, Vec<(u32, u32)>)> {
    [6, 8, 10]
        .into_iter()
        .map(|k| {
            let mut t: Vec<(u32, u32)> = brs
                .iter()
                .enumerate()
                .flat_map(|(i, rep)| rep.kmers.iter().filter(|x| x.0 == k).flat_map(move |x| x.1.iter().map(move |&y| (y, i as u32))))
                .collect();
            t.par_sort_unstable();
            (k, t)
        })
        .collect()
}

/// Candidates of query `q`, member `pos` of its block, when the block
/// starts: among the founders in the index, the most sharing (on either
/// strand; lists longer than the index's `max_post` skipped) within reach,
/// at most [`MAX_CAND`] in candidate order; and (shared, member) of the
/// earlier members of its block within reach, counted as a founder not yet
/// in the index would be (lists crowded in the index skipped, as there).
fn count_cands(
    q: &Query,
    pos: usize,
    (reps, brs): (&[Rep], &[Rep]),
    index: &Index,
    tables: &[(usize, Vec<(u32, u32)>)],
    cp: &CompareParams,
    (cn, cb): (&mut Counter, &mut Counter),
) -> (Vec<Cand>, Vec<Share>) {
    cn.reserve(reps.len());
    cb.reserve(pos);
    let table = tables.iter().find(|t| t.0 == q.k).map(|t| &t.1);
    for (add, km) in [(FWD, &q.kf), (REV, &q.kr)] {
        for &x in km.iter() {
            if let Some(v) = index.list(q.k, x) {
                if v.len() > index.max_post {
                    continue;
                }
                for &r in v {
                    cn.hit(r, add);
                }
            }
            if let Some(t) = table {
                let s = t.partition_point(|e| e.0 < x);
                for &(y, i) in &t[s..] {
                    if y != x || i as usize >= pos {
                        break;
                    }
                    cb.hit(i, add);
                }
            }
        }
    }
    let within = |n: u32, l: usize| in_window(q.len, l, cp) && n >= kmer_floor(q.len, l, q.k);
    let mut old: Vec<Cand> = cn.drain().into_iter().filter(|&(n, r, _)| within(n, reps[r].cons.len())).map(|(n, r, f)| (n, r, None, f)).collect();
    old.sort_unstable_by(cand_order);
    old.truncate(MAX_CAND);
    let mut share: Vec<Share> = cb.drain().into_iter().filter(|&(n, i, _)| within(n, brs[i].cons.len())).map(|(n, i, f)| (n, i as u32, f)).collect();
    share.sort_unstable_by_key(|x| x.1);
    (old, share)
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::new(Scratch::default());
}

/// [`fit`] with this thread's scratch.
fn fit_here(q: &Query, r: &[u8], cp: &CompareParams, best: Best, fwd_first: bool) -> Fit {
    // taken out while in use: a fit may run others on this thread while
    // it waits for its own rotations
    let mut sc = SCRATCH.take();
    let f = fit(q, r, cp, &mut sc, best, fwd_first);
    SCRATCH.set(sc);
    f
}

/// Works out the fits of `cands` (in candidate order, none known yet): the
/// first, then the others on all threads, each only as far as it could tie
/// or beat the first's. Candidates are only ever dropped from the end, with
/// every one after them, so one that cannot tie a fit before it is never
/// chosen.
fn fit_cands(q: &Query, cands: &mut [Cand], reps: &[Rep], cp: &CompareParams) {
    let Some((first, rest)) = cands.split_first_mut() else { return };
    let r = &reps[first.1].cons;
    first.2 = Some(fit_here(q, r, cp, None, first.3));
    let best = better(None, first.2, q.len, r.len());
    rest.par_iter_mut().with_max_len(1).for_each(|c| c.2 = Some(fit_here(q, &reps[c.1].cons, cp, best, c.3)));
}

/// `best` updated with a candidate's fit (`l`: the candidate's length).
fn better(best: Best, f: Option<Fit>, lq: usize, l: usize) -> Best {
    let Some(Some((identity, _))) = f else { return best };
    let ml = lq.max(l);
    let cost = ((1.0 - identity) * ml as f64).round() as u32;
    if best.is_none_or(|(bc, bl)| cost as u64 * (bl as u64) < bc as u64 * ml as u64) { Some((cost, ml)) } else { best }
}

/// The best fit among candidates: highest identity, ties to the earlier
/// founder.
fn best_of(cands: &[Cand]) -> Option<(usize, f64, bool)> {
    cands
        .iter()
        .filter_map(|c| c.2.flatten().map(|(id, st)| (c.1, id, st)))
        .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
}

/// Where a family goes: None founds a new founder (numbered in founding
/// order), Some((founder, identity, strand)) joins one.
type Placed = Option<(usize, f64, bool)>;

/// Counts and times of [`place`], for the timing line.
#[derive(Default, Debug)]
struct PlaceStats {
    blocks: usize,
    founders: usize,
    /// fits on the founders before each block
    fits: usize,
    /// fits ahead of founding, and those the order used
    ahead: usize,
    ahead_used: usize,
    /// fits worked out in order (on all threads), in how many rounds
    late: usize,
    rounds: usize,
    t_cands: f64,
    t_ahead: f64,
    t_order: f64,
}

/// Places the families with consensuses `cons` (largest first) by the
/// rule in the module notes: each family's candidates are the founders
/// before it sharing the most k-mers, at most [`MAX_CAND`]; it joins the
/// one it fits best, or founds one. The families go in blocks of `block`.
/// On all threads, each one's candidates among the founders before its
/// block are counted and fitted, and how many k-mers it shares with each
/// earlier member of its block. A family with no fit on the founders
/// before its block may found one, unless an earlier member founds one that
/// takes it: the later members that would have such a family among their
/// candidates are fitted to it ahead of founding, at most [`SPEC_FITS`]
/// each and only to members that look like founding (not sharing half
/// their k-mers with an earlier one that does, so the copies of one new
/// family in a block are fitted to the first, not to each other). Then
/// the block is taken in order; a fit not worked out ahead is worked out
/// when needed, with those of every later member of the block on the
/// founders so far, on all threads. Every fit depends only on the two
/// consensuses, and each fit not worked out (or cut short by a better fit)
/// is on a candidate that a fit before it in the final list beats, so the
/// result is the same as taking the families one at a time.
fn place(cons: &[&[u8]], cp: &CompareParams, block: usize, max_post: usize) -> (Vec<Placed>, PlaceStats) {
    let mut st = PlaceStats::default();
    let mut reps: Vec<Rep> = Vec::new();
    let mut index = Index::new(max_post);
    let mut out: Vec<Placed> = Vec::with_capacity(cons.len());
    for blk in cons.chunks(block.max(1)) {
        st.blocks += 1;
        let (nr0, m) = (reps.len(), blk.len());
        let t0 = Instant::now();
        // each member as a query and as a founder
        let (qs, mut brs): (Vec<Query>, Vec<Rep>) = blk.par_iter().with_max_len(1).map(|c| (Query::new(c), Rep::new(c, cp))).unzip();
        let tables = block_tables(&brs);
        // candidates among the founders so far, with their fits, and the
        // earlier members sharing enough
        let pre: Vec<(Vec<Cand>, Vec<Share>)> = (0..m)
            .into_par_iter()
            .with_max_len(1)
            .map_init(
                || (Counter::default(), Counter::default()),
                |(cn, cb), j| {
                    let (mut old, share) = count_cands(&qs[j], j, (&reps, &brs), &index, &tables, cp, (cn, cb));
                    fit_cands(&qs[j], &mut old, &reps, cp);
                    (old, share)
                },
            )
            .collect();
        st.fits += pre.iter().map(|x| x.0.len()).sum::<usize>();
        let t1 = Instant::now();
        st.t_cands += (t1 - t0).as_secs_f64();
        // the members that look like founding: no fit on the founders so
        // far, and not sharing half their k-mers with an earlier such
        let mut looks = vec![false; m];
        for j in 0..m {
            let (old, share) = &pre[j];
            let half = qs[j].kf.len().max(qs[j].kr.len()) as u32;
            looks[j] = !old.iter().any(|c| matches!(c.2, Some(Some(_)))) && !share.iter().any(|&(n, i, _)| looks[i as usize] && 2 * n >= half);
        }
        // candidate lengths by founder number, members of the block
        // numbered from nr0 on
        let blen: Vec<usize> = brs.iter().map(|x| x.cons.len()).collect();
        let len_of = |r: usize, reps: &[Rep]| if r < nr0 { reps[r].cons.len() } else { blen[r - nr0] };
        // fits ahead: (member, earlier member, bound from the fits on the
        // founders before it among the candidates, strand first)
        let mut jobs: Vec<(usize, usize, Best, bool)> = Vec::new();
        for j in 0..m {
            let (old, share) = &pre[j];
            let mut list: Vec<Cand> = old.clone();
            list.extend(share.iter().filter(|x| looks[x.1 as usize]).map(|&(n, i, f)| (n, nr0 + i as usize, None, f)));
            list.sort_by(cand_order);
            list.truncate(MAX_CAND);
            let mut best: Best = None;
            let mut taken = 0;
            for c in &list {
                if c.2.is_none() {
                    if taken < SPEC_FITS {
                        jobs.push((j, c.1 - nr0, best, c.3));
                        taken += 1;
                    }
                } else {
                    best = better(best, c.2, qs[j].len, len_of(c.1, &reps));
                }
            }
        }
        let fitted: Vec<Fit> = jobs.par_iter().with_max_len(1).map(|&(j, i, b, f)| fit_here(&qs[j], &brs[i].cons, cp, b, f)).collect();
        st.ahead += jobs.len();
        // fits known on members of the block, by member: (member, fit)
        let mut known: Vec<Vec<(usize, Fit, bool)>> = vec![Vec::new(); m];
        for (&(j, i, _, _), f) in jobs.iter().zip(fitted) {
            known[j].push((i, f, true));
        }
        let t2 = Instant::now();
        st.t_ahead += (t2 - t1).as_secs_f64();
        // in order
        let mut founded: Vec<Option<usize>> = vec![None; m];
        // member j's candidates: those before the block and the members
        // founded so far (numbered nr0 + member), with the fits known
        let cands_of = |j: usize, founded: &[Option<usize>], known: &[(usize, Fit, bool)]| -> Vec<Cand> {
            let (old, share) = &pre[j];
            let mut list: Vec<Cand> = old.clone();
            for &(n, i, f) in share {
                let i = i as usize;
                if founded[i].is_some() {
                    list.push((n, nr0 + i, known.iter().find(|x| x.0 == i).map(|x| x.1), f));
                }
            }
            list.sort_by(cand_order);
            list.truncate(MAX_CAND);
            list
        };
        for j in 0..m {
            let mut list = cands_of(j, &founded, &known[j]);
            if list.iter().any(|c| c.2.is_none()) {
                // the fits wanted on the founders so far, of this member
                // and every later one, on all threads
                st.rounds += 1;
                let mut late: Vec<(usize, usize, Best, bool)> = Vec::new();
                for j2 in j..m {
                    let mut best: Best = None;
                    for c in cands_of(j2, &founded, &known[j2]) {
                        if c.2.is_none() {
                            late.push((j2, c.1, best, c.3));
                        } else {
                            best = better(best, c.2, qs[j2].len, len_of(c.1, &reps));
                        }
                    }
                }
                let reps_r = &reps;
                let fitted: Vec<Fit> = late
                    .par_iter()
                    .with_max_len(1)
                    .map(|&(j2, r, b, f)| fit_here(&qs[j2], &reps_r[founded[r - nr0].expect("a founder")].cons, cp, b, f))
                    .collect();
                st.late += late.len();
                for (&(j2, r, _, _), f) in late.iter().zip(fitted) {
                    known[j2].push((r - nr0, f, false));
                }
                list = cands_of(j, &founded, &known[j]);
            }
            st.ahead_used += list.iter().filter(|c| c.1 >= nr0 && known[j].iter().any(|x| x.0 == c.1 - nr0 && x.2)).count();
            match best_of(&list) {
                Some((r, identity, strand)) => {
                    let r = if r < nr0 { r } else { founded[r - nr0].expect("a founder") };
                    out.push(Some((r, identity, strand)));
                }
                None => {
                    founded[j] = Some(reps.len());
                    reps.push(std::mem::take(&mut brs[j]));
                    out.push(None);
                }
            }
        }
        for (r, rep) in reps.iter().enumerate().skip(nr0) {
            index.add(r, rep);
        }
        st.t_order += t2.elapsed().as_secs_f64();
    }
    st.founders = reps.len();
    (out, st)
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
    let cons: Vec<&[u8]> = long.iter().map(|x| fam(x).consensus.as_slice()).collect();
    let (placed, st) = place(&cons, cp, BLOCK, MAX_POST);
    let mut rep_family: Vec<usize> = Vec::new();
    for (x, p) in long.iter().zip(placed) {
        let cons_len = fam(x).consensus.len();
        match p {
            Some((r, identity, strand)) => {
                cross[rep_family[r]].members.push(Member { input: x.0, family: x.1, strand, identity, cons_len, multiple: Multiple::ONE });
            }
            None => {
                rep_family.push(cross.len());
                cross.push(new_family(&fam(x).consensus, Member { input: x.0, family: x.1, strand: true, identity: 1.0, cons_len, multiple: Multiple::ONE }));
            }
        }
    }
    if std::env::var_os("MMSAT_TIMING").is_some() {
        eprintln!(
            "compare: match {} families of {}+ bp in {} blocks: candidates {:.2}s ({} fits), ahead {:.2}s ({} fits, {} used), in order {:.2}s ({} fits in {} rounds); {} founders",
            long.len(),
            cp.min_unit,
            st.blocks,
            st.t_cands,
            st.fits,
            st.t_ahead,
            st.ahead,
            st.ahead_used,
            st.t_order,
            st.late,
            st.rounds,
            st.founders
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

/// [`crate::templates::circular_distance_with`] for `b` made of a unit of length `period`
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
    /// per array (in `arrays` order): its monomers, as a range of `set`
    mono: Vec<(usize, usize)>,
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
                    support: f64::NAN,
                    alt_call: None,
                    alt_support: f64::NAN,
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

    /// Nearest neighbours of sampled monomers, the pairs' mixing and
    /// private shares, and the support of their calls.
    fn nearest(&mut self, cp: &CompareParams) {
        let np = self.present.len();
        let l = self.unit() as f64;
        let samples: Vec<(usize, u32)> =
            self.eligible.iter().enumerate().flat_map(|(k, v)| spaced(v, cp.sample).into_iter().map(move |i| (k, i))).collect();
        // the family's sequences, numbered across groups (group h's are
        // off[h]..off[h + 1]), and each one's eligible monomers as a range of
        // its group's
        let mut off = vec![0usize];
        let mut elig: Vec<(usize, usize)> = Vec::new();
        for (h, ss) in self.seqs.iter().enumerate() {
            let e = &self.eligible[h];
            for &(a, b) in ss {
                elig.push((e.partition_point(|&i| (i as usize) < a), e.partition_point(|&i| (i as usize) < b)));
            }
            off.push(elig.len());
        }
        let ns = elig.len();
        let reps = cp.replicates;
        let counts = draw_counts(cp.seed, self.family, reps, &off);
        // per sample: (its index, own group, fewest differences to each group
        // (its own leaving out its sequence), eligible monomers on its
        // sequence); and the replicates' tallies: for replicate r, group x
        // and another group y, at ((r * np + x) * np + y) * 2, x's sampled
        // monomers with a nearest relative at home and in y, and of them
        // those private, each counted as many times as its sequence was drawn
        let tlen = reps * np * np * 2;
        let (mut res, tally) = samples
            .par_iter()
            .enumerate()
            // fewer, larger pieces: each starts a tally of its own
            .with_min_len(16)
            .fold(
                || (Vec::new(), vec![0u32; tlen], Vec::new(), Vec::new()),
                |(mut res, mut tally, mut near, mut bounds), (i, &(k, q))| {
                    let q = q as usize;
                    let me = off[k] + self.seqs[k].partition_point(|r| r.1 <= q);
                    if reps == 0 {
                        // no replicates: each group's nearest in one pass over
                        // all its sequences, which stops each comparison once
                        // it is over the fewest so far
                        let (a, b) = self.seqs[k][me - off[k]];
                        let d: Vec<u32> = (0..np).map(|h| self.set.nearest(q, &self.eligible[h], if h == k { a..b } else { 0..0 })).collect();
                        res.push((i, k, d, (elig[me].1 - elig[me].0) as u32));
                        return (res, tally, near, bounds);
                    }
                    self.per_sequence(q, me, &off, &elig, &mut near, &mut bounds);
                    // the nearest of all sequences of a group comes first, and
                    // is exact
                    let d: Vec<u32> = (0..np).map(|h| near[bounds[h]..bounds[h + 1]].first().map_or(u32::MAX, |x| x.0)).collect();
                    res.push((i, k, d, (elig[me].1 - elig[me].0) as u32));
                    for r in 0..reps {
                        let c = &counts[r * ns..(r + 1) * ns];
                        let w = c[me];
                        if w == 0 {
                            continue;
                        }
                        let drawn = |t: u32| c[t as usize] > 0;
                        let Some(own) = self.first_drawn(q, &mut near[bounds[k]..bounds[k + 1]], k, &elig, drawn) else { continue };
                        for h in (0..np).filter(|&h| h != k) {
                            if let Some(oth) = self.first_drawn(q, &mut near[bounds[h]..bounds[h + 1]], h, &elig, drawn) {
                                let t = ((r * np + k) * np + h) * 2;
                                tally[t] += w;
                                tally[t + 1] += w * u32::from(is_private(own, oth, cp.private_ratio, cp.private_add));
                            }
                        }
                    }
                    (res, tally, near, bounds)
                },
            )
            .map(|(res, tally, _, _)| (res, tally))
            .reduce(
                || (Vec::new(), vec![0u32; tlen]),
                |(mut ra, mut ta), (rb, tb)| {
                    ra.extend(rb);
                    for (x, y) in ta.iter_mut().zip(&tb) {
                        *x += y;
                    }
                    (ra, ta)
                },
            );
        res.sort_unstable_by_key(|r| r.0);
        let res: Vec<(usize, Vec<u32>, u32)> = res.into_iter().map(|(_, k, d, e)| (k, d, e)).collect();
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
        if reps > 0 {
            self.support(reps, &counts, &off, &elig, &tally);
        }
    }

    /// Monomer `q`'s fewest differences (at positions known in both) to each
    /// sequence of the family with eligible monomers but its own (`me`; the
    /// numbering and ranges of [`FamWork::nearest`]): in `near` as
    /// (differences, sequence, exact), each group's at `bounds[h]..bounds[h + 1]`,
    /// nearest first (ties to the lower number). Only the [`EXACT`] nearest
    /// sequences of a group so far are counted in full; a sequence further
    /// than those is only known to be further (not exact, with the count it
    /// is at least), and [`FamWork::first_drawn`] counts it in full when a
    /// replicate needs it. The nearest of each group is always exact.
    fn per_sequence(&self, q: usize, me: usize, off: &[usize], elig: &[(usize, usize)], near: &mut Vec<(u32, u32, bool)>, bounds: &mut Vec<usize>) {
        near.clear();
        bounds.clear();
        bounds.push(0);
        for h in 0..self.present.len() {
            // the EXACT fewest so far, in order
            let mut least = [u32::MAX; EXACT];
            for (t, &(lo, hi)) in elig.iter().enumerate().take(off[h + 1]).skip(off[h]) {
                if t != me && lo < hi {
                    let bound = least[EXACT - 1].saturating_add(1);
                    let d = self.set.nearest_under(q, &self.eligible[h][lo..hi], bound);
                    let exact = d < bound;
                    if exact {
                        // d is at most the last of them, so goes in before it
                        let at = least.partition_point(|&x| x < d);
                        least.copy_within(at..EXACT - 1, at + 1);
                        least[at] = d;
                    }
                    near.push((d, t as u32, exact));
                }
            }
            let b = bounds[h];
            near[b..].sort_unstable();
            debug_assert!(near.get(b).is_none_or(|x| x.2));
            bounds.push(near.len());
        }
    }

    /// The fewest differences of monomer `q` to the sequences `drawn` keeps of
    /// group `h`, from its part of [`FamWork::per_sequence`]'s list (`seg`):
    /// the first kept, counted in full first if it was only known to be
    /// further than the nearest (which moves it no nearer: the list is
    /// sorted again behind it, and the walk goes on).
    fn first_drawn(&self, q: usize, seg: &mut [(u32, u32, bool)], h: usize, elig: &[(usize, usize)], drawn: impl Fn(u32) -> bool) -> Option<u32> {
        loop {
            let i = seg.iter().position(|x| drawn(x.1))?;
            let (d, t, exact) = seg[i];
            if exact {
                return Some(d);
            }
            let (lo, hi) = elig[t as usize];
            seg[i] = (self.set.nearest(q, &self.eligible[h][lo..hi], 0..0), t, true);
            seg[i..].sort_unstable();
        }
    }

    /// Each pair's call in every replicate, from the tallies of
    /// [`FamWork::nearest`]: the share giving the pair's call, and the most
    /// frequent other.
    fn support(&mut self, reps: usize, counts: &[u32], off: &[usize], elig: &[(usize, usize)], tally: &[u32]) {
        let np = self.present.len();
        let ns = elig.len();
        // eligible monomers of each group in each replicate
        let mono: Vec<usize> = (0..reps)
            .flat_map(|r| (0..np).map(move |h| (off[h]..off[h + 1]).map(|t| counts[r * ns + t] as usize * (elig[t].1 - elig[t].0)).sum()))
            .collect();
        let share = |r: usize, x: usize, y: usize| {
            let t = ((r * np + x) * np + y) * 2;
            if tally[t] > 0 { tally[t + 1] as f64 / tally[t] as f64 } else { f64::NAN }
        };
        for a in 0..np {
            for b in a + 1..np {
                // replicates giving each call, in `CALLS` order
                let mut n = [0usize; 5];
                for r in 0..reps {
                    n[call_of([mono[r * np + a], mono[r * np + b]], [share(r, a, b), share(r, b, a)]) as usize] += 1;
                }
                let pi = self.pair_index(a, b);
                let p = &mut self.pairs[pi];
                let c = call(p);
                let mut alt: Option<Call> = None;
                for &k in &CALLS {
                    if k != c && n[k as usize] > 0 && alt.is_none_or(|x| n[k as usize] > n[x as usize]) {
                        alt = Some(k);
                    }
                }
                p.support = n[c as usize] as f64 / reps as f64;
                p.alt_call = alt;
                p.alt_support = alt.map_or(0.0, |x| n[x as usize] as f64 / reps as f64);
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
    call_of(p.monomers, p.private)
}

/// [`call`] from the two groups' eligible monomers and private shares.
fn call_of(monomers: [usize; 2], private: [f64; 2]) -> Call {
    if monomers.iter().any(|&m| m < MIN_MONOMERS) || !private.iter().all(|x| x.is_finite()) {
        return Call::Few;
    }
    let (lo, hi) = (private[0].min(private[1]), private[0].max(private[1]));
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

/// The calls in their order (`as usize` indexes it).
const CALLS: [Call; 5] = [Call::Homogenised, Call::Separate, Call::Takeover, Call::Partial, Call::Few];

/// Sequences of a group counted in full for each sampled monomer (the
/// nearest so far, [`FamWork::per_sequence`]): a replicate needs a further
/// one only when it drew none of the nearest eight, about 1 in 3,000
/// replicates (0.37⁸) for a group of many sequences.
const EXACT: usize = 8;

/// The replicates' generator: SplitMix64 (Steele, Lea & Flood 2014).
struct Draws(u64);

impl Draws {
    /// Replicate `r` of family `fam` under `seed`: its own stream, whatever
    /// the order replicates and families are drawn in.
    fn new(seed: u64, fam: usize, r: usize) -> Self {
        let a = Draws(seed).next() ^ fam as u64;
        Draws(Draws(a).next() ^ r as u64)
    }

    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform in 0..n (n > 0), by multiplying and shifting (Lemire 2019;
    /// off by under n / 2^64).
    fn below(&mut self, n: usize) -> usize {
        ((self.next() as u128 * n as u128) >> 64) as usize
    }
}

/// The replicates' draws of family `fam`: at `r * n + t`, how many times
/// replicate r drew sequence t (of n, group h's being `off[h]..off[h + 1]`);
/// each group draws as many sequences as it has, with replacement.
fn draw_counts(seed: u64, fam: usize, reps: usize, off: &[usize]) -> Vec<u32> {
    let n = off.last().copied().unwrap_or(0);
    let mut c = vec![0u32; reps * n];
    for (r, row) in c.chunks_exact_mut(n.max(1)).enumerate().take(reps) {
        let mut g = Draws::new(seed, fam, r);
        for w in off.windows(2) {
            let k = w[1] - w[0];
            for _ in 0..k {
                row[w[0] + g.below(k)] += 1;
            }
        }
    }
    c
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
pub const PAIRS_HEADER: &str = "#family\tcons_len\tgroup1\tgroup2\tmonomers1\tmonomers2\tsites\tdiversity1\tdiversity2\tdxy\tnet_divergence\tfst\tcons_identity\tsampled1\tsampled2\tnn_within1\tnn_within2\tnn_between1\tnn_between2\tmixing1\tmixing2\tprivate1\tprivate2\tcall\tdonor\truns\trun_monomers\tlongest\trun_divergence\tsupport\talt_call\talt_support";

/// One row per analysed family and pair of groups that both have it.
pub fn write_pairs<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{PAIRS_HEADER}")?;
    for p in &c.pairs {
        let [a, b] = p.groups;
        writeln!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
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
            num(p.support),
            p.alt_call.map_or("-", Call::as_str),
            num(p.alt_support),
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
    use crate::templates::circular_distance_with;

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

    /// A family's work from `groups` of sequences of monomers (one array
    /// per sequence), its pairs made by [`FamWork::site_stats`].
    fn work_of(fam: usize, l: usize, groups: &[Vec<Vec<Vec<u8>>>], cp: &CompareParams) -> FamWork {
        let mut set = MonomerSet::new(l);
        let (mut mono, mut present, mut seqs) = (Vec::new(), Vec::new(), Vec::new());
        for (k, ss) in groups.iter().enumerate() {
            let g0 = set.len();
            let mut v = Vec::new();
            for s in ss {
                let at = set.len();
                for m in s {
                    set.push(m, mono.len() as u32, true);
                }
                mono.push((at, set.len()));
                v.push((at, set.len()));
            }
            present.push((k, g0, set.len()));
            seqs.push(v);
        }
        let max_unk = (cp.max_unknown * l as f64 + 1e-9).floor() as u32;
        let eligible = present.iter().map(|&(_, s, e)| (s..e).filter(|&i| set.unknown(i) <= max_unk).map(|i| i as u32).collect()).collect();
        let mut w = FamWork {
            family: fam,
            cons: vec![b'A'; l],
            set,
            mono,
            present,
            divs: Vec::new(),
            arrays: Vec::new(),
            seqs,
            sites: Vec::new(),
            eligible,
            gstats: Vec::new(),
            pairs: Vec::new(),
            exch: Vec::new(),
        };
        w.site_stats();
        w
    }

    /// Support: the share of replicates, each drawing every group's
    /// sequences again with replacement, that call a pair as the data do.
    /// [`FamWork::nearest`] walks each sampled monomer's nearest sequences
    /// in order to the first one drawn; here the same draws are counted
    /// directly over the monomers of the sequences drawn, a sequence drawn
    /// twice being one sequence (its own copy is not "another sequence")
    /// whose sampled monomers count twice.
    #[test]
    fn support_counts_the_calls_of_sequences_drawn_again() {
        let mut g = Rng(0x5a9f);
        let l = 60;
        let t0 = g.bases(l);
        let t1: Vec<u8> = t0.iter().map(|&b| g.sym(b, 15).min(3)).collect();
        let types = [t0, t1];
        // groups of 3, 6, 2 and 11 sequences of two types (about 12% apart;
        // 6% within a type): the first all of one, the others mixed, the last
        // more than are counted in full (EXACT); a few monomers too partial
        // to be eligible
        let mut groups: Vec<Vec<Vec<Vec<u8>>>> = Vec::new();
        for pick in [&[0, 0, 0][..], &[1, 1, 0, 1, 0, 0][..], &[0, 1][..], &[0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1][..]] {
            let mut ss = Vec::new();
            for &t in pick {
                let founder: Vec<u8> = types[t].iter().map(|&b| g.sym(b, 6).min(3)).collect();
                let k = 12 + g.below(20) as usize;
                ss.push((0..k).map(|i| founder.iter().map(|&b| if i == 1 { UNKNOWN } else { g.sym(b, 3) }).collect()).collect());
            }
            groups.push(ss);
        }
        let cp = CompareParams { sample: 9, replicates: 300, seed: 5, ..CompareParams::default() };
        let mut w = work_of(3, l, &groups, &cp);
        w.nearest(&cp);
        let np = groups.len();
        let mut off = vec![0];
        for ss in &groups {
            off.push(off.last().unwrap() + ss.len());
        }
        let counts = draw_counts(cp.seed, w.family, cp.replicates, &off);
        let ns = off[np];
        // each group draws as many sequences as it has
        for row in counts.chunks(ns) {
            assert!((0..np).all(|h| row[off[h]..off[h + 1]].iter().sum::<u32>() as usize == off[h + 1] - off[h]));
        }
        let seq_of = |h: usize, i: u32| w.seqs[h].partition_point(|r| r.1 <= i as usize);
        // (eligible monomers, private shares) of groups a and b with
        // sequence t drawn c(t) times
        let count = |c: &dyn Fn(usize) -> u32, a: usize, b: usize| -> ([usize; 2], [f64; 2]) {
            let mono = [a, b].map(|h| w.eligible[h].iter().map(|&i| c(off[h] + seq_of(h, i)) as usize).sum());
            let share = |x: usize, y: usize| {
                let (mut n, mut private) = (0u32, 0u32);
                for q in spaced(&w.eligible[x], cp.sample) {
                    let s = seq_of(x, q);
                    let wt = c(off[x] + s);
                    let near = |h: usize, other: &dyn Fn(usize) -> bool| {
                        w.eligible[h].iter().filter(|&&j| other(seq_of(h, j)) && c(off[h] + seq_of(h, j)) > 0).map(|&j| w.set.mismatches_known(q as usize, j as usize)).min()
                    };
                    if let (true, Some(own), Some(oth)) = (wt > 0, near(x, &|t| t != s), near(y, &|_| true)) {
                        n += wt;
                        private += wt * u32::from(is_private(own, oth, cp.private_ratio, cp.private_add));
                    }
                }
                if n > 0 { private as f64 / n as f64 } else { f64::NAN }
            };
            (mono, [share(a, b), share(b, a)])
        };
        let (mut partly, mut alts) = (0, 0);
        for a in 0..np {
            for b in a + 1..np {
                let p = &w.pairs[w.pair_index(a, b)];
                // all drawn once: the data's own shares
                let (_, private) = count(&|_| 1, a, b);
                assert!(private.iter().zip(&p.private).all(|(x, y)| x == y || (x.is_nan() && y.is_nan())), "{private:?} {p:#?}");
                let mut n = [0usize; 5];
                for r in 0..cp.replicates {
                    let (mono, private) = count(&|t| counts[r * ns + t], a, b);
                    n[call_of(mono, private) as usize] += 1;
                }
                let c = call(p);
                let alt = CALLS.into_iter().filter(|&k| k != c && n[k as usize] > 0).rev().max_by_key(|&k| n[k as usize]);
                assert_eq!(p.support, n[c as usize] as f64 / cp.replicates as f64, "{n:?} {p:#?}");
                assert_eq!((p.alt_call, p.alt_support), (alt, alt.map_or(0.0, |k| n[k as usize] as f64 / cp.replicates as f64)), "{n:?} {p:#?}");
                partly += usize::from(p.support > 0.0 && p.support < 1.0);
                alts += usize::from(alt.is_some_and(|k| k != Call::Few));
            }
        }
        // not all one way: calls that replicates split, and other calls than few
        assert!(partly >= 2 && alts >= 1, "{:#?}", w.pairs);
        // the same draws on any thread count; another family, other draws
        assert_eq!(counts, draw_counts(cp.seed, 3, cp.replicates, &off));
        assert_ne!(counts, draw_counts(cp.seed, 4, cp.replicates, &off));
        // without replicates, no support
        let cp0 = CompareParams { replicates: 0, ..cp.clone() };
        let mut w0 = work_of(3, l, &groups, &cp0);
        w0.nearest(&cp0);
        for (p0, p) in w0.pairs.iter().zip(&w.pairs) {
            assert!(p0.support.is_nan() && p0.alt_call.is_none() && p0.alt_support.is_nan());
            assert_eq!(format!("{:?}", (p0.private, p0.mixing, p0.nn_within, p0.nn_between)), format!("{:?}", (p.private, p.mixing, p.nn_within, p.nn_between)));
        }
    }

    /// [`FamWork::per_sequence`] counts only a group's nearest sequences in
    /// full; [`FamWork::first_drawn`] still gives the fewest differences to
    /// the sequences kept, however few and far they are.
    #[test]
    fn first_drawn_is_the_nearest_of_the_sequences_kept() {
        let mut g = Rng(0x5aa0);
        let l = 80;
        let t0 = g.bases(l);
        // groups of 20 and 15 sequences, each of its own founder
        let groups: Vec<Vec<Vec<Vec<u8>>>> = [20usize, 15]
            .iter()
            .map(|&n| {
                (0..n)
                    .map(|_| {
                        let founder: Vec<u8> = t0.iter().map(|&b| g.sym(b, 10).min(3)).collect();
                        (0..1 + g.below(6) as usize).map(|_| founder.iter().map(|&b| g.sym(b, 4)).collect()).collect()
                    })
                    .collect()
            })
            .collect();
        let w = work_of(0, l, &groups, &CompareParams::default());
        // the numbering and ranges of FamWork::nearest
        let (mut off, mut elig) = (vec![0], Vec::new());
        for (h, ss) in w.seqs.iter().enumerate() {
            let e = &w.eligible[h];
            for &(a, b) in ss {
                elig.push((e.partition_point(|&i| (i as usize) < a), e.partition_point(|&i| (i as usize) < b)));
            }
            off.push(elig.len());
        }
        let (mut near, mut bounds) = (Vec::new(), Vec::new());
        let mut further = 0;
        for (k, e) in w.eligible.iter().enumerate() {
            for &q in e {
                let q = q as usize;
                let me = off[k] + w.seqs[k].partition_point(|r| r.1 <= q);
                w.per_sequence(q, me, &off, &elig, &mut near, &mut bounds);
                further += near.iter().filter(|x| !x.2).count();
                for _ in 0..20 {
                    // an eighth of the sequences kept
                    let keep: Vec<bool> = (0..elig.len()).map(|_| g.below(8) == 0).collect();
                    for h in 0..groups.len() {
                        let want = (off[h]..off[h + 1])
                            .filter(|&t| t != me && keep[t])
                            .flat_map(|t| &w.eligible[h][elig[t].0..elig[t].1])
                            .map(|&j| w.set.mismatches_known(q, j as usize))
                            .min();
                        assert_eq!(w.first_drawn(q, &mut near[bounds[h]..bounds[h + 1]], h, &elig, |t| keep[t as usize]), want, "q {q}, group {h}");
                    }
                }
            }
        }
        // most sequences were only known to be further than the nearest
        assert!(further > 1000, "{further}");
    }

    /// A fit as the module notes define it, from both strands' circular
    /// edit distances in full (the reverse strand only when strictly
    /// better).
    fn fit_ref(c: &[u8], r: &[u8], cp: &CompareParams) -> Fit {
        let (lq, lr) = (c.len(), r.len());
        if lr == 0 || !in_window(lq, lr, cp) {
            return None;
        }
        let k = max_cost(lq, lr, cp.min_identity)?;
        let f = crate::templates::circular_distance(c, r, k).map(|x| x.0);
        let b = crate::templates::circular_distance(&revcomp(c), r, k).map(|x| x.0);
        let (cost, strand) = match (f, b) {
            (Some(f), Some(b)) if b < f => (b, false),
            (Some(f), _) => (f, true),
            (None, Some(b)) => (b, false),
            (None, None) => return None,
        };
        Some((1.0 - cost as f64 / lq.max(lr) as f64, strand))
    }

    /// The cut-off scans give the least circular distance as the full one
    /// does, at every bound, on consensuses of one block or several, with
    /// Ns, related or not.
    #[test]
    fn circ_cost_is_the_circular_distance() {
        let mut g = Rng(0x0dd_ba11);
        let mut sc = Scratch::default();
        for t in 0..2000 {
            let l = [1, 5, 40, 63, 64, 65, 130, 200, 300, 700][t % 10] + g.below(8) as usize;
            let a = g.bases(l);
            let (kind, extra, pct) = (g.below(3), g.below(l as u64 / 4 + 1) as usize, [0, 2, 10, 25, 40][g.below(5) as usize]);
            let b = if kind == 0 { g.bases(l + extra) } else { g.variant(&a, pct) };
            let ra: Vec<u8> = a.iter().rev().copied().collect();
            let (pa, pra) = (Pat::new(&a), Pat::new(&ra));
            let third = (l / 3) as u32;
            let at = crate::templates::circular_distance(&a, &b, third).map_or(third, |x| x.0);
            for k in [0, l as u32 / 20, l as u32 / 8, at.saturating_sub(1), at, at + 1, third] {
                let want = crate::templates::circular_distance(&a, &b, k).map(|x| x.0);
                assert_eq!(circ_cost(&pa, &pra, &b, k, &mut sc), want, "case {t}: {l} and {} bp, k {k}", b.len());
            }
        }
        // long consensuses of near-copies of a monomer (a higher-order
        // repeat, or a short unit over and over): many rotations within
        // reach, aligned on all threads, and many ruled out by a neighbour
        for t in 0..16 {
            let unit = [171, 31, 7, 171][t % 4];
            let mono = g.bases(unit);
            let n = (1200 + g.below(300) as usize) / unit;
            let a: Vec<u8> = (0..n).flat_map(|_| g.variant(&mono, 2)).collect();
            let pct = [3, 12, 25, 30][t % 3 + t / 12];
            let b = g.variant(&a, pct);
            let ra: Vec<u8> = a.iter().rev().copied().collect();
            let (pa, pra) = (Pat::new(&a), Pat::new(&ra));
            let third = (a.len().max(b.len()) as u32 * 3) / 10;
            let at = crate::templates::circular_distance(&a, &b, third).map_or(third, |x| x.0);
            for k in [at.saturating_sub(1), at, third] {
                let want = crate::templates::circular_distance(&a, &b, k).map(|x| x.0);
                assert_eq!(circ_cost(&pa, &pra, &b, k, &mut sc), want, "repeat case {t}: {} and {} bp, k {k}", a.len(), b.len());
            }
        }
        // the fit on both strands
        let cp = CompareParams::default();
        for t in 0..1500 {
            let l = [50, 63, 64, 100, 171, 340, 600][t % 7] + g.below(10) as usize;
            let a = g.bases(l);
            let pct = [0, 3, 12, 20, 30][g.below(5) as usize];
            let b = g.variant(&a, pct);
            let q = Query::new(&a);
            let want = fit_ref(&a, &b, &cp);
            assert_eq!(fit(&q, &b, &cp, &mut sc, None, true), want, "case {t}");
            assert_eq!(fit(&q, &b, &cp, &mut sc, None, false), want, "case {t}");
        }
    }

    /// Matching one family at a time, as the module notes define it: the
    /// reference for [`place`]. Each family's candidates are counted
    /// against every founder before it (a k-mer is skipped when more
    /// founders than `max_post` had it in that table when the family's
    /// block of `block` started), and every candidate is fitted in full.
    fn place_plain(cons: &[&[u8]], cp: &CompareParams, block: usize, max_post: usize) -> Vec<Placed> {
        let mut reps: Vec<Rep> = Vec::new();
        let mut out = Vec::new();
        for blk in cons.chunks(block) {
            let mut lists: HashMap<(usize, u32), usize> = HashMap::new();
            for rep in &reps {
                for (k, km) in &rep.kmers {
                    for &x in km {
                        *lists.entry((*k, x)).or_default() += 1;
                    }
                }
            }
            for c in blk {
                let q = Query::new(c);
                let crowded = |x: u32| lists.get(&(q.k, x)).is_some_and(|&n| n > max_post);
                let shared = |a: &[u32], b: &[u32]| a.iter().filter(|&&x| b.binary_search(&x).is_ok() && !crowded(x)).count() as u32;
                let mut cands: Vec<(u32, usize)> = reps
                    .iter()
                    .enumerate()
                    .filter_map(|(r, rep)| {
                        let lr = rep.cons.len();
                        if q.len.abs_diff(lr) as f64 > cp.max_len_diff * lr as f64 + 1e-9 {
                            return None;
                        }
                        let rk = &rep.kmers.iter().find(|x| x.0 == q.k)?.1;
                        let n = shared(&q.kf, rk).max(shared(&q.kr, rk));
                        (n >= kmer_floor(q.len, lr, q.k)).then_some((n, r))
                    })
                    .collect();
                cands.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
                cands.truncate(MAX_CAND);
                let best = cands
                    .iter()
                    .filter_map(|&(_, r)| fit_ref(c, &reps[r].cons, cp).map(|(id, st)| (r, id, st)))
                    .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)));
                if best.is_none() {
                    reps.push(Rep::new(c, cp));
                }
                out.push(best);
            }
        }
        out
    }

    impl Rng {
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
        fn bases(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| self.below(4) as u8).collect()
        }
        /// `s` with substitutions, insertions and deletions at `pct`% in
        /// all (an N now and then), rotated, and on either strand.
        fn variant(&mut self, s: &[u8], pct: u64) -> Vec<u8> {
            let mut v = Vec::with_capacity(s.len() + 8);
            for &b in s {
                if self.below(1000) >= pct * 10 {
                    v.push(b);
                    continue;
                }
                match self.below(10) {
                    0..=5 => v.push((b + 1 + self.below(3) as u8) % 4),
                    6 | 7 => {
                        v.push(b);
                        v.push(self.below(4) as u8);
                    }
                    8 => {}
                    _ => v.push(if self.below(4) == 0 { 4 } else { b }),
                }
            }
            if v.is_empty() {
                v.push(0);
            }
            let r = self.below(v.len() as u64) as usize;
            v.rotate_left(r);
            if self.below(2) == 0 { crate::seq::revcomp(&v) } else { v }
        }
    }

    /// Random families: unrelated consensuses of 50 to 900 bp and
    /// low-complexity ones (many sharing k-mers, so some lists are long),
    /// each with copies from 0% to 35% apart, shuffled.
    fn random_families(g: &mut Rng, n: usize) -> Vec<Vec<u8>> {
        let mut out = Vec::new();
        for _ in 0..n {
            let l = match g.below(4) {
                0 => 50 + g.below(20) as usize,
                1 => 60 + g.below(100) as usize,
                2 => 400 + g.below(250) as usize,
                _ => 500 + g.below(400) as usize,
            };
            let base = if g.below(5) == 0 {
                let ml = 2 + g.below(4) as usize;
                let motif = g.bases(ml);
                let s: Vec<u8> = motif.iter().cycle().take(l).copied().collect();
                g.variant(&s, 10)
            } else {
                g.bases(l)
            };
            out.push(base.clone());
            for _ in 0..g.below(6) {
                let pct = [0, 1, 3, 8, 15, 25, 35][g.below(7) as usize];
                out.push(g.variant(&base, pct));
            }
        }
        for i in (1..out.len()).rev() {
            out.swap(i, g.below(i as u64 + 1) as usize);
        }
        out
    }

    fn stats_fits(st: &PlaceStats) -> usize {
        st.fits + st.ahead + st.late
    }

    #[test]
    fn blocks_match_one_at_a_time() {
        let cp = CompareParams::default();
        for seed in 1..=6u64 {
            let mut g = Rng(0x9e37_79b9_7f4a_7c15 ^ seed);
            let fams = random_families(&mut g, 40);
            let cons: Vec<&[u8]> = fams.iter().map(|c| c.as_slice()).collect();
            for (block, max_post) in [(1, 5), (7, 3), (32, 6), (256, MAX_POST), (13, 1)] {
                let want = place_plain(&cons, &cp, block, max_post);
                let (got, st) = place(&cons, &cp, block, max_post);
                assert_eq!(got, want, "seed {seed}, block {block}, max_post {max_post}");
                assert!(got.iter().any(|x| x.is_some()) && got.iter().any(|x| x.is_none()));
                assert_eq!(st.founders, got.iter().filter(|x| x.is_none()).count());
            }
        }
    }

    /// Many copies of one new family in one block, a few percent apart
    /// (each shares most k-mers with the first) or more (fewer shared
    /// k-mers, so many look like founding): the same result as one at a
    /// time, and fits and time that grow with the copies, not their square.
    #[test]
    fn copies_of_one_new_family_in_a_block() {
        let cp = CompareParams::default();
        let mut g = Rng(0x00c0_ffee);
        for (l, pct) in [(171, 2), (171, 12), (680, 3), (60, 10)] {
            let base = g.bases(l);
            // other families first, so some copies have old candidates
            let others = random_families(&mut g, 4);
            let mut runs = Vec::new();
            for m in [48, BLOCK - others.len()] {
                let mut fams = others.clone();
                fams.extend((0..m).map(|_| g.variant(&base, pct)));
                let cons: Vec<&[u8]> = fams.iter().map(|c| c.as_slice()).collect();
                // the least of three timings, so that a busy machine
                // (tests run in parallel) does not fail the test
                let mut secs = f64::INFINITY;
                let mut placed = None;
                for _ in 0..3 {
                    let t = Instant::now();
                    placed = Some(place(&cons, &cp, BLOCK, MAX_POST));
                    secs = secs.min(t.elapsed().as_secs_f64());
                }
                let (got, st) = placed.expect("placed three times");
                assert_eq!(got, place_plain(&cons, &cp, BLOCK, MAX_POST), "{l} bp, {pct}%, {m} copies");
                // a few fits a family (fitted ahead to every earlier copy
                // among its candidates, it would be up to MAX_CAND)
                let n = stats_fits(&st);
                assert!(n <= 6 * fams.len(), "{l} bp, {pct}%, {m} copies: {n} fits, {st:?}");
                runs.push((m, n, secs));
            }
            // five times the copies: about five times the fits and time
            // (25 times if quadratic)
            let (a, b) = (runs[0], runs[1]);
            let size = b.0 as f64 / a.0 as f64;
            assert!((b.1 as f64) < 1.5 * size * a.1 as f64, "{l} bp, {pct}%: (copies, fits, seconds) {runs:?}");
            assert!(b.2 < 2.5 * size * a.2 + 0.02, "{l} bp, {pct}%: (copies, fits, seconds) {runs:?}");
        }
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
