//! Analyses run once families are known, all off by default
//! ([`crate::Params::analyses`]): each copy's identity to its family's
//! consensus, names from known repeats ([`crate::templates`]), HOR
//! pairs ([`crate::hor_pairs`]), and superfamilies
//! ([`crate::superfamilies`]). None changes the arrays or families.
//!
//! **Family identity.** The family consensus is turned to the array's
//! strand ([`crate::Array::strand`]) and rotated to the array consensus's
//! phase: the rotation where the array consensus's first base falls in an
//! exact circular alignment ([`crate::align::circular_start`]). The array's
//! copies are cut where its own consensus starts, so each then aligns to
//! that rotation once, bit-parallel (Myers/Hyyrö): globally, except that
//! the first copy may start, and the last end, anywhere in the consensus
//! (they can be partial), as in the decomposition that cut them. Identity
//! is 1 − edits / max(copy length, family consensus length), as for the
//! array consensus ([`crate::MonomerCopy::identity`]). Cost per copy:
//! O(copy length × ⌈family consensus length / 64⌉) word operations.
//!
//! **Projection.** For HOR pairs the same alignments, traced back, put each
//! copy on the family consensus's coordinates, forward strand: a base (the
//! complement, for arrays on the other strand), a deletion, or unknown (N,
//! or outside a partial copy); inserted bases are left out. The copies are
//! then cut again where the family consensus starts, each monomer taking
//! the end of one copy and the start of the next, so that every array's
//! monomers begin at the same place in the repeat: arrays whose own
//! consensuses start at different places would otherwise compare one
//! monomer's end with another's start. An array of n copies gives n + 1
//! monomers, the first and last partial unless the two phases agree.

use crate::align::{Ends, Profile, circular_start};
use crate::array::{Array, MonomerCopy};
use crate::family::Family;
use crate::hor_pairs::{self, DELETED, HorPairParams, MonomerSet, PairRun, UNKNOWN};
use crate::packed::Packed;
use crate::seq::{revcomp, rotate};
use crate::superfamilies::{Superfamily, SuperfamilyParams};
use crate::templates::{Namer, TemplateHit, TemplateParams};
use rayon::prelude::*;
use std::time::Instant;

/// Which analyses run once families are known ([`crate::Params::analyses`]).
/// The default runs none, and the arrays and families never depend on these.
#[derive(Clone, Debug, Default)]
pub struct Analyses {
    /// Each copy's identity to its family's consensus
    /// ([`crate::Report::divergence`]). Holds every array's bases until
    /// [`crate::Engine::finish`] (two bits a base).
    pub family_divergence: bool,
    /// Name families after known repeats ([`crate::Report::templates`]).
    pub templates: Option<TemplateParams>,
    /// HOR pairs within and between arrays ([`crate::Report::hor_pairs`]).
    /// Holds every array's bases until [`crate::Engine::finish`].
    pub hor_pairs: Option<HorPairParams>,
    /// Families that are one satellite at another length, a multiple or a
    /// fraction of a larger family's ([`crate::Report::superfamilies`]).
    /// Holds every array's bases until [`crate::Engine::finish`].
    pub superfamilies: Option<SuperfamilyParams>,
}

impl Analyses {
    /// True when any analysis is on.
    pub fn any(&self) -> bool {
        self.family_divergence || self.templates.is_some() || self.hor_pairs.is_some() || self.superfamilies.is_some()
    }

    /// True when the analyses need the arrays' bases at the end.
    pub fn needs_bases(&self) -> bool {
        self.needs_copies() || self.superfamilies.is_some()
    }

    /// True when the analyses need the arrays' copies at the end.
    pub fn needs_copies(&self) -> bool {
        self.family_divergence || self.hor_pairs.is_some()
    }
}

/// An array's copies against its family's consensus
/// ([`crate::Report::divergence`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ArrayDivergence {
    /// Length of the family consensus.
    pub family_len: usize,
    /// Identity of the array consensus to the family consensus (circular,
    /// on the array's strand): 1 − edits / max of the two lengths.
    pub consensus_identity: f64,
    /// Length-weighted mean identity of the copies to the family consensus.
    pub identity: f64,
    /// Median identity of the interior copies (all copies when there are
    /// two or fewer) to the family consensus.
    pub identity_median: f64,
    /// Edits of each copy to the family consensus, in the order of
    /// [`crate::Array::copies`]; empty when copies are not kept
    /// ([`crate::Params::keep_copies`]).
    pub costs: Vec<u32>,
}

impl ArrayDivergence {
    /// Identity of copy `c` with `cost` edits to the family consensus:
    /// 1 − cost / max(copy length, family consensus length).
    pub fn identity_of(&self, c: &MonomerCopy, cost: u32) -> f64 {
        MonomerCopy { cost, ..*c }.identity(self.family_len)
    }

    /// Each copy's identity to the family consensus, in order (none when
    /// copies were not kept).
    pub fn identities<'a>(&'a self, a: &'a Array) -> impl Iterator<Item = f64> + 'a {
        a.copies.iter().zip(&self.costs).map(|(c, &k)| self.identity_of(c, k))
    }
}

/// A run of monomers in one array ([`HorPair`]). The monomers are cut
/// where the family consensus starts, not where the array's copies do.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Block {
    /// Index into [`crate::Report::arrays`].
    pub array: usize,
    /// Sequence index.
    pub seq: usize,
    /// First base of the block's first monomer (0-based).
    pub start: usize,
    /// After the last base of its last monomer (exclusive).
    pub end: usize,
    /// The array's strand relative to the family consensus.
    pub strand: bool,
}

/// Two runs of monomers of one family that pair one to one
/// ([`crate::hor_pairs`]): the k-th monomer of `a` with the k-th of `b`
/// (parallel) or with the k-th from the end of `b` (inverted). Monomers
/// are compared in the family consensus's orientation, so an inverted pair
/// is what an inversion leaves: `b` reads as the reverse complement of `a`.
/// `a` starts before `b` in the report's order (sequence, then position).
#[derive(Clone, Debug, PartialEq)]
pub struct HorPair {
    /// Index into [`crate::Report::families`].
    pub family: usize,
    /// The first block.
    pub a: Block,
    /// The second block.
    pub b: Block,
    /// Monomers in each block (pairs in the run).
    pub monomers: usize,
    /// Second block in reverse order.
    pub inverted: bool,
    /// Differences summed over the pairs (consensus positions).
    pub mismatches: u64,
    /// Most differences in one pair.
    pub max_mismatches: u32,
    /// Family consensus length: positions compared per pair.
    pub unit_len: usize,
}

/// The HOR pairs of every family ([`crate::Report::hor_pairs`]), family by
/// family. Kept compact (each run as 32 bytes of monomer indices, plus each
/// monomer's array and span once): CHM13 has tens of millions of runs.
/// [`HorPairs::iter`] gives them as [`HorPair`]s, in family order, then by
/// first block, second block, parallel before inverted.
#[derive(Clone, Debug, Default)]
pub struct HorPairs {
    fams: Vec<FamilyRuns>,
    len: usize,
}

/// One family's runs, on the indices of its monomers.
#[derive(Clone, Debug)]
pub(crate) struct FamilyRuns {
    family: usize,
    unit_len: usize,
    runs: Vec<PairRun>,
    /// each monomer's array and span, in the order of the family's set
    origin: Vec<Origin>,
}

#[derive(Clone, Copy, Debug)]
struct Origin {
    array: u32,
    seq: u32,
    strand: bool,
    start: usize,
    end: usize,
}

impl FamilyRuns {
    /// Run `x` as a [`HorPair`].
    pub(crate) fn pair(&self, x: &PairRun) -> HorPair {
        let len = x.len as usize;
        let block = |first: usize| -> Block {
            let (o, last) = (&self.origin[first], &self.origin[first + len - 1]);
            Block { array: o.array as usize, seq: o.seq as usize, start: o.start, end: last.end, strand: o.strand }
        };
        let (i, j) = (x.i as usize, x.j as usize);
        HorPair {
            family: self.family,
            a: block(i),
            b: block(if x.inverted { j + 1 - len } else { j }),
            monomers: len,
            inverted: x.inverted,
            mismatches: x.mismatches,
            max_mismatches: x.max_mismatches,
            unit_len: self.unit_len,
        }
    }

    pub(crate) fn runs(&self) -> &[PairRun] {
        &self.runs
    }
}

impl HorPairs {
    /// Number of runs.
    pub fn len(&self) -> usize {
        self.len
    }

    /// True when there are no runs.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Every run, in order.
    pub fn iter(&self) -> impl Iterator<Item = HorPair> + '_ {
        self.fams.iter().flat_map(|f| f.runs.iter().map(move |x| f.pair(x)))
    }

    /// The runs of family `family` (an index into
    /// [`crate::Report::families`]), in order.
    pub fn of_family(&self, family: usize) -> impl Iterator<Item = HorPair> + '_ {
        let k = self.fams.partition_point(|f| f.family < family);
        self.fams[k..].iter().take_while(move |f| f.family == family).flat_map(|f| f.runs.iter().map(move |x| f.pair(x)))
    }

    /// Families with runs, in order.
    pub(crate) fn families(&self) -> &[FamilyRuns] {
        &self.fams
    }

    /// The runs gathered by array pair, orientation and shift
    /// ([`HorPairSummary`]), family by family.
    pub fn summary(&self) -> Vec<HorPairSummary> {
        self.fams.par_iter().map(FamilyRuns::summary).collect::<Vec<_>>().concat()
    }
}

impl HorPair {
    /// Differences per position compared: mismatches / (monomers × unit_len).
    pub fn divergence(&self) -> f64 {
        self.mismatches as f64 / (self.monomers * self.unit_len).max(1) as f64
    }
}

/// The HOR pairs between two arrays (or within one) at one shift
/// ([`HorPairs::summary`]). Each array's monomers are counted from its
/// start along the family consensus's orientation; a run whose k-th
/// monomer in array `a` pairs with the (k + shift)-th in array `b` belongs
/// to the group of that shift, so the runs of one group lie on one
/// alignment of the two arrays. Within one array the shift is the distance
/// between paired monomers, a multiple of the HOR's length.
#[derive(Clone, Debug, PartialEq)]
pub struct HorPairSummary {
    /// Index into [`crate::Report::families`].
    pub family: usize,
    /// The first array's monomers in the runs: from the start of the first
    /// run's block to the end of the last.
    pub a: Block,
    /// The second array's, likewise.
    pub b: Block,
    /// Opposite strands: each run pairs in reverse order.
    pub inverted: bool,
    /// Monomers from a monomer of `a` to its partner in `b`.
    pub shift: i64,
    /// Runs in the group.
    pub runs: usize,
    /// Monomer pairs summed over the runs.
    pub monomers: usize,
    /// Pairs in the longest run.
    pub longest: usize,
    /// Differences summed over the pairs.
    pub mismatches: u64,
    /// Family consensus length: positions compared per pair.
    pub unit_len: usize,
}

impl HorPairSummary {
    /// Differences per position compared: mismatches / (monomers × unit_len).
    pub fn divergence(&self) -> f64 {
        self.mismatches as f64 / (self.monomers * self.unit_len).max(1) as f64
    }
}

impl FamilyRuns {
    /// The family's runs by array pair, orientation and shift, in order of
    /// first array, second array, parallel before inverted, shift.
    fn summary(&self) -> Vec<HorPairSummary> {
        let n = self.origin.len();
        // each monomer's place in its array along the family's orientation
        // (an array's monomers are contiguous in the set)
        let mut k = vec![0u32; n];
        let mut s = 0;
        while s < n {
            let a = self.origin[s].array;
            let mut e = s + 1;
            while e < n && self.origin[e].array == a {
                e += 1;
            }
            for (i, x) in k.iter_mut().enumerate().take(e).skip(s) {
                *x = if self.origin[i].strand { (i - s) as u32 } else { (e - 1 - i) as u32 };
            }
            s = e;
        }
        let mut keyed: Vec<((u32, u32, bool, i64), u32)> = self
            .runs
            .par_iter()
            .enumerate()
            .map(|(r, x)| {
                let (i, j) = (x.i as usize, x.j as usize);
                let (a, b) = (self.origin[i].array, self.origin[j].array);
                let shift = if a == b { (j - i) as i64 } else { k[j] as i64 - k[i] as i64 };
                ((a, b, x.inverted, shift), r as u32)
            })
            .collect();
        keyed.par_sort_unstable();
        keyed
            .chunk_by(|x, y| x.0 == y.0)
            .map(|g| {
                let first = self.pair(&self.runs[g[0].1 as usize]);
                let mut s = HorPairSummary {
                    family: self.family,
                    a: first.a,
                    b: first.b,
                    inverted: first.inverted,
                    shift: g[0].0.3,
                    runs: g.len(),
                    monomers: 0,
                    longest: 0,
                    mismatches: 0,
                    unit_len: self.unit_len,
                };
                for &(_, r) in g {
                    let x = self.pair(&self.runs[r as usize]);
                    s.a.start = s.a.start.min(x.a.start);
                    s.a.end = s.a.end.max(x.a.end);
                    s.b.start = s.b.start.min(x.b.start);
                    s.b.end = s.b.end.max(x.b.end);
                    s.monomers += x.monomers;
                    s.longest = s.longest.max(x.monomers);
                    s.mismatches += x.mismatches;
                }
                s
            })
            .collect()
    }
}

/// What [`run`] found, and its stage times.
#[derive(Default)]
pub(crate) struct Results {
    pub divergence: Option<Vec<ArrayDivergence>>,
    pub templates: Option<Vec<Option<TemplateHit>>>,
    pub hor_pairs: Option<HorPairs>,
    pub superfamilies: Option<Vec<Option<Superfamily>>>,
    pub divergence_s: f64,
    pub templates_s: f64,
    pub hor_pairs_s: f64,
    pub superfamilies_s: f64,
}

/// An array's monomers for HOR pairs: their symbols ([`MonomerSet`]) and
/// spans in the sequence.
pub(crate) type Projected = (MonomerSet, Vec<(usize, usize)>);

/// An array's copies against its family's consensus, and their projection
/// when `hor` (the family's length is within its range).
fn one_array(a: &Array, f: &Family, bases: &Packed, keep_costs: bool, hor: bool, track: u32) -> (ArrayDivergence, Option<Projected>) {
    project(a, a.strand, &f.consensus, bases, keep_costs, hor, track)
}

/// [`one_array`] against any consensus `cons`, the array lying on `strand`
/// relative to it (as [`Array::strand`] to its family's); compare uses it
/// with a family consensus shared across inputs.
pub(crate) fn project(
    a: &Array,
    strand: bool,
    cons: &[u8],
    bases: &Packed,
    keep_costs: bool,
    hor: bool,
    track: u32,
) -> (ArrayDivergence, Option<Projected>) {
    let l = cons.len();
    let fo = if strand { cons.to_vec() } else { revcomp(cons) };
    let (ccost, off) = circular_start(&a.consensus, &fo);
    let prof = Profile::new(&rotate(&fo, off));
    let mut codes = Vec::new();
    bases.unpack_into(&mut codes);
    let n = a.copies.len();
    let mut proj: Option<Projected> = hor.then(|| (MonomerSet::new(l), Vec::with_capacity(n + 1)));
    // the monomer being filled and the next: a copy's bases at consensus
    // (oriented) positions from `off` on end the current monomer, those
    // before `off` start the next; with the sequence span of their bases
    let mut cur = (vec![UNKNOWN; l], (usize::MAX, 0usize));
    let mut nxt = (vec![UNKNOWN; l], (usize::MAX, 0usize));
    let mut cols = Vec::new();
    let mut costs = Vec::with_capacity(n);
    for (ci, c) in a.copies.iter().enumerate() {
        let (s, e) = ((c.start as usize).max(a.start) - a.start, (c.end as usize).min(a.end) - a.start);
        let q = &codes[s.min(e)..e];
        let at = a.start + s.min(e);
        let ends = match (ci == 0, ci + 1 == n) {
            (true, true) => Ends::Infix,
            (true, false) => Ends::FreeStart,
            (false, true) => Ends::FreeEnd,
            (false, false) => Ends::Global,
        };
        let cost = match proj.as_mut() {
            Some((set, spans)) => {
                let cost = prof.align(q, ends, &mut cols, |gi, j| {
                    let x = (gi + off) % l;
                    let (syms, span) = if x >= off { (&mut cur.0, &mut cur.1) } else { (&mut nxt.0, &mut nxt.1) };
                    let sym = match j {
                        Some(j) => {
                            span.0 = span.0.min(at + j);
                            span.1 = span.1.max(at + j + 1);
                            q[j]
                        }
                        None => DELETED,
                    };
                    let (p, sym) = if strand { (x, sym) } else { (l - 1 - x, if sym < 4 { 3 - sym } else { sym }) };
                    syms[p] = if sym == crate::seq::NB { UNKNOWN } else { sym };
                });
                // the current monomer is complete
                push_monomer(set, spans, &mut cur, track, strand, at);
                std::mem::swap(&mut cur, &mut nxt);
                cost
            }
            None => prof.cost(q, ends),
        };
        costs.push(cost);
    }
    if let Some((set, spans)) = proj.as_mut() {
        // the last copy's bases before `off`, if any
        if cur.0.iter().any(|&x| x != UNKNOWN) {
            let end = spans.last().map_or(a.start, |x| x.1);
            push_monomer(set, spans, &mut cur, track, strand, end);
        }
    }
    // the same statistics as the array's own identity and median
    let (mut w, mut sum) = (0f64, 0f64);
    for (c, &k) in a.copies.iter().zip(&costs) {
        w += c.len() as f64;
        sum += c.len() as f64 * MonomerCopy { cost: k, ..*c }.identity(l);
    }
    let range = if n > 2 { 1..n - 1 } else { 0..n };
    let mut v: Vec<f64> = range.map(|i| MonomerCopy { cost: costs[i], ..a.copies[i] }.identity(l)).collect();
    v.sort_by(f64::total_cmp);
    let d = ArrayDivergence {
        family_len: l,
        consensus_identity: 1.0 - ccost as f64 / a.consensus.len().max(l).max(1) as f64,
        identity: if w > 0.0 { sum / w } else { 0.0 },
        identity_median: v.get(v.len() / 2).copied().unwrap_or(0.0),
        costs: if keep_costs { costs } else { Vec::new() },
    };
    (d, proj)
}

/// Adds monomer `m` (symbols, span) to the set and clears it; a monomer
/// without bases spans nothing at `at`.
fn push_monomer(set: &mut MonomerSet, spans: &mut Vec<(usize, usize)>, m: &mut (Vec<u8>, (usize, usize)), track: u32, strand: bool, at: usize) {
    set.push(&m.0, track, strand);
    let span = if m.1.0 == usize::MAX { (at, at) } else { m.1 };
    spans.push(span);
    m.0.fill(UNKNOWN);
    m.1 = (usize::MAX, 0);
}

/// Runs the analyses `an` on arrays with their families assigned and,
/// when [`Analyses::needs_bases`], their `bases` (parallel to `arrays`),
/// and when [`Analyses::needs_copies`] their copies.
pub(crate) fn run(arrays: &[Array], families: &[Family], bases: &[Packed], an: &Analyses, keep_costs: bool) -> Results {
    let mut r = Results::default();
    if let Some(tp) = &an.templates {
        let t0 = Instant::now();
        let namer = Namer::new(tp);
        r.templates = Some(families.par_iter().map(|f| namer.name(&f.consensus)).collect());
        r.templates_s = t0.elapsed().as_secs_f64();
    }
    if let Some(sp) = &an.superfamilies {
        assert_eq!(bases.len(), arrays.len(), "bases for every array");
        let t0 = Instant::now();
        r.superfamilies = Some(crate::superfamilies::find(arrays, families, bases, sp));
        r.superfamilies_s = t0.elapsed().as_secs_f64();
    }
    if !an.needs_copies() {
        return r;
    }
    assert_eq!(bases.len(), arrays.len(), "bases for every array");
    let t0 = Instant::now();
    let hp = an.hor_pairs.as_ref();
    let in_range = |l: usize| hp.is_some_and(|h| (h.min_unit..=h.max_unit).contains(&l));
    let per: Vec<(ArrayDivergence, Option<Projected>)> = arrays
        .par_iter()
        .zip(bases.par_iter())
        .enumerate()
        .with_max_len(1)
        .map(|(i, (a, b))| {
            let f = &families[a.family];
            one_array(a, f, b, keep_costs, in_range(f.consensus.len()), i as u32)
        })
        .collect();
    let (div, mut sets): (Vec<ArrayDivergence>, Vec<Option<Projected>>) = per.into_iter().unzip();
    r.divergence_s = t0.elapsed().as_secs_f64();
    if an.family_divergence {
        r.divergence = Some(div);
    }
    if let Some(hp) = hp {
        let t1 = Instant::now();
        // each family's arrays' monomers, in array order, moved out of `sets`
        let groups: Vec<(usize, Vec<(usize, Projected)>)> = families
            .iter()
            .enumerate()
            .filter(|(_, f)| in_range(f.consensus.len()))
            .map(|(fi, f)| {
                let mut members = f.members.clone();
                members.sort_unstable();
                (fi, members.into_iter().filter_map(|ai| sets[ai].take().map(|x| (ai, x))).collect())
            })
            .collect();
        drop(sets);
        let fams: Vec<FamilyRuns> = groups
            .into_par_iter()
            .with_max_len(1)
            .filter_map(|(fi, group)| {
                let l = families[fi].consensus.len();
                let mut set = MonomerSet::new(l);
                let mut origin: Vec<Origin> = Vec::new();
                for (ai, (s, spans)) in group {
                    set.append(&s);
                    let a = &arrays[ai];
                    origin.extend(spans.iter().map(|&(start, end)| Origin { array: ai as u32, seq: a.seq as u32, strand: a.strand, start, end }));
                }
                let runs = hor_pairs::find_runs(&set, hp);
                (!runs.is_empty()).then(|| FamilyRuns { family: fi, unit_len: l, runs, origin })
            })
            .collect();
        let len = fams.iter().map(|f| f.runs.len()).sum();
        r.hor_pairs = Some(HorPairs { fams, len });
        r.hor_pairs_s = t1.elapsed().as_secs_f64();
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::array::Detector;
    use crate::hor_pairs::tests::naive;
    use crate::period::PeriodEst;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn seq(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| (self.next() % 4) as u8).collect()
        }
        /// substitutions, deletions, insertions and Ns at about `pct`%
        fn mutate(&mut self, s: &[u8], pct: u64) -> Vec<u8> {
            let mut o = Vec::new();
            for &b in s {
                match self.next() % 100 {
                    x if x < pct / 2 => o.push((self.next() % 5) as u8),
                    x if x < pct * 3 / 4 => {}
                    x if x < pct => o.extend([b, (self.next() % 4) as u8]),
                    _ => o.push(b),
                }
            }
            o
        }
        /// substitutions only, at about `pct`%
        fn subst(&mut self, s: &[u8], pct: u64) -> Vec<u8> {
            s.iter().map(|&b| if self.next() % 100 < pct { (b + 1 + (self.next() % 3) as u8) % 4 } else { b }).collect()
        }
    }

    fn array(seq: usize, start: usize, consensus: Vec<u8>, copies: Vec<MonomerCopy>, strand: bool) -> Array {
        let per = consensus.len() as u32;
        Array {
            seq,
            start,
            end: copies.last().map_or(start, |c| c.end as usize),
            consensus,
            consensus_family: Vec::new(),
            hor_unit: None,
            period_est: PeriodEst { top: per, fund: per, mult: 1, top_count: 0, n: 0 },
            copies,
            summary: None,
            score: 0.0,
            family: 0,
            strand,
            hor: None,
            gc: 0.0,
            detector: Detector::Satellite,
            stats: None,
        }
    }

    /// Copies laid end to end from `start`: (sequence, copies).
    fn lay(start: usize, pieces: &[Vec<u8>]) -> (Vec<u8>, Vec<MonomerCopy>) {
        let (mut s, mut cs, mut at) = (Vec::new(), Vec::new(), start);
        for p in pieces {
            s.extend_from_slice(p);
            cs.push(MonomerCopy { start: at as u32, end: (at + p.len()) as u32, cost: 0 });
            at += p.len();
        }
        (s, cs)
    }

    /// Unit-cost DP of all of `q` against `r`, the reference's ends free
    /// as `ends` says.
    fn dp(q: &[u8], r: &[u8], ends: Ends) -> u32 {
        let (n, m) = (q.len(), r.len());
        let fs = matches!(ends, Ends::FreeStart | Ends::Infix);
        let fe = matches!(ends, Ends::FreeEnd | Ends::Infix);
        let mut d = vec![vec![0u32; n + 1]; m + 1];
        for (j, x) in d[0].iter_mut().enumerate() {
            *x = j as u32;
        }
        for i in 1..=m {
            d[i][0] = if fs { 0 } else { i as u32 };
            for j in 1..=n {
                let mis = (q[j - 1] != r[i - 1] || q[j - 1] > 3) as u32;
                d[i][j] = (d[i - 1][j - 1] + mis).min(d[i - 1][j] + 1).min(d[i][j - 1] + 1);
            }
        }
        if fe { (0..=m).map(|i| d[i][n]).min().unwrap() } else { d[m][n] }
    }

    #[test]
    fn family_identity_matches_plain_dp() {
        let mut g = Rng(0xfa_1d);
        for case in 0..300 {
            let l = 8 + (g.next() % 150) as usize;
            let f = g.seq(l);
            let strand = case % 2 == 0;
            let fo = if strand { f.clone() } else { revcomp(&f) };
            let r = (g.next() % l as u64) as usize;
            let c = g.mutate(&rotate(&fo, r), case % 12);
            let n = 1 + (g.next() % 7) as usize;
            let mut pieces: Vec<Vec<u8>> = (0..n).map(|_| g.mutate(&c, (case % 25) as u64)).collect();
            // partial first and last copies
            let cut = (g.next() as usize) % (pieces[0].len() + 1);
            pieces[0].drain(..cut);
            if n > 1 {
                let keep = (g.next() as usize) % (pieces[n - 1].len() + 1);
                pieces[n - 1].truncate(keep);
            }
            let start = 1000;
            let (s, copies) = lay(start, &pieces);
            let a = array(0, start, c.clone(), copies, strand);
            let fam = Family { consensus: f.clone(), members: vec![0], total_bp: a.len(), n_seqs: 1 };
            let bases = Packed::new(&s);
            let (d, _) = one_array(&a, &fam, &bases, true, false, 0);
            let (dh, proj) = one_array(&a, &fam, &bases, true, l >= 2, 0);
            assert_eq!(d, dh, "case {case}: the traceback path gives the same costs");
            let (ccost, off) = circular_start(&c, &fo);
            let gr = rotate(&fo, off);
            for (k, p) in pieces.iter().enumerate() {
                let ends = match (k == 0, k + 1 == n) {
                    (true, true) => Ends::Infix,
                    (true, false) => Ends::FreeStart,
                    (false, true) => Ends::FreeEnd,
                    (false, false) => Ends::Global,
                };
                assert_eq!(d.costs[k], dp(p, &gr, ends), "case {case}, copy {k} of {n}");
            }
            // the statistics, written out
            let ids: Vec<f64> =
                a.copies.iter().zip(&d.costs).map(|(c, &k)| 1.0 - k as f64 / (c.len() as usize).max(l) as f64).map(|x| x.max(0.0)).collect();
            let w: f64 = a.copies.iter().map(|c| c.len() as f64).sum();
            let mean = if w > 0.0 { a.copies.iter().zip(&ids).map(|(c, x)| c.len() as f64 * x).sum::<f64>() / w } else { 0.0 };
            assert!((d.identity - mean).abs() < 1e-12, "case {case}");
            let mut mid: Vec<f64> = if n > 2 { ids[1..n - 1].to_vec() } else { ids.clone() };
            mid.sort_by(f64::total_cmp);
            assert_eq!(d.identity_median, mid[mid.len() / 2], "case {case}");
            assert_eq!(d.consensus_identity, 1.0 - ccost as f64 / c.len().max(l) as f64);
            let got: Vec<f64> = d.identities(&a).collect();
            assert_eq!(got, ids, "case {case}");
            // the monomers, re-cut at the family consensus's start, cover
            // the array: n + 1 of them, or n when the last is empty
            let (set, spans) = proj.unwrap();
            assert!(set.len() == n || set.len() == n + 1, "case {case}: {} monomers from {n} copies", set.len());
            assert!(spans.windows(2).all(|x| x[0].1 <= x[1].0 || x[0].0 == x[0].1 || x[1].0 == x[1].1), "case {case}");
        }
    }

    /// Exact runs on arrays laid out by hand: an HOR of three units in
    /// one phase, its inversion on another sequence, a copy with one variant
    /// per monomer on a third, and an unrelated HOR beside the first.
    #[test]
    fn hor_pairs_exact_on_laid_out_arrays() {
        let mut g = Rng(0x40e5);
        let l = 120;
        let f = g.seq(l);
        let u: Vec<Vec<u8>> = (0..3).map(|_| g.subst(&f, 10)).collect();
        let v: Vec<Vec<u8>> = (0..2).map(|_| g.subst(&f, 12)).collect();
        let hor = |reps: usize| -> Vec<Vec<u8>> { (0..reps).flat_map(|_| u.iter().cloned()).collect() };
        let stream = |ms: &[Vec<u8>]| -> Vec<u8> { ms.concat() };
        // A0, sequence 0 at 500: 12 monomers, its consensus in phase 30, so
        // its copies start 30 bp into each monomer
        let m0 = hor(4);
        let s0 = stream(&m0);
        let r0 = 30;
        let pieces0: Vec<Vec<u8>> = (0..12).map(|k| s0[r0 + k * l..(r0 + (k + 1) * l).min(s0.len())].to_vec()).collect();
        let (seq0a, c0) = lay(500 + r0, &pieces0);
        let a0 = array(0, 500 + r0, rotate(&f, r0), c0, true);
        // A3, sequence 0 at 5000: an unrelated HOR (v0 v1) x 3
        let m3: Vec<Vec<u8>> = (0..3).flat_map(|_| v.iter().cloned()).collect();
        let (seq0b, c3) = lay(5000, &m3);
        let a3 = array(0, 5000, f.clone(), c3, true);
        // A1, sequence 1 at 200: the HOR twice, reverse-complemented
        let s1 = revcomp(&stream(&hor(2)));
        let pieces1: Vec<Vec<u8>> = s1.chunks(l).map(|x| x.to_vec()).collect();
        let (seq1, c1) = lay(200, &pieces1);
        let a1 = array(1, 200, revcomp(&f), c1, false);
        // A2, sequence 2 at 0: the HOR twice, one substitution per monomer
        let m2: Vec<Vec<u8>> = hor(2)
            .into_iter()
            .enumerate()
            .map(|(k, mut x)| {
                x[7 + 11 * k] = (x[7 + 11 * k] + 1) % 4;
                x
            })
            .collect();
        let (seq2, c2) = lay(0, &m2);
        let a2 = array(2, 0, f.clone(), c2, true);
        let arrays = vec![a0, a3, a1, a2];
        let bases = vec![Packed::new(&seq0a), Packed::new(&seq0b), Packed::new(&seq1), Packed::new(&seq2)];
        let fam = Family { consensus: f.clone(), members: vec![0, 1, 2, 3], total_bp: 0, n_seqs: 3 };
        let hp = HorPairParams { max_div: 0.03, min_run: 3, min_unit: 50, max_unit: 5000 };
        let an = Analyses { family_divergence: true, templates: None, hor_pairs: Some(hp.clone()), superfamilies: None };
        let res = run(&arrays, &[fam], &bases, &an, true);
        // the monomers expected, cut where the family consensus starts
        let unk = |x: &[u8], from: usize| -> Vec<u8> { (0..l).map(|p| if p < from { UNKNOWN } else { x[p] }).collect() };
        let mut syms: Vec<Vec<u8>> = Vec::new();
        let mut tracks: Vec<u32> = Vec::new();
        let mut spans: Vec<(usize, usize, usize)> = Vec::new(); // array, start, end
        // A0: the first monomer known from 30 on, then 11 whole ones
        syms.push(unk(&m0[0], r0));
        spans.push((0, 500 + r0, 500 + l));
        for (k, x) in m0.iter().enumerate().skip(1) {
            syms.push(x.clone());
            spans.push((0, 500 + k * l, 500 + (k + 1) * l));
        }
        tracks.extend([0; 12]);
        for (k, x) in m3.iter().enumerate() {
            syms.push(x.clone());
            spans.push((1, 5000 + k * l, 5000 + (k + 1) * l));
            tracks.push(1);
        }
        // A1 in its sequence's order: the units backwards
        for (k, x) in hor(2).iter().rev().enumerate() {
            syms.push(x.clone());
            spans.push((2, 200 + k * l, 200 + (k + 1) * l));
            tracks.push(2);
        }
        for (k, x) in m2.iter().enumerate() {
            syms.push(x.clone());
            spans.push((3, k * l, (k + 1) * l));
            tracks.push(3);
        }
        let seq_of = [0usize, 0, 1, 2];
        let strand_of = [true, true, false, true];
        let strands: Vec<bool> = tracks.iter().map(|&t| strand_of[t as usize]).collect();
        let want_runs = naive(&syms, &tracks, &strands, &hp);
        let block = |first: usize, len: usize| {
            let ai = spans[first].0;
            Block { array: ai, seq: seq_of[ai], start: spans[first].1, end: spans[first + len - 1].2, strand: strand_of[ai] }
        };
        let want: Vec<HorPair> = want_runs
            .iter()
            .map(|x| {
                let (i, j, len) = (x.i as usize, x.j as usize, x.len as usize);
                HorPair {
                    family: 0,
                    a: block(i, len),
                    b: block(if x.inverted { j + 1 - len } else { j }, len),
                    monomers: len,
                    inverted: x.inverted,
                    mismatches: x.mismatches,
                    max_mismatches: x.max_mismatches,
                    unit_len: l,
                }
            })
            .collect();
        let got = res.hor_pairs.as_ref().unwrap();
        assert_eq!(got.iter().collect::<Vec<_>>(), want);
        assert_eq!(got.len(), want.len());
        assert_eq!(got.of_family(0).count(), want.len());
        assert_eq!(got.of_family(1).count(), 0);
        // what the layout promises: parallel runs every 3 monomers within
        // A0, A1 inverted against A0, A2 parallel to A0 with one difference
        // per pair, A3 paired with nothing outside itself
        let hp = res.hor_pairs.unwrap();
        assert!(hp.iter().any(|x| x.a.array == 0 && x.b.array == 0 && !x.inverted && x.b.start - x.a.start == 3 * l && x.monomers == 8));
        assert!(hp.iter().any(|x| x.a.array == 0 && x.b.array == 2 && x.inverted && x.monomers == 6 && x.mismatches == 0));
        assert!(hp.iter().any(|x| x.a.array == 0 && x.b.array == 3 && !x.inverted && x.monomers == 6 && x.mismatches == 6));
        assert!(hp.iter().all(|x| (x.a.array == 1) == (x.b.array == 1)));
        assert!(hp.iter().all(|x| x.a.array != 1 || (x.b.start - x.a.start) % (2 * l) == 0));
        // the family identities: every copy against the family consensus
        let d = res.divergence.unwrap();
        assert_eq!(d.len(), 4);
        assert!(d.iter().all(|x| x.identity > 0.8 && x.identity < 0.95), "{d:?}");
    }
}
