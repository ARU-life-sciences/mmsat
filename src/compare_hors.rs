//! Higher-order repeat (HOR) units compared across groups
//! ([`CompareParams::hors`], `mmsat compare --hors`).
//!
//! Monomers tell which monomer types two groups share; HOR units tell
//! whether they share the order the types come in. Two groups can build
//! their HORs from the same monomer types (as human and chimpanzee alpha
//! satellite build theirs from suprachromosomal families 1 to 3) and still
//! hold different HORs.
//!
//! **Units.** An array's HOR period ([`super::CrossArray::hor_period`], in
//! monomers of the shared consensus) is `find`'s: its `hor_mult` for an
//! array called at the monomer, k (times its `hor_mult`, if any) for one
//! called at a unit of k monomers, and `hor_mult` / k for one called at
//! 1/k of the monomer when k divides it. Its monomers on the shared
//! consensus, in the consensus's orientation (from its last, for an array
//! on the other strand), are cut into units of that many consecutive
//! monomers, from the first monomer with known bases at 1 −
//! [`CompareParams::max_unknown`] of its positions or more; a unit is
//! *eligible* when it has known bases at that share of its positions.
//!
//! **Nearest relatives.** For up to [`CompareParams::sample`] eligible units
//! of each group (evenly spaced over the group's monomers in units, so that
//! an array counts by its monomers, not by its number of units), the fewest
//! differences, at positions known
//! in both and summed over the unit's monomers, to a stretch of as many
//! consecutive monomers, in order, of an array on another sequence of its
//! group (`within`) and of each other group's arrays (`between`). Every
//! start in every array of the family is tried, whatever that array's own
//! period, or none, among stretches with known bases at the share above: so
//! the phase units are cut at does not matter, and units of different
//! lengths in two groups are compared rather than left out (a unit of 12
//! monomers against 12 consecutive monomers of an 11-monomer HOR: the
//! stretch lacks one of its monomers and differs there). A unit is
//! *private* to its group as a monomer is, per position: its nearest in
//! the other group has at least [`CompareParams::private_ratio`] times the
//! differences of its nearest at home, plus [`CompareParams::private_add`]
//! per monomer of the unit. It *shares its type* with the other group when
//! its nearest there differs at no more than [`HorParams::shared_div`] of
//! its positions. The call, from the private shares of eligible units, and
//! its support (the same bootstrap draws of sequences, the nearest relatives
//! found again among the sequences drawn) follow the monomer-level rules.
//!
//! The cost is the sampled units times the monomers of the family, each
//! stretch stopping once over the fewest so far (one XOR/popcount per
//! monomer pair, AVX2 where the CPU has it), less the stretches skipped as
//! [`MonomerSet::nearest_run`] does: in an array of HORs, a stretch one
//! period on is nearly the same, so one summed in full bounds the next.
//!
//! **Assignment** ([`HorParams::assign`]). The sequences at each sampled
//! unit's fewest differences in each group come from the same list of
//! per-sequence differences the replicates use (with `--replicates 0` it is
//! made for them), before the replicates count further sequences in full;
//! the rows are made in `src/compare_hor_assign.rs`. The HOR comparison's
//! own rows are the same with or without it.

use super::hor_assign::{HorAssign, HorSeqNeighbours, Orthologue, UnitNear, Units, orthologues_of};
use super::{CALLS, Call, CompareParams, Comparison, EXACT, FamWork, call_of, draw_counts, is_private, median, num};
use crate::array::Array;
use crate::hor_pairs::MonomerSet;
use crate::multiples::Multiple;
use rayon::prelude::*;
use std::io::{self, Write};

/// Settings of the HOR-level comparison ([`CompareParams::hors`]).
#[derive(Clone, Debug)]
pub struct HorParams {
    /// A unit shares its type with another group when its nearest relative
    /// there differs at no more than this fraction of its positions
    /// (default 0.03).
    pub shared_div: f64,
    /// Where each sampled unit's nearest relatives are, by group and by
    /// sequence, and how often on an orthologue of its sequence
    /// ([`Comparison::hor_assign`], [`Comparison::hor_sequences`]; default
    /// false). The HOR comparison's own rows are the same either way.
    pub assign: bool,
    /// With `assign`: orthology labels of sequences ([`Orthologue`]);
    /// sequences sharing a label are orthologues. Empty (the default): no
    /// orthologue columns.
    pub orthologues: Vec<Orthologue>,
}

impl Default for HorParams {
    fn default() -> Self {
        Self { shared_div: 0.03, assign: false, orthologues: Vec::new() }
    }
}

/// A family's rows of the HOR comparison, and with [`HorParams::assign`] of
/// the assignment.
#[derive(Default)]
pub(super) struct HorOut {
    pub(super) stats: Vec<HorStats>,
    pub(super) assign: Vec<HorAssign>,
    pub(super) seqs: Vec<HorSeqNeighbours>,
}

/// A sampled unit as the fold leaves it: (sample index, present group,
/// fewest differences to each group, monomers, with [`HorParams::assign`]
/// the sequences at them and the fewest to an orthologue per group).
type Found = (usize, usize, Vec<u32>, usize, Option<(Vec<Vec<u32>>, Vec<u32>)>);

/// Two groups in an analysed family with HOR units, compared unit by unit
/// (notes at the top of `src/compare_hors.rs`). Fields in pairs are for
/// `groups[0]` and `groups[1]`; NaN where there was nothing to measure.
#[derive(Clone, Debug)]
pub struct HorStats {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// The two groups, in the order of [`Comparison::groups`].
    pub groups: [usize; 2],
    /// The shared consensus's length.
    pub unit_len: usize,
    /// Arrays with a HOR period.
    pub hor_arrays: [usize; 2],
    /// Monomers in them.
    pub hor_monomers: [usize; 2],
    /// The period (monomers) of most of the monomers in the group's eligible
    /// units (ties to the shorter); 0 without.
    pub period: [usize; 2],
    /// Eligible units.
    pub units: [usize; 2],
    /// Units whose nearest relatives were looked for.
    pub sampled: [usize; 2],
    /// Median differences per position from a sampled unit to the nearest
    /// stretch of its own group on another sequence.
    pub nn_within: [f64; 2],
    /// The same to the nearest stretch of the other group.
    pub nn_between: [f64; 2],
    /// The share of sampled units whose nearest stretch in the other group
    /// differs at no more than [`HorParams::shared_div`] of their positions.
    pub shared: [f64; 2],
    /// The share of sampled units private to their group.
    pub private: [f64; 2],
    /// The reading, by the monomer-level rules on units.
    pub call: Call,
    /// For [`Call::Takeover`]: the group with fewer private units.
    pub donor: Option<usize>,
    /// The share of bootstrap replicates giving `call`; NaN without.
    pub support: f64,
    /// The call most replicates gave other than `call`.
    pub alt_call: Option<Call>,
    /// The share of replicates giving `alt_call`; NaN without replicates.
    pub alt_support: f64,
}

/// An array's HOR period in monomers of the shared consensus, its family's
/// unit being `m` of it ([module notes](self)); 0 without one.
pub(super) fn period(a: &Array, m: Multiple) -> usize {
    let h = a.hor.as_ref().map_or(1, |h| h.mult.max(1));
    let p = match m {
        Multiple::Times(k) => k.max(1) * h,
        Multiple::Part(k) if h % k == 0 => h / k,
        Multiple::Part(_) => 1,
    };
    if p >= 2 { p as usize } else { 0 }
}

/// Up to `n` of the units of lengths `lens`, evenly spaced over their
/// monomers (all when there are no more than `n`): an array's units are
/// drawn by its monomers, not by their number, so arrays of short units
/// weigh no more than arrays of long ones.
fn spaced_by(lens: &[usize], n: usize) -> Vec<usize> {
    if lens.len() <= n {
        return (0..lens.len()).collect();
    }
    let mut cum = Vec::with_capacity(lens.len());
    let mut t = 0u64;
    for &x in lens {
        cum.push(t);
        t += x as u64;
    }
    let mut out: Vec<usize> = (0..n as u64).map(|k| cum.partition_point(|&c| c <= k * t / n as u64) - 1).collect();
    out.dedup();
    out
}

/// Units whose nearest relatives are looked for together: each block of
/// [`BLOCK`] starts of an array is read from memory once for all of them.
const CHUNK: usize = 16;

/// Starts of stretches in a block.
const BLOCK: usize = 1024;

/// A sampled unit: its monomers (indices into the set), its group, the
/// most unknown positions of a stretch it is compared with, and its
/// sequence.
struct Unit<'a> {
    q: &'a [u32],
    group: usize,
    mu: u32,
    me: usize,
}

/// A family's arrays laid out for stretches of monomers.
struct Layout<'a> {
    set: &'a MonomerSet,
    /// every array's monomers (indices into `set`) in the shared consensus's
    /// orientation, array a's at `at[a]..at[a + 1]`
    ord: Vec<u32>,
    /// unknown positions before each of them, array a's at
    /// `at[a] + a..=at[a + 1] + a`
    pre: Vec<u32>,
    /// differences between each monomer and the one `per[a]` on, summed
    /// before each monomer, laid out as `pre`
    sft: Vec<u32>,
    /// each array's HOR period, or 1
    per: Vec<usize>,
    at: Vec<usize>,
    /// arrays of each sequence, numbered across the present groups (group
    /// h's sequences at `off[h]..off[h + 1]`)
    seq_arrays: Vec<Vec<usize>>,
    off: Vec<usize>,
}

impl Layout<'_> {
    fn ord(&self, a: usize) -> &[u32] {
        &self.ord[self.at[a]..self.at[a + 1]]
    }

    fn pre(&self, a: usize) -> &[u32] {
        &self.pre[self.at[a] + a..=self.at[a + 1] + a]
    }

    /// Array a's shift for [`MonomerSet::nearest_run`].
    fn shift(&self, a: usize) -> Option<(usize, &[u32])> {
        Some((self.per[a], &self.sft[self.at[a] + a..=self.at[a + 1] + a]))
    }

    /// The fewest differences of unit `q` to a stretch of sequence `t` with
    /// at most `mu` unknown positions, when under `bound` (else `bound`);
    /// `None` when the sequence has no such stretch.
    fn to_seq(&self, q: &[u32], t: usize, mu: u32, bound: u32) -> Option<u32> {
        let mut best = None;
        let mut b = bound;
        for &a in &self.seq_arrays[t] {
            if let Some(d) = self.set.nearest_run(q, self.ord(a), self.pre(a), self.shift(a), mu, 0..self.at[a + 1] - self.at[a], b) {
                b = d;
                best = Some(b);
            }
        }
        best
    }

    /// [`Layout::to_seq`] for every unit of `us` but those on sequence `t`,
    /// a block of starts at a time: each unit's fewest differences under
    /// its `b` go in its `b`, and `found` is set when the sequence has a
    /// stretch for it.
    fn to_seq_all(&self, us: &[Unit], t: usize, b: &mut [u32], found: &mut [bool]) {
        for &a in &self.seq_arrays[t] {
            let (ord, pre, shift) = (self.ord(a), self.pre(a), self.shift(a));
            for s in (0..ord.len()).step_by(BLOCK) {
                for (i, u) in us.iter().enumerate().filter(|x| x.1.me != t) {
                    if let Some(d) = self.set.nearest_run(u.q, ord, pre, shift, u.mu, s..s + BLOCK, b[i]) {
                        b[i] = d;
                        found[i] = true;
                    }
                }
            }
        }
    }

    /// Each unit's fewest differences to each group (its own leaving out its
    /// sequence; `u32::MAX` for none), in one pass over the group that stops
    /// each stretch once over the fewest so far.
    fn nearest(&self, us: &[Unit]) -> Vec<Vec<u32>> {
        let ng = self.off.len() - 1;
        let mut d = vec![vec![u32::MAX; ng]; us.len()];
        let (mut b, mut found) = (vec![0; us.len()], vec![false; us.len()]);
        for h in 0..ng {
            b.fill(u32::MAX);
            for t in self.off[h]..self.off[h + 1] {
                self.to_seq_all(us, t, &mut b, &mut found);
            }
            for (x, &y) in d.iter_mut().zip(&b) {
                x[h] = y;
            }
        }
        d
    }

    /// Each unit's fewest differences to each sequence but its own, as
    /// [`FamWork::per_sequence`] gives a monomer's: in `near[i]` as
    /// (differences, sequence, exact), group h's at
    /// `bounds[i][h]..bounds[i][h + 1]`, nearest first, only the [`EXACT`]
    /// nearest of a group so far counted in full.
    fn per_sequence(&self, us: &[Unit], near: &mut [Vec<(u32, u32, bool)>], bounds: &mut [Vec<usize>]) {
        let n = us.len();
        for i in 0..n {
            near[i].clear();
            bounds[i].clear();
            bounds[i].push(0);
        }
        let mut least = vec![[u32::MAX; EXACT]; n];
        let (mut bound, mut b, mut found) = (vec![0; n], vec![0; n], vec![false; n]);
        for h in 0..self.off.len() - 1 {
            least.fill([u32::MAX; EXACT]);
            for t in self.off[h]..self.off[h + 1] {
                for i in 0..n {
                    bound[i] = least[i][EXACT - 1].saturating_add(1);
                    b[i] = bound[i];
                }
                found.fill(false);
                self.to_seq_all(us, t, &mut b, &mut found);
                for i in (0..n).filter(|&i| found[i]) {
                    let (d, least) = (b[i], &mut least[i]);
                    let exact = d < bound[i];
                    if exact {
                        let at = least.partition_point(|&x| x < d);
                        least.copy_within(at..EXACT - 1, at + 1);
                        least[at] = d;
                    }
                    near[i].push((d, t as u32, exact));
                }
            }
            for i in 0..n {
                let s = bounds[i][h];
                near[i][s..].sort_unstable();
                bounds[i].push(near[i].len());
            }
        }
    }

    /// The fewest differences of unit `q` to the sequences `drawn` keeps of
    /// one group, from its part of [`Layout::per_sequence`]'s list, as
    /// [`FamWork::first_drawn`] for a monomer.
    fn first_drawn(&self, q: &[u32], mu: u32, seg: &mut [(u32, u32, bool)], drawn: impl Fn(u32) -> bool) -> Option<u32> {
        loop {
            let i = seg.iter().position(|x| drawn(x.1))?;
            let (d, t, exact) = seg[i];
            if exact {
                return Some(d);
            }
            seg[i] = (self.to_seq(q, t as usize, mu, u32::MAX).expect("a stretch, as before"), t, true);
            seg[i..].sort_unstable();
        }
    }

    /// For [`HorParams::assign`]: the sequences at unit `u`'s fewest
    /// differences in each group, from its part of
    /// [`Layout::per_sequence`]'s list (where those at a group's fewest are
    /// always counted in full), and its fewest differences to a stretch of
    /// each group on a sequence of `orth` (sorted; `u32::MAX` for none),
    /// counted in full: a sequence not counted in full in the list has at
    /// least the differences listed, so it is counted only when that is
    /// under the fewest so far.
    fn unit_near(&self, u: &Unit, near: &[(u32, u32, bool)], bounds: &[usize], orth: &[u32]) -> (Vec<Vec<u32>>, Vec<u32>) {
        let ng = bounds.len() - 1;
        let mut at = Vec::with_capacity(ng);
        let mut od = vec![u32::MAX; ng];
        for g in 0..ng {
            let seg = &near[bounds[g]..bounds[g + 1]];
            at.push(seg.iter().take_while(|x| x.0 == seg[0].0).map(|x| x.1).collect());
            if orth.is_empty() {
                continue;
            }
            let is_orth = |t: u32| orth.binary_search(&t).is_ok();
            let mut best = seg.iter().filter(|x| x.2 && is_orth(x.1)).map(|x| x.0).min().unwrap_or(u32::MAX);
            for &(d, t, exact) in seg {
                if !exact && d < best && is_orth(t) {
                    if let Some(x) = self.to_seq(u.q, t as usize, u.mu, best) {
                        best = x;
                    }
                }
            }
            od[g] = best;
        }
        (at, od)
    }
}

/// The HOR-level comparison of an analysed family: a row per pair of its
/// present groups of which one or both have eligible units; with
/// [`HorParams::assign`], the assignment's rows too, `labels` giving each
/// input's sequences' orthology labels (empty without).
pub(super) fn compare(w: &FamWork, cp: &CompareParams, hp: &HorParams, labels: &[Vec<Vec<u32>>]) -> HorOut {
    let l = w.unit();
    let set = &w.set;
    let np = w.present.len();
    let na = w.arrays.len();
    let pidx = |g: usize| w.present.iter().position(|x| x.0 == g).expect("a present group");
    let mut lay = Layout { set, ord: Vec::with_capacity(set.len()), pre: Vec::with_capacity(set.len() + na), sft: Vec::new(), per: Vec::new(), at: Vec::with_capacity(na + 1), seq_arrays: Vec::new(), off: vec![0] };
    let mut seq_of = vec![0usize; na];
    let mut seq_group: Vec<usize> = Vec::new();
    for a in 0..na {
        let x = &w.arrays[a];
        lay.at.push(lay.ord.len());
        let (lo, hi) = (w.mono[a].0 as u32, w.mono[a].1 as u32);
        if x.strand {
            lay.ord.extend(lo..hi);
        } else {
            lay.ord.extend((lo..hi).rev());
        }
        let mut u = 0u32;
        lay.pre.push(0);
        for i in lay.at[a]..lay.ord.len() {
            u += set.unknown(lay.ord[i] as usize);
            lay.pre.push(u);
        }
        // arrays of one sequence are adjacent, in group order
        if a == 0 || (w.arrays[a - 1].input, w.arrays[a - 1].seq) != (x.input, x.seq) {
            lay.seq_arrays.push(Vec::new());
            seq_group.push(pidx(x.group));
        }
        seq_of[a] = lay.seq_arrays.len() - 1;
        lay.seq_arrays.last_mut().expect("just pushed").push(a);
    }
    lay.at.push(lay.ord.len());
    for h in 0..np {
        lay.off.push(seq_group.partition_point(|&g| g <= h));
    }
    let max_unk = |h: usize| (cp.max_unknown * (h * l) as f64 + 1e-9).floor() as u32;
    // eligible units of each present group, (array, first monomer in its
    // `ord`), and of each sequence
    let mut units: Vec<Vec<(u32, u32)>> = vec![Vec::new(); np];
    let mut seq_units = vec![0usize; lay.seq_arrays.len()];
    let (mut hor_arrays, mut hor_monomers) = (vec![0usize; np], vec![0usize; np]);
    let mut periods: Vec<Vec<(usize, usize)>> = vec![Vec::new(); np];
    for a in 0..na {
        let h = w.arrays[a].hor_period;
        if h < 2 {
            continue;
        }
        let k = pidx(w.arrays[a].group);
        let n = lay.at[a + 1] - lay.at[a];
        hor_arrays[k] += 1;
        hor_monomers[k] += n;
        let pre = lay.pre(a);
        let Some(first) = (0..n).find(|&s| pre[s + 1] - pre[s] <= max_unk(1)) else { continue };
        let (mu, before) = (max_unk(h), units[k].len());
        for s in (first..n.saturating_sub(h - 1)).step_by(h) {
            if pre[s + h] - pre[s] <= mu {
                units[k].push((a as u32, s as u32));
            }
        }
        let got = units[k].len() - before;
        seq_units[seq_of[a]] += got;
        match periods[k].iter_mut().find(|x| x.0 == h) {
            Some(x) => x.1 += got * h,
            None => periods[k].push((h, got * h)),
        }
    }
    if units.iter().all(Vec::is_empty) {
        return HorOut::default();
    }
    // each array's differences to itself one HOR period on, to skip stretches
    lay.per = w.arrays.iter().map(|x| x.hor_period.max(1)).collect();
    let sft: Vec<Vec<u32>> = (0..na)
        .into_par_iter()
        .map(|a| {
            let (ord, p) = (lay.ord(a), lay.per[a]);
            let mut v = Vec::with_capacity(ord.len() + 1);
            let mut d = 0u32;
            v.push(0);
            for i in 0..ord.len() {
                if i + p < ord.len() {
                    d += set.mismatches_known(ord[i] as usize, ord[i + p] as usize);
                }
                v.push(d);
            }
            v
        })
        .collect();
    lay.sft = sft.concat();
    // for the assignment: each sequence's labels and orthologues
    let ns = lay.seq_arrays.len();
    let seq_labels: Vec<Vec<u32>> = if hp.assign {
        lay.seq_arrays
            .iter()
            .map(|v| {
                let x = &w.arrays[v[0]];
                labels.get(x.input).and_then(|s| s.get(x.seq)).cloned().unwrap_or_default()
            })
            .collect()
    } else {
        Vec::new()
    };
    let orth = if hp.assign { orthologues_of(&seq_labels) } else { Vec::new() };
    let orth = &orth;
    // evenly spaced over the group's monomers in units, so that an array
    // counts by its monomers whatever its period
    let samples: Vec<(usize, u32, u32)> = units
        .iter()
        .enumerate()
        .flat_map(|(k, u)| {
            let lens: Vec<usize> = u.iter().map(|x| w.arrays[x.0 as usize].hor_period).collect();
            spaced_by(&lens, cp.sample).into_iter().map(move |i| (k, u[i].0, u[i].1))
        })
        .collect();
    let reps = cp.replicates;
    let counts = draw_counts(cp.seed, w.key(), reps, &lay.off);
    // as in FamWork::nearest: per sample (index, group, fewest differences to
    // each group, period); the replicates' tallies at ((r * np + x) * np + y) * 2
    let tlen = reps * np * np * 2;
    let lay = &lay;
    let (mut res, tally) = samples
        .par_chunks(CHUNK)
        .enumerate()
        .fold(
            || (Vec::new(), vec![0u32; tlen], Vec::new(), Vec::new()),
            |(mut res, mut tally, mut near, mut bounds): (Vec<Found>, Vec<u32>, Vec<Vec<(u32, u32, bool)>>, Vec<Vec<usize>>), (ci, chunk)| {
                let us: Vec<Unit> = chunk
                    .iter()
                    .map(|&(k, a, s)| {
                        let (a, s) = (a as usize, s as usize);
                        let h = w.arrays[a].hor_period;
                        Unit { q: &lay.ord(a)[s..s + h], group: k, mu: max_unk(h), me: seq_of[a] }
                    })
                    .collect();
                if reps == 0 && !hp.assign {
                    for (j, (u, d)) in us.iter().zip(lay.nearest(&us)).enumerate() {
                        res.push((ci * CHUNK + j, u.group, d, u.q.len(), None));
                    }
                    return (res, tally, near, bounds);
                }
                near.resize_with(us.len(), Vec::new);
                bounds.resize_with(us.len(), Vec::new);
                lay.per_sequence(&us, &mut near, &mut bounds);
                for (j, u) in us.iter().enumerate() {
                    let (near, bounds, k, h) = (&mut near[j], &bounds[j], u.group, u.q.len());
                    let d: Vec<u32> = (0..np).map(|g| near[bounds[g]..bounds[g + 1]].first().map_or(u32::MAX, |x| x.0)).collect();
                    // before the replicates, which count some sequences in full
                    let found = hp.assign.then(|| lay.unit_near(u, near, bounds, &orth[u.me]));
                    res.push((ci * CHUNK + j, k, d, h, found));
                    let add = cp.private_add.saturating_mul(h as u32);
                    for r in 0..reps {
                        let c = &counts[r * ns..(r + 1) * ns];
                        let wt = c[u.me];
                        if wt == 0 {
                            continue;
                        }
                        let drawn = |t: u32| c[t as usize] > 0;
                        let Some(own) = lay.first_drawn(u.q, u.mu, &mut near[bounds[k]..bounds[k + 1]], drawn) else { continue };
                        for g in (0..np).filter(|&g| g != k) {
                            if let Some(oth) = lay.first_drawn(u.q, u.mu, &mut near[bounds[g]..bounds[g + 1]], drawn) {
                                let t = ((r * np + k) * np + g) * 2;
                                tally[t] += wt;
                                tally[t + 1] += wt * u32::from(is_private(own, oth, cp.private_ratio, add));
                            }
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
    let period_of = |k: usize| periods[k].iter().max_by(|x, y| x.1.cmp(&y.1).then(y.0.cmp(&x.0))).map_or(0, |x| x.0);
    let mut out = Vec::with_capacity(np * np.saturating_sub(1) / 2);
    for a in 0..np {
        for b in a + 1..np {
            // a pair with no units on either side has nothing to say
            if units[a].is_empty() && units[b].is_empty() {
                continue;
            }
            let mut p = HorStats {
                family: w.family,
                groups: [w.present[a].0, w.present[b].0],
                unit_len: l,
                hor_arrays: [hor_arrays[a], hor_arrays[b]],
                hor_monomers: [hor_monomers[a], hor_monomers[b]],
                period: [period_of(a), period_of(b)],
                units: [units[a].len(), units[b].len()],
                sampled: [0; 2],
                nn_within: [f64::NAN; 2],
                nn_between: [f64::NAN; 2],
                shared: [f64::NAN; 2],
                private: [f64::NAN; 2],
                call: Call::Few,
                donor: None,
                support: f64::NAN,
                alt_call: None,
                alt_support: f64::NAN,
            };
            for (side, (x, y)) in [(a, b), (b, a)].into_iter().enumerate() {
                let mine: Vec<&Found> = res.iter().filter(|r| r.1 == x).collect();
                let per = |r: &Found, d: u32| d as f64 / (r.3 * l) as f64;
                let within: Vec<f64> = mine.iter().filter(|r| r.2[x] != u32::MAX).map(|r| per(r, r.2[x])).collect();
                let between: Vec<f64> = mine.iter().filter(|r| r.2[y] != u32::MAX).map(|r| per(r, r.2[y])).collect();
                let shared = mine.iter().filter(|r| r.2[y] != u32::MAX && r.2[y] as f64 <= hp.shared_div * (r.3 * l) as f64 + 1e-9).count();
                let (mut n, mut private) = (0usize, 0usize);
                for r in &mine {
                    let (own, oth) = (r.2[x], r.2[y]);
                    if own != u32::MAX && oth != u32::MAX {
                        n += 1;
                        private += usize::from(is_private(own, oth, cp.private_ratio, cp.private_add.saturating_mul(r.3 as u32)));
                    }
                }
                p.sampled[side] = mine.len();
                p.shared[side] = if between.is_empty() { f64::NAN } else { shared as f64 / between.len() as f64 };
                p.nn_within[side] = median(within);
                p.nn_between[side] = median(between);
                p.private[side] = if n > 0 { private as f64 / n as f64 } else { f64::NAN };
            }
            p.call = call_of(p.units, p.private);
            if p.call == Call::Takeover {
                p.donor = Some(if p.private[0] <= p.private[1] { p.groups[0] } else { p.groups[1] });
            }
            if reps > 0 {
                // eligible units of each group in each replicate
                let u = |r: usize, h: usize| -> usize { (lay.off[h]..lay.off[h + 1]).map(|t| counts[r * ns + t] as usize * seq_units[t]).sum() };
                let share = |r: usize, x: usize, y: usize| {
                    let t = ((r * np + x) * np + y) * 2;
                    if tally[t] > 0 { tally[t + 1] as f64 / tally[t] as f64 } else { f64::NAN }
                };
                let mut n = [0usize; 5];
                for r in 0..reps {
                    n[call_of([u(r, a), u(r, b)], [share(r, a, b), share(r, b, a)]) as usize] += 1;
                }
                let c = p.call;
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
            out.push(p);
        }
    }
    if !hp.assign {
        return HorOut { stats: out, ..HorOut::default() };
    }
    // each sequence's eligible monomers, where stretches start
    let elig: Vec<usize> = lay
        .seq_arrays
        .iter()
        .map(|v| {
            v.iter()
                .map(|&a| {
                    let pre = lay.pre(a);
                    pre.windows(2).filter(|x| x[1] - x[0] <= max_unk(1)).count()
                })
                .sum()
        })
        .collect();
    let seq_id = lay.seq_arrays.iter().map(|v| (w.arrays[v[0]].input, w.arrays[v[0]].seq)).collect();
    let near = res
        .into_iter()
        .map(|(i, group, d, len, found)| {
            let (at, orth) = found.expect("found with assign");
            UnitNear { group, me: seq_of[samples[i].1 as usize] as u32, len, d, at, orth }
        })
        .collect();
    let fam = Units {
        family: w.family,
        key: w.key(),
        unit_len: l,
        groups: w.present.iter().map(|x| x.0).collect(),
        off: lay.off.clone(),
        seq_id,
        elig,
        seq_units,
        labels: seq_labels,
        orth: orth.clone(),
        units: near,
    };
    let (assign, seqs) = super::hor_assign::rows(&fam, cp);
    HorOut { stats: out, assign, seqs }
}

/// Header of [`write_hors`].
pub const HORS_HEADER: &str = "#family\tcons_len\tgroup1\tgroup2\thor_arrays1\thor_arrays2\thor_monomers1\thor_monomers2\tperiod1\tperiod2\tunits1\tunits2\tsampled1\tsampled2\tnn_within1\tnn_within2\tnn_between1\tnn_between2\tshared1\tshared2\tprivate1\tprivate2\tcall\tdonor\tsupport\talt_call\talt_support";

/// One row per analysed family and pair of groups that both have it, one or
/// both with HOR units ([`Comparison::hors`], with [`CompareParams::hors`]).
pub fn write_hors<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{HORS_HEADER}")?;
    for p in &c.hors {
        let [a, b] = p.groups;
        writeln!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            p.family + 1,
            p.unit_len,
            c.groups[a],
            c.groups[b],
            p.hor_arrays[0],
            p.hor_arrays[1],
            p.hor_monomers[0],
            p.hor_monomers[1],
            p.period[0],
            p.period[1],
            p.units[0],
            p.units[1],
            p.sampled[0],
            p.sampled[1],
            num(p.nn_within[0]),
            num(p.nn_within[1]),
            num(p.nn_between[0]),
            num(p.nn_between[1]),
            num(p.shared[0]),
            num(p.shared[1]),
            num(p.private[0]),
            num(p.private[1]),
            p.call.as_str(),
            p.donor.map_or("-", |g| c.groups[g].as_str()),
            num(p.support),
            p.alt_call.map_or("-", Call::as_str),
            num(p.alt_support),
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::spaced_by;

    /// Units are drawn by their monomers: an array of long units holds as
    /// many of the draws as its share of the monomers.
    #[test]
    fn units_are_spaced_by_their_monomers() {
        assert_eq!(spaced_by(&[2, 2, 2], 5), vec![0, 1, 2]);
        // 100 units of 2 monomers, then 10 of 20: half the monomers each
        let lens: Vec<usize> = [vec![2; 100], vec![20; 10]].concat();
        let got = spaced_by(&lens, 20);
        assert_eq!(got.iter().filter(|&&i| i < 100).count(), 10);
        assert_eq!(got.iter().filter(|&&i| i >= 100).count(), 10);
        // more draws than long units: each long unit once
        let got = spaced_by(&lens, 100);
        assert_eq!(got.iter().filter(|&&i| i >= 100).count(), 10);
        assert!(got.windows(2).all(|x| x[0] < x[1]));
    }
}
