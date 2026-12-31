//! Where each sampled HOR unit's nearest relative lives, by group and by
//! sequence, and whether it is on an orthologue of the unit's sequence
//! ([`HorParams::assign`](super::HorParams::assign), `mmsat compare --hors
//! --hor-assign`): [`HorAssign`] (`compare_hor_assign.tsv`) and
//! [`HorSeqNeighbours`] (`compare_hor_sequences.tsv`). A child module of
//! [`super`], reading the nearest relatives that the HOR comparison
//! (`src/compare_hors.rs`) finds for its sampled units.
//!
//! **Nearest relatives.** Each unit sampled for the HOR comparison has, in
//! each group, a fewest number of differences to a stretch of as many
//! consecutive monomers (its own group leaving out its sequence), and the
//! sequences holding the stretches at those fewest differences, all counted
//! in full (ties kept). Distances are those of the HOR comparison: a unit is
//! set against every start of every array of the family, whatever that
//! array's period, so the phase a unit was cut at does not matter, and a
//! unit of h monomers set against h consecutive monomers of a HOR of
//! another period differs where the two part.
//!
//! **By group** ([`HorAssign::share`]), as `compare_assign.tsv` for
//! monomers: a unit's nearest relative is in the group or groups at its
//! fewest differences, ties split; `expected` is the group's eligible
//! monomers (where stretches start) over all eligible monomers but those of
//! the unit's own sequence, averaged over the units.
//!
//! **By sequence** ([`HorSeqNeighbours`]), as `compare_sequences.tsv`: for
//! each sequence with sampled units and each group, the sequences holding
//! the nearest relatives there of its units (ties split), the first
//! [`TOP`].
//!
//! **Orthologues** ([`Orthologue`]). Sequences sharing a label are
//! orthologues (or, in one group, homologues); a sequence may have several
//! labels (human chromosome 2 both chimpanzee 2A's and 2B's). For a unit on
//! sequence S and a group Y holding an orthologue of S with eligible
//! monomers:
//! - `orth_share`: the share of such units whose nearest relative in Y is on
//!   an orthologue of S (ties among Y's sequences split);
//! - `orth_expected`: the share expected if a unit's nearest stretch in Y
//!   were drawn at random among those searched: the orthologues' eligible
//!   monomers over Y's (leaving out S), averaged over the units;
//!   `orth_expected_units` the same with eligible HOR units, a HOR unit of Y
//!   drawn at random;
//! - `orth_nn`: the fewest differences to a stretch on an orthologue,
//!   counted in full even when the orthologue is not the nearest (against
//!   `nn`, to the nearest stretch in Y).
//!
//! Units of one array are near-copies of one another, so they are not
//! independent; sequences are. The sequence-level test counts the sequences
//! of X with [`MIN_SEQ_UNITS`] such units or more whose sequence with the
//! largest share of their nearest relatives in Y is an orthologue
//! (`seqs_orth` of `seqs`). Its null deals the label sets of Y's labelled
//! sequences with eligible monomers out again at random among them (for Y =
//! X, those of X's, the sequence itself included): `seqs_expected` is the
//! exact expectation, and `p` the share of
//! [`CompareParams::permutations`] such deals (plus one, the deal
//! observed, over their number plus one) giving at least `seqs_orth`.
//! Deals are seeded by [`CompareParams::seed`], the family's consensus and
//! the pair of groups, so the same on any thread count and whatever the
//! family's number. A top sequence without a label
//! never matches under any deal.

use super::assign::TOP;
use super::{CompareParams, Comparison, Draws, InputInfo, Neighbour, median, num};
use std::collections::HashMap;
use std::io::{self, Write};

/// Sequences with fewer units with a relative in a group (and an orthologue
/// there) are left out of the sequence-level orthologue test.
pub const MIN_SEQ_UNITS: usize = 5;

/// Salt of the deals' seed, apart from the replicates' and permutations'.
const SALT: u64 = 0x686f_725f_6f72_7468;

/// A sequence's orthology label ([`HorParams::orthologues`](super::HorParams::orthologues)):
/// sequences sharing a label are orthologues. A sequence may have several
/// labels, one per entry.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Orthologue {
    /// The input's name; `None`: a sequence of this name in any input
    /// without entries of its own for it.
    pub input: Option<String>,
    /// The sequence's name.
    pub seq: String,
    /// Its label.
    pub label: String,
}

/// Each analysed family with sampled HOR units and pair (X, Y) of its
/// groups, Y possibly X: where X's sampled units have their nearest
/// relatives, and how often on an orthologue of their sequence (notes at the
/// top of `src/compare_hor_assign.rs`). NaN where there was nothing to
/// measure.
#[derive(Clone, Debug)]
pub struct HorAssign {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// X and Y (indices into [`Comparison::groups`]).
    pub groups: [usize; 2],
    /// X's sampled units.
    pub sampled: usize,
    /// Of which with a relative on another sequence, in any group.
    pub assigned: usize,
    /// The share of those whose nearest relative is in Y (ties split among
    /// the groups at the fewest differences).
    pub share: f64,
    /// The share expected of one pool: Y's eligible monomers over all
    /// eligible monomers but those of the unit's sequence, averaged.
    pub expected: f64,
    /// X's sampled units with a relative in Y, on sequences with an
    /// orthologue in Y.
    pub orth_units: usize,
    /// The share of those whose nearest relative in Y is on an orthologue
    /// (ties split).
    pub orth_share: f64,
    /// Its expectation if their nearest stretch in Y were drawn at random:
    /// the orthologues' eligible monomers over Y's (leaving out the unit's
    /// sequence), averaged.
    pub orth_expected: f64,
    /// The same by eligible HOR units (NaN when Y has none).
    pub orth_expected_units: f64,
    /// Median differences per position of those units to their nearest
    /// stretch in Y.
    pub nn: f64,
    /// The same to their nearest stretch on an orthologue.
    pub orth_nn: f64,
    /// X's sequences with an orthologue in Y and [`MIN_SEQ_UNITS`] or more
    /// of those units.
    pub seqs: usize,
    /// Of which whose sequence with the largest share of their nearest
    /// relatives in Y is an orthologue.
    pub seqs_orth: usize,
    /// The expectation of `seqs_orth` with Y's labels dealt at random.
    pub seqs_expected: f64,
    /// The share of deals giving `seqs_orth` or more, the deal observed
    /// counted; NaN without deals or tested sequences.
    pub p: f64,
}

impl HorAssign {
    /// `share` / `expected`: about 1 for one pool.
    pub fn ratio(&self) -> f64 {
        if self.expected > 0.0 { self.share / self.expected } else { f64::NAN }
    }
}

/// A sequence of an analysed family with sampled HOR units, and a group:
/// where the nearest relatives of its units are in that group.
#[derive(Clone, Debug)]
pub struct HorSeqNeighbours {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// The sequence's group (index into [`Comparison::groups`]).
    pub group: usize,
    /// Its input.
    pub input: usize,
    /// The sequence (index into the input's `seq_names`).
    pub seq: usize,
    /// Eligible HOR units on it.
    pub units: usize,
    /// Of which sampled.
    pub sampled: usize,
    /// Of which with a relative on another sequence, in any group.
    pub assigned: usize,
    /// The group looked in (index into [`Comparison::groups`]).
    pub nearest_group: usize,
    /// The share of `assigned` whose nearest relative in any group is in
    /// `nearest_group` (ties split among groups); NaN when none.
    pub share: f64,
    /// The share expected of one pool (eligible monomers).
    pub expected: f64,
    /// Sampled units with a relative in `nearest_group`.
    pub found: usize,
    /// Median differences per position of those to their nearest there.
    pub nn: f64,
    /// Sequences of `nearest_group` holding those nearest relatives.
    pub sequences: usize,
    /// The first three of them: largest share first, then lowest `nn`,
    /// then in table order.
    pub top: Vec<Neighbour>,
    /// The sequence's orthologues in `nearest_group` with eligible monomers,
    /// as (input, sequence).
    pub orthologues: Vec<(usize, usize)>,
    /// The share of `found` whose nearest relative there is on an
    /// orthologue (ties split); NaN without orthologues.
    pub orth_share: f64,
    /// Its expectation by eligible monomers, as [`HorAssign::orth_expected`].
    pub orth_expected: f64,
    /// The same by eligible HOR units.
    pub orth_expected_units: f64,
    /// Median differences per position of `found` to their nearest stretch
    /// on an orthologue.
    pub orth_nn: f64,
    /// Whether the first of `top` is an orthologue; `None` without
    /// orthologues.
    pub orth_top: Option<bool>,
}

/// A sampled unit's nearest relatives ([`Units::units`]).
pub(super) struct UnitNear {
    /// its present group
    pub(super) group: usize,
    /// its sequence (numbered as in [`Units`])
    pub(super) me: u32,
    /// its monomers
    pub(super) len: usize,
    /// fewest differences to each present group (`u32::MAX`: no stretch)
    pub(super) d: Vec<u32>,
    /// the sequences at them, per present group
    pub(super) at: Vec<Vec<u32>>,
    /// fewest differences to a stretch on an orthologue of its sequence, per
    /// present group (`u32::MAX`: none)
    pub(super) orth: Vec<u32>,
}

/// A family's sequences and sampled units, for [`rows`]. Sequences are
/// numbered across the present groups, in the order of the family's arrays.
pub(super) struct Units {
    pub(super) family: usize,
    /// the family's key for its deals (its consensus's hash)
    pub(super) key: u64,
    /// the shared consensus's length
    pub(super) unit_len: usize,
    /// the present groups (indices into [`Comparison::groups`])
    pub(super) groups: Vec<usize>,
    /// present group h's sequences at `off[h]..off[h + 1]`
    pub(super) off: Vec<usize>,
    /// per sequence: (input, sequence)
    pub(super) seq_id: Vec<(usize, usize)>,
    /// per sequence: eligible monomers
    pub(super) elig: Vec<usize>,
    /// per sequence: eligible HOR units
    pub(super) seq_units: Vec<usize>,
    /// per sequence: its labels, sorted
    pub(super) labels: Vec<Vec<u32>>,
    /// per sequence: its orthologues, sorted ([`orthologues_of`])
    pub(super) orth: Vec<Vec<u32>>,
    /// the sampled units, in sample order
    pub(super) units: Vec<UnitNear>,
}

/// Each input's sequences' labels, by input then sequence (label ids in
/// order of first appearance in `o`, sorted): a sequence takes the entries
/// naming its input, or, without any, those naming no input.
pub(super) fn resolve(o: &[Orthologue], inputs: &[&InputInfo]) -> Vec<Vec<Vec<u32>>> {
    let mut ids: HashMap<&str, u32> = HashMap::new();
    let mut by: HashMap<(Option<&str>, &str), Vec<u32>> = HashMap::new();
    for x in o {
        let n = ids.len() as u32;
        let id = *ids.entry(x.label.as_str()).or_insert(n);
        let v = by.entry((x.input.as_deref(), x.seq.as_str())).or_default();
        if !v.contains(&id) {
            v.push(id);
        }
    }
    inputs
        .iter()
        .map(|inp| {
            inp.seq_names
                .iter()
                .map(|s| {
                    let mut v = by.get(&(Some(inp.name.as_str()), s.as_str())).or_else(|| by.get(&(None, s.as_str()))).cloned().unwrap_or_default();
                    v.sort_unstable();
                    v
                })
                .collect()
        })
        .collect()
}

/// The entries of `o` that name a sequence of `inputs` (of the input named,
/// if any).
pub fn matched_orthologues(o: &[Orthologue], inputs: &[InputInfo]) -> usize {
    o.iter()
        .filter(|x| inputs.iter().any(|i| x.input.as_ref().is_none_or(|n| *n == i.name) && i.seq_names.iter().any(|s| *s == x.seq)))
        .count()
}

/// Each sequence's orthologues (sharing a label, itself left out), sorted.
pub(super) fn orthologues_of(labels: &[Vec<u32>]) -> Vec<Vec<u32>> {
    let mut by: HashMap<u32, Vec<u32>> = HashMap::new();
    for (t, ls) in labels.iter().enumerate() {
        for &x in ls {
            by.entry(x).or_default().push(t as u32);
        }
    }
    labels
        .iter()
        .enumerate()
        .map(|(t, ls)| {
            let mut v: Vec<u32> = ls.iter().flat_map(|x| by[x].iter().copied()).filter(|&s| s as usize != t).collect();
            v.sort_unstable();
            v.dedup();
            v
        })
        .collect()
}

/// Whether two sorted lists share an element.
fn meet(a: &[u32], b: &[u32]) -> bool {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => return true,
        }
    }
    false
}

/// The share of sequences `at` (ties) in sorted `o`.
fn share_in(at: &[u32], o: &[u32]) -> f64 {
    at.iter().filter(|s| o.binary_search(s).is_ok()).count() as f64 / at.len() as f64
}

/// The sequence-level test of X's `tested` sequences, each with its top
/// sequence in Y (notes at the top of `src/compare_hor_assign.rs`):
/// (observed, expected, p), p from `perms` deals drawn from `g`.
fn label_test(u: &Units, same: bool, y_seqs: std::ops::Range<usize>, tested: &[(usize, u32)], perms: usize, mut g: Draws) -> (usize, f64, f64) {
    // Y's labelled sequences with eligible monomers, and each sequence's place among them
    let cand: Vec<usize> = y_seqs.filter(|&s| !u.labels[s].is_empty() && u.elig[s] > 0).collect();
    let mut pos = vec![usize::MAX; u.labels.len()];
    for (j, &s) in cand.iter().enumerate() {
        pos[s] = j;
    }
    let n = cand.len();
    let count = |idx: &[usize]| {
        let lab = |s: usize| -> &[u32] { &u.labels[cand[idx[pos[s]]]] };
        tested
            .iter()
            .filter(|&&(t, top)| {
                let top = top as usize;
                pos[top] != usize::MAX && meet(if same { lab(t) } else { &u.labels[t] }, lab(top))
            })
            .count()
    };
    let mut idx: Vec<usize> = (0..n).collect();
    let obs = count(&idx);
    if tested.is_empty() {
        return (0, f64::NAN, f64::NAN);
    }
    let on = tested.iter().filter(|x| pos[x.1 as usize] != usize::MAX).count() as f64;
    let expected = if same {
        // two distinct sequences drawn at random share a label
        let mut pairs = 0usize;
        for a in 0..n {
            for b in 0..n {
                pairs += usize::from(a != b && meet(&u.labels[cand[a]], &u.labels[cand[b]]));
            }
        }
        if n >= 2 { on * pairs as f64 / (n * (n - 1)) as f64 } else { 0.0 }
    } else {
        tested
            .iter()
            .filter(|x| pos[x.1 as usize] != usize::MAX)
            .map(|&(t, _)| cand.iter().filter(|&&c| meet(&u.labels[t], &u.labels[c])).count() as f64 / n as f64)
            .sum()
    };
    if perms == 0 {
        return (obs, expected, f64::NAN);
    }
    let mut ge = 0usize;
    for _ in 0..perms {
        for j in (1..n).rev() {
            idx.swap(j, g.below(j + 1));
        }
        ge += usize::from(count(&idx) >= obs);
    }
    (obs, expected, (1 + ge) as f64 / (1 + perms) as f64)
}

/// The rows of `compare_hor_assign.tsv` and `compare_hor_sequences.tsv` for
/// one family.
pub(super) fn rows(u: &Units, cp: &CompareParams) -> (Vec<HorAssign>, Vec<HorSeqNeighbours>) {
    let np = u.groups.len();
    let ns = u.seq_id.len();
    let l = u.unit_len as f64;
    let mut group_of = vec![0usize; ns];
    for h in 0..np {
        group_of[u.off[h]..u.off[h + 1]].fill(h);
    }
    let mono: Vec<usize> = (0..np).map(|h| u.elig[u.off[h]..u.off[h + 1]].iter().sum()).collect();
    let total: usize = mono.iter().sum();
    let mut by_seq: Vec<Vec<usize>> = vec![Vec::new(); ns];
    for (i, x) in u.units.iter().enumerate() {
        by_seq[x.me as usize].push(i);
    }
    let least = |x: &UnitNear| x.d.iter().copied().min().unwrap_or(u32::MAX);
    let ties = |x: &UnitNear, m: u32| x.d.iter().filter(|&&v| v == m).count() as f64;
    let per = |x: &UnitNear, d: u32| d as f64 / (x.len as f64 * l);
    // per (sequence, group): its orthologues there with eligible monomers, and
    // the share of the group's eligible monomers and HOR units on them
    // (leaving out the sequence)
    let oin: Vec<Vec<u32>> = (0..ns * np).map(|z| u.orth[z / np].iter().copied().filter(|&s| group_of[s as usize] == z % np && u.elig[s as usize] > 0).collect()).collect();
    let null: Vec<(f64, f64)> = (0..ns * np)
        .map(|z| {
            let (t, y) = (z / np, z % np);
            let others = (u.off[y]..u.off[y + 1]).filter(|&s| s != t);
            let (m, k) = others.fold((0usize, 0usize), |a, s| (a.0 + u.elig[s], a.1 + u.seq_units[s]));
            let (om, ok) = oin[z].iter().fold((0usize, 0usize), |a, &s| (a.0 + u.elig[s as usize], a.1 + u.seq_units[s as usize]));
            let frac = |a: usize, b: usize| if b > 0 { a as f64 / b as f64 } else { f64::NAN };
            (frac(om, m), frac(ok, k))
        })
        .collect();
    // by sequence; the top sequence of each (sequence, group) with orthologues
    let mut seqs = Vec::new();
    let mut tops: Vec<(usize, usize, usize, u32)> = Vec::new();
    for t in 0..ns {
        let mine = &by_seq[t];
        if mine.is_empty() {
            continue;
        }
        let h = group_of[t];
        let (input, seq) = u.seq_id[t];
        let e = u.elig[t];
        let assigned = mine.iter().filter(|&&i| least(&u.units[i]) != u32::MAX).count();
        for y in 0..np {
            let o = &oin[t * np + y];
            let (mut share, mut found, mut nn, mut osh, mut onn) = (0f64, 0usize, Vec::new(), 0f64, Vec::new());
            let mut by_nb: HashMap<u32, (f64, Vec<f64>)> = HashMap::new();
            for &i in mine {
                let x = &u.units[i];
                let m = least(x);
                if m != u32::MAX && x.d[y] == m {
                    share += 1.0 / ties(x, m);
                }
                if x.d[y] == u32::MAX {
                    continue;
                }
                found += 1;
                let v = per(x, x.d[y]);
                nn.push(v);
                let at = &x.at[y];
                for &s in at {
                    let w = by_nb.entry(s).or_default();
                    w.0 += 1.0 / at.len() as f64;
                    w.1.push(v);
                }
                if !o.is_empty() {
                    osh += share_in(at, o);
                    if x.orth[y] != u32::MAX {
                        onn.push(per(x, x.orth[y]));
                    }
                }
            }
            if found == 0 {
                continue;
            }
            let mut nb: Vec<(u32, f64, f64)> = by_nb.into_iter().map(|(s, (w, ds))| (s, w, median(ds))).collect();
            nb.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.2.total_cmp(&b.2)).then(a.0.cmp(&b.0)));
            let top = nb
                .iter()
                .take(TOP)
                .map(|&(s, w, x)| {
                    let (input, seq) = u.seq_id[s as usize];
                    Neighbour { input, seq, share: w / found as f64, nn: x }
                })
                .collect();
            let has = !o.is_empty();
            if has {
                tops.push((t, y, found, nb[0].0));
            }
            let ny = if y == h { mono[y] - e } else { mono[y] };
            let (em, eu) = null[t * np + y];
            let na = |x: f64| if has { x } else { f64::NAN };
            seqs.push(HorSeqNeighbours {
                family: u.family,
                group: u.groups[h],
                input,
                seq,
                units: u.seq_units[t],
                sampled: mine.len(),
                assigned,
                nearest_group: u.groups[y],
                share: if assigned > 0 { share / assigned as f64 } else { f64::NAN },
                expected: if total > e { ny as f64 / (total - e) as f64 } else { f64::NAN },
                found,
                nn: median(nn),
                sequences: nb.len(),
                top,
                orthologues: o.iter().map(|&s| u.seq_id[s as usize]).collect(),
                orth_share: na(osh / found as f64),
                orth_expected: na(em),
                orth_expected_units: na(eu),
                orth_nn: median(onn),
                orth_top: has.then(|| o.binary_search(&nb[0].0).is_ok()),
            });
        }
    }
    // by pair of groups
    let mut pairs = Vec::new();
    for k in 0..np {
        let mine: Vec<&UnitNear> = u.units.iter().filter(|x| x.group == k).collect();
        if mine.is_empty() {
            continue;
        }
        let assigned = mine.iter().filter(|x| least(x) != u32::MAX).count();
        for y in 0..np {
            let (mut share, mut exp) = (0f64, 0f64);
            let (mut on, mut osh, mut oe, mut oeu, mut nn, mut onn) = (0usize, 0f64, 0f64, 0f64, Vec::new(), Vec::new());
            for x in &mine {
                let me = x.me as usize;
                let m = least(x);
                if m != u32::MAX {
                    if x.d[y] == m {
                        share += 1.0 / ties(x, m);
                    }
                    let e = u.elig[me];
                    let ny = if y == k { mono[y] - e } else { mono[y] };
                    exp += if total > e { ny as f64 / (total - e) as f64 } else { f64::NAN };
                }
                let o = &oin[me * np + y];
                if x.d[y] == u32::MAX || o.is_empty() {
                    continue;
                }
                on += 1;
                osh += share_in(&x.at[y], o);
                let (em, eu) = null[me * np + y];
                oe += em;
                oeu += eu;
                nn.push(per(x, x.d[y]));
                if x.orth[y] != u32::MAX {
                    onn.push(per(x, x.orth[y]));
                }
            }
            let tested: Vec<(usize, u32)> = tops.iter().filter(|z| group_of[z.0] == k && z.1 == y && z.2 >= MIN_SEQ_UNITS).map(|z| (z.0, z.3)).collect();
            let g = Draws::new(cp.seed ^ SALT, u.key, k * np + y);
            let (seqs_orth, seqs_expected, p) = label_test(u, k == y, u.off[y]..u.off[y + 1], &tested, cp.permutations, g);
            let of = |x: f64, n: usize| if n > 0 { x / n as f64 } else { f64::NAN };
            pairs.push(HorAssign {
                family: u.family,
                groups: [u.groups[k], u.groups[y]],
                sampled: mine.len(),
                assigned,
                share: of(share, assigned),
                expected: of(exp, assigned),
                orth_units: on,
                orth_share: of(osh, on),
                orth_expected: of(oe, on),
                orth_expected_units: of(oeu, on),
                nn: median(nn),
                orth_nn: median(onn),
                seqs: tested.len(),
                seqs_orth,
                seqs_expected,
                p,
            });
        }
    }
    (pairs, seqs)
}

// ---------------------------------------------------------------------
// Tables

/// A sequence elsewhere in a table: `INPUT:SEQ`.
fn seq_name(c: &Comparison, input: usize, seq: usize) -> String {
    format!("{}:{}", c.inputs[input].name, c.inputs[input].seq_names[seq])
}

/// Header of [`write_hor_assign`].
pub const HOR_ASSIGN_HEADER: &str = "#family\tgroup\tnearest_group\tsampled\tassigned\tshare\texpected\tratio\torth_units\torth_share\torth_expected\torth_expected_units\tnn\torth_nn\tseqs\tseqs_orth\tseqs_expected\tp";

/// One row per analysed family with sampled HOR units, group X with sampled
/// units and group Y that has the family, Y possibly X
/// ([`Comparison::hor_assign`]).
pub fn write_hor_assign<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{HOR_ASSIGN_HEADER}")?;
    for a in &c.hor_assign {
        writeln!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            a.family + 1,
            c.groups[a.groups[0]],
            c.groups[a.groups[1]],
            a.sampled,
            a.assigned,
            num(a.share),
            num(a.expected),
            num(a.ratio()),
            a.orth_units,
            num(a.orth_share),
            num(a.orth_expected),
            num(a.orth_expected_units),
            num(a.nn),
            num(a.orth_nn),
            a.seqs,
            a.seqs_orth,
            num(a.seqs_expected),
            num(a.p),
        )?;
    }
    Ok(())
}

/// Header of [`write_hor_sequences`].
pub const HOR_SEQUENCES_HEADER: &str = "#family\tgroup\tinput\tseq\tunits\tsampled\tassigned\tnearest_group\tshare\texpected\tfound\tnn\tsequences\tnearest1\tshare1\tnn1\tnearest2\tshare2\tnn2\tnearest3\tshare3\tnn3\torthologues\torth_share\torth_expected\torth_expected_units\torth_nn\torth_top";

/// One row per analysed family, sequence with sampled HOR units, and group
/// with relatives of them ([`Comparison::hor_sequences`]).
pub fn write_hor_sequences<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{HOR_SEQUENCES_HEADER}")?;
    for s in &c.hor_sequences {
        let inp = &c.inputs[s.input];
        write!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.family + 1,
            c.groups[s.group],
            inp.name,
            inp.seq_names[s.seq],
            s.units,
            s.sampled,
            s.assigned,
            c.groups[s.nearest_group],
            num(s.share),
            num(s.expected),
            s.found,
            num(s.nn),
            s.sequences
        )?;
        for k in 0..TOP {
            match s.top.get(k) {
                Some(x) => write!(w, "\t{}\t{}\t{}", seq_name(c, x.input, x.seq), num(x.share), num(x.nn))?,
                None => write!(w, "\t-\tNA\tNA")?,
            }
        }
        let orth = if s.orthologues.is_empty() { "-".to_string() } else { s.orthologues.iter().map(|&(i, q)| seq_name(c, i, q)).collect::<Vec<_>>().join(",") };
        let top = match s.orth_top {
            Some(true) => "yes",
            Some(false) => "no",
            None => "-",
        };
        writeln!(w, "\t{orth}\t{}\t{}\t{}\t{}\t{top}", num(s.orth_share), num(s.orth_expected), num(s.orth_expected_units), num(s.orth_nn))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info(name: &str, seqs: &[&str]) -> InputInfo {
        InputInfo {
            name: name.into(),
            seq_names: seqs.iter().map(|s| s.to_string()).collect(),
            seq_groups: vec![Some(0); seqs.len()],
            bp: 0,
            grouped_bp: 0,
            arrays: 0,
            families: 0,
            seconds: 0.0,
        }
    }

    fn orth(input: Option<&str>, seq: &str, label: &str) -> Orthologue {
        Orthologue { input: input.map(str::to_string), seq: seq.into(), label: label.into() }
    }

    /// A sequence takes the entries naming its input, else those naming none;
    /// several labels per sequence; orthologues share one.
    #[test]
    fn labels_resolve_by_input_then_any() {
        let o = vec![
            orth(None, "chr1", "1"),
            orth(Some("b"), "chr1", "2a"),
            orth(Some("b"), "chr1", "2b"),
            orth(Some("a"), "chr2", "2a"),
            orth(Some("a"), "chr2", "2b"),
            orth(None, "chrX", "X"),
            orth(Some("c"), "chr9", "9"),
        ];
        let (a, b) = (info("a", &["chr1", "chr2", "chr3"]), info("b", &["chr1", "chrX"]));
        let l = resolve(&o, &[&a, &b]);
        // ids in order of first appearance: 1 → 0, 2a → 1, 2b → 2, X → 3, 9 → 4
        assert_eq!(l, vec![vec![vec![0], vec![1, 2], vec![]], vec![vec![1, 2], vec![3]]]);
        assert_eq!(matched_orthologues(&o, &[a, b]), 6);
        // across the two inputs' five sequences: b:chr1 and a:chr2 share both labels
        let flat: Vec<Vec<u32>> = l.into_iter().flatten().collect();
        assert_eq!(orthologues_of(&flat), vec![vec![], vec![3], vec![], vec![1], vec![]]);
    }

    /// Units for [`label_test`]: sequences 0..ns, all of one group or two
    /// (`off`), with labels, every one with eligible monomers.
    fn units(labels: Vec<Vec<u32>>, off: Vec<usize>) -> Units {
        let ns = labels.len();
        Units {
            family: 0,
            key: 0,
            unit_len: 10,
            groups: (0..off.len() - 1).collect(),
            off,
            seq_id: (0..ns).map(|t| (0, t)).collect(),
            elig: vec![10; ns],
            seq_units: vec![2; ns],
            orth: orthologues_of(&labels),
            labels,
            units: Vec::new(),
        }
    }

    /// Every permutation of 0..n, by Heap's algorithm.
    fn perms(n: usize) -> Vec<Vec<usize>> {
        fn go(k: usize, a: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
            if k <= 1 {
                out.push(a.clone());
                return;
            }
            for i in 0..k {
                go(k - 1, a, out);
                let j = if k % 2 == 0 { i } else { 0 };
                a.swap(j, k - 1);
            }
        }
        let mut out = Vec::new();
        go(n, &mut (0..n).collect(), &mut out);
        out
    }

    /// The label test's expectation is the mean over every deal of Y's
    /// labelled sequences' labels, and its p-value near the share of deals at
    /// or above the count observed; a top without a label never matches.
    #[test]
    fn label_test_against_every_deal() {
        // X: sequences 0..4; Y: 4..9, of which 8 unlabelled; Y's 7 has two labels
        let labels = vec![vec![0], vec![1], vec![2], vec![3], vec![0], vec![1], vec![2], vec![3, 4], vec![]];
        let u = units(labels.clone(), vec![0, 4, 9]);
        let tested = [(0usize, 4u32), (1, 5), (2, 7), (3, 8)];
        // Y's labelled sequences 4..8, dealt again
        let cand = [4usize, 5, 6, 7];
        let count = |p: &[usize]| {
            let lab = |s: usize| cand.iter().position(|&c| c == s).map(|j| &labels[cand[p[j]]]);
            tested.iter().filter(|&&(t, top)| lab(top as usize).is_some_and(|l| meet(&labels[t], l))).count()
        };
        let all = perms(4);
        let mean = all.iter().map(|p| count(p)).sum::<usize>() as f64 / all.len() as f64;
        let (obs, exp, p) = label_test(&u, false, 4..9, &tested, 20_000, Draws::new(7, 0, 1));
        assert_eq!(obs, 2);
        assert!((exp - mean).abs() < 1e-12, "{exp} {mean}");
        let tail = all.iter().filter(|p| count(p) >= obs).count() as f64 / all.len() as f64;
        assert!((p - tail).abs() < 0.015, "{p} {tail}");
        // within one group: both ends dealt
        let u = units(vec![vec![0], vec![0], vec![1], vec![1], vec![2], vec![]], vec![0, 6]);
        let tested = [(0usize, 1u32), (2, 3), (4, 0), (1, 5)];
        let cand = [0usize, 1, 2, 3, 4];
        let count = |p: &[usize]| {
            let lab = |s: usize| cand.iter().position(|&c| c == s).map(|j| &u.labels[cand[p[j]]]);
            tested.iter().filter(|&&(t, top)| matches!((lab(t), lab(top as usize)), (Some(a), Some(b)) if meet(a, b))).count()
        };
        let all = perms(5);
        let mean = all.iter().map(|p| count(p)).sum::<usize>() as f64 / all.len() as f64;
        let (obs, exp, p) = label_test(&u, true, 0..6, &tested, 20_000, Draws::new(7, 0, 2));
        assert_eq!(obs, 2);
        assert!((exp - mean).abs() < 1e-12, "{exp} {mean}");
        let tail = all.iter().filter(|p| count(p) >= obs).count() as f64 / all.len() as f64;
        assert!((p - tail).abs() < 0.015, "{p} {tail}");
        // no deals: no p; nothing tested: neither
        assert!(label_test(&u, true, 0..6, &tested, 0, Draws::new(7, 0, 2)).2.is_nan());
        let (o, e, p) = label_test(&u, true, 0..6, &[], 99, Draws::new(7, 0, 2));
        assert!(o == 0 && e.is_nan() && p.is_nan());
    }

    /// Rows from planted nearest relatives: shares by group and on the
    /// orthologue, ties split, and the sequence-level count.
    #[test]
    fn rows_from_planted_neighbours() {
        // X: sequences 0..3 (labels 0, 1, 2); Y: 3..7 (labels 0, 1, 2, none)
        let mut u = units(vec![vec![0], vec![1], vec![2], vec![0], vec![1], vec![2], vec![]], vec![0, 3, 7]);
        u.elig = vec![10, 10, 10, 30, 10, 10, 50];
        u.seq_units = vec![2, 2, 2, 6, 2, 2, 0];
        let unit = |me: u32, d: [u32; 2], at: [Vec<u32>; 2], orth: [u32; 2]| UnitNear { group: 0, me, len: 2, d: d.to_vec(), at: at.to_vec(), orth: orth.to_vec() };
        // sequence 0: five units nearest its orthologue 3 in Y; sequence 1:
        // five nearest 6 (no label), one tied between 4 (its orthologue) and 5
        let mut near: Vec<UnitNear> = (0..5).map(|_| unit(0, [9, 4], [vec![1], vec![3]], [9, 4])).collect();
        near.extend((0..5).map(|_| unit(1, [3, 6], [vec![0], vec![6]], [9, 8])));
        near.push(unit(1, [3, 6], [vec![2], vec![4, 5]], [9, 6]));
        u.units = near;
        let cp = CompareParams { permutations: 199, ..CompareParams::default() };
        let (pairs, seqs) = rows(&u, &cp);
        assert_eq!(pairs.len(), 2);
        let xy = &pairs[1];
        assert_eq!((xy.groups, xy.sampled, xy.assigned, xy.orth_units), ([0, 1], 11, 11, 11));
        // nearest in Y for sequence 0's five units only
        assert!((xy.share - 5.0 / 11.0).abs() < 1e-12, "{xy:?}");
        // on the orthologue: 5 + 0.5 of 11
        assert!((xy.orth_share - 5.5 / 11.0).abs() < 1e-12, "{xy:?}");
        // sequence 0: 30 of Y's 100 eligible monomers on 3; sequence 1: 10;
        // by units 6 of 10, 2 of 10
        assert!((xy.orth_expected - (5.0 * 0.3 + 6.0 * 0.1) / 11.0).abs() < 1e-12, "{xy:?}");
        assert!((xy.orth_expected_units - (5.0 * 0.6 + 6.0 * 0.2) / 11.0).abs() < 1e-12, "{xy:?}");
        assert_eq!((xy.seqs, xy.seqs_orth), (2, 1));
        // sequence 0's top is labelled (1 of 3 labels its), sequence 1's is not
        assert!((xy.seqs_expected - 1.0 / 3.0).abs() < 1e-12, "{xy:?}");
        // upper medians of 0.2 (5), 0.3 (6) and of 0.2 (5), 0.3, 0.4 (5)
        assert!((xy.nn - 0.3).abs() < 1e-12 && (xy.orth_nn - 0.3).abs() < 1e-12, "{xy:?}");
        let s1: Vec<&HorSeqNeighbours> = seqs.iter().filter(|s| s.seq == 1 && s.nearest_group == 1).collect();
        assert_eq!(s1.len(), 1);
        let s1 = s1[0];
        assert_eq!((s1.found, s1.sequences, s1.orthologues.clone(), s1.orth_top), (6, 3, vec![(0, 4)], Some(false)));
        assert_eq!((s1.top[0].seq, s1.top[1].seq, s1.top[2].seq), (6, 4, 5));
        assert!((s1.top[0].share - 5.0 / 6.0).abs() < 1e-12 && (s1.orth_share - 0.5 / 6.0).abs() < 1e-12, "{s1:?}");
        // X's home row: no orthologues at home
        let xx = &pairs[0];
        assert!(xx.orth_units == 0 && xx.orth_share.is_nan() && xx.seqs == 0 && xx.p.is_nan(), "{xx:?}");
        assert!((xx.share + xy.share - 1.0).abs() < 1e-12);
    }
}
