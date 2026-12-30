//! Where each sampled monomer's nearest relative lives: by group, all groups
//! at once ([`Assign`], `compare_assign.tsv`), and by sequence
//! ([`SeqNeighbours`], `compare_sequences.tsv`); and, with
//! [`CompareParams::trees`](super::CompareParams::trees), a tree of each
//! family's sequences ([`Tree`], `compare_trees.nwk`). A child module of
//! [`super`], whose family work it reads.
//!
//! **By group.** [`FamWork::nearest`] finds each sampled monomer's fewest
//! differences to every group, its own leaving out its sequence. Its nearest
//! relative is in the group or groups at the fewest, ties split. The share of
//! group X's sampled monomers whose nearest relative is in group Y (Y = X: at
//! home, on another sequence) is set beside the share expected if every
//! group's monomers were one pool: Y's eligible monomers over all eligible
//! monomers, leaving out those of the monomer's own sequence, averaged over
//! X's monomers (as `mixing` for one pair, after Hudson's 2000 S_nn).
//!
//! **By sequence.** The sequences at those fewest differences: for each
//! sequence and group, the sequences of the group that hold the nearest
//! relatives there of the sequence's sampled monomers (ties split), the
//! first [`TOP`]. With replicates they come from [`FamWork::per_sequence`]'s
//! list, where the sequences at a group's fewest are always counted in full;
//! without, from [`FamWork::nearest_seqs`], one pass per group over its
//! sequences, which gives the same fewest differences as
//! [`MonomerSet::nearest`](crate::hor_pairs::MonomerSet::nearest) over the
//! whole group. Both give the same rows.
//!
//! **Trees.** Per family, each sequence's symbol counts at each position
//! (all its monomers, unknown positions left out), d_xy between every two
//! sequences (mean differences per position between a monomer of each, over
//! the positions where both have one) and neighbour joining (Saitou & Nei
//! 1987, Mol Biol Evol 4:406; the Q criterion of Studier & Keppler 1988, Mol
//! Biol Evol 5:729). d_xy holds each sequence's own diversity, which goes to
//! its leaf's branch. O(S²·L) for S sequences of a family of length L, then
//! O(S³); families of more than [`MAX_TREE`] sequences keep those with the
//! most monomers.

use super::{Comparison, Counts, FamWork, dxy, median, num};
use crate::hor_pairs::DELETED;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::{self, Write};

/// Neighbouring sequences listed per sequence and group.
pub const TOP: usize = 3;

/// Most sequences in a family's tree: a family with more keeps those with
/// the most monomers.
pub const MAX_TREE: usize = 1000;

/// Each analysed family and pair (X, Y) of its groups, Y possibly X: where
/// X's sampled monomers have their nearest relative (notes at the top of
/// `src/compare_assign.rs`).
#[derive(Clone, Debug)]
pub struct Assign {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// X and Y (indices into [`Comparison::groups`]).
    pub groups: [usize; 2],
    /// X's sampled monomers.
    pub sampled: usize,
    /// Of which with a relative on another sequence, in any group.
    pub assigned: usize,
    /// The share of those whose nearest relative is in Y (ties split among
    /// the groups at the fewest differences); NaN when none.
    pub share: f64,
    /// The share expected of one pool; NaN when none.
    pub expected: f64,
}

impl Assign {
    /// `share` / `expected`: about 1 for one pool.
    pub fn ratio(&self) -> f64 {
        if self.expected > 0.0 { self.share / self.expected } else { f64::NAN }
    }
}

/// A sequence near another's sampled monomers ([`SeqNeighbours::top`]).
#[derive(Clone, Debug)]
pub struct Neighbour {
    /// Its input (index into [`Comparison::inputs`]).
    pub input: usize,
    /// Its sequence (index into the input's `seq_names`).
    pub seq: usize,
    /// The share of the monomers with a relative in its group whose nearest
    /// there is on it (ties split among the sequences at the fewest).
    pub share: f64,
    /// Median differences per consensus position of those monomers to it.
    pub nn: f64,
}

/// A sequence of an analysed family and a group: where the nearest relatives
/// of the sequence's sampled monomers are in that group.
#[derive(Clone, Debug)]
pub struct SeqNeighbours {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// The sequence's group (index into [`Comparison::groups`]).
    pub group: usize,
    /// Its input.
    pub input: usize,
    /// The sequence (index into the input's `seq_names`).
    pub seq: usize,
    /// Eligible monomers on it.
    pub eligible: usize,
    /// Of which sampled.
    pub sampled: usize,
    /// Of which with a relative on another sequence, in any group.
    pub assigned: usize,
    /// The group looked in (index into [`Comparison::groups`]).
    pub nearest_group: usize,
    /// The share of `assigned` whose nearest relative in any group is in
    /// `nearest_group` (ties split among groups); NaN when none.
    pub share: f64,
    /// The share expected of one pool.
    pub expected: f64,
    /// Sampled monomers with a relative in `nearest_group`, on another
    /// sequence.
    pub found: usize,
    /// Median differences per consensus position of those to their nearest
    /// there.
    pub nn: f64,
    /// Sequences of `nearest_group` holding those nearest relatives.
    pub sequences: usize,
    /// The first `TOP` (3) of them: largest share first, then lowest `nn`,
    /// then in table order.
    pub top: Vec<Neighbour>,
}

/// A family's neighbour-joining tree of its sequences (notes at the top of
/// `src/compare_assign.rs`). Nodes are numbered leaves first, then joins in
/// order.
#[derive(Clone, Debug)]
pub struct Tree {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// The leaves: (input, sequence).
    pub leaves: Vec<(usize, usize)>,
    /// Each join: the two nodes joined and their branch lengths.
    pub joins: Vec<(usize, usize, f64, f64)>,
    /// The last three nodes, joined at the root, and their branch lengths.
    pub root: [(usize, f64); 3],
}

/// A sampled monomer's sequence and, per present group, the sequences at its
/// fewest differences, lowest first (numbered as in [`FamWork::nearest`]).
#[derive(Clone, Debug, Default)]
pub(super) struct Near {
    me: u32,
    at: Vec<Vec<u32>>,
}

impl Near {
    /// From [`FamWork::per_sequence`]'s list: each group's part starts with
    /// its sequences at the fewest differences, all counted in full (a
    /// sequence not counted in full is further than the nearest).
    pub(super) fn from_list(me: usize, near: &[(u32, u32, bool)], bounds: &[usize]) -> Self {
        let at = bounds
            .windows(2)
            .map(|b| {
                let seg = &near[b[0]..b[1]];
                seg.iter().take_while(|x| x.0 == seg[0].0).map(|x| x.1).collect()
            })
            .collect();
        Near { me: me as u32, at }
    }
}

/// What [`FamWork::nearest`] leaves for this module, then its rows.
#[derive(Clone, Debug, Default)]
pub(super) struct Work {
    /// per sampled monomer, in sample order: own present group, fewest
    /// differences to each group, eligible monomers on its sequence
    res: Vec<(usize, Vec<u32>, u32)>,
    near: Vec<Near>,
    /// sequences numbered across groups (group h's are off[h]..off[h + 1])
    off: Vec<usize>,
    /// each sequence's eligible monomers, as a range of its group's
    elig: Vec<(usize, usize)>,
    assign: Vec<Assign>,
    seqs: Vec<SeqNeighbours>,
    tree: Option<Tree>,
}

impl Work {
    pub(super) fn new(res: Vec<(usize, Vec<u32>, u32)>, near: Vec<Near>, off: Vec<usize>, elig: Vec<(usize, usize)>) -> Self {
        Work { res, near, off, elig, ..Work::default() }
    }
}

/// Moves a family's rows into the comparison.
pub(super) fn collect(out: &mut Comparison, w: &mut Work) {
    out.assign.append(&mut w.assign);
    out.sequences.append(&mut w.seqs);
    out.trees.extend(w.tree.take());
}

impl FamWork {
    /// Monomer `q`'s fewest differences (at positions known in both) to each
    /// group, its own leaving out its sequence `me` (`u32::MAX` for none), as
    /// [`MonomerSet::nearest`](crate::hor_pairs::MonomerSet::nearest) over
    /// the group gives them, and the sequences at them (numbering and ranges
    /// of [`FamWork::nearest`]): one pass per group over its sequences, each
    /// comparison stopping once over the fewest so far.
    pub(super) fn nearest_seqs(&self, q: usize, me: usize, off: &[usize], elig: &[(usize, usize)]) -> (Vec<u32>, Near) {
        let np = self.present.len();
        let (mut d, mut at) = (Vec::with_capacity(np), Vec::with_capacity(np));
        for h in 0..np {
            let (mut best, mut seqs) = (u32::MAX, Vec::new());
            for (t, &(lo, hi)) in elig.iter().enumerate().take(off[h + 1]).skip(off[h]) {
                if t == me || lo == hi {
                    continue;
                }
                // exact when at most the fewest so far
                let x = self.set.nearest_under(q, &self.eligible[h][lo..hi], best.saturating_add(1));
                if x < best {
                    best = x;
                    seqs.clear();
                }
                if x == best {
                    seqs.push(t as u32);
                }
            }
            d.push(best);
            at.push(seqs);
        }
        (d, Near { me: me as u32, at })
    }

    /// Sequence `j` of present group `h` (with monomers) as (input,
    /// sequence).
    fn seq_id(&self, h: usize, j: usize) -> (usize, usize) {
        let a = self.seqs[h][j].0;
        let i = self.mono.partition_point(|m| m.1 <= a);
        (self.arrays[i].input, self.arrays[i].seq)
    }

    /// The rows of `compare_assign.tsv` and `compare_sequences.tsv` from what
    /// [`FamWork::nearest`] left, and with `trees` the family's tree.
    pub(super) fn assign(&mut self, trees: bool) {
        self.assign.assign = self.assign_rows();
        self.assign.seqs = self.seq_rows();
        self.assign.tree = if trees { self.tree() } else { None };
    }

    fn assign_rows(&self) -> Vec<Assign> {
        let np = self.present.len();
        let n_el: Vec<usize> = self.eligible.iter().map(Vec::len).collect();
        let total: usize = n_el.iter().sum();
        let (mut sampled, mut assigned) = (vec![0usize; np], vec![0usize; np]);
        let (mut obs, mut exp) = (vec![0f64; np * np], vec![0f64; np * np]);
        for (k, d, e) in &self.assign.res {
            let (k, e) = (*k, *e as usize);
            sampled[k] += 1;
            let m = d.iter().copied().min().unwrap_or(u32::MAX);
            if m == u32::MAX {
                continue;
            }
            assigned[k] += 1;
            let ties = d.iter().filter(|&&x| x == m).count() as f64;
            let rest = (total - e) as f64;
            for y in 0..np {
                if d[y] == m {
                    obs[k * np + y] += 1.0 / ties;
                }
                let ny = if y == k { n_el[y] - e } else { n_el[y] };
                exp[k * np + y] += ny as f64 / rest;
            }
        }
        let mut rows = Vec::with_capacity(np * np);
        for x in 0..np {
            let n = assigned[x] as f64;
            for y in 0..np {
                rows.push(Assign {
                    family: self.family,
                    groups: [self.present[x].0, self.present[y].0],
                    sampled: sampled[x],
                    assigned: assigned[x],
                    share: if assigned[x] > 0 { obs[x * np + y] / n } else { f64::NAN },
                    expected: if assigned[x] > 0 { exp[x * np + y] / n } else { f64::NAN },
                });
            }
        }
        rows
    }

    fn seq_rows(&self) -> Vec<SeqNeighbours> {
        let Work { res, near, off, elig, .. } = &self.assign;
        let np = self.present.len();
        let l = self.unit() as f64;
        let n_el: Vec<usize> = self.eligible.iter().map(Vec::len).collect();
        let total: usize = n_el.iter().sum();
        let mut by_seq: Vec<Vec<usize>> = vec![Vec::new(); elig.len()];
        for (i, n) in near.iter().enumerate() {
            by_seq[n.me as usize].push(i);
        }
        let mut rows = Vec::new();
        for h in 0..np {
            for (t, mine) in by_seq.iter().enumerate().take(off[h + 1]).skip(off[h]) {
                if mine.is_empty() {
                    continue;
                }
                let (input, seq) = self.seq_id(h, t - off[h]);
                let e = elig[t].1 - elig[t].0;
                let least = |i: usize| res[i].1.iter().copied().min().unwrap_or(u32::MAX);
                let assigned = mine.iter().filter(|&&i| least(i) != u32::MAX).count();
                for y in 0..np {
                    let (mut share, mut found, mut nn) = (0f64, 0usize, Vec::new());
                    // per neighbouring sequence: its share (ties split) and the
                    // differences per position of the monomers that have it
                    let mut by_nb: HashMap<u32, (f64, Vec<f64>)> = HashMap::new();
                    for &i in mine {
                        let (d, m) = (&res[i].1, least(i));
                        if m != u32::MAX && d[y] == m {
                            share += 1.0 / d.iter().filter(|&&x| x == m).count() as f64;
                        }
                        if d[y] == u32::MAX {
                            continue;
                        }
                        found += 1;
                        let x = d[y] as f64 / l;
                        nn.push(x);
                        let at = &near[i].at[y];
                        for &u in at {
                            let v = by_nb.entry(u).or_default();
                            v.0 += 1.0 / at.len() as f64;
                            v.1.push(x);
                        }
                    }
                    if found == 0 {
                        continue;
                    }
                    let mut nb: Vec<(u32, f64, f64)> = by_nb.into_iter().map(|(u, (wt, ds))| (u, wt, median(ds))).collect();
                    nb.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.2.total_cmp(&b.2)).then(a.0.cmp(&b.0)));
                    let top = nb
                        .iter()
                        .take(TOP)
                        .map(|&(u, wt, x)| {
                            let (input, seq) = self.seq_id(y, u as usize - off[y]);
                            Neighbour { input, seq, share: wt / found as f64, nn: x }
                        })
                        .collect();
                    let ny = if y == h { n_el[y] - e } else { n_el[y] };
                    rows.push(SeqNeighbours {
                        family: self.family,
                        group: self.present[h].0,
                        input,
                        seq,
                        eligible: e,
                        sampled: mine.len(),
                        assigned,
                        nearest_group: self.present[y].0,
                        share: if assigned > 0 { share / assigned as f64 } else { f64::NAN },
                        expected: if total > e { ny as f64 / (total - e) as f64 } else { f64::NAN },
                        found,
                        nn: median(nn),
                        sequences: nb.len(),
                        top,
                    });
                }
            }
        }
        rows
    }

    /// The family's sequences with monomers (at most [`MAX_TREE`], those with
    /// the most) joined by neighbour joining on d_xy between them; None with
    /// fewer than three.
    fn tree(&self) -> Option<Tree> {
        let l = self.unit();
        // (present group, sequence's index in it, its monomers)
        let mut seqs: Vec<(usize, usize, (usize, usize))> = Vec::new();
        for (h, ss) in self.seqs.iter().enumerate() {
            for (j, &r) in ss.iter().enumerate() {
                if r.0 < r.1 {
                    seqs.push((h, j, r));
                }
            }
        }
        if seqs.len() < 3 {
            return None;
        }
        if seqs.len() > MAX_TREE {
            let mut keep: Vec<usize> = (0..seqs.len()).collect();
            keep.sort_by_key(|&i| std::cmp::Reverse(seqs[i].2.1 - seqs[i].2.0));
            keep.truncate(MAX_TREE);
            keep.sort_unstable();
            seqs = keep.into_iter().map(|i| seqs[i]).collect();
        }
        let set = &self.set;
        let counts: Vec<Vec<Counts>> = seqs
            .par_iter()
            .map(|&(_, _, (a, b))| {
                let mut c = vec![[0u32; 5]; l];
                for i in a..b {
                    for (p, x) in c.iter_mut().enumerate() {
                        match set.symbol(i, p) {
                            s @ 0..=3 => x[s as usize] += 1,
                            DELETED => x[4] += 1,
                            _ => {}
                        }
                    }
                }
                c
            })
            .collect();
        let n = seqs.len();
        let upper: Vec<Vec<f64>> = (0..n)
            .into_par_iter()
            .map(|i| {
                (i + 1..n)
                    .map(|j| {
                        let (mut s, mut k) = (0f64, 0usize);
                        for (x, y) in counts[i].iter().zip(&counts[j]) {
                            if let Some(v) = dxy(x, y) {
                                s += v;
                                k += 1;
                            }
                        }
                        // no position known in both: as far apart as can be
                        if k > 0 { s / k as f64 } else { 1.0 }
                    })
                    .collect()
            })
            .collect();
        let mut d = vec![0f64; n * n];
        for (i, row) in upper.iter().enumerate() {
            for (k, &v) in row.iter().enumerate() {
                let j = i + 1 + k;
                d[i * n + j] = v;
                d[j * n + i] = v;
            }
        }
        let (joins, root) = neighbour_joining(d, n);
        let leaves = seqs.iter().map(|&(h, j, _)| self.seq_id(h, j)).collect();
        Some(Tree { family: self.family, leaves, joins, root })
    }
}

/// Neighbour joining on the symmetric `n` × `n` matrix `d` (n ≥ 3): the joins
/// in order (nodes numbered leaves first, then joins), and the last three
/// nodes with their branch lengths. The pair joined is the first (in the
/// order of the remaining nodes) of least Q = (m − 2) d(i, j) − r(i) − r(j).
fn neighbour_joining(mut d: Vec<f64>, n: usize) -> (Vec<(usize, usize, f64, f64)>, [(usize, f64); 3]) {
    // node at each slot of the matrix; slots still in the tree
    let mut node: Vec<usize> = (0..n).collect();
    let mut live: Vec<usize> = (0..n).collect();
    let mut joins = Vec::with_capacity(n.saturating_sub(3));
    while live.len() > 3 {
        let m = live.len();
        let r: Vec<f64> = live.iter().map(|&i| live.iter().map(|&j| d[i * n + j]).sum()).collect();
        let (mut bi, mut bj, mut bq) = (0, 1, f64::INFINITY);
        for a in 0..m {
            for b in a + 1..m {
                let q = (m - 2) as f64 * d[live[a] * n + live[b]] - r[a] - r[b];
                if q < bq {
                    (bi, bj, bq) = (a, b, q);
                }
            }
        }
        let (i, j) = (live[bi], live[bj]);
        let dij = d[i * n + j];
        let li = dij / 2.0 + (r[bi] - r[bj]) / (2.0 * (m - 2) as f64);
        joins.push((node[i], node[j], li, dij - li));
        for &k in &live {
            if k != i && k != j {
                let v = (d[i * n + k] + d[j * n + k] - dij) / 2.0;
                d[i * n + k] = v;
                d[k * n + i] = v;
            }
        }
        node[i] = n + joins.len() - 1;
        live.remove(bj);
    }
    let (a, b, c) = (live[0], live[1], live[2]);
    let (ab, ac, bc) = (d[a * n + b], d[a * n + c], d[b * n + c]);
    (joins, [(node[a], (ab + ac - bc) / 2.0), (node[b], (ab + bc - ac) / 2.0), (node[c], (ac + bc - ab) / 2.0)])
}

// ---------------------------------------------------------------------
// Tables

/// A sequence elsewhere in a table: `INPUT:SEQ`.
fn seq_name(c: &Comparison, input: usize, seq: usize) -> String {
    format!("{}:{}", c.inputs[input].name, c.inputs[input].seq_names[seq])
}

/// Header of [`write_assign`].
pub const ASSIGN_HEADER: &str = "#family\tgroup\tnearest_group\tsampled\tassigned\tshare\texpected\tratio";

/// One row per analysed family and pair (X, Y) of the groups that have it,
/// Y possibly X: where X's sampled monomers have their nearest relative.
pub fn write_assign<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{ASSIGN_HEADER}")?;
    for a in &c.assign {
        writeln!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            a.family + 1,
            c.groups[a.groups[0]],
            c.groups[a.groups[1]],
            a.sampled,
            a.assigned,
            num(a.share),
            num(a.expected),
            num(a.ratio())
        )?;
    }
    Ok(())
}

/// Header of [`write_sequences`].
pub const SEQUENCES_HEADER: &str = "#family\tgroup\tinput\tseq\teligible\tsampled\tassigned\tnearest_group\tshare\texpected\tfound\tnn\tsequences\tnearest1\tshare1\tnn1\tnearest2\tshare2\tnn2\tnearest3\tshare3\tnn3";

/// One row per analysed family, sequence with sampled monomers, and group
/// with relatives of them: where in that group their nearest relatives are.
pub fn write_sequences<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    writeln!(w, "{SEQUENCES_HEADER}")?;
    for s in &c.sequences {
        let inp = &c.inputs[s.input];
        write!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.family + 1,
            c.groups[s.group],
            inp.name,
            inp.seq_names[s.seq],
            s.eligible,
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
        writeln!(w)?;
    }
    Ok(())
}

/// A leaf's label, quoted (`INPUT:SEQ` holds a colon).
fn leaf(c: &Comparison, (input, seq): (usize, usize)) -> String {
    format!("'{}'", seq_name(c, input, seq).replace('\'', "''"))
}

/// Node `v` of `t` in Newick, into `out`.
fn newick(c: &Comparison, t: &Tree, v: usize, out: &mut String) {
    let n = t.leaves.len();
    if v < n {
        out.push_str(&leaf(c, t.leaves[v]));
        return;
    }
    let (a, b, la, lb) = t.joins[v - n];
    out.push('(');
    newick(c, t, a, out);
    out.push_str(&format!(":{:.4},", la.max(0.0)));
    newick(c, t, b, out);
    out.push_str(&format!(":{:.4})", lb.max(0.0)));
}

/// One line per analysed family with a tree: its sequences' neighbour-joining
/// tree in Newick, leaves `'INPUT:SEQ'`, the root named after the family
/// (`X…`); branch lengths in differences per position, negative ones as 0.
pub fn write_trees<W: Write>(w: &mut W, c: &Comparison) -> io::Result<()> {
    for t in &c.trees {
        let mut s = String::from("(");
        for (k, &(v, len)) in t.root.iter().enumerate() {
            if k > 0 {
                s.push(',');
            }
            newick(c, t, v, &mut s);
            s.push_str(&format!(":{:.4}", len.max(0.0)));
        }
        writeln!(w, "{s})X{};", t.family + 1)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::{CompareParams, CrossArray, Detector, Multiple};
    use super::*;
    use crate::hor_pairs::{MonomerSet, UNKNOWN};

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
        /// `b` changed at `pct`% (to any symbol 0..=3)
        fn sym(&mut self, b: u8, pct: u64) -> u8 {
            if self.below(100) < pct { (self.next() % 4) as u8 } else { b }
        }
    }

    /// A family's work from `groups` of sequences of monomers (one array per
    /// sequence, sequence j of group k on input k), as far as
    /// [`FamWork::nearest`] needs it.
    fn work_of(l: usize, groups: &[Vec<Vec<Vec<u8>>>]) -> FamWork {
        let mut set = MonomerSet::new(l);
        let (mut mono, mut present, mut seqs, mut arrays) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (k, ss) in groups.iter().enumerate() {
            let g0 = set.len();
            let mut v = Vec::new();
            for (j, s) in ss.iter().enumerate() {
                let at = set.len();
                for m in s {
                    set.push(m, mono.len() as u32, true);
                }
                mono.push((at, set.len()));
                v.push((at, set.len()));
                arrays.push(CrossArray {
                    family: 0,
                    group: k,
                    input: k,
                    seq: j,
                    start: 0,
                    end: 1,
                    strand: true,
                    copies: s.len(),
                    identity: 1.0,
                    family_identity: 1.0,
                    family_identity_median: 1.0,
                    consensus_identity: 1.0,
                    detector: Detector::Satellite,
                    multiple: Multiple::Times(1),
                    hor_period: 0,
                });
            }
            present.push((k, g0, set.len()));
            seqs.push(v);
        }
        let max_unk = (0.1 * l as f64 + 1e-9).floor() as u32;
        let eligible = present.iter().map(|&(_, s, e)| (s..e).filter(|&i| set.unknown(i) <= max_unk).map(|i| i as u32).collect()).collect();
        let mut w = FamWork {
            family: 0,
            cons: vec![b'A'; l],
            set,
            mono,
            present,
            divs: vec![crate::analyses::ArrayDivergence::default(); arrays.len()],
            arrays,
            seqs,
            seq_ids: Vec::new(),
            sites: Vec::new(),
            eligible,
            gstats: Vec::new(),
            pairs: Vec::new(),
            exch: Vec::new(),
            assign: Work::default(),
        };
        w.site_stats();
        w
    }

    /// Groups of sequences of few types, so that many monomers have their
    /// nearest relatives on several sequences at once (ties); some monomers
    /// too partial to be eligible, a sequence with none eligible.
    fn groups(g: &mut Rng, l: usize) -> Vec<Vec<Vec<Vec<u8>>>> {
        let t0: Vec<u8> = (0..l).map(|_| (g.next() % 4) as u8).collect();
        let types: Vec<Vec<u8>> = (0..3).map(|_| t0.iter().map(|&b| g.sym(b, 12)).collect()).collect();
        [5usize, 3, 9, 1]
            .iter()
            .enumerate()
            .map(|(k, &n)| {
                (0..n)
                    .map(|j| {
                        let founder: Vec<u8> = types[(k + j) % 3].iter().map(|&b| g.sym(b, 2)).collect();
                        let unk = k == 2 && j == 4;
                        (0..2 + g.below(8) as usize)
                            .map(|i| founder.iter().map(|&b| if unk || (i == 1 && j % 2 == 0) { UNKNOWN } else { g.sym(b, 2) }).collect())
                            .collect()
                    })
                    .collect()
            })
            .collect()
    }

    /// The sequences at a monomer's fewest differences in each group, both
    /// ways (with replicates from [`FamWork::per_sequence`]'s list, without
    /// from [`FamWork::nearest_seqs`]), against every monomer compared.
    #[test]
    fn nearest_sequences_both_ways_are_every_tie() {
        let mut g = Rng(0x7a55);
        let l = 40;
        for _ in 0..4 {
            let w = work_of(l, &groups(&mut g, l));
            let (mut off, mut elig) = (vec![0], Vec::new());
            for (h, ss) in w.seqs.iter().enumerate() {
                let e = &w.eligible[h];
                for &(a, b) in ss {
                    elig.push((e.partition_point(|&i| (i as usize) < a), e.partition_point(|&i| (i as usize) < b)));
                }
                off.push(elig.len());
            }
            let (mut near, mut bounds) = (Vec::new(), Vec::new());
            let mut ties = 0;
            for (k, e) in w.eligible.iter().enumerate() {
                for &q in e {
                    let q = q as usize;
                    let me = off[k] + w.seqs[k].partition_point(|r| r.1 <= q);
                    let (d, at) = w.nearest_seqs(q, me, &off, &elig);
                    w.per_sequence(q, me, &off, &elig, &mut near, &mut bounds);
                    let listed = Near::from_list(me, &near, &bounds);
                    assert_eq!((listed.me, &listed.at), (at.me, &at.at));
                    for h in 0..w.present.len() {
                        // every monomer of every other sequence
                        let per: Vec<(u32, u32)> = (off[h]..off[h + 1])
                            .filter(|&t| t != me)
                            .filter_map(|t| w.eligible[h][elig[t].0..elig[t].1].iter().map(|&j| w.set.mismatches_known(q, j as usize)).min().map(|x| (x, t as u32)))
                            .collect();
                        let least = per.iter().map(|x| x.0).min().unwrap_or(u32::MAX);
                        let want: Vec<u32> = per.iter().filter(|x| x.0 == least).map(|x| x.1).collect();
                        let (a, b) = w.seqs[k][me - off[k]];
                        assert_eq!(d[h], w.set.nearest(q, &w.eligible[h], if h == k { a..b } else { 0..0 }), "q {q} group {h}");
                        assert_eq!((d[h], &at.at[h]), (least, &want), "q {q} group {h}");
                        ties += usize::from(want.len() > 1);
                    }
                }
            }
            assert!(ties > 20, "{ties}");
        }
    }

    /// The tables' rows from the same samples: shares sum to one; a
    /// sequence's rows add up to its group's.
    #[test]
    fn sequence_rows_add_up_to_group_rows() {
        let mut g = Rng(0x7a56);
        let l = 40;
        let mut w = work_of(l, &groups(&mut g, l));
        let cp = CompareParams { sample: 12, replicates: 0, ..CompareParams::default() };
        w.nearest(&cp);
        w.assign(true);
        let np = w.present.len();
        assert_eq!(w.assign.assign.len(), np * np);
        for x in 0..np {
            let rows = &w.assign.assign[x * np..(x + 1) * np];
            let sum: f64 = rows.iter().map(|a| a.share).sum();
            let exp: f64 = rows.iter().map(|a| a.expected).sum();
            assert!((sum - 1.0).abs() < 1e-9 && (exp - 1.0).abs() < 1e-9, "{rows:?}");
            for (y, a) in rows.iter().enumerate() {
                // the sequences' monomers whose nearest is in y, over the group's
                let s: Vec<&SeqNeighbours> = w.assign.seqs.iter().filter(|s| s.group == x && s.nearest_group == y).collect();
                let n: f64 = s.iter().map(|s| s.share * s.assigned as f64).sum();
                assert!((n - a.share * a.assigned as f64).abs() < 1e-9, "{x} {y}: {n} {a:?}");
                for s in s {
                    let top: f64 = s.top.iter().map(|t| t.share).sum();
                    assert!(top <= 1.0 + 1e-9 && s.top.len() == s.sequences.min(TOP), "{s:?}");
                    assert!(s.top.windows(2).all(|t| t[0].share >= t[1].share), "{s:?}");
                    // neighbours are in the group looked in, never the sequence itself
                    assert!(s.top.iter().all(|t| t.input == y && !(t.input == s.input && t.seq == s.seq)), "{s:?}");
                }
            }
        }
        // every sequence with monomers is a leaf, once
        let t = w.assign.tree.as_ref().expect("a tree");
        let want: usize = w.seqs.iter().map(|ss| ss.iter().filter(|r| r.0 < r.1).count()).sum();
        assert_eq!(t.leaves.len(), want);
        assert_eq!(t.joins.len(), want - 3);
    }

    /// Neighbour joining gives back an additive tree: its path lengths are
    /// the distances given.
    #[test]
    fn neighbour_joining_recovers_an_additive_tree() {
        // path lengths between the nodes of a tree given by its edges
        let paths = |edges: &[(usize, usize, f64)], nodes: usize| {
            let mut adj = vec![Vec::new(); nodes];
            for &(a, b, x) in edges {
                adj[a].push((b, x));
                adj[b].push((a, x));
            }
            (0..nodes)
                .map(|s| {
                    let mut d = vec![f64::NAN; nodes];
                    let mut stack = vec![(s, 0.0)];
                    while let Some((v, x)) = stack.pop() {
                        if d[v].is_nan() {
                            d[v] = x;
                            stack.extend(adj[v].iter().map(|&(u, y)| (u, x + y)));
                        }
                    }
                    d
                })
                .collect::<Vec<_>>()
        };
        // leaves 0..7; internal nodes 7.. (a caterpillar with a cherry at each end)
        let edges = [
            (0, 7, 1.0),
            (1, 7, 2.0),
            (7, 8, 1.5),
            (2, 8, 3.0),
            (8, 9, 0.5),
            (3, 9, 0.25),
            (9, 10, 2.0),
            (4, 10, 1.0),
            (10, 11, 0.75),
            (5, 11, 0.5),
            (6, 11, 1.25),
        ];
        let n = 7;
        let p = paths(&edges, 12);
        let m: Vec<f64> = (0..n * n).map(|k| p[k / n][k % n]).collect();
        let (joins, root) = neighbour_joining(m.clone(), n);
        assert_eq!(joins.len(), n - 3);
        // the tree NJ gave, as edges: join k is node n + k; the root is node 2n - 3
        let mut got: Vec<(usize, usize, f64)> = Vec::new();
        for (k, &(a, b, la, lb)) in joins.iter().enumerate() {
            got.push((n + k, a, la));
            got.push((n + k, b, lb));
        }
        for &(v, x) in &root {
            got.push((2 * n - 3, v, x));
        }
        let q = paths(&got, 2 * n - 2);
        for i in 0..n {
            for j in 0..n {
                assert!((q[i][j] - m[i * n + j]).abs() < 1e-9, "{i} {j}: {} against {}; {joins:?} {root:?}", q[i][j], m[i * n + j]);
            }
        }
        assert!(got.iter().all(|e| e.2 > 0.0), "{got:?}");
    }
}
