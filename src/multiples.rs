//! Families at a multiple or a fraction of another's length, shared by
//! `mmsat compare` ([`crate::compare`], module notes "Multiples and
//! fractions") and `mmsat find --superfamilies` ([`crate::superfamilies`]).
//!
//! `find` calls a higher-order repeat array at its unit of k monomers when
//! the unit's monomer types are about 20% or more apart, and an array at
//! half a monomer when the monomer's halves are alike enough; lengths
//! within 15% do not put these in the monomer's family. Here, largest
//! family first, a family of [`FoldParams::min_unit`] to
//! [`FoldParams::max_unit`] bp whose consensus is k times a larger
//! family's (k ≥ 2, within [`FoldParams::max_len_diff`] of the multiple)
//! joins it when it matches that consensus repeated k times at
//! [`FoldParams::min_identity`] or more; one whose consensus is 1/k of a
//! larger family's joins it when its largest arrays read as that
//! consensus ([`find_hosts`]). A family joins the candidate it fits best
//! that has not itself joined another, so every family joined is joined
//! to its founder directly.

use crate::align::{Ends, Profile, circular_within, max_cost};
use crate::seq::revcomp;
use rayon::prelude::*;
use std::collections::HashMap;
use std::time::Instant;

/// The length of a family's unit against another family's consensus: the
/// same, or k times it or 1/k of it ([`crate::compare::Member::multiple`],
/// [`crate::superfamilies::Superfamily::relation`]).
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

/// The settings of [`find_hosts`]: compare's
/// ([`crate::compare::CompareParams`]) or `find`'s
/// ([`crate::superfamilies::SuperfamilyParams`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct FoldParams {
    /// lowest identity of a multiple's consensus to the larger consensus
    /// repeated k times, and of a fraction's arrays to the larger consensus
    pub(crate) min_identity: f64,
    /// largest difference from the multiple, as a fraction of the joined
    /// family's side (its consensus, or that repeated k times)
    pub(crate) max_len_diff: f64,
    /// families with shorter consensuses neither join nor are joined
    pub(crate) min_unit: usize,
    /// nor with longer ones
    pub(crate) max_unit: usize,
}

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
pub(crate) fn folds(lj: usize, lh: usize, d: f64) -> Vec<u32> {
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
pub(crate) struct Fold {
    pub(crate) multiple: Multiple,
    pub(crate) cost: u32,
    /// length of the longer of the two sequences aligned
    pub(crate) len: usize,
    pub(crate) strand: bool,
}

impl Fold {
    pub(crate) fn identity(&self) -> f64 {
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
/// The best k by differences per base; ties to the earlier in `ks`. Starts
/// from `best`, a fit at a multiple before those in `ks` (None at first),
/// which is kept unless one in `ks` is strictly better.
fn fold_fit_at(
    q: &[u8],
    h: &[u8],
    ks: &[u32],
    min_identity: f64,
    mut best: Option<Fold>,
    sc: &mut (Vec<u32>, Vec<(u32, usize)>),
) -> Option<Fold> {
    let host_short = h.len() < q.len();
    let rev = |s: &[u8]| -> Vec<u8> { s.iter().rev().copied().collect() };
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
pub(crate) fn fold_fit(q: &[u8], h: &[u8], fp: &FoldParams, sc: &mut (Vec<u32>, Vec<(u32, usize)>)) -> Option<Fold> {
    fold_fit_at(q, h, &folds(q.len(), h.len(), fp.max_len_diff), fp.min_identity, None, sc)
}

/// Pairs with more multiples to try than this fit them on all threads
/// ([`fold_fit_split`]); others in turn, each from the best so far.
const SPLIT_FOLDS: usize = 8;

/// [`fold_fit`] with the multiples after the nearest on all threads, for
/// the same fit, when there are more than [`SPLIT_FOLDS`]: a long consensus
/// against a short one has many multiples to try (a 7,436 bp family
/// against one of 51 bp, 45), and one such pair could hold up all the
/// others. Each later multiple starts from the nearest's fit alone rather
/// than the best so far, so it finds every fit [`fold_fit`] finds there
/// (the cost of a rotation does not depend on the bound it is searched
/// within), and some that lose to the best; the best is then taken in the
/// same order, ties to the earlier multiple. Starting from the best so far
/// saves work, hence the threshold.
pub(crate) fn fold_fit_split(q: &[u8], h: &[u8], fp: &FoldParams, sc: &mut (Vec<u32>, Vec<(u32, usize)>)) -> Option<Fold> {
    let ks = folds(q.len(), h.len(), fp.max_len_diff);
    if ks.len() <= SPLIT_FOLDS {
        return fold_fit_at(q, h, &ks, fp.min_identity, None, sc);
    }
    let (k0, rest) = ks.split_first()?;
    let first = fold_fit_at(q, h, &[*k0], fp.min_identity, None, sc);
    let later: Vec<Option<Fold>> = rest
        .par_iter()
        .with_max_len(1)
        .map_init(|| (Vec::new(), Vec::new()), |sc, &k| fold_fit_at(q, h, &[k], fp.min_identity, first, sc))
        .collect();
    later.into_iter().flatten().fold(first, |b, f| if b.is_none_or(|b| f.order(&b).is_lt()) { Some(f) } else { b })
}

/// For each family of [`FoldParams::min_unit`] to
/// [`FoldParams::max_unit`] bp (`cons`, its consensus, largest family
/// first), the families before it (larger) whose
/// consensus may be a multiple or fraction of its own: lengths within a
/// window ([`folds`]) and, at the shorter's k-mer length, enough positions
/// of the longer whose k-mer the shorter has, on either strand
/// ([`fold_floor`]). At most [`FOLD_CAND`] per family, the largest share
/// of the longer's positions first, ties to the earlier family; families
/// in order.
fn fold_candidates(cons: &[&[u8]], fp: &FoldParams) -> Vec<(usize, Vec<usize>)> {
    let d = fp.max_len_diff;
    let mut by_len: Vec<usize> = (0..cons.len()).filter(|&i| (fp.min_unit..=fp.max_unit).contains(&cons[i].len())).collect();
    by_len.sort_by_key(|&i| (cons[i].len(), i));
    let lens: Vec<usize> = by_len.iter().map(|&i| cons[i].len()).collect();
    // each as the shorter of a pair: its distinct k-mers
    let mut index = FoldIndex::new();
    let mut buf = Vec::new();
    for (r, &i) in by_len.iter().enumerate() {
        let k = fold_k(lens[r]);
        kmers_at(cons[i], k, &mut buf);
        buf.sort_unstable();
        buf.dedup();
        for &x in &buf {
            index.list_mut(k, x).push(r as u32);
        }
    }
    // each family's best candidates so far, best first: (share of the
    // longer's positions, the larger family); a total order, so the lists
    // do not depend on the order pairs come in
    let tops: Vec<std::sync::Mutex<Vec<(f64, usize)>>> = (0..cons.len()).map(|_| std::sync::Mutex::new(Vec::new())).collect();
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
            let c = cons[g];
            let rc = revcomp(c);
            // the k-mer lengths of the consensuses short enough
            let (k_lo, k_hi) = (fold_k(lens[0]), fold_k(lens[top - 1]));
            for k in [6, 8, 10].into_iter().filter(|k| (k_lo..=k_hi).contains(k)) {
                for (s, c) in [c, &rc[..]].into_iter().enumerate() {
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
                if n < fold_floor(ls, lg, fold_k(ls), fp.min_identity) {
                    continue;
                }
                let f = by_len[r as usize];
                let (j, h) = (f.max(g), f.min(g));
                if !folds(cons[j].len(), cons[h].len(), d).is_empty() {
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
pub(crate) fn fold_on(q: &[u8], h: &[u8], k: u32, strand: bool, sc: &mut (Vec<u32>, Vec<(u32, usize)>)) -> Fold {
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
pub(crate) const FRACTION_ARRAYS: usize = 8;

/// One of a family's arrays, for [`fraction_by_arrays`].
pub(crate) struct Stretch {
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

/// A family's way into a larger one ([`find_hosts`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Join {
    /// its founder's consensus against the larger family's
    pub(crate) fold: Fold,
    /// for a fraction, which joins by its arrays ([`fraction_by_arrays`]):
    /// the cost and length of the stretch read
    pub(crate) arrays: Option<(u32, usize)>,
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


impl Stretch {
    /// An array's stretch from all its bases (`codes`, the sequence's +
    /// strand), the array lying on `strand` against its family's
    /// consensus: only the middle is kept, as much as any reading of a
    /// consensus of up to `max_unit` bp takes.
    pub(crate) fn new(mut codes: Vec<u8>, strand: bool, max_unit: usize) -> Stretch {
        let wmax = STRETCH.max(2 * max_unit);
        let n = codes.len();
        let keep = n.min(wmax);
        codes.drain(..(n - keep) / 2);
        codes.truncate(keep);
        Stretch { bases: codes, len: n, strand, own: Vec::new() }
    }
}

/// What [`find_hosts`] did, for the timing lines: candidate pairs and the
/// time to find them, the time of the fits, and the pairs fitted by
/// consensus and by arrays, with their time summed over pairs (about the
/// time over threads: a pair's multiples can run on several threads, and
/// its time then counts any work a waiting thread takes up meanwhile).
pub(crate) struct HostStats {
    pub(crate) pairs: usize,
    pub(crate) cands_s: f64,
    pub(crate) fits_s: f64,
    pub(crate) by_cons: (u64, f64),
    pub(crate) by_arrays: (u64, f64),
}

/// The larger family each family joins at a multiple or fraction of its
/// length, if any. `cons` are the families' consensuses, largest family
/// first; `stretches(j)` the largest arrays of family `j` whose own unit is
/// its length, largest first, at most [`FRACTION_ARRAYS`]
/// ([`Stretch::new`]). In order, largest first, a family of
/// [`FoldParams::min_unit`] to [`FoldParams::max_unit`] bp joins the
/// larger family it fits best among its candidates ([`fold_candidates`])
/// that have not joined another: at a multiple by its consensus
/// ([`fold_fit`]), at a fraction by its largest arrays
/// ([`fraction_by_vote`]; the consensus of a fraction blends the parts of
/// the monomer its copies alternate between). Multiples come before
/// fractions, then fewer differences per base. A fraction's
/// [`Join::fold`] is its consensus against the larger one at the multiple
/// nearest its length, on the strand its arrays read, whatever the
/// identity ([`fold_on`]).
pub(crate) fn find_hosts(
    cons: &[&[u8]],
    fp: &FoldParams,
    stretches: impl Fn(usize) -> Vec<Stretch> + Sync,
) -> (Vec<Option<(usize, Join)>>, HostStats) {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    let t0 = Instant::now();
    let cands = fold_candidates(cons, fp);
    let (n_pairs, t_cands) = (cands.iter().map(|c| c.1.len()).sum::<usize>(), t0.elapsed().as_secs_f64());
    // pairs fitted by consensus and by arrays: how many, and nanoseconds
    let (n_cons, n_arrays) = ([AtomicU64::new(0), AtomicU64::new(0)], [AtomicU64::new(0), AtomicU64::new(0)]);
    let new_sc = || (Vec::new(), Vec::new());
    // each candidate's way in, best first, ties to the earlier family
    let t1 = Instant::now();
    // the candidates of one family at a multiple on all threads too, and
    // its multiples after the nearest ([`fold_fit_split`]): one family of
    // 7,436 bp took 53 of the 55 s of fits on CHM13 when its 23 candidates
    // ran on one thread
    let fits: Vec<(usize, Vec<(usize, Join)>)> = cands
        .into_par_iter()
        .with_max_len(1)
        .map(|(j, hosts)| {
            let jc = cons[j];
            let multiples: Vec<Option<(usize, Join)>> = hosts
                .par_iter()
                .with_max_len(1)
                .map_init(new_sc, |sc, &h| {
                    let hc = cons[h];
                    if jc.len() <= hc.len() {
                        return None;
                    }
                    let t = Instant::now();
                    let fit = fold_fit_split(jc, hc, fp, sc).map(|fold| (h, Join { fold, arrays: None }));
                    n_cons[0].fetch_add(1, Relaxed);
                    n_cons[1].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
                    fit
                })
                .collect();
            // the fractions in turn: its largest arrays are read once, and
            // each keeps its reading as its own consensus between them
            let (mut arr, mut sc): (Option<Vec<Stretch>>, _) = (None, new_sc());
            let mut v: Vec<(usize, Join)> = Vec::new();
            for (&h, m) in hosts.iter().zip(multiples) {
                let hc = cons[h];
                if jc.len() > hc.len() {
                    v.extend(m);
                    continue;
                }
                let t = Instant::now();
                let ss = arr.get_or_insert_with(|| stretches(j));
                if let Some((cost, len, strand)) = fraction_by_vote(ss, jc, hc, fp.min_identity) {
                    let k = folds(jc.len(), hc.len(), fp.max_len_diff)[0];
                    v.push((h, Join { fold: fold_on(jc, hc, k, strand, &mut sc), arrays: Some((cost, len)) }));
                }
                n_arrays[0].fetch_add(1, Relaxed);
                n_arrays[1].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
            }
            v.sort_by(|a, b| a.1.order(&b.1).then(a.0.cmp(&b.0)));
            (j, v)
        })
        .collect();
    let t_fits = t1.elapsed().as_secs_f64();
    // in order: the best family that has not joined another
    let mut host_of: Vec<Option<(usize, Join)>> = vec![None; cons.len()];
    for (j, v) in &fits {
        if let Some(&(h, f)) = v.iter().find(|x| host_of[x.0].is_none()) {
            host_of[*j] = Some((h, f));
        }
    }
    let stats = HostStats {
        pairs: n_pairs,
        cands_s: t_cands,
        fits_s: t_fits,
        by_cons: (n_cons[0].load(Relaxed), n_cons[1].load(Relaxed) as f64 * 1e-9),
        by_arrays: (n_arrays[0].load(Relaxed), n_arrays[1].load(Relaxed) as f64 * 1e-9),
    };
    (host_of, stats)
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

    /// Fitting the multiples after the nearest on other threads, each from
    /// the nearest's fit alone, gives the fit of fitting them in turn, at a
    /// multiple and at a fraction, on either strand, where several
    /// multiples fit (identity 0.5) and where none does, with few multiples
    /// to try (fitted in turn) and many (more than [`SPLIT_FOLDS`]).
    #[test]
    fn multiples_on_all_threads_fit_as_in_turn() {
        let mut g = Rng(0x51ab);
        let seq = |n: usize, g: &mut Rng| -> Vec<u8> { (0..n).map(|_| (g.next() % 4) as u8).collect() };
        let key = |f: Option<Fold>| f.map(|f| (f.multiple, f.cost, f.len, f.strand));
        let mut sc = (Vec::new(), Vec::new());
        let (mut fits, mut several, mut split) = (0, 0, 0);
        for t in 0..40 {
            // a unit of 12 to 68 bp 3 to 11 times, or one of 12 to 14 bp 28
            // to 33 times (many multiples to try), and part of one more
            let (h, reps) = if t % 2 == 0 { (seq(12 + (t % 9) * 7, &mut g), 3 + t % 9) } else { (seq(12 + t % 3, &mut g), 28 + t % 6) };
            let mut q = h.repeat(reps);
            q.extend_from_slice(&h[..(t * 5) % h.len()]);
            let rate = [20, 8, 5, 3][t % 4];
            let mut q: Vec<u8> = q.iter().map(|&c| if g.next().is_multiple_of(rate) { (g.next() % 4) as u8 } else { c }).collect();
            if t % 5 == 4 {
                q = revcomp(&q);
            }
            if t % 7 == 6 {
                q = seq(q.len(), &mut g);
            }
            for &mi in if t % 2 == 0 { &[0.7, 0.5][..] } else { &[0.5][..] } {
                let fp = FoldParams { min_identity: mi, max_len_diff: 0.15, min_unit: 1, max_unit: 100_000 };
                for (a, b) in [(&q, &h), (&h, &q)] {
                    let want = fold_fit(a, b, &fp, &mut sc);
                    assert_eq!(key(fold_fit_split(a, b, &fp, &mut sc)), key(want), "case {t}, identity {mi}");
                    fits += want.is_some() as usize;
                    let ks = folds(a.len(), b.len(), fp.max_len_diff);
                    if ks.len() > SPLIT_FOLDS {
                        split += want.is_some() as usize;
                    } else {
                        several += (ks.iter().filter(|&&k| fold_fit_at(a, b, &[k], mi, None, &mut sc).is_some()).count() > 1) as usize;
                    }
                }
            }
        }
        assert!(fits > 60 && several > 25 && split > 15, "{fits} fits, {several} with several multiples, {split} split");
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
}
