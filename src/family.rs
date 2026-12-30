//! Satellite families: arrays whose monomer consensuses match, allowing any
//! rotation and either strand.
//!
//! Greedy, largest array first: each array joins the most similar existing
//! family at or above the identity threshold, or founds one. A family's
//! consensus is its founder's, in canonical form (least rotation over both
//! strands), so the same satellite reads the same in every genome.

use crate::align::{circular_within, circular_within2, max_cost};
use crate::array::{Array, Detector};
use std::collections::HashMap;
use crate::seq::{canonical_rotation, revcomp, rotate};
use rayon::prelude::*;

/// Arrays whose monomer consensuses match (any rotation, either strand).
#[derive(Clone, Debug)]
pub struct Family {
    /// canonical monomer consensus (codes)
    pub consensus: Vec<u8>,
    /// indices into the report's arrays, largest first
    pub members: Vec<usize>,
    /// Total length of the member arrays.
    pub total_bp: usize,
    /// distinct sequences carrying the family
    pub n_seqs: usize,
}

impl Family {
    /// The canonical consensus as bases (`ACGTN`): its least rotation over
    /// both strands, so the same satellite reads the same in any genome.
    pub fn consensus_seq(&self) -> String {
        crate::seq::decode(&self.consensus)
    }
}

/// Assigns `family`, `strand` and `consensus_family` on every array and
/// returns the families, numbered by total length (largest first).
///
/// Every family within the length ratio 1.3 is weighed (`best_family`).
/// The arrays go in blocks (sized as for the diverged arrays): each array
/// of a block is weighed against the families founded before the block,
/// all at once on all threads; then, in order, each array that founds a
/// family has the later arrays of its block weighed against it
/// (`fit_above`), so the result is the same as taking the arrays one at a
/// time.
pub fn cluster(arrays: &mut [Array], min_identity: f64) -> Vec<Family> {
    cluster_blocks(arrays, min_identity, None)
}

/// An array's best family: (family, identity, strand, offset).
type Best = (usize, f64, bool, usize);

/// [`cluster`] with its block size (None: sized by [`BLOCK_NEW`]).
fn cluster_blocks(arrays: &mut [Array], min_identity: f64, block: Option<usize>) -> Vec<Family> {
    let mut order: Vec<usize> = (0..arrays.len()).collect();
    order.sort_by(|&a, &b| {
        arrays[b]
            .len()
            .cmp(&arrays[a].len())
            .then(arrays[a].seq.cmp(&arrays[b].seq))
            .then(arrays[a].start.cmp(&arrays[b].start))
    });
    let mut fams: Vec<Family> = Vec::new();
    let mut index = KmerIndex::new(MAX_POST);
    let scratches = Scratches::new();
    // other families within the length ratio: aligned in full (no floor),
    // up to a floor, or ruled out
    let tally = Tally::new();
    let (mut t_par, mut t_ser) = (std::time::Duration::ZERO, std::time::Duration::ZERO);
    let (mut n_blocks, mut n_ahead) = (0usize, 0usize);
    let (mut next, mut size) = (0usize, block.unwrap_or(BLOCK_MIN).max(1));
    while next < order.len() {
        let blk = &order[next..(next + size).min(order.len())];
        next += blk.len();
        n_blocks += 1;
        let nf0 = fams.len();
        let t0 = std::time::Instant::now();
        // each array's best among the families so far, on all threads
        let mut pre: Vec<(Vec<u8>, Option<Best>)> = blk
            .par_iter()
            .map(|&ai| {
                let c = &arrays[ai].consensus;
                let rc = revcomp(c);
                let best = best_family(c, &rc, &fams, &index, min_identity, &scratches, &tally);
                (rc, best)
            })
            .collect();
        t_par += t0.elapsed();
        let t1 = std::time::Instant::now();
        for bi in 0..blk.len() {
            let ai = blk[bi];
            let (rc, best) = std::mem::take(&mut pre[bi]);
            let c = arrays[ai].consensus.clone();
            match best {
                Some((fi, _, strand, off)) => {
                    let lb = fams[fi].consensus.len();
                    let oriented = if strand { c } else { rc };
                    // `oriented[0]` sits at `off` in the family consensus
                    let shift = ((lb - off % lb) % lb) as f64 * oriented.len() as f64 / lb as f64;
                    let a = &mut arrays[ai];
                    a.consensus_family = rotate(&oriented, shift.round() as usize);
                    a.family = fi;
                    a.strand = strand;
                    fams[fi].members.push(ai);
                }
                None => {
                    let (canon, strand) = canonical_rotation(&c);
                    let a = &mut arrays[ai];
                    a.consensus_family = canon.clone();
                    a.family = fams.len();
                    a.strand = strand;
                    index.add(fams.len(), &canon);
                    fams.push(Family { consensus: canon, members: vec![ai], total_bp: 0, n_seqs: 0 });
                    // the later arrays of the block on the new family: it
                    // is the newest, so it must beat the best each has
                    let fnew = fams.len() - 1;
                    let (arr, fc, pre_r) = (&*arrays, &fams[fnew].consensus, &pre);
                    let found: Vec<(usize, (f64, bool, usize))> = (bi + 1..blk.len())
                        .into_par_iter()
                        .filter_map(|j| {
                            let (rc, best) = &pre_r[j];
                            fit_above(&arr[blk[j]].consensus, rc, fc, best.map(|b| b.1), min_identity, &scratches, &tally).map(|f| (j, f))
                        })
                        .collect();
                    n_ahead += found.len();
                    for (j, (id, strand, off)) in found {
                        pre[j].1 = Some((fnew, id, strand, off));
                    }
                }
            }
        }
        t_ser += t1.elapsed();
        if block.is_none() {
            // aim at BLOCK_NEW new families in the next block
            let founded = fams.len() - nf0;
            size = (blk.len() * BLOCK_NEW / founded.max(1)).clamp(BLOCK_MIN, BLOCK_MAX).min(2 * blk.len());
        }
    }
    crate::timing::timing!(
        "families: satellites on all threads {:.2}s, in order {:.2}s ({n_ahead} better fits on a family founded in their block); {n_blocks} blocks; other families within the length ratio aligned in full {}, up to a floor {}, ruled out {}",
        t_par.as_secs_f64(),
        t_ser.as_secs_f64(),
        tally.sum(0),
        tally.sum(1),
        tally.sum(2)
    );
    for f in fams.iter_mut() {
        f.total_bp = f.members.iter().map(|&i| arrays[i].len()).sum();
        let mut seqs: Vec<usize> = f.members.iter().map(|&i| arrays[i].seq).collect();
        seqs.sort_unstable();
        seqs.dedup();
        f.n_seqs = seqs.len();
    }
    // renumber by total length
    let mut idx: Vec<usize> = (0..fams.len()).collect();
    idx.sort_by(|&a, &b| fams[b].total_bp.cmp(&fams[a].total_bp).then(a.cmp(&b)));
    let mut new_id = vec![0usize; fams.len()];
    for (new, &old) in idx.iter().enumerate() {
        new_id[old] = new;
    }
    for a in arrays.iter_mut() {
        if a.family != usize::MAX {
            a.family = new_id[a.family];
        }
    }
    let mut slots: Vec<Option<Family>> = fams.into_iter().map(Some).collect();
    idx.iter().map(|&old| slots[old].take().expect("family")).collect()
}

/// Families aligned first in [`best_family`] (those sharing the most
/// k-mers): their best identity is the floor the others must reach.
const PROBES: usize = 2;

/// The family of `fams` an array of consensus `c` (reverse complement
/// `rc`) joins: the one of highest identity at or above `min_identity`
/// among those within the length ratio 1.3, ties to the older family.
///
/// To weigh them all without changing the outcome, the [`PROBES`] families
/// sharing the most k-mers with the array (`index`) are aligned first, and
/// the best identity found so far is a floor: a family below it cannot win
/// (the family that set it beats it), so the others are aligned only up to
/// the cost that reaches it (exact up to there), and those the q-gram lemma
/// ([`qgrams_exclude`]) shows to be above that cost on both strands are not
/// aligned at all. The floor rises as the families are weighed, on all
/// threads; whatever the order, every family at or above the best identity
/// is aligned exactly, so the outcome is the same.
fn best_family(c: &[u8], rc: &[u8], fams: &[Family], index: &KmerIndex, min_identity: f64, scratches: &Scratches, tally: &Tally) -> Option<Best> {
    let la = c.len() as f64;
    let cands = index.candidates(&Query::new(c, rc), 0, &mut scratches.get());
    let probed: Vec<(usize, Fit)> = cands.iter().take(PROBES).map(|&(_, fi, fwd)| (fi, fit_from(c, rc, &fams[fi].consensus, min_identity, fwd))).collect();
    let floor = probed.iter().filter_map(|p| p.1.map(|f| f.0)).max_by(f64::total_cmp);
    // the best identity so far (identities are at least 0, so their bits
    // order as they do); 0 stands for none
    let best_id = std::sync::atomic::AtomicU64::new(floor.unwrap_or(0.0).to_bits());
    let qg = QGrams::new(c, rc);
    fams.par_iter()
        .enumerate()
        .filter_map(|(fi, f)| {
            if let Some(p) = probed.iter().find(|p| p.0 == fi) {
                return p.1.map(|(id, strand, off)| (fi, id, strand, off));
            }
            let lb = f.consensus.len() as f64;
            if la.max(lb) / la.min(lb).max(1.0) > 1.3 {
                return None;
            }
            // the highest cost that still reaches the floor (any identity
            // below it loses to the family that set it)
            let floor = f64::from_bits(best_id.load(std::sync::atomic::Ordering::Relaxed)).max(min_identity);
            let Some(k) = max_cost(c.len(), f.consensus.len(), floor) else {
                tally.add(2);
                return None;
            };
            if qgrams_exclude(c.len(), k, &qg, &f.consensus, &mut scratches.get().bits) {
                tally.add(2);
                return None;
            }
            tally.add((floor > min_identity) as usize);
            let (cost, strand, off) = best_strand(c, rc, &f.consensus, k);
            if cost > k {
                return None;
            }
            let id = 1.0 - cost as f64 / la.max(lb);
            best_id.fetch_max(id.to_bits(), std::sync::atomic::Ordering::Relaxed);
            (id >= min_identity).then_some((fi, id, strand, off))
        })
        .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
}

/// The fit of an array (consensus `c`, reverse complement `rc`) on the
/// newest family (consensus `fc`) when it beats the array's best so far
/// (identity `above`; ties go to the older family) or, with none, reaches
/// `min_identity`; as [`best_family`] weighs a family, only up to the cost
/// that reaches that identity.
fn fit_above(c: &[u8], rc: &[u8], fc: &[u8], above: Option<f64>, min_identity: f64, scratches: &Scratches, tally: &Tally) -> Option<(f64, bool, usize)> {
    let (la, lb) = (c.len() as f64, fc.len() as f64);
    if la.max(lb) / la.min(lb).max(1.0) > 1.3 {
        return None;
    }
    let floor = above.unwrap_or(min_identity);
    let Some(k) = max_cost(c.len(), fc.len(), floor) else {
        tally.add(2);
        return None;
    };
    if qgrams_exclude(c.len(), k, &QGrams::new(c, rc), fc, &mut scratches.get().bits) {
        tally.add(2);
        return None;
    }
    tally.add(above.is_some() as usize);
    let (cost, strand, off) = best_strand(c, rc, fc, k);
    if cost > k {
        return None;
    }
    let id = 1.0 - cost as f64 / la.max(lb);
    let beats = match above {
        Some(b) => id > b,
        None => id >= min_identity,
    };
    beats.then_some((id, strand, off))
}

/// Event counts summed over threads, for timing lines; each thread adds to
/// its own cache line.
struct Tally(Vec<TallyLine>);

#[repr(align(64))]
#[derive(Default)]
struct TallyLine([std::sync::atomic::AtomicU64; 3]);

impl Tally {
    fn new() -> Self {
        Self((0..=rayon::current_num_threads()).map(|_| TallyLine::default()).collect())
    }

    fn add(&self, i: usize) {
        let t = rayon::current_thread_index().map_or(0, |x| x + 1) % self.0.len();
        self.0[t].0[i].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }

    fn sum(&self, i: usize) -> u64 {
        self.0.iter().map(|l| l.0[i].load(std::sync::atomic::Ordering::Relaxed)).sum()
    }
}

/// q-gram lengths for the q-gram test ([`qgrams_exclude`]).
const QS: [usize; 3] = [6, 8, 10];

/// A query's q-grams for [`qgrams_exclude`]: for each q in [`QS`], the
/// q-gram at each position of the consensus and of its reverse complement
/// (positions over N left out), worked out when first needed.
struct QGrams<'a> {
    c: &'a [u8],
    rc: &'a [u8],
    grams: [std::sync::OnceLock<[Vec<u32>; 2]>; 3],
}

impl<'a> QGrams<'a> {
    fn new(c: &'a [u8], rc: &'a [u8]) -> Self {
        Self { c, rc, grams: Default::default() }
    }

    /// Both strands' q-grams for q = `QS[t]`.
    fn get(&self, t: usize) -> &[Vec<u32>; 2] {
        self.grams[t].get_or_init(|| [lin_qgrams(self.c, QS[t]), lin_qgrams(self.rc, QS[t])])
    }
}

/// The q-grams of `c` at each position (over N skipped).
fn lin_qgrams(c: &[u8], q: usize) -> Vec<u32> {
    let mask = (1u32 << (2 * q)) - 1;
    let (mut x, mut run) = (0u32, 0usize);
    let mut out = Vec::with_capacity(c.len());
    for &b in c {
        if b > 3 {
            run = 0;
            continue;
        }
        x = ((x << 2) | b as u32) & mask;
        run += 1;
        if run >= q {
            out.push(x);
        }
    }
    out
}

/// Sets (or clears) the bit of every q-gram of `fc` read circularly (the
/// q-grams of `fc` repeated; those over N left out).
fn circ_qgram_bits(fc: &[u8], q: usize, bits: &mut [u64], set: bool) {
    let n = fc.len();
    if n == 0 {
        return;
    }
    let mask = (1u32 << (2 * q)) - 1;
    let (mut x, mut run) = (0u32, 0usize);
    for i in 0..n + q - 1 {
        let b = fc[i % n];
        if b > 3 {
            run = 0;
            continue;
        }
        x = ((x << 2) | b as u32) & mask;
        run += 1;
        if run >= q {
            let (w, m) = (x as usize / 64, 1u64 << (x % 64));
            if set {
                bits[w] |= m;
            } else {
                bits[w] &= !m;
            }
        }
    }
}

/// The q-gram test [`qgrams_exclude`] makes for a query of length `la`, a
/// family consensus of length `lb` and costs up to `k`: the index in
/// [`QS`] of the q-gram length, and how many of the query's q-grams an
/// alignment within k keeps in the family's set (la − q + 1 − qk), or None
/// when no test is worth making. Of the lengths whose floor is positive,
/// the one whose floor most exceeds the q-grams a random family of that
/// length would hold (la · min(1, lb / 4^q)); none when that excess is not
/// positive. (Any q gives a sound test; the choice only saves time.)
fn qgram_choice(la: usize, lb: usize, k: u32) -> Option<(usize, usize)> {
    let mut best: Option<(f64, usize, usize)> = None;
    for (t, &q) in QS.iter().enumerate() {
        let need = (la as i64 - q as i64 + 1) - q as i64 * k as i64;
        if need < 1 {
            continue;
        }
        let excess = need as f64 - la as f64 * (lb as f64 / (1u64 << (2 * q)) as f64).min(1.0);
        if excess > 0.0 && best.is_none_or(|b| excess > b.0) {
            best = Some((excess, t, need as usize));
        }
    }
    best.map(|b| (b.1, b.2))
}

/// Whether the q-gram lemma rules out a circular alignment (as
/// [`best_strand`] makes it) of cost at most `k` of either strand of a
/// query, of length `la` and q-grams `qg`, to the family consensus `fc`.
/// `bits` is scratch space, all zero between calls.
///
/// Each edit spoils at most q of the query's la − q + 1 q-grams; one left
/// whole lies, unchanged, in `fc` read circularly (and has no N, which
/// matches nothing). So an alignment of cost at most k keeps at least
/// la − q + 1 − qk of the query's q-grams in the set of `fc`'s; fewer, on
/// both strands, rule it out. q as [`qgram_choice`] picks it.
fn qgrams_exclude(la: usize, k: u32, qg: &QGrams, fc: &[u8], bits: &mut Vec<u64>) -> bool {
    let Some((t, need)) = qgram_choice(la, fc.len(), k) else {
        return false;
    };
    let q = QS[t];
    let words = (1usize << (2 * q)) / 64;
    if bits.len() < words {
        bits.resize(words, 0);
    }
    circ_qgram_bits(fc, q, bits, true);
    let reaches = |grams: &[u32]| {
        let mut n = 0;
        for &x in grams {
            n += (bits[x as usize / 64] >> (x % 64)) as usize & 1;
            if n >= need {
                return true;
            }
        }
        false
    };
    let [fwd, rev] = qg.get(t);
    let out = !reaches(fwd) && !reaches(rev);
    circ_qgram_bits(fc, q, bits, false);
    out
}

/// Families' k-mers (circular, distinct), for finding the families an
/// array's consensus may join without aligning it to every one: k = 6 for
/// consensuses under 64 bp, 8 under 512 bp, 10 from there. Each posting
/// list holds family indices in increasing order (families are added in
/// order), with their consensus lengths' bins ([`len_bin`]), so a query
/// counts only the families its length ratio reaches.
struct KmerIndex {
    /// posting lists by k-mer: k = 6 and 8 in flat tables; k = 10 in the
    /// order first met, `s10` holding each k-mer's place in `p10` plus one
    /// (0 for none)
    p6: Vec<Postings>,
    p8: Vec<Postings>,
    s10: Vec<u32>,
    p10: Vec<Postings>,
    /// longest posting list followed ([`MAX_POST`])
    max_post: usize,
    /// lists (k, k-mer) that grew past `max_post` since the last clear
    crossed: Vec<(usize, u32)>,
    /// consensus length of each family indexed (by family, so the
    /// candidates' length test reads a dense table)
    lens: Vec<u32>,
}

/// Longest posting list followed (low-complexity k-mers shared by very
/// many families carry little signal).
const MAX_POST: usize = 5_000;

/// One k-mer's posting list: the families listed so far (`total`), and,
/// while there are no more than the longest list followed, which they are,
/// in increasing order, and their length bins. (A longer list is never
/// read again: lists only grow.)
#[derive(Clone, Default)]
struct Postings {
    total: u32,
    fams: Vec<u32>,
    bins: Vec<u8>,
}

/// Bin of a consensus length: lengths under 16 each their own, then eight
/// bins to each doubling (each at most 1/8 wider than the last), 255 from
/// 2^33. Never decreases as the length grows.
fn len_bin(len: usize) -> u8 {
    if len < 16 {
        return len as u8;
    }
    let e = (usize::BITS - 1 - len.leading_zeros()) as usize;
    let m = (len >> (e - 3)) & 7;
    (16 + (e - 4) * 8 + m).min(255) as u8
}

/// The shortest and the longest family lengths within the length ratio of
/// a query of length `la` ([`within_ratio`] is true on that one interval of
/// lengths around la); the bins it reaches are theirs ([`len_bin`]) and
/// those between.
fn len_range(la: usize) -> (usize, usize) {
    let mut hi = (la as f64 * 1.3) as usize;
    while within_ratio(la, hi + 1) {
        hi += 1;
    }
    while hi > la && !within_ratio(la, hi) {
        hi -= 1;
    }
    let mut lo = ((la as f64 / 1.3) as usize).min(la);
    while lo > 0 && within_ratio(la, lo - 1) {
        lo -= 1;
    }
    while lo < la && !within_ratio(la, lo) {
        lo += 1;
    }
    (lo, hi)
}

/// Block sizes for [`assign_blocks`]: a block holds about [`BLOCK_NEW`]
/// new families, from [`BLOCK_MIN`] to [`BLOCK_MAX`] arrays. Each array is
/// fitted, in order, to the families founded earlier in its block, so the
/// fewer founded, the less of the work is in order; each block's parallel
/// step has a cost of its own, so blocks are not made smaller than needed.
const BLOCK_NEW: usize = 16;
const BLOCK_MIN: usize = 64;
const BLOCK_MAX: usize = 4096;
/// Fits ahead of founding a block may have, an array, before arrays
/// sharing k-mers with an earlier one fitted ahead are left to founding.
const SPEC_FITS: usize = 16;

fn index_k(len: usize) -> usize {
    match len {
        0..64 => 6,
        64..512 => 8,
        _ => 10,
    }
}

/// Most candidate families aligned per array (those sharing the most
/// k-mers).
const MAX_CANDIDATES: usize = 16;

/// Distinct k-mers of `c` read circularly (k-mers over N skipped), k up to
/// 16: one rolling pass over `c` and its first k - 1 bases again.
fn circ_kmers(c: &[u8], k: usize) -> Vec<u32> {
    let n = c.len();
    if n < k || k == 0 {
        return Vec::new();
    }
    let mask = (((1u64 << (2 * k)) - 1) & u32::MAX as u64) as u32;
    let mut out = Vec::with_capacity(n);
    // the k-mer ending at each base, and the bases since the last N
    let (mut x, mut run) = (0u32, 0usize);
    for &b in c.iter().chain(&c[..k - 1]) {
        if b > 3 {
            run = 0;
            continue;
        }
        x = ((x << 2) | b as u32) & mask;
        run += 1;
        if run >= k {
            out.push(x);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// A family consensus's k-mers for each table its queries could use
/// (k = 6, 8, 10; None for the others): a query of length la uses
/// k = [`index_k`](la) and matches families within the length ratio 1.3,
/// so a family of length lb only goes where some la in [lb / 1.3, 1.3 lb]
/// uses that k. (A long consensus holds most 6-mers: in every list it
/// would only be filtered out.)
fn table_kmers(cons: &[u8]) -> [Option<Vec<u32>>; 3] {
    let lb = cons.len() as f64;
    let reach = |lo: f64, hi: f64| lb * 1.3 >= lo && lb / 1.3 < hi;
    [(6, 0.0, 64.0), (8, 64.0, 512.0), (10, 512.0, f64::INFINITY)].map(|(k, lo, hi)| reach(lo, hi).then(|| circ_kmers(cons, k)))
}

/// A candidate family: (shared k-mers, family, forward strand).
type Cand = (u32, usize, bool);

/// The order candidates are tried in: most shared k-mers first, ties to
/// the older family, then the forward strand.
fn cand_order(a: &Cand, b: &Cand) -> std::cmp::Ordering {
    b.0.cmp(&a.0).then(a.1.cmp(&b.1)).then(b.2.cmp(&a.2))
}

/// The first [`MAX_CANDIDATES`] families of the entries `out` (shared
/// k-mers, family, strand; at most one a strand) in [`cand_order`], each on
/// its first entry. (`out` is left reordered and cut.)
fn first_per_family(out: &mut Vec<Cand>) -> Vec<Cand> {
    // a family comes at most twice (once a strand), so they are among the
    // first 2 * MAX_CANDIDATES entries
    if out.len() > 2 * MAX_CANDIDATES {
        out.select_nth_unstable_by(2 * MAX_CANDIDATES - 1, cand_order);
        out.truncate(2 * MAX_CANDIDATES);
    }
    out.sort_unstable_by(cand_order);
    let mut best: Vec<Cand> = Vec::with_capacity(MAX_CANDIDATES);
    for &x in out.iter() {
        if best.len() == MAX_CANDIDATES {
            break;
        }
        if !best.iter().any(|y| y.1 == x.1) {
            best.push(x);
        }
    }
    best
}

/// Per-thread counters for [`KmerIndex::candidates`]: a counter for every
/// family, all zero between calls, the families counted (its first
/// entries), a posting list's entries within the length bins (its first
/// entries), and the candidates found.
#[derive(Default)]
struct Scratch {
    counts: Vec<u32>,
    touched: Vec<u32>,
    out: Vec<Cand>,
    /// for [`qgrams_exclude`]
    bits: Vec<u64>,
}

/// A [`Scratch`] for each thread of the rayon pool, kept from block to
/// block: a fresh one zeroes a counter for every family, megabytes once
/// there are millions of families, each time a parallel step splits.
struct Scratches(Vec<std::sync::Mutex<Scratch>>);

impl Scratches {
    fn new() -> Self {
        Self((0..=rayon::current_num_threads()).map(|_| Default::default()).collect())
    }

    /// The calling thread's scratch (slot 0 outside the pool; the lock
    /// only guards against two threads sharing a slot).
    fn get(&self) -> std::sync::MutexGuard<'_, Scratch> {
        let i = rayon::current_thread_index().map_or(0, |i| i + 1) % self.0.len();
        self.0[i].lock().unwrap_or_else(|e| e.into_inner())
    }
}

/// The k-mers of a newly founded family whose posting lists are followed
/// (no longer than `max_post` with it added), sorted, by table (k = 6, 8,
/// 10; empty for a table it is not in): what a query shares with it, as
/// [`KmerIndex::candidates`] counts it from that family on.
struct Newest {
    fi: usize,
    kmers: [Vec<u32>; 3],
}

/// Shared k-mers below which a family is no candidate for a query of
/// length `la` (k-mers of length `k`) against a family consensus of length
/// `lb`: half those two consensuses 70% alike share, but no more than twice
/// those two random ones share, at least 1. `p7` and `p4` are 0.7^k and
/// 4^k. Never falls as `lb` grows.
#[inline]
fn floor_shared(p7: f64, p4: f64, la: usize, lb: usize) -> f64 {
    let lo = la.min(lb) as f64;
    let expect = p7 * lo;
    let random = la as f64 * lb as f64 / p4;
    floor_pos(0.5 * expect).min(ceil_pos(2.0 * random + 1.0)).max(1.0)
}

/// `x.floor()` for x from 0 to 2^63 without a call (x86-64 has no rounding
/// instruction before SSE4.1): truncation is the floor there.
#[inline]
fn floor_pos(x: f64) -> f64 {
    debug_assert!((0.0..9.2e18).contains(&x), "{x}");
    (x as u64) as f64
}

/// `x.ceil()` for x from 0 to 2^63, as [`floor_pos`]: the truncation, or one
/// more when x is not a whole number.
#[inline]
fn ceil_pos(x: f64) -> f64 {
    debug_assert!((0.0..9.2e18).contains(&x), "{x}");
    let t = (x as u64) as f64;
    if t < x { t + 1.0 } else { t }
}

/// Calls `f` on each family of a posting list (`fams`, with their length
/// bins `bins`) whose bin is from `blo` to `blo + span`, in order: 16 bins
/// compared at once (SSE2, in every x86-64 target), then each family in
/// them taken by the mask's set bits.
#[inline(always)]
fn for_in_bins(fams: &[u32], bins: &[u8], blo: u8, span: u8, mut f: impl FnMut(u32)) {
    debug_assert_eq!(fams.len(), bins.len());
    #[cfg_attr(not(target_arch = "x86_64"), allow(unused_mut))] // advanced by the SSE2 loop only
    let mut i = 0;
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::{__m128i, _mm_cmpeq_epi8, _mm_loadu_si128, _mm_min_epu8, _mm_movemask_epi8, _mm_set1_epi8, _mm_sub_epi8};
        // SAFETY: SSE2 is in every x86-64 target
        let (vlo, vspan) = unsafe { (_mm_set1_epi8(blo as i8), _mm_set1_epi8(span as i8)) };
        while i + 16 <= bins.len() {
            // SAFETY: SSE2 as above, and the 16 bytes from i are within `bins`
            // (an unaligned load); bin - blo (wrapping) at most span, as below
            let mut mask = unsafe {
                let d = _mm_sub_epi8(_mm_loadu_si128(bins.as_ptr().add(i).cast::<__m128i>()), vlo);
                _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_min_epu8(d, vspan), d)) as u32
            };
            while mask != 0 {
                f(fams[i + mask.trailing_zeros() as usize]);
                mask &= mask - 1;
            }
            i += 16;
        }
    }
    for (&fi, &b) in fams[i..].iter().zip(&bins[i..]) {
        if b.wrapping_sub(blo) <= span {
            f(fi);
        }
    }
}

/// Whether lengths `la` and `lb` are within the ratio 1.3 [`cluster`]
/// allows.
#[inline]
fn within_ratio(la: usize, lb: usize) -> bool {
    let (lo, hi) = (la.min(lb) as f64, la.max(lb) as f64);
    hi / lo.max(1.0) <= 1.3
}

/// Number of values two sorted, distinct lists share.
fn n_shared(a: &[u32], b: &[u32]) -> usize {
    let (mut i, mut j, mut n) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                n += 1;
                i += 1;
                j += 1;
            }
        }
    }
    n
}

impl KmerIndex {
    fn new(max_post: usize) -> Self {
        Self {
            p6: vec![Postings::default(); 1 << 12],
            p8: vec![Postings::default(); 1 << 16],
            s10: vec![0; 1 << 20],
            p10: Vec::new(),
            max_post,
            crossed: Vec::new(),
            lens: Vec::new(),
        }
    }

    fn list(&self, k: usize, x: u32) -> Option<&Postings> {
        match k {
            6 => Some(&self.p6[x as usize]),
            8 => Some(&self.p8[x as usize]),
            _ => self.s10[x as usize].checked_sub(1).map(|i| &self.p10[i as usize]),
        }
    }

    /// Indexes family `fi` in the tables whose queries it could match
    /// ([`table_kmers`]).
    fn add(&mut self, fi: usize, cons: &[u8]) {
        self.add_kmers(fi, cons.len(), table_kmers(cons));
    }

    /// [`add`](Self::add) with the consensus's length and its k-mers by
    /// table, worked out before ([`table_kmers`]). Returns, by table
    /// (k = 6, 8, 10), those of its k-mers whose lists are still followed
    /// (at most `max_post` families, this one included: each k-mer once, so
    /// as any later look would find them until another family is added).
    fn add_kmers(&mut self, fi: usize, len: usize, kmers: [Option<Vec<u32>>; 3]) -> [Vec<u32>; 3] {
        debug_assert_eq!(fi, self.lens.len(), "families are indexed in order");
        self.lens.push(len as u32);
        let max_post = self.max_post;
        let bin = len_bin(len);
        let push = |k: usize, x: u32, v: &mut Postings, crossed: &mut Vec<(usize, u32)>| {
            v.total += 1;
            if v.total as usize <= max_post {
                v.fams.push(fi as u32);
                v.bins.push(bin);
            } else if v.total as usize == max_post + 1 {
                crossed.push((k, x));
                (v.fams, v.bins) = Default::default();
            }
            v.total as usize <= max_post
        };
        let [mut k6, mut k8, mut k10] = kmers.map(Option::unwrap_or_default);
        k6.retain(|&x| push(6, x, &mut self.p6[x as usize], &mut self.crossed));
        k8.retain(|&x| push(8, x, &mut self.p8[x as usize], &mut self.crossed));
        k10.retain(|&x| {
            let s = &mut self.s10[x as usize];
            if *s == 0 {
                self.p10.push(Postings::default());
                *s = self.p10.len() as u32;
            }
            push(10, x, &mut self.p10[*s as usize - 1], &mut self.crossed)
        });
        [k6, k8, k10]
    }

    /// Adds family `fi`, the newest, of consensus length `len` and k-mers
    /// by table `kmers` ([`table_kmers`]), and returns its [`Newest`].
    fn add_newest(&mut self, fi: usize, len: usize, kmers: [Option<Vec<u32>>; 3]) -> Newest {
        let kmers = self.add_kmers(fi, len, kmers);
        debug_assert!(
            [6, 8, 10].into_iter().zip(&kmers).all(|(k, v)| v.iter().all(|&x| self.list(k, x).is_some_and(|l| l.total as usize <= self.max_post))),
            "k-mers kept whose lists are not followed"
        );
        Newest { fi, kmers }
    }

    /// What `candidates(q, nw.fi, _)` counts for the newest family `nw.fi`
    /// before it keeps one entry a family: an entry (shared k-mers, family,
    /// strand) for each strand sharing enough, from its own k-mers met in
    /// the query's instead of counters for every family. (`fi` is the last
    /// entry of each list it is in, so from `fi` on a query counts exactly
    /// its k-mers in `nw.kmers` whose lists are followed.)
    fn newest_cands(&self, q: &Query, nw: &Newest) -> Vec<Cand> {
        let la = q.len;
        let k = index_k(la);
        let lb = self.lens[nw.fi] as usize;
        if !within_ratio(la, lb) {
            return Vec::new();
        }
        let mine = &nw.kmers[match k {
            6 => 0,
            8 => 1,
            _ => 2,
        }];
        if mine.is_empty() {
            return Vec::new();
        }
        let thr = floor_shared(0.7f64.powi(k as i32), 4f64.powi(k as i32), la, lb);
        [(true, &q.fwd), (false, &q.rev)]
            .into_iter()
            .filter_map(|(fwd, kmers)| {
                let n = n_shared(kmers, mine);
                (n as f64 >= thr).then_some((n as u32, nw.fi, fwd))
            })
            .collect()
    }

    /// Families `from` onwards sharing enough k-mers with either strand of
    /// the consensus `c` (`rc` its reverse complement), within the length
    /// ratio [`cluster`] allows, in [`cand_order`], each family once (on
    /// the strand sharing more), at most [`MAX_CANDIDATES`]. The floor is
    /// [`floor_shared`].
    fn candidates(&self, q: &Query, from: usize, sc: &mut Scratch) -> Vec<Cand> {
        let la = q.len;
        let k = index_k(la);
        let (p7, p4) = (0.7f64.powi(k as i32), 4f64.powi(k as i32));
        // families outside these bins are outside the length ratio, and
        // within it are those of lengths lo to hi
        let (lo, hi) = len_range(la);
        let (blo, span) = (len_bin(lo), len_bin(hi) - len_bin(lo));
        // the floor at the shortest and longest lengths within the ratio, no
        // higher and no lower than at any other (whole numbers, so counts
        // below the first fall short and those from the second reach it)
        let thr_lo = floor_shared(p7, p4, la, lo) as u32;
        let thr_hi = floor_shared(p7, p4, la, hi) as u32;
        let Scratch { counts, touched, out, .. } = sc;
        if counts.len() < self.lens.len() {
            counts.resize(self.lens.len(), 0);
        }
        let counts = &mut counts[..];
        out.clear();
        for (fwd, kmers) in [(true, &q.fwd), (false, &q.rev)] {
            // families counted so far (the first `nt` of `touched`)
            let mut nt = 0;
            for &x in kmers {
                let Some(v) = self.list(k, x) else { continue };
                if v.total as usize > self.max_post {
                    continue;
                }
                // the families from `from` on are the list's tail
                let s = if from == 0 { 0 } else { v.fams.partition_point(|&fi| (fi as usize) < from) };
                let (fams, bins) = (&v.fams[s..], &v.bins[s..]);
                // those in the bins ([`for_in_bins`]), counted, each family
                // listed in `touched` when first met
                if touched.len() < nt + fams.len() {
                    touched.resize(nt + fams.len(), 0);
                }
                for_in_bins(fams, bins, blo, span, |fi| {
                    let c = &mut counts[fi as usize];
                    touched[nt] = fi;
                    nt += (*c == 0) as usize;
                    *c += 1;
                });
            }
            for &fi in &touched[..nt] {
                let n = std::mem::take(&mut counts[fi as usize]);
                if n < thr_lo {
                    continue;
                }
                let lb = self.lens[fi as usize] as usize;
                if lb < lo || lb > hi {
                    continue;
                }
                if n >= thr_hi || n as f64 >= floor_shared(p7, p4, la, lb) {
                    out.push((n, fi as usize, fwd));
                }
            }
        }
        first_per_family(out)
    }

    /// Whether a list that query `q` reads crossed `max_post` since the
    /// last clear.
    fn reads_crossed(&self, q: &Query) -> bool {
        let k = index_k(q.len);
        self.crossed.iter().any(|&(kx, x)| kx == k && (q.fwd.binary_search(&x).is_ok() || q.rev.binary_search(&x).is_ok()))
    }
}

/// A consensus's k-mers for [`KmerIndex::candidates`] (k by its length),
/// both strands, sorted.
struct Query {
    len: usize,
    fwd: Vec<u32>,
    rev: Vec<u32>,
}

impl Query {
    fn new(c: &[u8], rc: &[u8]) -> Self {
        let k = index_k(c.len());
        Self { len: c.len(), fwd: circ_kmers(c, k), rev: circ_kmers(rc, k) }
    }
}

/// An alignment to a candidate family: (identity, strand, offset), or None
/// below the identity floor.
type Fit = Option<(f64, bool, usize)>;

/// Aligns both strands of `c` to family `f`'s consensus.
fn fit(c: &[u8], rc: &[u8], f: &Family, min_identity: f64) -> Fit {
    fit_from(c, rc, &f.consensus, min_identity, true)
}

/// [`fit`] on the family consensus `fc`, aligning the forward strand first
/// or not ([`best_strand_from`]).
fn fit_from(c: &[u8], rc: &[u8], fc: &[u8], min_identity: f64, fwd_first: bool) -> Fit {
    let (la, lb) = (c.len() as f64, fc.len() as f64);
    let k = max_cost(c.len(), fc.len(), min_identity)?;
    let (cost, strand, off) = best_strand_from(c, rc, fc, k, fwd_first);
    let id = 1.0 - cost as f64 / la.max(lb);
    (id >= min_identity).then_some((id, strand, off))
}

/// (cost, strand, offset) of the better strand of `c` (reverse complement
/// `rc`) on the family consensus `fc`, ties to the forward strand, as two
/// [`circular`](crate::align::circular) alignments would give it whenever
/// the cost is at most `k`; above k some cost above k. Only costs within
/// the identity threshold matter, and the strand aligned second only up to
/// the first one's cost, which bounds its alignment more tightly.
fn best_strand(c: &[u8], rc: &[u8], fc: &[u8], k: u32) -> (u32, bool, usize) {
    best_strand_from(c, rc, fc, k, true)
}

/// [`best_strand`], aligning the forward strand first or the reverse
/// (better first when one is likelier to fit, as the strand sharing more
/// k-mers). The same either way: the strand aligned second is exact up to
/// the first one's cost (or k), where it wins only below it (forward) or
/// at it (reverse), so whichever strand wins is worked out exactly.
///
/// Both strands go at once where [`circular_within2`] runs, each up to k:
/// the same result, as the strand aligned second is then exact wherever it
/// was before (and further).
fn best_strand_from(c: &[u8], rc: &[u8], fc: &[u8], k: u32, fwd_first: bool) -> (u32, bool, usize) {
    match circular_within2(c, rc, fc, k) {
        Some([(cf, of), (cr, or)]) => pick_strand((cf, of), (cr, or)),
        None => best_strand_seq(c, rc, fc, k, fwd_first),
    }
}

/// [`best_strand_from`] one strand after the other, the second up to the
/// first one's cost.
fn best_strand_seq(c: &[u8], rc: &[u8], fc: &[u8], k: u32, fwd_first: bool) -> (u32, bool, usize) {
    let (f, r) = if fwd_first {
        let f = circular_within(c, fc, k);
        (f, circular_within(rc, fc, k.min(f.0)))
    } else {
        let r = circular_within(rc, fc, k);
        (circular_within(c, fc, k.min(r.0)), r)
    };
    pick_strand(f, r)
}

/// The better of the forward and reverse strands' (cost, offset), ties to
/// the forward, as (cost, forward, offset).
fn pick_strand((cf, of): (u32, usize), (cr, or): (u32, usize)) -> (u32, bool, usize) {
    if cf <= cr {
        (cf, true, of)
    } else {
        (cr, false, or)
    }
}

/// A candidate's fit as [`fits_floored`] leaves it: worked out, or known
/// only to be below an identity (that of a candidate of the same array
/// fitted before it).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Fitted {
    Done(Fit),
    Below(f64),
}

/// The fit of `c` (reverse complement `rc`, q-grams `qg`) on the family
/// consensus `fc` as [`fit`] gives it, except that with a `floor` (the identity of a fit
/// of the same array on another family) it is aligned only up to the cost
/// that reaches the floor (exact when within it), or ruled out by the
/// q-gram test ([`qgrams_exclude`]), and is otherwise recorded as below
/// it. The strand `fwd_first` says is aligned first ([`best_strand_from`]);
/// `bits` is scratch for the q-gram test; `tally` counts fits in full (0),
/// up to a floor (1) and ruled out (2).
#[allow(clippy::too_many_arguments)]
fn fit_floored(c: &[u8], rc: &[u8], qg: &QGrams, fc: &[u8], floor: Option<f64>, min_identity: f64, fwd_first: bool, bits: &mut Vec<u64>, tally: &Tally) -> Fitted {
    let Some(b) = floor else {
        tally.add(0);
        return Fitted::Done(fit_from(c, rc, fc, min_identity, fwd_first));
    };
    let Some(k) = max_cost(c.len(), fc.len(), b) else {
        tally.add(2);
        return Fitted::Below(b);
    };
    if qgrams_exclude(c.len(), k, qg, fc, bits) {
        tally.add(2);
        return Fitted::Below(b);
    }
    tally.add(1);
    let (cost, strand, off) = best_strand_from(c, rc, fc, k, fwd_first);
    if cost > k {
        return Fitted::Below(b);
    }
    let id = 1.0 - cost as f64 / (c.len() as f64).max(fc.len() as f64);
    Fitted::Done(Some((id, strand, off)))
}

/// The fits of `c` (reverse complement `rc`) on the candidate families
/// `cands`, in that order, by [`fit_floored`] (the strand sharing more
/// k-mers first), the floor the best identity so far once one fits. (While
/// the family that set the floor is among the candidates, those below it
/// cannot win.)
fn fits_floored(c: &[u8], rc: &[u8], cands: &[Cand], fams: &[Family], min_identity: f64, bits: &mut Vec<u64>, tally: &Tally) -> Vec<Fitted> {
    let mut floor: Option<f64> = None;
    let qg = QGrams::new(c, rc);
    cands
        .iter()
        .map(|&(_, fi, fwd)| {
            let r = fit_floored(c, rc, &qg, &fams[fi].consensus, floor, min_identity, fwd, bits, tally);
            if let Fitted::Done(Some((id, _, _))) = r {
                floor = Some(floor.map_or(id, |b| b.max(id)));
            }
            r
        })
        .collect()
}

/// An array's reverse complement, query, candidates and their fits.
type Pre = (Vec<u8>, Query, Vec<Cand>, Vec<Fitted>);

/// An array as it would found a family: the family's consensus (the
/// array's [`canonical_rotation`]), the strand it is on, and its k-mers by
/// table ([`table_kmers`]).
type Canon = (Vec<u8>, bool, [Option<Vec<u32>>; 3]);

/// An array that may found a family: the family's consensus, the later
/// arrays of its block sharing enough of its k-mers (index, k-mers shared
/// by the forward and reverse strands) and how many it has to share in
/// each table ([`sharing`]).
type Founder = (Vec<u8>, Vec<(usize, u32, u32)>, [usize; 3]);

/// The arrays among `later` (index, query) that share enough k-mers with a
/// family consensus `fc` (its k-mers by table `tk`, [`table_kmers`]) on
/// either strand to have it among their candidates were it added to
/// `index` now or later ([`KmerIndex::newest_cands`]'s test with its k-mers
/// whose lists are not yet at the longest followed: lists only grow, so
/// those it finds are among these), each with the k-mers its forward and
/// reverse strands share; and how many k-mers of `fc` there are to share in
/// each table (k = 6, 8, 10; 0 for one no array within the length ratio
/// uses).
fn sharing<'a>(
    fc: &[u8],
    tk: &[Option<Vec<u32>>; 3],
    index: &KmerIndex,
    later: impl Iterator<Item = (usize, &'a Query)>,
) -> (Vec<(usize, u32, u32)>, [usize; 3]) {
    let lb = fc.len();
    let mut kmers: [Option<Vec<u32>>; 3] = Default::default();
    let mut out = Vec::new();
    for (j, q) in later {
        let la = q.len;
        if !within_ratio(la, lb) {
            continue;
        }
        let k = index_k(la);
        let mine = kmers[(k - 6) / 2].get_or_insert_with(|| {
            let mut v = tk[(k - 6) / 2].clone().unwrap_or_else(|| circ_kmers(fc, k));
            v.retain(|&x| index.list(k, x).is_none_or(|l| (l.total as usize) < index.max_post));
            v
        });
        if mine.is_empty() {
            continue;
        }
        let thr = floor_shared(0.7f64.powi(k as i32), 4f64.powi(k as i32), la, lb);
        let (nf, nr) = (n_shared(&q.fwd, mine), n_shared(&q.rev, mine));
        if nf as f64 >= thr || nr as f64 >= thr {
            out.push((j, nf as u32, nr as u32));
        }
    }
    (out, kmers.map(|v| v.map_or(0, |v| v.len())))
}

/// The best fit among the first [`MAX_CANDIDATES`] candidates: highest
/// identity, ties to the older family.
fn best_fit(fits: impl Iterator<Item = (usize, Fit)>) -> Option<(usize, f64, bool, usize)> {
    fits.filter_map(|(fi, f)| f.map(|(id, strand, off)| (fi, id, strand, off)))
        .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
}

/// [`best_fit`] over candidates fitted by [`fits_floored`]: one recorded as
/// below an identity no higher than the best worked out cannot win; any
/// other (the candidate that set its floor no longer among them) is fitted
/// in full first. Returns the best and how many were fitted again.
fn best_fitted(c: &[u8], rc: &[u8], fits: &[(usize, Fitted)], fams: &[Family], min_identity: f64) -> (Option<(usize, f64, bool, usize)>, usize) {
    let done = |&(fi, f): &(usize, Fitted)| match f {
        Fitted::Done(f) => Some((fi, f)),
        Fitted::Below(_) => None,
    };
    let best = best_fit(fits.iter().filter_map(done));
    let m = best.map_or(f64::NEG_INFINITY, |b| b.1);
    let open = fits.iter().filter(|x| matches!(x.1, Fitted::Below(b) if b > m)).count();
    if open == 0 {
        return (best, 0);
    }
    let all = fits.iter().map(|&(fi, f)| {
        let f = match f {
            Fitted::Done(f) => f,
            Fitted::Below(b) if b > m => fit(c, rc, &fams[fi], min_identity),
            Fitted::Below(_) => None,
        };
        (fi, f)
    });
    (best_fit(all), open)
}

/// Puts the arrays `idx` (largest first) into the families `fams` by
/// [`cluster`]'s rule, founding new ones as needed; candidates from a
/// `KmerIndex`. Arrays go in blocks (sized as [`BLOCK_NEW`] says): on all threads each
/// array's candidates are found and aligned among the families that
/// existed when its block started; then, in order, the families founded
/// earlier in the block are added to its candidates (they can only push
/// old ones out of the first [`MAX_CANDIDATES`]), so the result is the
/// same as taking the arrays one at a time. An array reading a posting
/// list that grew past [`MAX_POST`] within its block (it would have been
/// skipped) is redone from scratch.
fn assign_indexed(arrays: &mut [Array], idx: &[usize], fams: &mut Vec<Family>, min_identity: f64) {
    assign_blocks(arrays, idx, fams, min_identity, None, MAX_POST, true);
}

/// [`assign_indexed`] with its block size (None: sized by [`BLOCK_NEW`])
/// and posting-list limit, and whether later arrays are fitted to the
/// families arrays may found ahead of founding (`fit_ahead`; otherwise when
/// they are founded); returns how many arrays merged in families founded
/// in their block, how many were redone, how many founded a family
/// with its later arrays fitted ahead of founding, and otherwise, and how
/// many fits were worked out ahead of founding.
fn assign_blocks(
    arrays: &mut [Array],
    idx: &[usize],
    fams: &mut Vec<Family>,
    min_identity: f64,
    block: Option<usize>,
    max_post: usize,
    fit_ahead: bool,
) -> (usize, usize, usize, usize, usize) {
    let mut order = idx.to_vec();
    order.sort_by(|&a, &b| {
        arrays[b]
            .len()
            .cmp(&arrays[a].len())
            .then(arrays[a].seq.cmp(&arrays[b].seq))
            .then(arrays[a].start.cmp(&arrays[b].start))
    });
    let mut index = KmerIndex::new(max_post);
    for (fi, f) in fams.iter().enumerate() {
        index.add(fi, &f.consensus);
    }
    index.crossed.clear();
    let scratches = Scratches::new();
    let (tally, tally_ahead, tally_spec, tally_redo) = (Tally::new(), Tally::new(), Tally::new(), Tally::new());
    let (mut t_redo, mut n_kept) = (std::time::Duration::ZERO, 0usize);
    let (mut t_spec, mut n_spec, mut n_spec_left, mut n_spec_capped, mut n_spec_fits, mut n_founded_spec, mut n_founded_other) =
        (std::time::Duration::ZERO, 0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
    let timing = crate::timing::on();
    let (mut t_par, mut n_redo, mut n_merge) = (std::time::Duration::ZERO, 0usize, 0usize);
    let (mut t_ser, mut t_new, mut t_found, mut n_newfits) = (std::time::Duration::ZERO, std::time::Duration::ZERO, std::time::Duration::ZERO, 0usize);
    let (mut t_ahead, mut n_ahead, mut n_missed, mut n_refit) = (std::time::Duration::ZERO, 0usize, 0usize, 0usize);
    let mut sc = Scratch::default();
    let (mut next, mut size, mut n_blocks) = (0usize, block.unwrap_or(BLOCK_MIN).max(1), 0usize);
    while next < order.len() {
        let blk = &order[next..(next + size).min(order.len())];
        next += blk.len();
        n_blocks += 1;
        let nf0 = fams.len();
        let t0 = std::time::Instant::now();
        // candidates and fits among the families so far, on all threads
        let mut pre: Vec<Option<Pre>> = blk
            .par_iter()
            .map(|&ai| {
                let c = &arrays[ai].consensus;
                let rc = revcomp(c);
                let q = Query::new(c, &rc);
                let mut sc = scratches.get();
                let cands = index.candidates(&q, 0, &mut sc);
                let fits = fits_floored(c, &rc, &cands, fams, min_identity, &mut sc.bits, &tally);
                Some((rc, q, cands, fits))
            })
            .collect();
        t_par += t0.elapsed();
        // fits of the later arrays of the block on the families founded in
        // it (a fit depends only on the two consensuses), worked out on all
        // threads before the block is taken in order: an array that fits no
        // family before the block founds one, unless a family founded
        // earlier in the block takes it, and the new family's consensus is
        // its canonical rotation, so the later arrays that may have it among
        // their candidates are fitted to it now, floored by the best each
        // has on the families before the block. (Each such array's canonical
        // rotation and k-mers, as it would found a family, are worked out
        // here too, fitted ahead or not, so founding in order only adds them.)
        let t4 = std::time::Instant::now();
        let (mut canons, mut spec): (Vec<Option<Canon>>, Vec<Option<Founder>>) = (0..blk.len())
            .into_par_iter()
            .map(|i| {
                let (_, _, _, fits) = pre[i].as_ref().expect("all arrays");
                if fits.iter().any(|f| matches!(f, Fitted::Done(Some(_)))) {
                    return (None, None);
                }
                let (canon, strand) = canonical_rotation(&arrays[blk[i]].consensus);
                let tk = table_kmers(&canon);
                let founder = fit_ahead.then(|| {
                    let (pairs, lens) = sharing(&canon, &tk, &index, (i + 1..blk.len()).map(|j| (j, &pre[j].as_ref().expect("all arrays").1)));
                    (canon.clone(), pairs, lens)
                });
                (Some((canon, strand, tk)), founder)
            })
            .unzip();
        // a block of the copies of one new family would have each copy
        // fitted ahead to every later one (quadratic in the block): past
        // SPEC_FITS fits an array, an array sharing k-mers enough with an
        // earlier one fitted ahead is not fitted ahead itself (should it
        // found a family, its later arrays are fitted when it does). Not
        // always: most such arrays still found a family, and fitting when
        // they do is in order
        if spec.iter().flatten().map(|x| x.1.len()).sum::<usize>() > SPEC_FITS * blk.len() {
            n_spec_capped += 1;
            let mut shared = vec![false; blk.len()];
            for i in 0..blk.len() {
                if shared[i] {
                    n_spec_left += spec[i].take().is_some() as usize;
                } else if let Some((_, pairs, _)) = &spec[i] {
                    for &(j, _, _) in pairs {
                        shared[j] = true;
                    }
                }
            }
        }
        let jobs: Vec<(usize, usize, bool)> =
            spec.iter().enumerate().flat_map(|(i, x)| x.iter().flat_map(move |(_, p, _)| p.iter().map(move |&(j, nf, nr)| (i, j, nf >= nr)))).collect();
        let fitted: Vec<Fitted> = jobs
            .par_iter()
            .map(|&(i, j, fwd)| {
                // the strand sharing more first
                let (rc, _, _, fits) = pre[j].as_ref().expect("all arrays");
                let c = &arrays[blk[j]].consensus;
                let floor = fits
                    .iter()
                    .filter_map(|f| match f {
                        Fitted::Done(Some((id, _, _))) => Some(*id),
                        _ => None,
                    })
                    .max_by(f64::total_cmp);
                let fc = &spec[i].as_ref().expect("a founder's").0;
                fit_floored(c, rc, &QGrams::new(c, rc), fc, floor, min_identity, fwd, &mut scratches.get().bits, &tally_spec)
            })
            .collect();
        // by founder: its later arrays' fits (in the order found)
        let mut spec_fits: Vec<Vec<Fitted>> = vec![Vec::new(); blk.len()];
        for (&(i, _, _), f) in jobs.iter().zip(fitted) {
            spec_fits[i].push(f);
        }
        n_spec += spec.iter().filter(|x| x.is_some()).count();
        n_spec_fits += jobs.len();
        t_spec += t4.elapsed();
        // fits of the later arrays on the families founded in the block
        let mut ahead: Vec<Vec<(usize, Fitted)>> = vec![Vec::new(); blk.len()];
        // and their entries as candidates of those families
        let mut newc: Vec<Vec<Cand>> = vec![Vec::new(); blk.len()];
        let t1 = std::time::Instant::now();
        for (bi, &ai) in blk.iter().enumerate() {
            let (rc, q, cands, fits) = pre[bi].take().expect("each array once");
            let c = arrays[ai].consensus.clone();
            let best = if fams.len() == nf0 && index.crossed.is_empty() {
                let (best, n) = best_fitted(&c, &rc, &cands.iter().map(|x| x.1).zip(fits).collect::<Vec<_>>(), fams, min_identity);
                n_refit += n;
                best
            } else if index.reads_crossed(&q) {
                // a list it reads grew past the longest followed in the
                // block: its candidates searched again, with the fits worked
                // out before (on the families before the block, and ahead
                // on those founded in it) kept, the others worked out up to
                // the best identity among those
                n_redo += 1;
                let t2 = std::time::Instant::now();
                let all = index.candidates(&q, 0, &mut sc);
                let mine = &ahead[bi];
                let known: Vec<Option<Fitted>> =
                    all.iter().map(|x| cands.iter().position(|y| y.1 == x.1).map(|i| fits[i]).or_else(|| mine.iter().find(|y| y.0 == x.1).map(|y| y.1))).collect();
                n_kept += known.iter().flatten().count();
                let floor = known
                    .iter()
                    .filter_map(|f| match f {
                        Some(Fitted::Done(Some((id, _, _)))) => Some(*id),
                        _ => None,
                    })
                    .max_by(f64::total_cmp);
                let qg = QGrams::new(&c, &rc);
                let fits: Vec<(usize, Fitted)> = all
                    .par_iter()
                    .zip(&known)
                    .map(|(x, f)| (x.1, f.unwrap_or_else(|| fit_floored(&c, &rc, &qg, &fams[x.1].consensus, floor, min_identity, x.2, &mut scratches.get().bits, &tally_redo))))
                    .collect();
                let (best, n) = best_fitted(&c, &rc, &fits, fams, min_identity);
                n_refit += n;
                t_redo += t2.elapsed();
                best
            } else {
                // old candidates with their fits, and the families founded
                // in this block, merged in candidate order
                n_merge += 1;
                let t2 = std::time::Instant::now();
                // as `index.candidates(&q, nf0, _)`: no list this array reads
                // grew past MAX_POST in the block, so it counts what each
                // new family's founding counted
                let new = first_per_family(&mut newc[bi]);
                n_newfits += new.len();
                let mut all: Vec<(Cand, Option<Fitted>)> =
                    cands.into_iter().zip(fits).map(|(x, f)| (x, Some(f))).chain(new.into_iter().map(|x| (x, None))).collect();
                all.sort_by(|a, b| cand_order(&a.0, &b.0));
                all.truncate(MAX_CANDIDATES);
                let mine = &ahead[bi];
                let fits: Vec<(usize, Fitted)> = all
                    .iter()
                    .map(|(x, f)| {
                        let f = f.or_else(|| mine.iter().find(|y| y.0 == x.1).map(|y| y.1)).unwrap_or_else(|| {
                            n_missed += 1;
                            Fitted::Done(fit_from(&c, &rc, &fams[x.1].consensus, min_identity, x.2))
                        });
                        (x.1, f)
                    })
                    .collect();
                let (best, n) = best_fitted(&c, &rc, &fits, fams, min_identity);
                n_refit += n;
                t_new += t2.elapsed();
                best
            };
            match best {
                Some((fi, _, strand, off)) => {
                    let lb = fams[fi].consensus.len();
                    let oriented = if strand { c } else { rc };
                    let shift = ((lb - off % lb) % lb) as f64 * oriented.len() as f64 / lb as f64;
                    let a = &mut arrays[ai];
                    a.consensus_family = rotate(&oriented, shift.round() as usize);
                    a.family = fi;
                    a.strand = strand;
                    fams[fi].members.push(ai);
                }
                None => {
                    let t2 = std::time::Instant::now();
                    let (canon, strand, tk) = canons[bi].take().unwrap_or_else(|| {
                        let (canon, strand) = canonical_rotation(&c);
                        let tk = table_kmers(&canon);
                        (canon, strand, tk)
                    });
                    let a = &mut arrays[ai];
                    a.consensus_family = canon.clone();
                    a.family = fams.len();
                    a.strand = strand;
                    let newest = index.add_newest(fams.len(), canon.len(), tk);
                    fams.push(Family { consensus: canon, members: vec![ai], total_bp: 0, n_seqs: 0 });
                    t_found += t2.elapsed();
                    // the later arrays that have the new family among their
                    // candidates, their entries, and their fits on it (on
                    // all threads when there are several), floored by the
                    // best each has so far (as in the parallel step: should
                    // the family that set the floor drop out of the
                    // candidates, the fit is worked out again)
                    let t3 = std::time::Instant::now();
                    let fnew = fams.len() - 1;
                    if let Some((fc, pairs, lens)) = &spec[bi] {
                        // fitted ahead: only the arrays found sharing its
                        // k-mers can have entries
                        n_founded_spec += 1;
                        debug_assert!(
                            (bi + 1..blk.len()).all(|j| pairs.iter().any(|x| x.0 == j) || index.newest_cands(&pre[j].as_ref().expect("later").1, &newest).is_empty()),
                            "an array with entries not fitted ahead"
                        );
                        for (&(j, nf, nr), &f) in pairs.iter().zip(&spec_fits[bi]) {
                            let (_, q, _, _) = pre[j].as_ref().expect("later arrays not taken yet");
                            let k = index_k(q.len);
                            // its entries: from the k-mers counted ahead when
                            // no list of the family's grew past the longest
                            // followed since (the same k-mers)
                            let entries = if newest.kmers[(k - 6) / 2].len() == lens[(k - 6) / 2] {
                                let thr = floor_shared(0.7f64.powi(k as i32), 4f64.powi(k as i32), q.len, fc.len());
                                [(nf, true), (nr, false)].into_iter().filter(|&(n, _)| n as f64 >= thr).map(|(n, fwd)| (n, fnew, fwd)).collect()
                            } else {
                                index.newest_cands(q, &newest)
                            };
                            debug_assert_eq!(entries, index.newest_cands(q, &newest));
                            if entries.is_empty() {
                                continue;
                            }
                            n_ahead += 1;
                            newc[j].extend(entries);
                            ahead[j].push((fnew, f));
                        }
                        t_ahead += t3.elapsed();
                        continue;
                    }
                    n_founded_other += 1;
                    let (arr, fams_r, pre_r, ahead_r, index_r) = (&*arrays, &*fams, &pre, &ahead, &index);
                    let fit_j = |j: usize| {
                        let (rc, q, _, fits) = pre_r[j].as_ref().expect("later arrays not taken yet");
                        let entries = index_r.newest_cands(q, &newest);
                        if entries.is_empty() {
                            return None;
                        }
                        let floor = fits
                            .iter()
                            .chain(ahead_r[j].iter().map(|x| &x.1))
                            .filter_map(|f| match f {
                                Fitted::Done(Some((id, _, _))) => Some(*id),
                                _ => None,
                            })
                            .max_by(f64::total_cmp);
                        let c = &arr[blk[j]].consensus;
                        // the strand its candidate entry is on
                        let fwd = entries.iter().min_by(|a, b| cand_order(a, b)).is_some_and(|x| x.2);
                        let f = fit_floored(c, rc, &QGrams::new(c, rc), &fams_r[fnew].consensus, floor, min_identity, fwd, &mut scratches.get().bits, &tally_ahead);
                        Some((j, entries, f))
                    };
                    let later = bi + 1..blk.len();
                    let found: Vec<(usize, Vec<Cand>, Fitted)> =
                        if later.len() > 1 { later.into_par_iter().filter_map(fit_j).collect() } else { later.filter_map(fit_j).collect() };
                    n_ahead += found.len();
                    for (j, entries, f) in found {
                        newc[j].extend(entries);
                        ahead[j].push((fnew, f));
                    }
                    t_ahead += t3.elapsed();
                }
            }
        }
        t_ser += t1.elapsed();
        index.crossed.clear();
        if block.is_none() {
            // aim at BLOCK_NEW new families in the next block
            let founded = fams.len() - nf0;
            size = (blk.len() * BLOCK_NEW / founded.max(1)).clamp(BLOCK_MIN, BLOCK_MAX).min(2 * blk.len());
        }
    }
    if timing {
        crate::timing::line(format_args!(
            "families: candidates and fits on all threads {:.2}s ({} fits in full, {} up to a floor, {} ruled out); {n_merge} merged, {n_redo} redone, {n_refit} fits below a floor worked out",
            t_par.as_secs_f64(),
            tally.sum(0),
            tally.sum(1),
            tally.sum(2)
        ));
        crate::timing::line(format_args!(
            "families: fits ahead of founding on all threads {:.2}s ({n_spec} arrays fitting no family before their block, {n_founded_spec} of them founding one, and {n_spec_left} more left to founding as sharing k-mers with an earlier one in {n_spec_capped} blocks; {n_spec_fits} fits: {} in full, {} up to a floor, {} ruled out)",
            t_spec.as_secs_f64(),
            tally_spec.sum(0),
            tally_spec.sum(1),
            tally_spec.sum(2)
        ));
        crate::timing::line(format_args!(
            "families: in order {:.2}s, of which new candidates and fits {:.2}s ({n_newfits} fits, {n_missed} not worked out ahead), founding {:.2}s, fits ahead {:.2}s ({n_ahead} fits; at founding: {} in full, {} up to a floor, {} ruled out), candidates searched again {:.2}s ({n_redo} arrays, {n_kept} fits kept; {} in full, {} up to a floor, {} ruled out); {n_blocks} blocks",
            t_ser.as_secs_f64(),
            t_new.as_secs_f64(),
            t_found.as_secs_f64(),
            t_ahead.as_secs_f64(),
            tally_ahead.sum(0),
            tally_ahead.sum(1),
            tally_ahead.sum(2),
            t_redo.as_secs_f64(),
            tally_redo.sum(0),
            tally_redo.sum(1),
            tally_redo.sum(2)
        ));
    }
    (n_merge, n_redo, n_founded_spec, n_founded_other, n_spec_fits)
}

/// Families of all arrays: satellite arrays by [`cluster`]; diverged
/// arrays then join those families or found new ones by the same rule, the
/// candidates picked by shared k-mers (`KmerIndex`); short-period
/// arrays by their canonical unit (least rotation over both strands, exact),
/// so (CA)n and (TG)n share one family. Families are numbered by total
/// length, largest first, and `members` index `arrays`.
pub fn cluster_all(arrays: &mut [Array], min_identity: f64) -> Vec<Family> {
    let sat_idx: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].detector == Detector::Satellite).collect();
    let div_idx: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].detector == Detector::Diverged).collect();
    let short_idx: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].detector == Detector::Short).collect();
    // satellite families on a compact copy, then mapped back
    let mut sat: Vec<Array> = sat_idx.iter().map(|&i| arrays[i].clone()).collect();
    let timing = crate::timing::on();
    let t0 = std::time::Instant::now();
    let mut fams = cluster(&mut sat, min_identity);
    if timing {
        crate::timing::line(format_args!("families: {} satellite arrays into {} families in {:.2}s", sat.len(), fams.len(), t0.elapsed().as_secs_f64()));
    }
    let t1 = std::time::Instant::now();
    for (k, a) in sat.into_iter().enumerate() {
        arrays[sat_idx[k]] = a;
    }
    for f in fams.iter_mut() {
        for m in f.members.iter_mut() {
            *m = sat_idx[*m];
        }
    }
    let nf = fams.len();
    assign_indexed(arrays, &div_idx, &mut fams, min_identity);
    if timing {
        crate::timing::line(format_args!("families: {} diverged arrays, {} new families in {:.2}s", div_idx.len(), fams.len() - nf, t1.elapsed().as_secs_f64()));
    }
    let mut by_unit: HashMap<Vec<u8>, usize> = HashMap::new();
    for &i in &short_idx {
        let (canon, strand) = canonical_rotation(&arrays[i].consensus);
        let fi = *by_unit.entry(canon.clone()).or_insert_with(|| {
            fams.push(Family { consensus: canon.clone(), members: Vec::new(), total_bp: 0, n_seqs: 0 });
            fams.len() - 1
        });
        let a = &mut arrays[i];
        a.consensus_family = canon;
        a.family = fi;
        a.strand = strand;
        fams[fi].members.push(i);
    }
    for f in fams.iter_mut() {
        f.members.sort_by(|&x, &y| arrays[y].len().cmp(&arrays[x].len()).then(x.cmp(&y)));
        f.total_bp = f.members.iter().map(|&i| arrays[i].len()).sum();
        let mut seqs: Vec<usize> = f.members.iter().map(|&i| arrays[i].seq).collect();
        seqs.sort_unstable();
        seqs.dedup();
        f.n_seqs = seqs.len();
    }
    let mut idx: Vec<usize> = (0..fams.len()).collect();
    idx.sort_by(|&a, &b| fams[b].total_bp.cmp(&fams[a].total_bp).then(a.cmp(&b)));
    let mut new_id = vec![0usize; fams.len()];
    for (new, &old) in idx.iter().enumerate() {
        new_id[old] = new;
    }
    for a in arrays.iter_mut() {
        if a.family != usize::MAX {
            a.family = new_id[a.family];
        }
    }
    let mut slots: Vec<Option<Family>> = fams.into_iter().map(Some).collect();
    idx.iter().map(|&old| slots[old].take().expect("family")).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::circular;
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
        /// substitutions and 1-bp indels at rate `pct`%
        fn mutate(&mut self, s: &[u8], pct: u64) -> Vec<u8> {
            let mut out = Vec::new();
            for &b in s {
                match self.next() % 100 {
                    r if r < pct * 8 / 10 => out.push((self.next() % 4) as u8),
                    r if r < pct * 9 / 10 => {}
                    r if r < pct => out.extend([b, (self.next() % 4) as u8]),
                    _ => out.push(b),
                }
            }
            out
        }
    }

    fn array(i: usize, consensus: Vec<u8>) -> Array {
        let est = PeriodEst { top: consensus.len() as u32, fund: consensus.len() as u32, mult: 1, top_count: 0, n: 0 };
        Array {
            seq: 0,
            start: i * 100_000,
            end: i * 100_000 + 3 * consensus.len(),
            consensus,
            consensus_family: Vec::new(),
            hor_unit: None,
            period_est: est,
            copies: Vec::new(),
            summary: None,
            score: 0.0,
            family: usize::MAX,
            strand: true,
            hor: None,
            gc: 0.0,
            detector: Detector::Diverged,
            stats: None,
        }
    }

    /// Partition of array indices by family, comparable between runs.
    fn partition(arrays: &[Array]) -> Vec<Vec<usize>> {
        let mut by: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, a) in arrays.iter().enumerate() {
            by.entry(a.family).or_default().push(i);
        }
        let mut v: Vec<Vec<usize>> = by.into_values().collect();
        v.sort();
        v
    }

    /// Diverged arrays found through the k-mer index fall into the same
    /// families as the exhaustive search puts them in: five copies each of
    /// six units (40 bp to 2 kb, 8% mutated, rotated, either strand), and
    /// eight unrelated consensuses on their own.
    #[test]
    fn indexed_assignment_matches_exhaustive() {
        let mut r = Rng(0xfa_0001);
        let mut cons = Vec::new();
        let mut truth = Vec::new();
        for (u, len) in [40usize, 90, 171, 300, 1000, 2000].into_iter().enumerate() {
            let unit = r.seq(len);
            for _ in 0..5 {
                let mut c = r.mutate(&unit, 8);
                let rot = (r.next() % c.len() as u64) as usize;
                c.rotate_left(rot);
                if r.next() % 2 == 1 {
                    c = revcomp(&c);
                }
                cons.push(c);
                truth.push(u);
            }
        }
        for (u, len) in [40usize, 60, 90, 150, 171, 300, 700, 1500].into_iter().enumerate() {
            cons.push(r.seq(len));
            truth.push(100 + u);
        }
        let mut exh: Vec<Array> = cons.iter().enumerate().map(|(i, c)| array(i, c.clone())).collect();
        let fams = cluster(&mut exh, 0.7);
        let mut idx: Vec<Array> = cons.iter().enumerate().map(|(i, c)| array(i, c.clone())).collect();
        let all: Vec<usize> = (0..idx.len()).collect();
        let mut ifams = Vec::new();
        assign_indexed(&mut idx, &all, &mut ifams, 0.7);
        assert_eq!(fams.len(), 6 + 8);
        assert_eq!(partition(&exh), partition(&idx));
        // and the partition is the planted one
        let mut want: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, &u) in truth.iter().enumerate() {
            want.entry(u).or_default().push(i);
        }
        let mut want: Vec<Vec<usize>> = want.into_values().collect();
        want.sort();
        assert_eq!(partition(&idx), want);
        // members' family consensuses share one orientation and phase
        for f in &ifams {
            for &m in &f.members {
                let (cost, _) = circular(&idx[m].consensus_family, &f.consensus);
                assert!(cost as f64 <= 0.3 * f.consensus.len() as f64);
            }
        }
    }

    /// Assignment in parallel blocks gives what one array at a time gives
    /// (block 1), with families already present, families founded inside a
    /// block, and posting lists growing past the limit inside a block.
    #[test]
    fn blocks_match_one_at_a_time() {
        let mut r = Rng(0xfa_0002);
        let mut cons = Vec::new();
        for u in 0..40 {
            let len = [12usize, 20, 33, 47, 60, 80, 171, 340, 700, 1400][u % 10] + u;
            let unit = r.seq(len);
            for i in 0..6 {
                let mut c = r.mutate(&unit, [5, 12, 20, 26][(u + i) % 4]);
                let rot = (r.next() % c.len() as u64) as usize;
                c.rotate_left(rot);
                if r.next() % 2 == 1 {
                    c = revcomp(&c);
                }
                cons.push(c);
            }
        }
        for u in 0..60 {
            cons.push(r.seq(10 + 23 * u % 900));
        }
        // families already there: those of the first five units
        let mut pre: Vec<Array> = cons[..30].iter().enumerate().map(|(i, c)| array(i, c.clone())).collect();
        let pre_fams = cluster_ref(&mut pre, 0.7);
        let rest: Vec<usize> = (30..cons.len()).collect();
        let run = |block: Option<usize>, max_post: usize, ahead: bool| {
            let mut arrays: Vec<Array> = cons.iter().enumerate().map(|(i, c)| array(i, c.clone())).collect();
            let mut fams = pre_fams.clone();
            let stats = assign_blocks(&mut arrays, &rest, &mut fams, 0.7, block, max_post, ahead);
            let got: Vec<(usize, bool, Vec<u8>)> =
                rest.iter().map(|&i| (arrays[i].family, arrays[i].strand, arrays[i].consensus_family.clone())).collect();
            let fams: Vec<(Vec<u8>, Vec<usize>)> = fams.into_iter().map(|f| (f.consensus, f.members)).collect();
            (got, fams, stats)
        };
        let (mut merged, mut redone, mut spec, mut other) = (0, 0, 0, 0);
        for max_post in [MAX_POST, 4, 1] {
            // one at a time, with the original candidate search and every
            // candidate fitted in full
            let mut arrays: Vec<Array> = cons.iter().enumerate().map(|(i, c)| array(i, c.clone())).collect();
            let mut want_fams = pre_fams.clone();
            assign_ref(&mut arrays, &rest, &mut want_fams, 0.7, max_post);
            let want: Vec<(usize, bool, Vec<u8>)> =
                rest.iter().map(|&i| (arrays[i].family, arrays[i].strand, arrays[i].consensus_family.clone())).collect();
            let want_fams: Vec<(Vec<u8>, Vec<usize>)> = want_fams.into_iter().map(|f| (f.consensus, f.members)).collect();
            assert!(want_fams.len() > pre_fams.len() + 20, "{} families", want_fams.len());
            // fixed sizes, and sized by the families founded
            for (block, ahead) in [Some(1), Some(2), Some(5), Some(16), Some(1000), None].into_iter().flat_map(|b| [(b, true), (b, false)]) {
                let (got, got_fams, (m, d, sp, ot, _)) = run(block, max_post, ahead);
                assert_eq!(got, want, "block {block:?}, max_post {max_post}, ahead {ahead}");
                assert_eq!(got_fams, want_fams, "block {block:?}, max_post {max_post}, ahead {ahead}");
                merged += m;
                redone += d;
                spec += sp;
                other += ot;
            }
        }
        // both the merge and the redo paths ran, and families were founded
        // with their later arrays fitted ahead of founding and otherwise
        eprintln!("blocks_match_one_at_a_time: merged {merged}, redone {redone}, founded {spec} fitted ahead, {other} not");
        assert!(merged > 0 && redone > 0 && spec > 0 && other > 0, "merged {merged}, redone {redone}, founded {spec} fitted ahead, {other} not");
    }

    /// Copies of one new family in one block: only the first is fitted
    /// ahead of founding, not every copy to every later one (quadratic in
    /// the block), and the result is that of one array at a time.
    #[test]
    fn copies_of_a_new_family_fitted_ahead_once() {
        let mut r = Rng(0xfa_0003);
        let unit = r.seq(150);
        let cons: Vec<Vec<u8>> = (0..300).map(|_| r.mutate(&unit, 10)).collect();
        let idx: Vec<usize> = (0..cons.len()).collect();
        let fresh = || -> Vec<Array> { cons.iter().enumerate().map(|(i, c)| array(i, c.clone())).collect() };
        let result = |arrays: &[Array], fams: Vec<Family>| {
            let got: Vec<(usize, bool, Vec<u8>)> = arrays.iter().map(|a| (a.family, a.strand, a.consensus_family.clone())).collect();
            (got, fams.into_iter().map(|f| (f.consensus, f.members)).collect::<Vec<_>>())
        };
        let mut arrays = fresh();
        let mut fams = Vec::new();
        assign_ref(&mut arrays, &idx, &mut fams, 0.7, MAX_POST);
        let want = result(&arrays, fams);
        assert!(want.1.len() < 10, "{} families", want.1.len());
        for ahead in [true, false] {
            let mut arrays = fresh();
            let mut fams = Vec::new();
            let (_, _, spec, _, fits) = assign_blocks(&mut arrays, &idx, &mut fams, 0.7, Some(1000), MAX_POST, ahead);
            assert_eq!(result(&arrays, fams), want, "ahead {ahead}");
            if ahead {
                assert!(spec >= 1 && fits < 2 * cons.len(), "{spec} founded fitted ahead, {fits} fits ahead");
            }
        }
    }

    /// [`assign_blocks`] as first written, one array at a time (block size
    /// 1): the original candidate search ([`candidates_ref`]) and every
    /// candidate fitted in full.
    fn assign_ref(arrays: &mut [Array], idx: &[usize], fams: &mut Vec<Family>, min_identity: f64, max_post: usize) {
        let mut order = idx.to_vec();
        order.sort_by(|&a, &b| {
            arrays[b]
                .len()
                .cmp(&arrays[a].len())
                .then(arrays[a].seq.cmp(&arrays[b].seq))
                .then(arrays[a].start.cmp(&arrays[b].start))
        });
        let mut flat = FlatIndex { p: Default::default(), max_post };
        for (fi, f) in fams.iter().enumerate() {
            flat.add(fi, &f.consensus);
        }
        for &ai in &order {
            let c = arrays[ai].consensus.clone();
            let rc = revcomp(&c);
            let q = Query::new(&c, &rc);
            let cands = candidates_ref(&flat, &q, fams, 0).0;
            let best = best_fit(cands.iter().map(|&(_, fi, _)| (fi, fit(&c, &rc, &fams[fi], min_identity))));
            match best {
                Some((fi, _, strand, off)) => {
                    let lb = fams[fi].consensus.len();
                    let oriented = if strand { c } else { rc };
                    let shift = ((lb - off % lb) % lb) as f64 * oriented.len() as f64 / lb as f64;
                    let a = &mut arrays[ai];
                    a.consensus_family = rotate(&oriented, shift.round() as usize);
                    a.family = fi;
                    a.strand = strand;
                    fams[fi].members.push(ai);
                }
                None => {
                    let (canon, strand) = canonical_rotation(&c);
                    let a = &mut arrays[ai];
                    a.consensus_family = canon.clone();
                    a.family = fams.len();
                    a.strand = strand;
                    flat.add(fams.len(), &canon);
                    fams.push(Family { consensus: canon, members: vec![ai], total_bp: 0, n_seqs: 0 });
                }
            }
        }
    }

    /// Fits against a floor ([`fits_floored`]), resolved by
    /// [`best_fitted`], pick what fitting every candidate in full picks,
    /// for every tail of the candidate list (the candidates that set the
    /// floors dropped, as when families founded later in a block push them
    /// out): queries of 10 bp to 1.5 kb against families 0-40% diverged
    /// from them, at thresholds 0.7 and 0.9.
    #[test]
    fn floored_fits_match_full() {
        let mut r = Rng(0xfa_0300);
        let (mut n_below, mut n_refit, mut n_lists) = (0usize, 0usize, 0usize);
        let mut bits = Vec::new();
        for len in [10usize, 25, 40, 64, 100, 171, 300, 700, 1500] {
            for _ in 0..6 {
                let unit = r.seq(len);
                let c = r.mutate(&unit, 3);
                let rc = revcomp(&c);
                let mut fams: Vec<Family> = (0..12)
                    .map(|i| {
                        let mut f = if i % 4 == 3 { r.seq(len) } else { r.mutate(&unit, [0, 5, 10, 20, 25, 30, 35, 40][(i + len) % 8]) };
                        if f.is_empty() {
                            f.push(0);
                        }
                        if r.next() % 2 == 1 {
                            f = revcomp(&f);
                        }
                        let rot = (r.next() % f.len() as u64) as usize;
                        f.rotate_left(rot);
                        Family { consensus: f, members: Vec::new(), total_bp: 0, n_seqs: 0 }
                    })
                    .collect();
                // candidate order: shuffled
                for i in (1..fams.len()).rev() {
                    fams.swap(i, (r.next() % (i as u64 + 1)) as usize);
                }
                // either strand first
                let cands: Vec<Cand> = (0..fams.len()).map(|fi| (1, fi, r.next().is_multiple_of(2))).collect();
                for min_identity in [0.7, 0.9] {
                    let floored = fits_floored(&c, &rc, &cands, &fams, min_identity, &mut bits, &Tally::new());
                    let full: Vec<Fit> = cands.iter().map(|&(_, fi, _)| fit(&c, &rc, &fams[fi], min_identity)).collect();
                    for (f, g) in floored.iter().zip(&full) {
                        match f {
                            Fitted::Done(f) => assert_eq!(f, g),
                            Fitted::Below(b) => {
                                assert!(g.is_none_or(|g| g.0 < *b));
                                n_below += 1;
                            }
                        }
                    }
                    for from in 0..cands.len() {
                        let tail: Vec<(usize, Fitted)> = cands[from..].iter().map(|x| x.1).zip(floored[from..].iter().copied()).collect();
                        let (got, n) = best_fitted(&c, &rc, &tail, &fams, min_identity);
                        let want = best_fit(cands[from..].iter().map(|x| x.1).zip(full[from..].iter().copied()));
                        assert_eq!(got, want, "len {len}, from {from}");
                        n_refit += n;
                        n_lists += 1;
                    }
                }
            }
        }
        eprintln!("floored_fits_match_full: {n_lists} lists, {n_below} fits only bounded, {n_refit} fitted again");
        assert!(n_below > 100 && n_refit > 20, "{n_below} {n_refit}");
    }

    /// Aligning the reverse strand first, or both strands at once (the two
    /// lanes of [`circular_within2`]), gives what aligning the forward
    /// strand first gives (cost, strand and offset) whenever the cost is
    /// within k, otherwise a cost above k: pairs of 3 bp to 1.2 kb related
    /// on either strand (0-40% diverged, so both strands sometimes within
    /// k, and ties), palindromic units, unrelated pairs, every k up to past
    /// the cost.
    #[test]
    fn strand_order_is_exact() {
        let mut r = Rng(0xfa_0400);
        let (mut n_within, mut n_rev) = (0usize, 0usize);
        for t in 0..1500 {
            let len = [3usize, 6, 10, 20, 40, 90, 171, 400, 1200][t % 9];
            let mut c = r.seq(len);
            if t % 11 == 0 {
                // a palindrome: both strands alike
                let h = c[..len / 2].to_vec();
                c = h.iter().copied().chain(revcomp(&h)).collect();
                if c.is_empty() {
                    c.push(0);
                }
            }
            let rc = revcomp(&c);
            let mut f = if t % 5 == 4 { r.seq(len) } else { r.mutate(if t % 2 == 0 { &c } else { &rc }, [0, 3, 10, 20, 40][t % 5]) };
            if f.is_empty() {
                f.push(1);
            }
            let rot = (r.next() % f.len() as u64) as usize;
            f.rotate_left(rot);
            let lmax = c.len().max(f.len()) as u32;
            for k in [0, 1, 2, 5, lmax / 10, lmax / 4, lmax / 3, lmax / 2, lmax] {
                let want = best_strand_seq(&c, &rc, &f, k, true);
                for got in [best_strand_from(&c, &rc, &f, k, false), best_strand_seq(&c, &rc, &f, k, false), best_strand(&c, &rc, &f, k)] {
                    if want.0 <= k {
                        assert_eq!(got, want, "t {t}, len {len}, k {k}");
                    } else {
                        assert!(got.0 > k, "t {t}, len {len}, k {k}: {got:?} vs {want:?}");
                    }
                }
                if want.0 <= k {
                    n_within += 1;
                    n_rev += !want.1 as usize;
                }
            }
        }
        assert!(n_within > 3000 && n_rev > 1000, "{n_within} {n_rev}");
    }

    /// The k-mer index as first written: whole posting lists of family
    /// indices, kept however long they grow.
    struct FlatIndex {
        p: [HashMap<u32, Vec<u32>>; 3],
        max_post: usize,
    }

    impl FlatIndex {
        fn add(&mut self, fi: usize, cons: &[u8]) {
            let lb = cons.len() as f64;
            let reach = |lo: f64, hi: f64| lb * 1.3 >= lo && lb / 1.3 < hi;
            for (t, (k, lo, hi)) in [(6, 0.0, 64.0), (8, 64.0, 512.0), (10, 512.0, f64::INFINITY)].into_iter().enumerate() {
                if reach(lo, hi) {
                    for x in circ_kmers(cons, k) {
                        self.p[t].entry(x).or_default().push(fi as u32);
                    }
                }
            }
        }

        fn list(&self, k: usize, x: u32) -> Option<&Vec<u32>> {
            self.p[[6, 8, 10].iter().position(|&y| y == k).expect("k")].get(&x)
        }
    }

    /// The candidate search as first written (every candidate sorted, then
    /// deduplicated with a set; fresh counters), to check the faster one
    /// against. Also returns how many (family, strand) pairs passed the
    /// floor.
    fn candidates_ref(index: &FlatIndex, q: &Query, fams: &[Family], from: usize) -> (Vec<Cand>, usize) {
        let la = q.len;
        let k = index_k(la);
        let mut counts = vec![0u32; fams.len()];
        let mut out: Vec<Cand> = Vec::new();
        for (fwd, kmers) in [(true, &q.fwd), (false, &q.rev)] {
            let mut touched = Vec::new();
            for &x in kmers {
                let Some(v) = index.list(k, x) else { continue };
                if v.len() > index.max_post {
                    continue;
                }
                for &fi in v.iter().rev().take_while(|&&fi| fi as usize >= from) {
                    if counts[fi as usize] == 0 {
                        touched.push(fi);
                    }
                    counts[fi as usize] += 1;
                }
            }
            for &fi in &touched {
                let n = std::mem::take(&mut counts[fi as usize]);
                let lb = fams[fi as usize].consensus.len();
                let (lo, hi) = (la.min(lb) as f64, la.max(lb) as f64);
                if hi / lo.max(1.0) > 1.3 {
                    continue;
                }
                let expect = 0.7f64.powi(k as i32) * lo;
                let random = la as f64 * lb as f64 / 4f64.powi(k as i32);
                let thr = ((0.5 * expect).floor()).min((2.0 * random + 1.0).ceil()).max(1.0);
                if n as f64 >= thr {
                    out.push((n, fi as usize, fwd));
                }
            }
        }
        let passed = out.len();
        out.sort_unstable_by(cand_order);
        let mut seen = std::collections::HashSet::new();
        out.retain(|x| seen.insert(x.1));
        out.truncate(MAX_CANDIDATES);
        (out, passed)
    }

    /// [`cluster`] as first written: every family within the length ratio
    /// aligned up to the threshold's cost.
    fn cluster_ref(arrays: &mut [Array], min_identity: f64) -> Vec<Family> {
        let mut order: Vec<usize> = (0..arrays.len()).collect();
        order.sort_by(|&a, &b| {
            arrays[b]
                .len()
                .cmp(&arrays[a].len())
                .then(arrays[a].seq.cmp(&arrays[b].seq))
                .then(arrays[a].start.cmp(&arrays[b].start))
        });
        let mut fams: Vec<Family> = Vec::new();
        for &ai in &order {
            let c = arrays[ai].consensus.clone();
            let rc = revcomp(&c);
            let la = c.len() as f64;
            let best: Option<(usize, f64, bool, usize)> = fams
                .iter()
                .enumerate()
                .filter_map(|(fi, f)| {
                    let lb = f.consensus.len() as f64;
                    if la.max(lb) / la.min(lb).max(1.0) > 1.3 {
                        return None;
                    }
                    let k = max_cost(c.len(), f.consensus.len(), min_identity)?;
                    let (cost, strand, off) = best_strand(&c, &rc, &f.consensus, k);
                    let id = 1.0 - cost as f64 / la.max(lb);
                    (id >= min_identity).then_some((fi, id, strand, off))
                })
                .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)));
            match best {
                Some((fi, _, strand, off)) => {
                    let lb = fams[fi].consensus.len();
                    let oriented = if strand { c } else { rc };
                    let shift = ((lb - off % lb) % lb) as f64 * oriented.len() as f64 / lb as f64;
                    let a = &mut arrays[ai];
                    a.consensus_family = rotate(&oriented, shift.round() as usize);
                    a.family = fi;
                    a.strand = strand;
                    fams[fi].members.push(ai);
                }
                None => {
                    let (canon, strand) = canonical_rotation(&c);
                    let a = &mut arrays[ai];
                    a.consensus_family = canon.clone();
                    a.family = fams.len();
                    a.strand = strand;
                    fams.push(Family { consensus: canon, members: vec![ai], total_bp: 0, n_seqs: 0 });
                }
            }
        }
        for f in fams.iter_mut() {
            f.total_bp = f.members.iter().map(|&i| arrays[i].len()).sum();
            let mut seqs: Vec<usize> = f.members.iter().map(|&i| arrays[i].seq).collect();
            seqs.sort_unstable();
            seqs.dedup();
            f.n_seqs = seqs.len();
        }
        let mut idx: Vec<usize> = (0..fams.len()).collect();
        idx.sort_by(|&a, &b| fams[b].total_bp.cmp(&fams[a].total_bp).then(a.cmp(&b)));
        let mut new_id = vec![0usize; fams.len()];
        for (new, &old) in idx.iter().enumerate() {
            new_id[old] = new;
        }
        for a in arrays.iter_mut() {
            if a.family != usize::MAX {
                a.family = new_id[a.family];
            }
        }
        let mut slots: Vec<Option<Family>> = fams.into_iter().map(Some).collect();
        idx.iter().map(|&old| slots[old].take().expect("family")).collect()
    }

    /// The pruned [`cluster`] gives what aligning every family gives
    /// (family, strand and family consensus of every array; every family's
    /// consensus and members): satellite-like consensuses of 3 bp to 3 kb,
    /// variants 0-40% diverged (around the 70% threshold and well inside
    /// it), rotated, on either strand, some with Ns, some arrays of equal
    /// length (ties), at thresholds 0.7, 0.8 and 0.95.
    #[test]
    fn cluster_matches_exhaustive() {
        let (mut n_arrays, mut n_joined) = (0usize, 0usize);
        for seed in 0..6u64 {
            let mut r = Rng(0xfa_0100 + seed);
            let mut cons: Vec<Vec<u8>> = Vec::new();
            let lens: &[usize] = match seed % 3 {
                0 => &[3, 5, 8, 12, 17, 25, 36, 50],
                1 => &[60, 90, 120, 171, 178, 250, 340],
                _ => &[500, 700, 1100, 1800, 3000],
            };
            for &len in lens {
                for _ in 0..2 {
                    let unit = r.seq(len);
                    // a sister unit about 75% alike
                    let sister = r.mutate(&unit, 25);
                    for i in 0..10 {
                        let base = if i % 3 == 2 { &sister } else { &unit };
                        let mut c = r.mutate(base, [0, 2, 5, 10, 15, 20, 30, 40][(i + len) % 8]);
                        if c.is_empty() {
                            c.push(1);
                        }
                        let rot = (r.next() % c.len() as u64) as usize;
                        c.rotate_left(rot);
                        if r.next() % 2 == 1 {
                            c = revcomp(&c);
                        }
                        if i == 7 {
                            let at = (r.next() % c.len() as u64) as usize;
                            c[at] = 4;
                        }
                        cons.push(c);
                    }
                }
            }
            for min_identity in [0.7, 0.8, 0.95] {
                let make = || -> Vec<Array> {
                    cons.iter()
                        .enumerate()
                        .map(|(i, c)| {
                            let mut a = array(i, c.clone());
                            a.detector = Detector::Satellite;
                            // equal lengths now and then
                            a.end = a.start + 3 * c.len() / 2 * 2;
                            a
                        })
                        .collect()
                };
                let mut want = make();
                let want_fams = cluster_ref(&mut want, min_identity);
                let view = |a: &[Array]| -> Vec<(usize, bool, Vec<u8>)> { a.iter().map(|x| (x.family, x.strand, x.consensus_family.clone())).collect() };
                let fview = |f: &[Family]| -> Vec<(Vec<u8>, Vec<usize>, usize, usize)> {
                    f.iter().map(|x| (x.consensus.clone(), x.members.clone(), x.total_bp, x.n_seqs)).collect()
                };
                // one at a time, small blocks, and sized as the run sizes them
                for block in [Some(1), Some(3), Some(16), None] {
                    let mut got = make();
                    let got_fams = cluster_blocks(&mut got, min_identity, block);
                    assert_eq!(view(&got), view(&want), "seed {seed}, min_identity {min_identity}, block {block:?}");
                    assert_eq!(fview(&got_fams), fview(&want_fams), "seed {seed}, min_identity {min_identity}, block {block:?}");
                }
                n_arrays += want.len();
                n_joined += want.len() - want_fams.len();
            }
        }
        eprintln!("cluster_matches_exhaustive: {n_arrays} arrays, {n_joined} joined a family");
        assert!(n_joined > n_arrays / 3, "{n_joined} of {n_arrays}");
    }

    /// [`circ_kmers`]'s rolling pass gives what reading each k-mer whole
    /// around the circle (as it was first written) gives: random sequences
    /// of every length to 40 and some longer, with and without Ns, at every
    /// k the tables use and some others.
    #[test]
    fn circ_kmers_match_whole_reads() {
        let first = |c: &[u8], k: usize| -> Vec<u32> {
            let n = c.len();
            if n < k {
                return Vec::new();
            }
            let mut out = Vec::new();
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
        };
        let mut r = Rng(0x5eed_0c1c);
        for n in (0..40).chain([63, 64, 65, 200, 511, 513, 2000]) {
            for trial in 0..30u64 {
                let mut c = r.seq(n);
                // Ns: none, a few, or many
                let n_ns = [0, 1, 3, n / 3][trial as usize % 4];
                for _ in 0..n_ns {
                    if n > 0 {
                        let i = (r.next() % n as u64) as usize;
                        c[i] = 4;
                    }
                }
                for k in [1, 2, 6, 8, 10, 13, 16] {
                    assert_eq!(circ_kmers(&c, k), first(&c, k), "n {n}, k {k}, trial {trial}");
                }
            }
        }
    }

    /// [`for_in_bins`] takes the families a plain loop over the list takes,
    /// in order: lists of 0 to 100 entries, bins anywhere from 0 to 255 or
    /// near the range, and ranges at either end.
    #[test]
    fn bins_select_as_a_plain_loop() {
        let mut r = Rng(0x5eed_b175);
        for trial in 0..20_000u64 {
            let n = (r.next() % 101) as usize;
            let (blo, span) = ((r.next() % 256) as u8, (r.next() % 12) as u8);
            let span = span.min(255 - blo);
            let fams: Vec<u32> = (0..n).map(|_| r.next() as u32).collect();
            let bins: Vec<u8> = (0..n)
                .map(|_| if trial % 2 == 0 { r.next() as u8 } else { blo.wrapping_add((r.next() % 16) as u8).wrapping_sub(2) })
                .collect();
            let want: Vec<u32> = fams.iter().zip(&bins).filter(|x| x.1.wrapping_sub(blo) <= span).map(|x| *x.0).collect();
            let mut got = Vec::new();
            for_in_bins(&fams, &bins, blo, span, |fi| got.push(fi));
            assert_eq!(got, want, "trial {trial}: n {n}, bins {blo}+{span}");
        }
    }

    /// [`floor_shared`] is the libm floor and ceil form it was first written
    /// in, and never falls as the family's length grows (so the floor at the
    /// shortest length within the ratio rules out counts below it, as
    /// [`KmerIndex::candidates`] uses it): every query length to 3,000 and
    /// some longer, at every k, against every family length within its
    /// ratio; and the cast forms against floor and ceil on random values.
    #[test]
    fn floor_shared_rises_with_length() {
        let first = |p7: f64, p4: f64, la: usize, lb: usize| {
            let lo = la.min(lb) as f64;
            ((0.5 * (p7 * lo)).floor()).min((2.0 * (la as f64 * lb as f64 / p4) + 1.0).ceil()).max(1.0)
        };
        for la in (0..3000usize).chain([4_999, 6_500, 12_345, 99_999]) {
            for k in [6, 8, 10] {
                let (p7, p4) = (0.7f64.powi(k), 4f64.powi(k));
                let (lo, hi) = len_range(la);
                let mut prev = floor_shared(p7, p4, la, lo);
                for lb in lo..=hi {
                    let t = floor_shared(p7, p4, la, lb);
                    assert_eq!(t, first(p7, p4, la, lb), "la {la}, lb {lb}, k {k}");
                    assert!(t >= prev && t.fract() == 0.0, "la {la}, lb {lb}, k {k}");
                    prev = t;
                }
            }
        }
        let mut r = Rng(0x5eed_f100);
        for i in 0..200_000u64 {
            let x = (r.next() >> (11 + i % 40)) as f64 / (1u64 << (i % 23)) as f64;
            assert_eq!(floor_pos(x), x.floor(), "{x}");
            assert_eq!(ceil_pos(x), x.ceil(), "{x}");
        }
    }

    /// Length bins never decrease with the length, grow by at most 1/8,
    /// and a query's bin range holds the bins of every length within its
    /// length ratio (and the lengths just outside are outside it).
    #[test]
    fn length_bins() {
        let mut prev = 0u8;
        for len in 1..200_000usize {
            let b = len_bin(len);
            assert!(b == prev || b == prev + 1, "{len}");
            if b == prev + 1 && len >= 16 {
                // the bin that just ended spans at most an eighth of its start
                let start = (1..len).rev().take_while(|&l| len_bin(l) == prev).last().unwrap();
                assert!((len - start) * 8 <= start, "{start}..{len}");
            }
            prev = b;
        }
        assert_eq!(len_bin(usize::MAX), 255);
        for la in (0..5000usize).chain([65_535, 1 << 20]) {
            let lo = (0..=la).find(|&lb| within_ratio(la, lb)).unwrap();
            let hi = (la..).take_while(|&lb| within_ratio(la, lb)).last().unwrap();
            assert!((lo..=hi).all(|lb| within_ratio(la, lb)), "{la}");
            assert_eq!(len_range(la), (lo, hi), "{la}");
        }
    }

    /// The q-gram test never rules out a pair whose circular alignment
    /// (either strand) costs at most k: pairs of 1 bp to 1.2 kb, 0-60%
    /// diverged, with Ns, against every k from 0 to the length; and it
    /// does rule out most unrelated pairs at small k.
    #[test]
    fn qgram_test_is_exact() {
        let mut r = Rng(0xfa_0200);
        let (mut n_tests, mut n_excluded, mut n_unrelated, mut n_unrelated_out) = (0usize, 0usize, 0usize, 0usize);
        for len in [1usize, 2, 5, 6, 7, 8, 9, 12, 20, 33, 64, 65, 100, 171, 300, 640, 1200] {
            for div in [0u64, 3, 8, 15, 25, 40, 60, 100] {
                let a = r.seq(len);
                let extra = (r.next() % (len as u64 / 4 + 1)) as usize;
                let mut b = if div == 100 { r.seq(len + extra) } else { r.mutate(&a, div) };
                if b.is_empty() {
                    b.push(2);
                }
                let rot = (r.next() % b.len() as u64) as usize;
                b.rotate_left(rot);
                if div % 2 == 1 {
                    b = revcomp(&b);
                }
                let mut a = a;
                if len > 10 && div == 8 {
                    a[len / 2] = 4;
                    let at = b.len() / 3;
                    b[at] = 4;
                }
                let ra = revcomp(&a);
                let cost = circular(&a, &b).0.min(circular(&ra, &b).0);
                let qg = QGrams::new(&a, &ra);
                let mut bits = Vec::new();
                let ks: Vec<u32> = if len > 100 { (0..=len as u32).step_by(7).chain([cost.saturating_sub(1), cost]).collect() } else { (0..=len as u32).collect() };
                for k in ks {
                    let out = qgrams_exclude(a.len(), k, &qg, &b, &mut bits);
                    assert!(bits.iter().all(|&w| w == 0));
                    assert!(!out || cost > k, "len {len}, div {div}: cost {cost} ruled out at k {k}");
                    n_tests += 1;
                    n_excluded += out as usize;
                    if div == 100 && k as usize <= len / 20 && len >= 20 {
                        n_unrelated += 1;
                        n_unrelated_out += out as usize;
                    }
                }
            }
        }
        // the bit-set count against a plain one: the q-grams at each
        // position of the query (and of its reverse complement) found among
        // all windows of the family consensus repeated, over short random
        // sequences with Ns
        let mut bits = Vec::new();
        for _ in 0..3000 {
            let rand_seq = |r: &mut Rng, n: usize| -> Vec<u8> { (0..n).map(|_| if r.next().is_multiple_of(15) { 4 } else { (r.next() % 4) as u8 }).collect() };
            let la = 1 + (r.next() % 60) as usize;
            let lb = 1 + (r.next() % 40) as usize;
            let a = rand_seq(&mut r, la);
            let ra = revcomp(&a);
            // a family made of the query's bases now and then, so that
            // q-grams are shared
            let b = if r.next().is_multiple_of(2) { rand_seq(&mut r, lb) } else { a[..lb.min(la)].iter().rev().copied().chain(a.iter().copied()).take(lb).collect() };
            let k = (r.next() % 8) as u32;
            let qg = QGrams::new(&a, &ra);
            let Some((t, need)) = qgram_choice(la, b.len(), k) else {
                assert!(!qgrams_exclude(la, k, &qg, &b, &mut bits));
                continue;
            };
            let q = QS[t];
            let windows: Vec<Vec<u8>> = (0..b.len()).map(|i| (0..q).map(|t| b[(i + t) % b.len()]).collect()).collect();
            let found = |s: &[u8]| s.len() >= q && s.windows(q).filter(|w| w.iter().all(|&x| x < 4) && windows.iter().any(|v| v == w)).count() >= need;
            assert_eq!(qgrams_exclude(la, k, &qg, &b, &mut bits), !found(&a) && !found(&ra), "{a:?} {b:?} {k}");
            assert!(bits.iter().all(|&w| w == 0));
        }
        eprintln!("qgram_test_is_exact: {n_tests} tests, {n_excluded} ruled out; unrelated at k <= 5%: {n_unrelated_out} of {n_unrelated}");
        assert!(
            n_excluded > n_tests / 20 && n_unrelated_out * 10 >= n_unrelated * 9,
            "{n_tests} tests, {n_excluded} ruled out; unrelated {n_unrelated_out} of {n_unrelated}"
        );
    }

    /// Consensuses for the index tests: variants (5-30% mutated, rotated,
    /// either strand) of a few units of each length, so that a query
    /// shares k-mers with dozens of families (one unit of 30 bp and one of
    /// 130 bp with 48 variants), plus unrelated ones and some with Ns.
    fn index_consensuses(r: &mut Rng, lens: &[usize]) -> Vec<Vec<u8>> {
        let mut cons = Vec::new();
        for &len in lens {
            for u in 0..3 {
                let unit = r.seq(len);
                let n = if u == 0 && (len == 30 || len == 130) { 48 } else { 12 };
                for i in 0..n {
                    let mut c = r.mutate(&unit, [5, 10, 20, 30][i % 4]);
                    if c.is_empty() {
                        c.push(0);
                    }
                    let rot = (r.next() % c.len() as u64) as usize;
                    c.rotate_left(rot);
                    if r.next() % 2 == 1 {
                        c = revcomp(&c);
                    }
                    if i % 12 == 11 {
                        let at = (r.next() % c.len() as u64) as usize;
                        c[at] = 4;
                    }
                    cons.push(c);
                }
            }
            cons.push(r.seq(len));
        }
        // shuffled, so families of every length are added throughout
        for i in (1..cons.len()).rev() {
            cons.swap(i, (r.next() % (i as u64 + 1)) as usize);
        }
        cons
    }

    /// Candidates (persistent counters, partial selection) match the
    /// original search, and the newest family's entries match the search
    /// from itself on, for consensuses of 4 bp to 2 kb
    /// (all three k-mer tables), with posting lists cut at several
    /// lengths, from the first family on and from later ones.
    #[test]
    fn candidates_match_reference() {
        let mut r = Rng(0xfa_0003);
        let lens = [4usize, 9, 14, 20, 30, 45, 70, 130, 330, 560, 2000];
        let cons = index_consensuses(&mut r, &lens);
        let queries: Vec<Vec<u8>> = (0..cons.len()).step_by(8).map(|i| r.mutate(&cons[i], 8)).filter(|q| !q.is_empty()).collect();
        let (mut n_cands, mut n_newest, mut n_long, mut n_wide) = (0usize, 0usize, 0usize, 0usize);
        for max_post in [MAX_POST, 12, 3] {
            let mut index = KmerIndex::new(max_post);
            let mut flat = FlatIndex { p: Default::default(), max_post };
            let mut fams: Vec<Family> = Vec::new();
            let mut sc = Scratch::default();
            for (fi, c) in cons.iter().enumerate() {
                let (canon, _) = canonical_rotation(c);
                let nw = index.add_newest(fi, canon.len(), table_kmers(&canon));
                flat.add(fi, &canon);
                fams.push(Family { consensus: canon, members: vec![fi], total_bp: 0, n_seqs: 0 });
                for (qi, qc) in queries.iter().enumerate() {
                    let q = Query::new(qc, &revcomp(qc));
                    let want_new = candidates_ref(&flat, &q, &fams, fi).0;
                    assert_eq!(first_per_family(&mut index.newest_cands(&q, &nw)), want_new, "max_post {max_post}, family {fi}, query {qi}");
                    n_newest += !want_new.is_empty() as usize;
                    // the full search now and then (and every query at the end)
                    if (fi + qi) % 7 == 0 || fi + 1 == cons.len() {
                        for from in [0, fi / 2, fi] {
                            let (want, passed) = candidates_ref(&flat, &q, &fams, from);
                            assert_eq!(index.candidates(&q, from, &mut sc), want, "max_post {max_post}, family {fi}, query {qi}, from {from}");
                            n_cands += !want.is_empty() as usize;
                            n_long += (want.len() == MAX_CANDIDATES) as usize;
                            n_wide += (passed > 2 * MAX_CANDIDATES) as usize;
                        }
                    }
                }
            }
            assert!(sc.counts.iter().all(|&n| n == 0));
        }
        // the searches found candidates, often more than are kept (and more
        // than twice as many), and the newest family was often one
        eprintln!("candidates_match_reference: {n_cands} searches with candidates, {n_long} with all kept, {n_wide} with over twice that; newest a candidate {n_newest} times");
        assert!(n_cands > 300 && n_long > 30 && n_wide > 10 && n_newest > 300, "{n_cands} {n_long} {n_wide} {n_newest}");
    }
}
