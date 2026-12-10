//! Diverged tandem arrays, and arrays too short for the satellite engine,
//! found by aligning each copy with its neighbour.
//!
//! The satellite engine needs many copies that each resemble the consensus
//! closely enough for 11-mers and 13-mers to survive; arrays of a few
//! copies, or of copies 15–25% diverged, escape it. This detector follows
//! FasTAN's plan (BSD licence, Copyright (c) 2020 Eugene W. Myers; the method,
//! not the code, is taken):
//!
//! 1. **Seeds.** For each position, the distance back to the previous
//!    occurrence of its 8-mer, kept when it lies between
//!    [`DivergedParams::min_period`] and [`DivergedParams::max_period`].
//!    Inside an array of period p most seeds sit at distance ≈ p.
//! 2. **Clusters.** Seeds are binned by distance (bins widen with the
//!    distance, so that indels, which move a seed by a base or two, keep it
//!    in its bin; two staggered binnings catch clusters on a bin edge) and,
//!    per bin, maximal runs denser than random seeds are found (Ruzzo–Tompa
//!    on +1 per seed, −ρ per base between seeds).
//! 3. **Self-alignment.** Largest clusters first, the sequence is aligned
//!    with itself at the cluster's offset by banded X-drop extension both
//!    ways from a seed: each copy only has to resemble its neighbour. An
//!    alignment spanning at least [`MIN_SPAN`] of its offset holds about two
//!    copies or more; its span masks later clusters.
//! 4. **Consensus.** The first copy is polished into a consensus on
//!    lenient wraparound alignments (match +2, mismatch and indel −3), as
//!    in the short-period detector, and the final alignment gives the
//!    array's ends, its copies and their statistics.
//!
//! Arrays the satellite engine found are masked first: seeds inside them
//! are dropped.

use crate::array::{Array, Detector};
use crate::kmer::with_scanner;
use crate::seq::NB;
use crate::short::{self, CopyStats, LocalAln, ShortArray, ShortParams, Step};
use rayon::prelude::*;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// Nanoseconds and counts per stage, for MMSAT_TIMING.
static T_SEED: AtomicU64 = AtomicU64::new(0);
static T_SELF: AtomicU64 = AtomicU64::new(0);
static T_REFINE: AtomicU64 = AtomicU64::new(0);
static N_CLUSTERS: AtomicU64 = AtomicU64::new(0);
static N_SELF: AtomicU64 = AtomicU64::new(0);
static N_REFINE: AtomicU64 = AtomicU64::new(0);
static CELLS_SELF: AtomicU64 = AtomicU64::new(0);
static T_UNITS: AtomicU64 = AtomicU64::new(0);
static CELLS_POLISH: AtomicU64 = AtomicU64::new(0);
static CELLS_FINAL: AtomicU64 = AtomicU64::new(0);
static ROUNDS: AtomicU64 = AtomicU64::new(0);
static N_UNITS: AtomicU64 = AtomicU64::new(0);
static N_UNITS_WON: AtomicU64 = AtomicU64::new(0);

/// Settings of the neighbour-copy detector.
#[derive(Clone, Debug)]
pub struct DivergedParams {
    /// shortest period looked for (bp)
    pub min_period: usize,
    /// longest period looked for (bp)
    pub max_period: usize,
    /// lowest score of the lenient consensus alignment (match +2, mismatch
    /// and indel −3)
    pub min_score: i32,
    /// fewest copies (aligned length / consensus length)
    pub min_copies: f64,
    /// lowest identity of the copies to the consensus
    pub min_identity: f64,
    /// bases of seed positions per job
    pub chunk: usize,
}

impl Default for DivergedParams {
    fn default() -> Self {
        Self {
            min_period: 20,
            max_period: 10_000,
            min_score: 50,
            min_copies: 1.9,
            min_identity: 0.6,
            chunk: 1 << 20,
        }
    }
}

impl DivergedParams {
    /// The scoring of the final consensus alignments.
    fn aln(&self) -> ShortParams {
        ShortParams {
            min_score: self.min_score,
            match_score: 2,
            mismatch: FINAL_PENALTY,
            indel: FINAL_PENALTY,
            min_copies: self.min_copies,
            ..ShortParams::default()
        }
    }
}

/// Mismatch and indel penalty of the consensus alignments (match +2):
/// positive down to 60% identity. Random sequence aligns to a long
/// consensus at a profit under these scores, so the alignment is confined
/// to the self-alignment's span and [`END_SLACK`] bases either side.
pub const FINAL_PENALTY: i32 = short::POLISH_PENALTY;
/// Bases beyond the self-alignment the consensus alignment may reach.
const END_SLACK: usize = 8;

/// Seed k-mer size.
const K: usize = 8;
/// Fewest seeds in a cluster.
const MIN_SEEDS: usize = 3;
/// A cluster's seeds must span this fraction of its distance.
const SEED_SPAN: f64 = 0.4;
/// The self-alignment must span this fraction of its offset (≈ 1.9 copies).
pub const MIN_SPAN: f64 = 0.9;
/// Lowest self-alignment score worth a consensus (on Arabidopsis chr1, 14
/// of 849 candidates below it gave an array).
const MIN_SELF: i32 = 20;
/// Self-alignment scores: match, mismatch, indel; X-drop.
const S_MATCH: i32 = 1;
const S_MISS: i32 = 1;
const S_GAP: i32 = 2;
const S_XDROP: i32 = 25;
/// Traceback cells (bytes) for one consensus alignment; longer arrays are
/// aligned in windows of whole copies.
const BUDGET: usize = 1 << 24;

/// Width of the seed bin starting at distance `d`.
fn width(d: usize) -> usize {
    (d / 32).max(1)
}

/// Density of seeds (per base) a cluster must beat, for bins of width `w`:
/// random 8-mers recur at a given distance about once in 65,536 bases, and
/// a bin of width w collects w distances.
fn rho(w: usize) -> f64 {
    0.008 + 4.0 * w as f64 / 65_536.0
}

/// Bin of each distance in `0..=dmax` (u32::MAX below `dmin`), the bins'
/// widths, for bins starting at `dmin` (or, `stagger`ed, half a bin later).
fn binning(dmin: usize, dmax: usize, stagger: bool) -> (Vec<u32>, Vec<usize>) {
    let mut of = vec![u32::MAX; dmax + 1];
    let mut widths = Vec::new();
    let mut d = dmin;
    if stagger {
        let h = width(dmin) / 2;
        if h > 0 {
            for x in of.iter_mut().take((dmin + h).min(dmax + 1)).skip(dmin) {
                *x = 0;
            }
            widths.push(h);
            d += h;
        }
    }
    while d <= dmax {
        let w = width(d);
        let b = widths.len() as u32;
        for x in of.iter_mut().take((d + w).min(dmax + 1)).skip(d) {
            *x = b;
        }
        widths.push(w);
        d += w;
    }
    (of, widths)
}

/// A dense run of seeds in one bin.
#[derive(Clone, Copy, Debug)]
struct Cluster {
    n: usize,
    /// first and last seed position (k-mer end)
    first: usize,
    last: usize,
    /// a seed in the middle: position and distance
    i: usize,
    d: usize,
}

/// Sorted, disjoint intervals; `hit` asks whether `x` lies in one.
struct Mask<'a> {
    v: &'a [(usize, usize)],
}

impl Mask<'_> {
    fn hit(&self, x: usize) -> bool {
        let i = self.v.partition_point(|&(_, e)| e <= x);
        i < self.v.len() && self.v[i].0 <= x
    }

    /// The unmasked stretch [lo, hi) holding `x` (not itself masked) in a
    /// sequence of `n` bases.
    fn gap(&self, x: usize, n: usize) -> (usize, usize) {
        let i = self.v.partition_point(|&(_, e)| e <= x);
        let lo = if i > 0 { self.v[i - 1].1 } else { 0 };
        let hi = if i < self.v.len() { self.v[i].0.max(x + 1) } else { n };
        (lo, hi)
    }
}

/// Seeds `(position, distance)` with positions in `from..to`, in position
/// order.
fn seeds(s: &[u8], from: usize, to: usize, p: &DivergedParams, mask: &Mask) -> Vec<(u32, u32)> {
    let ctx = from.saturating_sub(p.max_period);
    let mut out = Vec::new();
    with_scanner(K, |sc| {
        sc.scan(s, ctx, from, to, p.max_period as u32, |i, d| {
            if d as usize >= p.min_period && !mask.hit(i) && !mask.hit(i - d as usize) {
                out.push((i as u32, d));
            }
        });
    });
    out
}

/// Dense runs of seeds per bin, for one binning.
fn clusters(sd: &[(u32, u32)], of: &[u32], widths: &[usize], out: &mut Vec<Cluster>) {
    let nb = widths.len();
    let mut start = vec![0usize; nb + 1];
    for &(_, d) in sd {
        start[of[d as usize] as usize + 1] += 1;
    }
    for b in 0..nb {
        start[b + 1] += start[b];
    }
    let mut fill = start.clone();
    let mut by_bin = vec![(0u32, 0u32); sd.len()];
    for &x in sd {
        let b = of[x.1 as usize] as usize;
        by_bin[fill[b]] = x;
        fill[b] += 1;
    }
    let mut sc: Vec<f64> = Vec::new();
    for b in 0..nb {
        let v = &by_bin[start[b]..start[b + 1]];
        if v.len() < MIN_SEEDS {
            continue;
        }
        let r = rho(widths[b]);
        sc.clear();
        for (t, &(i, _)) in v.iter().enumerate() {
            if t > 0 {
                sc.push(-r * (i - v[t - 1].0) as f64);
            }
            sc.push(1.0);
        }
        for (a, e) in crate::segment::max_segments(&sc) {
            // segments start and end on seeds (even indices)
            let (t0, t1) = (a / 2, (e - 1) / 2);
            let n = t1 + 1 - t0;
            if n < MIN_SEEDS {
                continue;
            }
            let run = &v[t0..=t1];
            let mut ds: Vec<u32> = run.iter().map(|x| x.1).collect();
            ds.sort_unstable();
            let dm = ds[n / 2] as usize;
            let (first, last) = (run[0].0 as usize, run[n - 1].0 as usize);
            if ((last - first + K) as f64) < SEED_SPAN * dm as f64 {
                continue;
            }
            // the middle seed at the median distance, or the middle one
            let mid = run[n / 2..].iter().chain(run[..n / 2].iter().rev()).find(|x| x.1 as usize == dm).unwrap_or(&run[n / 2]);
            out.push(Cluster { n, first, last, i: mid.0 as usize, d: mid.1 as usize });
        }
    }
}

/// Best cell of one X-drop extension, and the offset of the best cell of
/// each row up to it.
struct Ext {
    score: i32,
    /// row (sequence position) and offset of the best cell
    i: usize,
    k: usize,
    row_k: Vec<u32>,
}

/// Banded X-drop extension of the self-alignment of `s` from cell
/// (`i0`, `k0`) with score 0: forwards over rows i0+1, i0+2, … or
/// backwards over rows i0−1, i0−2, …. A cell (i, k) aligns s[i] with
/// s[i − k]. Each row holds offsets kb..kb + 2·half, re-centred on the row
/// before's best cell, so the band follows copies of drifting length.
#[inline(always)]
fn const_assert_half(half: usize) {
    debug_assert!(half >= 1);
}

fn extend(s: &[u8], (lo, hi): (usize, usize), i0: usize, k0: usize, half: usize, fwd: bool) -> Ext {
    const NEG: i32 = i32::MIN / 4;
    let w = 2 * half + 1;
    let mut rows = 0u64;
    // cells by x = k − kb, stored at O + x; margins of w NEG cells either
    // side, as the band moves by at most `half` a row
    const_assert_half(half);
    let o = w + 1;
    let mut prev = vec![NEG; 3 * w + 2];
    let mut cur = vec![NEG; 3 * w + 2];
    let mut h0 = vec![NEG; w];
    let mut pkb = k0.saturating_sub(half).max(1);
    prev[o + k0 - pkb] = 0;
    let mut kb = pkb;
    let (mut best, mut bi, mut bk) = (0i32, i0, k0);
    let mut row_k = Vec::new();
    let mut i = i0;
    loop {
        if fwd {
            i += 1;
            if i >= hi {
                break;
            }
        } else {
            if i <= lo {
                break;
            }
            i -= 1;
        }
        if i < lo + kb {
            break;
        }
        let wv = (i - lo - kb + 1).min(w); // offsets with a partner at lo or later
        let floor = best - S_XDROP;
        let c = s[i];
        // partner of x is s[i − kb − x]: part[wv − 1 − x]
        let part = &s[i + 1 - kb - wv..=i - kb];
        // the band moved by sh offsets: x here is x + sh in the row before
        let sh = kb as isize - pkb as isize;
        let po = (o as isize + sh) as usize; // prev index of x = 0
        for x in cur[o + wv..o + w].iter_mut() {
            *x = NEG;
        }
        let cm = if c < NB { c } else { u8::MAX }; // N matches nothing
        let h = &mut h0[..wv];
        // diagonal and insertion moves, independent across the band
        let diag = &prev[po..po + wv];
        let ins = if fwd { &prev[po - 1..po - 1 + wv] } else { &prev[po + 1..po + 1 + wv] };
        for (((h, &d), &g), &b) in h.iter_mut().zip(diag).zip(ins).zip(part.iter().rev()) {
            let sg = if b == cm { S_MATCH } else { -S_MISS };
            *h = (d + sg).max(g - S_GAP);
        }
        // deletions run along the row: from higher offsets forwards, lower
        // ones backwards. Flooring after the run changes nothing: a cell
        // under the floor hands on less than the floor too.
        let mut run = NEG;
        if fwd {
            for h in h.iter_mut().rev() {
                run = (run - S_GAP).max(*h);
                *h = run;
            }
        } else {
            for h in h.iter_mut() {
                run = (run - S_GAP).max(*h);
                *h = run;
            }
        }
        for (cv, &hv) in cur[o..o + wv].iter_mut().zip(h.iter()) {
            *cv = if hv < floor { NEG } else { hv };
        }
        let row = &cur[o..o + wv];
        let rmax = row.iter().copied().max().unwrap_or(NEG);
        // ties: the offset met first in the old serial order (highest
        // forwards, lowest backwards)
        let rx = if rmax <= NEG {
            0
        } else if fwd {
            row.iter().rposition(|&v| v == rmax).unwrap_or(0)
        } else {
            row.iter().position(|&v| v == rmax).unwrap_or(0)
        };
        rows += 1;
        if rmax <= NEG / 2 {
            break;
        }
        let rk = kb + rx;
        row_k.push(rk as u32);
        if rmax > best {
            best = rmax;
            bi = i;
            bk = rk;
        }
        std::mem::swap(&mut prev, &mut cur);
        pkb = kb;
        kb = rk.saturating_sub(half).max(1);
    }
    CELLS_SELF.fetch_add(rows * w as u64, Relaxed);
    row_k.truncate(bi.abs_diff(i0));
    Ext { score: best, i: bi, k: bk, row_k }
}

/// A self-alignment: the array it implies and its period.
#[derive(Clone, Copy, Debug)]
struct SelfAln {
    start: usize,
    end: usize,
    period: usize,
    score: i32,
    /// span of the later copy (end − start − period, roughly)
    span: usize,
}

/// Self-alignment through the seed `(i, d)` (the 8-mer ending at i recurs
/// d earlier), in a band of ±max(3, min(d/10, 24)) offsets that follows the
/// best one.
fn self_align(s: &[u8], bounds: (usize, usize), i: usize, d: usize) -> Option<SelfAln> {
    let half = (d / 10).clamp(3, 24);
    let i_b0 = i + 1 - K; // first base of the seed
    if i_b0 < bounds.0 + d || i >= bounds.1 {
        return None;
    }
    let f = extend(s, bounds, i, d, half, true);
    let r = extend(s, bounds, i_b0, d, half, false);
    let score = f.score + r.score + (K as i32) * S_MATCH;
    let (lo, hi) = (r.i, f.i);
    let mut ks: Vec<u32> = r.row_k.iter().chain(f.row_k.iter()).copied().collect();
    ks.push(d as u32);
    ks.sort_unstable();
    let period = ks[ks.len() / 2] as usize;
    let start = lo.checked_sub(r.k)?;
    Some(SelfAln { start, end: hi + 1, period, score, span: hi + 1 - lo })
}

/// The self-alignment at `sa`'s offset or at a k-th of it (k = 2..=6)
/// from the same position, whichever scores most (ties to the shorter):
/// seeds pile up at multiples of the unit too, and wider bins collect more
/// of them. A true unit aligns over a longer span at the same identity and
/// so scores more; a higher-order unit whose copies agree far better than
/// its monomers keeps its offset.
fn best_offset(s: &[u8], bounds: (usize, usize), i: usize, sa: SelfAln) -> SelfAln {
    let mut best = sa;
    for k in 2..=6usize {
        let q = (sa.period + k / 2) / k;
        if q < 1 {
            break;
        }
        if i < q + K {
            continue;
        }
        if let Some(sb) = self_align(s, bounds, i, q)
            && sb.score >= best.score
            && sb.span as f64 >= MIN_SPAN * sb.period as f64
        {
            best = sb;
        }
    }
    best
}

/// Periods from which consensus alignments are banded and anchored
/// ([`wrap_anchored`]) instead of full wraparound DP.
const BANDED_FROM: usize = 400;
/// X-drop of the anchored alignments. At 70% identity the lenient score
/// gains 0.5 a base with a standard deviation of 2.3, so over tens of kb
/// dips of 50 to 100 are expected inside an array; past its end the score
/// falls about 1.25 a base.
const WRAP_XDROP: i32 = 150;

/// Half-width of the band of an anchored alignment to a consensus of `m`.
/// The band's centre follows the best cell, so it needs room for the indels
/// of a stretch, not of a whole copy: 96 serves long consensuses too
/// (`anchored_alignment_agrees_with_full_dp` up to 5 kb).
pub(crate) fn half_band(m: usize) -> usize {
    (m / 16).clamp(48, 96)
}

/// One direction of [`wrap_anchored`]: text[0] aligned against cons[0]
/// onwards, the band (2·half + 1 consensus columns, modulo m) re-centred
/// on each row's best cell, X-drop. Steps and score of the best cell's path.
pub(crate) fn wrap_extend(text: &[u8], cons: &[u8], p: &ShortParams, half: usize) -> (i32, Vec<Step>) {
    use short::{P_DEL, P_DIAG, P_INS, P_NONE, P_START};
    const NEG: i32 = i32::MIN / 4;
    let m = cons.len();
    let w = 2 * half + 1;
    debug_assert!(w < m);
    let n = text.len();
    let (ms, mm, gap) = (p.match_score, p.mismatch, p.indel);
    let mut tb: Vec<u8> = Vec::with_capacity(n.min(1 << 20) * w);
    let mut base: Vec<usize> = Vec::new(); // first column of each row's band
    // rows stored at O + x with NEG margins of w + 2 either side (the band
    // moves by at most half + 1 a row)
    let o = w + 2;
    let len = 3 * w + 4;
    // virtual row −1: only column m − 1 (score 0), at band index `half`
    let mut prev = vec![NEG; len];
    prev[o + half] = 0;
    let mut pbase = (m - half - 1) % m;
    let mut cur = vec![NEG; len];
    let mut center = 0usize; // consensus column expected at this row
    let (mut best, mut bi, mut bx) = (0i32, usize::MAX, 0usize);
    for (i, &t) in text.iter().enumerate() {
        let b = (center + m - half) % m;
        let delta = (b + m - pbase) % m;
        // the band moved by δ columns (as a signed shift): band index x of
        // this row is x + δ of the row before
        let sh: isize = if delta > m / 2 { delta as isize - m as isize } else { delta as isize };
        let po = (o as isize + sh) as usize;
        let row0 = tb.len();
        tb.resize(row0 + w, P_NONE);
        let row = &mut tb[row0..row0 + w];
        let floor = best - WRAP_XDROP;
        let (mut rmax, mut rx) = (NEG, 0usize);
        let mut left = NEG;
        let dptr = if i == 0 { P_START } else { P_DIAG };
        let ins_ok = i > 0;
        let mut j = b;
        for x in 0..w {
            let sc = if t < NB && t == cons[j] { ms } else { -mm };
            j += 1;
            if j == m {
                j = 0;
            }
            // diagonal from column j − 1 of the row before (index x + δ − 1);
            // insertion from column j (index x + δ)
            let pd = prev[po + x - 1];
            let pi = if ins_ok { prev[po + x] } else { NEG };
            let mut h = pd + sc;
            let mut ptr = dptr;
            if pi - gap > h {
                h = pi - gap;
                ptr = P_INS;
            }
            if left - gap > h {
                h = left - gap;
                ptr = P_DEL;
            }
            if h < floor || h <= NEG / 2 {
                h = NEG;
                ptr = P_NONE;
            }
            cur[o + x] = h;
            row[x] = ptr;
            left = h;
            if h > rmax {
                rmax = h;
                rx = x;
            }
        }
        base.push(b);
        if rmax == NEG {
            break;
        }
        if rmax > best {
            best = rmax;
            bi = i;
            bx = rx;
        }
        center = (b + rx + 1) % m;
        pbase = b;
        std::mem::swap(&mut prev, &mut cur);
        if i + 1 == n {
            break;
        }
    }
    if bi == usize::MAX {
        return (0, Vec::new());
    }
    let mut steps = Vec::new();
    let (mut i, mut x) = (bi, bx);
    loop {
        let b = base[i];
        let j = (b + x) % m;
        match tb[i * w + x] {
            P_START => {
                steps.push(Step::Diag(i as u32, j as u32));
                break;
            }
            P_DIAG => {
                steps.push(Step::Diag(i as u32, j as u32));
                let pb = base[i - 1];
                x = (j + m - 1 + m - pb) % m;
                i -= 1;
            }
            P_INS => {
                steps.push(Step::Ins(i as u32));
                let pb = base[i - 1];
                x = (j + m - pb) % m;
                i -= 1;
            }
            P_DEL => {
                steps.push(Step::Del(i as u32 + 1, j as u32));
                x -= 1;
            }
            _ => unreachable!("anchored traceback reached an empty cell"),
        }
    }
    steps.reverse();
    (best, steps)
}

/// Alignment of `text` to an endless tandem of `cons` through an anchor:
/// text[anchor] against cons[0], extended both ways by [`wrap_extend`].
/// Costs text × band instead of text × consensus. `None` when neither
/// direction scores.
fn wrap_anchored(text: &[u8], cons: &[u8], p: &ShortParams, anchor: usize) -> Option<LocalAln> {
    let m = cons.len();
    let half = half_band(m);
    if 2 * half + 1 >= m || anchor >= text.len() {
        return short::wrap_local(text, cons, p);
    }
    let (fs, fsteps) = wrap_extend(&text[anchor..], cons, p, half);
    let rt: Vec<u8> = text[..anchor].iter().rev().copied().collect();
    let rc: Vec<u8> = cons.iter().rev().copied().collect();
    let (bs, bsteps) = wrap_extend(&rt, &rc, p, half);
    if fs <= 0 && bs <= 0 {
        return None;
    }
    let a = anchor as u32;
    let mj = m as u32 - 1;
    let mut steps: Vec<Step> = Vec::with_capacity(fsteps.len() + bsteps.len());
    if bs > 0 {
        for st in bsteps.iter().rev() {
            steps.push(match *st {
                Step::Diag(i, j) => Step::Diag(a - 1 - i, mj - j),
                Step::Ins(i) => Step::Ins(a - 1 - i),
                Step::Del(i, j) => Step::Del(a - i, mj - j),
            });
        }
    }
    if fs > 0 {
        steps.extend(fsteps.iter().map(|st| match *st {
            Step::Diag(i, j) => Step::Diag(a + i, j),
            Step::Ins(i) => Step::Ins(a + i),
            Step::Del(i, j) => Step::Del(a + i, j),
        }));
    }
    let start = match steps.first() {
        Some(Step::Diag(i, _) | Step::Ins(i) | Step::Del(i, _)) => *i as usize,
        None => return None,
    };
    let end = steps.iter().rev().find_map(|st| match *st {
        Step::Diag(i, _) | Step::Ins(i) => Some(i),
        Step::Del(..) => None,
    })? as usize
        + 1;
    Some(LocalAln { score: fs.max(0) + bs.max(0), start, end, steps })
}

/// Local wraparound alignment of `text` to `cons` in windows of whole
/// copies when the text is too long for one traceback: (start, end,
/// copies, score) relative to the text plus `off`.
fn wrap_chain(text: &[u8], cons: &[u8], p: &ShortParams, off: usize) -> Option<(usize, usize, Vec<CopyStats>, i32)> {
    let m = cons.len();
    let win = (BUDGET / m).max(4 * m);
    if text.len() <= win {
        let a = short::wrap_local(text, cons, p)?;
        let copies = short::copies_of(text, cons, &a, off);
        return Some((off + a.start, off + a.end, copies, a.score));
    }
    let mut pos = 0usize;
    let mut copies: Vec<CopyStats> = Vec::new();
    loop {
        let end = (pos + win).min(text.len());
        let Some(a) = short::wrap_local(&text[pos..end], cons, p) else { break };
        let mut cs = short::copies_of(&text[pos..end], cons, &a, off + pos);
        let more = end < text.len() && a.end + m >= end - pos && cs.len() > 2;
        if more {
            cs.pop();
        }
        if !copies.is_empty() && cs.first().is_some_and(|c| c.start > copies[copies.len() - 1].end + m) {
            // a gap: keep the better side
            let a_sc: i32 = copies.iter().map(|c| c.score(p)).sum();
            let b_sc: i32 = cs.iter().map(|c| c.score(p)).sum();
            if b_sc > a_sc {
                copies = cs;
            }
            if !more {
                break;
            }
        } else {
            copies.extend(cs);
        }
        if !more {
            break;
        }
        pos = copies.last().map_or(end, |c| c.end - off);
    }
    if copies.is_empty() {
        return None;
    }
    let score = copies.iter().map(|c| c.score(p)).sum();
    Some((copies[0].start, copies[copies.len() - 1].end, copies, score))
}

/// Wraparound alignment of `text` to `cons`: banded and anchored at
/// `anchor` (where cons[0] is expected) for long consensuses, full local
/// DP otherwise.
fn align(text: &[u8], cons: &[u8], p: &ShortParams, anchor: usize) -> Option<LocalAln> {
    if cons.len() >= BANDED_FROM {
        wrap_anchored(text, cons, p, anchor)
    } else {
        short::wrap_local(text, cons, p)
    }
}

/// The final alignment of the whole array: anchored when banded and the
/// traceback fits, else full DP in windows ([`wrap_chain`]).
fn align_final(text: &[u8], cons: &[u8], p: &ShortParams, anchor: usize, off: usize) -> Option<(usize, usize, Vec<CopyStats>, i32)> {
    let m = cons.len();
    if m >= BANDED_FROM && text.len() * (2 * half_band(m) + 1) <= 4 * BUDGET {
        CELLS_FINAL.fetch_add((text.len() * (2 * half_band(m) + 1)) as u64, Relaxed);
        let a = wrap_anchored(text, cons, p, anchor)?;
        let copies = short::copies_of(text, cons, &a, off);
        return Some((off + a.start, off + a.end, copies, a.score));
    }
    CELLS_FINAL.fetch_add((text.len() * m) as u64, Relaxed);
    wrap_chain(text, cons, p, off)
}

/// Consensus and copies of the array a self-alignment implies.
fn refine(s: &[u8], sa: &SelfAln, p: &ShortParams, min_unit: usize) -> Option<ShortArray> {
    let per = sa.period;
    let margin = END_SLACK;
    let lenient = ShortParams { mismatch: short::POLISH_PENALTY, indel: short::POLISH_PENALTY, ..p.clone() };
    let ta = sa.start.saturating_sub(margin);
    let tb = (sa.end + margin).min(s.len());
    let text = &s[ta..tb];
    // seed: a copy from the middle (the first may carry flank)
    let ncop = (sa.end - sa.start) / per.max(1);
    let mid = (sa.start + per * (ncop.saturating_sub(1) / 2)).min(sa.end.saturating_sub(per));
    let mut cons: Vec<u8> = s[mid..(mid + per).min(s.len())].to_vec();
    // polish on at most 8 copies (and a budget's worth) around it
    let pw = (BUDGET / per).max(4 * per).min(8 * per + 64).min(text.len());
    let p0 = (mid - ta).saturating_sub(pw / 2).min(text.len() - pw);
    let ptext = &text[p0..p0 + pw];
    let pa = mid - ta - p0; // the seed copy's start in ptext
    let mut last = None;
    for _ in 0..4 {
        let cells = if cons.len() >= BANDED_FROM { 2 * half_band(cons.len()) + 1 } else { cons.len() };
        CELLS_POLISH.fetch_add((ptext.len() * cells) as u64, Relaxed);
        ROUNDS.fetch_add(1, Relaxed);
        let la = align(ptext, &cons, &lenient, pa)?;
        let nc = short::polish(ptext, &cons, &la);
        if nc == cons || nc.len() < 2 {
            last = Some(la);
            break;
        }
        cons = nc;
    }
    // the converged alignment is the final one when it saw all the text
    let reuse = last.filter(|_| pw == text.len() && FINAL_PENALTY == short::POLISH_PENALTY);
    let (mut st, mut en, mut copies, mut score) = match reuse {
        Some(la) => (ta + la.start, ta + la.end, short::copies_of(text, &cons, &la, ta), la.score),
        None => align_final(text, &cons, p, mid - ta, ta)?,
    };
    // a consensus of k units (k·q bp give or take an indel): seeded with
    // its first part, polished, and taken when it scores as well
    let tu = std::time::Instant::now();
    let mut best_adj = short::adjusted(score, cons.len(), p);
    // (start, end, copies, score, unit) of the best shorter unit
    type Unit = (usize, usize, Vec<CopyStats>, i32, Vec<u8>);
    let mut best: Option<Unit> = None;
    for unit in sub_units(&cons, min_unit) {
        N_UNITS.fetch_add(1, Relaxed);
        let mut u = unit;
        for _ in 0..3 {
            let Some(la) = align(ptext, &u, &lenient, pa) else { break };
            let nu = short::polish(ptext, &u, &la);
            if nu == u || nu.len() < 2 {
                break;
            }
            u = nu;
        }
        if let Some((s2, e2, c2, sc2)) = align_final(text, &u, p, mid - ta, ta) {
            let adj = short::adjusted(sc2, u.len(), p);
            if std::env::var_os("MMSAT_DEBUG").is_some() {
                eprintln!("diverged_unit\t{}\t{}\t{best_adj}\t{}\t{adj}\t{s2}-{e2}", cons.len(), score, u.len());
            }
            if adj >= best_adj {
                best_adj = adj;
                best = Some((s2, e2, c2, sc2, u));
            }
        }
    }
    T_UNITS.fetch_add(tu.elapsed().as_nanos() as u64, Relaxed);
    if let Some(b) = best {
        N_UNITS_WON.fetch_add(1, Relaxed);
        (st, en, copies, score, cons) = b;
    }
    Some(ShortArray { start: st, end: en, cons, copies, score })
}

/// Matches in the best alignment of `a` with `b` within 3 diagonals of
/// the main one (indels in a consensus shift its parts by a base or two).
fn banded_matches(a: &[u8], b: &[u8]) -> usize {
    const B: usize = 3;
    let (n, m) = (a.len(), b.len());
    // dp over (i, j) with |i − j| <= B: matches, maximised
    let w = 2 * B + 1;
    let mut prev = vec![0usize; w];
    let mut cur = vec![0usize; w];
    for i in 1..=n {
        for x in 0..w {
            let j = (i + x).wrapping_sub(B);
            cur[x] = 0;
            if j == 0 || j > m || j > i + B {
                continue;
            }
            // (i−1, j−1) is x in prev; (i−1, j) is x+1 in prev; (i, j−1) is x−1 in cur
            let mut v = prev[x] + (a[i - 1] == b[j - 1] && a[i - 1] < NB) as usize;
            if x + 1 < w {
                v = v.max(prev[x + 1]);
            }
            if x > 0 {
                v = v.max(cur[x - 1]);
            }
            cur[x] = v;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev.iter().copied().max().unwrap_or(0)
}

/// Units `cons` may be k copies of (k = 2..=6, units of at least
/// `min_unit` bp): for q = round(m / k), the first q bases, when cons and
/// cons shifted by q agree (allowing indels) at 65% of the positions or
/// more.
fn sub_units(cons: &[u8], min_unit: usize) -> Vec<Vec<u8>> {
    let m = cons.len();
    let mut out = Vec::new();
    for k in 2..=6usize {
        let q = (m + k / 2) / k;
        if q < min_unit.max(2) {
            break;
        }
        if 20 * banded_matches(&cons[..m - q], &cons[q..]) < 13 * (m - q) {
            continue;
        }
        out.push(cons[..q].to_vec());
    }
    out
}

/// Reported: copies and identity enough, and a score less a perfect first
/// copy (which a consensus voted from few copies matches for free) of
/// [`DivergedParams::min_score`].
fn passes(x: &ShortArray, sp: &ShortParams, p: &DivergedParams) -> bool {
    short::passes(x, sp) && short::adjusted(x.score, x.cons.len(), sp) >= p.min_score && identity(x) >= p.min_identity
}

fn identity(x: &ShortArray) -> f64 {
    let (mut m, mut t) = (0u64, 0u64);
    for c in &x.copies {
        m += c.matches as u64;
        t += (c.matches + c.mismatches + c.ins + c.dels) as u64;
    }
    if t == 0 { 0.0 } else { m as f64 / t as f64 }
}

/// Arrays whose seeds lie in `from..to`.
#[allow(clippy::too_many_arguments)]
fn chunk(s: &[u8], from: usize, to: usize, p: &DivergedParams, sp: &ShortParams, mask: &Mask, bins: &[(Vec<u32>, Vec<usize>); 2], debug: Option<usize>) -> Vec<ShortArray> {
    let t0 = std::time::Instant::now();
    let sd = seeds(s, from, to, p, mask);
    let mut cl = Vec::new();
    for (of, widths) in bins {
        clusters(&sd, of, widths, &mut cl);
    }
    T_SEED.fetch_add(t0.elapsed().as_nanos() as u64, Relaxed);
    N_CLUSTERS.fetch_add(cl.len() as u64, Relaxed);
    cl.sort_by(|a, b| b.n.cmp(&a.n).then(a.first.cmp(&b.first)));
    let mut done: Vec<(usize, usize)> = Vec::new(); // spans aligned, unsorted (few)
    let mut out = Vec::new();
    for c in &cl {
        let (ca, cb) = (c.first.saturating_sub(c.d + K), c.last + 1);
        let covered: usize = done.iter().map(|&(a, b)| b.min(cb).saturating_sub(a.max(ca))).sum();
        if 5 * covered >= 4 * (cb - ca) {
            continue;
        }
        let t1 = std::time::Instant::now();
        // a divisor is worth trying when the alignment spans 30% of its
        // offset (four copies of a unit seeded at three units)
        // the unmasked stretch around the seed: alignments stop at arrays
        // the satellite engine found
        let bounds = mask.gap(c.i, s.len());
        let sa = self_align(s, bounds, c.i, c.d)
            .map(|sa| if 10 * sa.span >= 3 * sa.period { best_offset(s, bounds, c.i, sa) } else { sa });
        T_SELF.fetch_add(t1.elapsed().as_nanos() as u64, Relaxed);
        N_SELF.fetch_add(1, Relaxed);
        let Some(sa) = sa else { continue };
        // periods below min_period are the short-period detector's
        let ok = sa.span as f64 >= MIN_SPAN * sa.period as f64 && sa.score >= MIN_SELF && sa.period >= p.min_period;
        if let Some(seq) = debug {
            eprintln!(
                "diverged_cand\t{seq}\t{}\t{}\t{}\t{}\t{}-{}\t{}\t{}\t{}",
                c.d, c.n, c.first, c.last, sa.start, sa.end, sa.period, sa.score, ok
            );
        }
        if !ok {
            continue;
        }
        done.push((sa.start, sa.end));
        let t2 = std::time::Instant::now();
        let rx = refine(s, &sa, sp, p.min_period);
        T_REFINE.fetch_add(t2.elapsed().as_nanos() as u64, Relaxed);
        N_REFINE.fetch_add(1, Relaxed);
        if let Some(x) = rx {
            let pass = passes(&x, sp, p);
            if let Some(seq) = debug {
                eprintln!(
                    "diverged_aln\t{seq}\t{}-{}\t{}\t{}\t{:.3}\t{}",
                    x.start,
                    x.end,
                    x.cons.len(),
                    x.score,
                    identity(&x),
                    pass
                );
            }
            if pass {
                done.push((x.start, x.end));
                out.push(x);
            }
        }
    }
    out
}

/// Diverged and short arrays of one sequence (codes), sorted by start,
/// outside the sorted, disjoint intervals `mask`; `seq` is its index. Runs
/// on rayon's current pool.
pub fn find(s: &[u8], seq: usize, p: &DivergedParams, mask: &[(usize, usize)]) -> Vec<Array> {
    let debug = std::env::var_os("MMSAT_DEBUG").is_some().then_some(seq);
    let timing = std::env::var_os("MMSAT_TIMING").is_some();
    let t0 = std::time::Instant::now();
    let sp = p.aln();
    let dmax = p.max_period.min(s.len() / 2);
    if dmax < p.min_period {
        return Vec::new();
    }
    let p = &DivergedParams { max_period: dmax, ..p.clone() };
    let bins = [binning(p.min_period, dmax, false), binning(p.min_period, dmax, true)];
    let mask = Mask { v: mask };
    let jobs: Vec<(usize, usize)> = (0..s.len()).step_by(p.chunk).map(|a| (a, (a + p.chunk).min(s.len()))).collect();
    let mut found: Vec<ShortArray> =
        jobs.par_iter().flat_map_iter(|&(a, b)| chunk(s, a, b, p, &sp, &mask, &bins, debug)).collect();
    let n_found = found.len();
    found.sort_by_key(|x| (x.start, x.end, x.cons.len()));
    found.dedup_by(|a, b| a.start == b.start && a.end == b.end && a.cons == b.cons);
    let out: Vec<Array> = short::resolve(found, &sp)
        .into_iter()
        .filter(|x| passes(x, &sp, p))
        .map(|x| short::to_array(x, seq, s, Detector::Diverged))
        .collect();
    if timing && seq == usize::MAX {
        eprintln!(
            "diverged_timing\tseq {seq}\t{} bp\t{:.2}s\t{n_found} arrays\t{} kept",
            s.len(),
            t0.elapsed().as_secs_f64(),
            out.len()
        );
    }
    out
}

/// Totals of the stage timers since the start (for MMSAT_TIMING).
pub fn timing_summary() -> String {
    let f = |a: &AtomicU64| a.load(Relaxed) as f64 / 1e9;
    format!(
        "diverged stages (thread-seconds): seeds+clusters {:.2}s ({} clusters), self-align {:.2}s ({} runs, {:.0}M cells), refine {:.2}s ({} runs, {} polish rounds, {:.0}M polish cells, {:.0}M final cells; shorter units {:.2}s, {} tried, {} won)",
        f(&T_SEED),
        N_CLUSTERS.load(Relaxed),
        f(&T_SELF),
        N_SELF.load(Relaxed),
        CELLS_SELF.load(Relaxed) as f64 / 1e6,
        f(&T_REFINE),
        N_REFINE.load(Relaxed),
        ROUNDS.load(Relaxed),
        CELLS_POLISH.load(Relaxed) as f64 / 1e6,
        CELLS_FINAL.load(Relaxed) as f64 / 1e6,
        f(&T_UNITS),
        N_UNITS.load(Relaxed),
        N_UNITS_WON.load(Relaxed)
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::encode;

    fn rng(x: &mut u64) -> u64 {
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        *x
    }

    fn random(n: usize, x: &mut u64) -> Vec<u8> {
        (0..n).map(|_| (rng(x) % 4) as u8).collect()
    }

    /// `copies` copies of a random unit of `per` bp, each with substitutions
    /// at `sub` and 1 bp indels at `indel` per thousand bases, in random
    /// flanks of 3 kb. Returns (sequence, array start, array end).
    fn plant(per: usize, copies: usize, sub: u64, indel: u64, seed: u64) -> (Vec<u8>, usize, usize) {
        let mut x = seed;
        let unit = random(per, &mut x);
        let mut s = random(3000, &mut x);
        let a = s.len();
        for _ in 0..copies {
            for &c in &unit {
                let r = rng(&mut x) % 1000;
                if r < sub {
                    s.push((c + 1 + (rng(&mut x) % 3) as u8) % 4);
                } else if r < sub + indel / 2 {
                } else if r < sub + indel {
                    s.push(c);
                    s.push((rng(&mut x) % 4) as u8);
                } else {
                    s.push(c);
                }
            }
        }
        let b = s.len();
        s.extend(random(3000, &mut x));
        (s, a, b)
    }

    fn found(got: &[Array], a: usize, b: usize, per: usize) -> bool {
        got.iter().any(|x| {
            let ov = x.end.min(b).saturating_sub(x.start.max(a));
            2 * ov >= b - a && (x.consensus.len() as f64 - per as f64).abs() <= 0.02 * per as f64 + 1.0
        })
    }

    #[test]
    fn binnings_cover_every_distance() {
        for stagger in [false, true] {
            let (of, w) = binning(20, 5000, stagger);
            assert!(of[..20].iter().all(|&b| b == u32::MAX));
            assert!(of[20..].iter().all(|&b| (b as usize) < w.len()));
            // bins are contiguous and as wide as said
            for (b, &wd) in w.iter().enumerate() {
                let n = of.iter().filter(|&&x| x as usize == b).count();
                assert!(n <= wd && n > 0, "bin {b}: {n} vs {wd}");
            }
        }
    }

    #[test]
    fn perfect_and_diverged_arrays() {
        let p = DivergedParams::default();
        // (period, copies, substitutions ‰, indels ‰)
        for (i, &(per, copies, sub, indel)) in
            [(100, 3, 0, 0), (171, 5, 120, 30), (300, 3, 160, 40), (1000, 3, 120, 30), (60, 10, 160, 40)].iter().enumerate()
        {
            let (s, a, b) = plant(per, copies, sub, indel, 11 + i as u64);
            let got = find(&s, 0, &p, &[]);
            assert!(found(&got, a, b, per), "period {per}: {:?}", got.iter().map(|x| (x.start, x.end, x.consensus.len())).collect::<Vec<_>>());
        }
    }

    #[test]
    fn random_sequence_is_quiet() {
        let mut x = 5u64;
        let s = random(400_000, &mut x);
        let got = find(&s, 0, &DivergedParams::default(), &[]);
        assert!(got.is_empty(), "{:?}", got.iter().map(|x| (x.start, x.end, x.consensus.len())).collect::<Vec<_>>());
    }

    #[test]
    fn masked_arrays_are_skipped() {
        let (s, a, b) = plant(200, 5, 0, 0, 3);
        let got = find(&s, 0, &DivergedParams::default(), &[(a, b)]);
        assert!(got.is_empty());
    }

    /// The banded, anchored alignment finds (nearly) the full DP's
    /// alignment on diverged long-unit arrays, with copies cut alike.
    #[test]
    fn anchored_alignment_agrees_with_full_dp() {
        let sp = DivergedParams::default().aln();
        for (t, &(per, copies, sub, indel)) in [(500usize, 4usize, 100u64, 30u64), (800, 3, 150, 40), (1200, 5, 60, 20), (3000, 3, 120, 30), (5000, 3, 100, 30)].iter().enumerate() {
            let (s, a, b) = plant(per, copies, sub, indel, 40 + t as u64);
            let text = &s[a - 8..b + 8];
            // consensus: the true unit is unknown here; use the second copy
            let mid = 8 + per;
            let cons = text[mid..mid + per].to_vec();
            let full = short::wrap_local(text, &cons, &sp).expect("full");
            let band = wrap_anchored(text, &cons, &sp, mid).expect("banded");
            assert!(band.score * 100 >= full.score * 97, "period {per}: banded {} vs full {}", band.score, full.score);
            assert!(band.start <= full.start + per / 20 && band.end + per / 20 >= full.end, "period {per}: {}-{} vs {}-{}", band.start, band.end, full.start, full.end);
            let cf = short::copies_of(text, &cons, &full, 0).len();
            let cb = short::copies_of(text, &cons, &band, 0).len();
            assert!(cf.abs_diff(cb) <= 1, "copies {cb} vs {cf}");
        }
    }

    #[test]
    fn extension_matches_both_ways() {
        let unit = encode(b"ACGTTGCAAGCTAGCTTACGGATCCAGT");
        let mut x = 9u64;
        let mut s = random(500, &mut x);
        let a = s.len();
        for _ in 0..4 {
            s.extend_from_slice(&unit);
        }
        let b = s.len();
        s.extend(random(500, &mut x));
        let sa = self_align(&s, (0, s.len()), a + 28 + 40, 28).expect("aligned");
        assert_eq!(sa.period, 28);
        assert!(sa.start <= a + 2 && sa.end + 2 >= b, "{sa:?} vs {a}-{b}");
    }
}
