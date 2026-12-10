//! Short-period arrays (microsatellites), periods 1 to [`ShortParams::max_period`].
//!
//! 1. **Filter.** The sequence is packed into bit planes, 64 bases a word.
//!    For each period p one XOR per plane marks the positions whose base
//!    equals the one p before. A 64-base window (at 32-base steps) is kept
//!    when it holds a run of [`RUN`] such matches (every perfect array that
//!    can reach TRF's score of 50 has one) or when [`DENSE`] of its 64
//!    positions match (diverged arrays). In random sequence a quarter of
//!    positions match by chance, so kept windows are rare.
//! 2. **Candidates.** Kept windows at one period are merged into intervals.
//!    An interval is dropped when a divisor of its period explains it as
//!    well (a (CA)n run also repeats at 4, 6, 8 ... bp).
//! 3. **Alignment.** A consensus is voted per phase over the interval's best
//!    run of matches, then the interval is aligned to an endless tandem of
//!    the consensus by local wraparound dynamic programming with TRF's
//!    scores (match +2, mismatch and indel −7). The consensus is polished
//!    from the alignment and the alignment redone until it stops changing;
//!    a consensus that is itself a tandem of a shorter unit is replaced by
//!    that unit. The alignment gives the array's ends, its copies and their
//!    matches, mismatches and indels.
//! 4. **Overlaps.** Arrays are kept best score first; a later one that
//!    overlaps a kept one loses the copies inside it.
//!
//! An array is reported when its score reaches [`ShortParams::min_score`]
//! and it holds at least [`ShortParams::min_copies`] copies.

use crate::array::{AlnStats, Array, Detector, MonomerCopy};
use crate::period::PeriodEst;
use crate::seq::NB;
use rayon::prelude::*;

/// Short-period detector settings. The defaults follow TRF's recommended
/// run (`2 7 7 80 10 50`).
#[derive(Clone, Debug)]
pub struct ShortParams {
    /// longest period looked for (bp, at most 62)
    pub max_period: usize,
    /// lowest alignment score reported
    pub min_score: i32,
    /// score of a match
    pub match_score: i32,
    /// penalty of a mismatch (positive)
    pub mismatch: i32,
    /// penalty of a 1 bp insertion or deletion (positive)
    pub indel: i32,
    /// fewest copies (aligned length / consensus length)
    pub min_copies: f64,
    /// bases per filter job
    pub chunk: usize,
}

impl Default for ShortParams {
    fn default() -> Self {
        Self { max_period: 50, min_score: 50, match_score: 2, mismatch: 7, indel: 7, min_copies: 1.9, chunk: 1 << 20 }
    }
}

/// Mismatch and indel penalty of the alignments a consensus is polished on
/// (match +2): copies 70% like the current consensus still score.
pub const POLISH_PENALTY: i32 = 3;

/// A window with a run of this many matches is kept.
pub const RUN: u32 = 10;
/// A 64-base window with this many matches is kept.
pub const DENSE: u32 = 28;

// ---------------------------------------------------------------- packing

/// Bit planes of 64 bases a word: low bit, high bit and "is ACGT".
pub(crate) struct Packed {
    lo: Vec<u64>,
    hi: Vec<u64>,
    ok: Vec<u64>,
}

#[cfg(target_arch = "x86_64")]
#[inline]
fn pack64(ch: &[u8]) -> (u64, u64, u64) {
    use std::arch::x86_64::*;
    debug_assert_eq!(ch.len(), 64);
    // SSE2 is part of x86_64: movemask takes bit 7 of each byte
    unsafe {
        let four = _mm_set1_epi8(NB as i8);
        let (mut l, mut h, mut o) = (0u64, 0u64, 0u64);
        for k in 0..4 {
            let v = _mm_loadu_si128(ch.as_ptr().add(16 * k) as *const __m128i);
            let lb = _mm_movemask_epi8(_mm_slli_epi16(v, 7)) as u32 as u64;
            let hb = _mm_movemask_epi8(_mm_slli_epi16(v, 6)) as u32 as u64;
            let ob = _mm_movemask_epi8(_mm_cmplt_epi8(v, four)) as u32 as u64;
            l |= lb << (16 * k);
            h |= hb << (16 * k);
            o |= ob << (16 * k);
        }
        (l, h, o)
    }
}

#[cfg(not(target_arch = "x86_64"))]
#[inline]
fn pack64(ch: &[u8]) -> (u64, u64, u64) {
    pack_scalar(ch)
}

#[inline]
fn pack_scalar(ch: &[u8]) -> (u64, u64, u64) {
    let (mut l, mut h, mut o) = (0u64, 0u64, 0u64);
    for (j, &c) in ch.iter().enumerate() {
        let v = (c < NB) as u64;
        l |= ((c & 1) as u64 & v) << j;
        h |= (((c >> 1) & 1) as u64 & v) << j;
        o |= v << j;
    }
    (l, h, o)
}

/// Packs `s` (codes); word `w` holds `s[64w..64w+64)`, bit j = base 64w+j.
pub(crate) fn pack(s: &[u8]) -> Packed {
    let nw = s.len().div_ceil(64);
    let mut p = Packed { lo: Vec::with_capacity(nw), hi: Vec::with_capacity(nw), ok: Vec::with_capacity(nw) };
    let mut it = s.chunks_exact(64);
    for ch in &mut it {
        let (l, h, o) = pack64(ch);
        p.lo.push(l);
        p.hi.push(h);
        p.ok.push(o);
    }
    let rest = it.remainder();
    if !rest.is_empty() {
        let (l, h, o) = pack_scalar(rest);
        p.lo.push(l);
        p.hi.push(h);
        p.ok.push(o);
    }
    p
}

// ---------------------------------------------------------------- filter

/// A stretch that repeats at distance `period`, from the filter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Cand {
    pub period: u32,
    pub start: usize,
    pub end: usize,
}

#[inline(always)]
fn shifted(x: &[u64], w: usize, p: u32) -> u64 {
    (x[w] << p) | (x[w - 1] >> (64 - p))
}

/// Positions where a run of at least [`RUN`] set bits starts (within `x`).
#[inline(always)]
fn runs(x: u64) -> u64 {
    let a1 = x & (x >> 1); // runs >= 2
    let a2 = a1 & (a1 >> 2); // >= 4
    let a3 = a2 & (a2 >> 4); // >= 8
    a3 & (a1 >> 8) // >= 10
}

/// Periods from this one up are also tested on the band p−1, p, p+1:
/// an indel in a copy moves its matches to the next diagonal for one period.
pub const BAND_FROM: usize = 8;
/// A 64-base window whose matches at p−1, p and p+1 add up to this many
/// (of 192; a quarter by chance) is kept.
pub const BAND_DENSE: u32 = 72;

/// Kept windows of one packed stretch, as candidate intervals per period.
/// `pk` word 0 is context only (positions `base - 64 ..base`).
fn filter_packed(pk: &Packed, base: usize, len: usize, max_p: usize, out: &mut Vec<Cand>) {
    let nw = pk.lo.len();
    let (lo, hi, ok) = (&pk.lo[..], &pk.hi[..], &pk.ok[..]);
    let end = base + len;
    // per period (index p, with p = max_p + 1 for the band): this word's
    // matches, the previous word's, and the open interval
    let np = max_p + 2;
    let mut m = vec![0u64; np];
    let mut prev_m = vec![0u64; np];
    let mut cur: Vec<Option<(usize, usize)>> = vec![None; np];
    let mut a_cnt = vec![0u32; np];
    let mut s_cnt = vec![0u32; np];
    for w in 1..nw {
        let (l0, h0, o0) = (lo[w], hi[w], ok[w]);
        for p in 1..np {
            let sh = p as u32;
            let mw = !((l0 ^ shifted(lo, w, sh)) | (h0 ^ shifted(hi, w, sh))) & o0 & shifted(ok, w, sh);
            let c0 = (mw as u32).count_ones();
            let c1 = ((mw >> 32) as u32).count_ones();
            a_cnt[p] = c0 + c1;
            s_cnt[p] = ((prev_m[p] >> 32) as u32).count_ones() + c0;
            m[p] = mw;
        }
        let wpos = base + (w - 1) * 64;
        for p in 1..=max_p {
            let ms = (m[p] << 32) | (prev_m[p] >> 32);
            let mut straddle = s_cnt[p] >= DENSE || runs(ms) != 0;
            let mut aligned = a_cnt[p] >= DENSE || runs(m[p]) != 0;
            if p >= BAND_FROM {
                straddle |= s_cnt[p - 1] + s_cnt[p] + s_cnt[p + 1] >= BAND_DENSE;
                aligned |= a_cnt[p - 1] + a_cnt[p] + a_cnt[p + 1] >= BAND_DENSE;
            }
            if !(straddle || aligned) {
                continue;
            }
            // (the straddling window of a sequence's first word starts at 0)
            let ws = if straddle { wpos.saturating_sub(32) } else { wpos };
            let we = (wpos + 64).min(end);
            cur[p] = match cur[p] {
                Some((s, e)) if ws <= e + 64 => Some((s, e.max(we))),
                Some((s, e)) => {
                    out.push(Cand { period: p as u32, start: s, end: e });
                    Some((ws, we))
                }
                None => Some((ws, we)),
            };
        }
        std::mem::swap(&mut m, &mut prev_m);
    }
    for (p, c) in cur.iter().enumerate() {
        if let Some((s, e)) = *c {
            out.push(Cand { period: p as u32, start: s, end: e });
        }
    }
}

/// Candidate intervals of a whole sequence, the chunks filtered on all
/// threads, merged per period across chunk boundaries.
pub(crate) fn candidates(s: &[u8], p: &ShortParams) -> Vec<Cand> {
    let max_p = p.max_period.clamp(1, 62);
    let chunk = (p.chunk / 64).max(16) * 64;
    let starts: Vec<usize> = (0..s.len()).step_by(chunk).collect();
    let mut all: Vec<Cand> = starts
        .par_iter()
        .flat_map_iter(|&cs| {
            let ce = (cs + chunk).min(s.len());
            // one word of context before the chunk (zeros at the sequence start)
            let pk = if cs == 0 {
                let mut pk = pack(&s[..ce]);
                pk.lo.insert(0, 0);
                pk.hi.insert(0, 0);
                pk.ok.insert(0, 0);
                pk
            } else {
                pack(&s[cs - 64..ce])
            };
            let mut out = Vec::new();
            filter_packed(&pk, cs, ce - cs, max_p, &mut out);
            out
        })
        .collect();
    all.sort_unstable_by_key(|c| (c.period, c.start));
    let mut merged: Vec<Cand> = Vec::with_capacity(all.len());
    for c in all {
        if let Some(l) = merged.last_mut()
            && l.period == c.period
            && c.start <= l.end + 64
        {
            l.end = l.end.max(c.end);
            continue;
        }
        merged.push(c);
    }
    merged
}

/// Score of a match in the self-alignment gate ([`self_score`]).
const SELF_MATCH: i32 = 2;
/// Penalty of a mismatch or a step between diagonals in the gate.
const SELF_MISS: i32 = 3;

/// Best local self-alignment of `s[a..b)` at offset `p`: each position is
/// compared with the one p (or, with `band` and from [`BAND_FROM`]/2 up,
/// p ± 1) before,
/// +2 for a match and −3 for a mismatch or a move between diagonals (an
/// indel in a copy). Returns (score, start, end) of the best segment.
///
/// When each copy is q like the consensus, neighbouring copies agree at
/// about q², and +2/−3 per comparison approximates TRF's per-base score
/// against the consensus (9q − 7): at q = 0.85 both are 0.65. So the score
/// plus the first copy estimates the alignment score before any alignment.
pub(crate) fn self_score(s: &[u8], a: usize, b: usize, p: usize, band: bool) -> (i32, usize, usize) {
    let (best, end) = self_fwd(s, a, b, p, band);
    if best <= 0 {
        return (0, a, a);
    }
    (best, self_start(s, a, end, p, band), end)
}

#[inline(always)]
fn hit(s: &[u8], i: usize, d: usize) -> i32 {
    let c = s[i];
    if c < NB && c == s[i - d] { SELF_MATCH } else { -SELF_MISS }
}

/// First diagonal offset compared: p − 1 with a band, else p.
#[inline(always)]
fn first(p: usize, band: bool) -> usize {
    if band && p >= BAND_FROM / 2 { p + 1 } else { p }
}

/// The best self-alignment score in `s[a..b)` and where it ends; scores
/// only, branch-free.
fn self_fwd(s: &[u8], a: usize, b: usize, p: usize, band: bool) -> (i32, usize) {
    let from = a + first(p, band);
    let (mut best, mut end) = (0i32, a);
    if b <= from {
        return (0, a);
    }
    if band && p >= BAND_FROM / 2 {
        let (mut s0, mut s1, mut s2) = (0i32, 0i32, 0i32); // diagonals p−1, p, p+1
        for i in from..b {
            let n0 = s0.max(s1 - SELF_MISS).max(0) + hit(s, i, p - 1);
            let n1 = s1.max(s0.max(s2) - SELF_MISS).max(0) + hit(s, i, p);
            let n2 = s2.max(s1 - SELF_MISS).max(0) + hit(s, i, p + 1);
            s0 = n0;
            s1 = n1;
            s2 = n2;
            let m = n0.max(n1).max(n2);
            if m > best {
                best = m;
                end = i + 1;
            }
        }
    } else {
        let mut r = 0i32;
        for i in from..b {
            r = r.max(0) + hit(s, i, p);
            if r > best {
                best = r;
                end = i + 1;
            }
        }
    }
    (best, end)
}

/// Start of a best self-alignment segment ending by `end`: the same
/// recurrence run from `end` back towards `a`.
fn self_start(s: &[u8], a: usize, end: usize, p: usize, band: bool) -> usize {
    let from = a + first(p, band);
    let (mut best, mut start) = (0i32, end);
    if band && p >= BAND_FROM / 2 {
        let (mut s0, mut s1, mut s2) = (0i32, 0i32, 0i32);
        for i in (from..end).rev() {
            let n0 = s0.max(s1 - SELF_MISS).max(0) + hit(s, i, p - 1);
            let n1 = s1.max(s0.max(s2) - SELF_MISS).max(0) + hit(s, i, p);
            let n2 = s2.max(s1 - SELF_MISS).max(0) + hit(s, i, p + 1);
            s0 = n0;
            s1 = n1;
            s2 = n2;
            let m = n0.max(n1).max(n2);
            if m > best {
                best = m;
                start = i;
            }
        }
    } else {
        let mut r = 0i32;
        for i in (from..end).rev() {
            r = r.max(0) + hit(s, i, p);
            if r > best {
                best = r;
                start = i;
            }
        }
    }
    start
}

/// Estimated alignment score of an array: the self-alignment score plus
/// the first copy (its matches at a typical 90% identity, less one penalty).
fn estimate(self_sc: i32, p: usize) -> i32 {
    self_sc + (16 * p as i32) / 10
}

/// Estimated alignment score less a perfect copy: [`adjusted`] before
/// aligning, for choosing between periods.
fn estimate_adj(self_sc: i32, p: usize) -> i32 {
    self_sc - (4 * p as i32) / 10
}

/// Lowest estimated score (`estimate`) for a candidate to be aligned
/// (the reporting threshold is 50; the slack covers estimation noise).
pub const MIN_ESTIMATE: i32 = 35;

/// Candidates worth aligning. A candidate needs an estimated score of
/// [`MIN_ESTIMATE`] over at least 0.9 periods beyond its first copy, and is
/// dropped when another period explains it as well:
/// - a divisor q of p whose interval covers at least half of it and whose
///   [`estimate_adj`] over it is at least as high ((CA)n also repeats at 4,
///   6, 8 ... bp);
/// - a period within 2 of p (indels move matches to p ± 1) whose interval
///   covers at least half of it and whose self-alignment scores higher
///   (ties to the shorter period).
fn prune(s: &[u8], cands: Vec<Cand>) -> Vec<Cand> {
    let maxp = cands.iter().map(|c| c.period).max().unwrap_or(0) as usize;
    let mut by_p: Vec<Vec<(usize, usize)>> = vec![Vec::new(); maxp + 3];
    for c in &cands {
        by_p[c.period as usize].push((c.start, c.end));
    }
    let covers = |q: usize, c: &Cand| -> bool {
        if q == 0 || q >= by_p.len() {
            return false;
        }
        let v = &by_p[q];
        let i = v.partition_point(|&(_, e)| e <= c.start);
        let mut cov = 0usize;
        for &(s0, e0) in &v[i..] {
            if s0 >= c.end {
                break;
            }
            cov += e0.min(c.end) - s0.max(c.start);
        }
        2 * cov >= c.end - c.start
    };
    cands
        .into_par_iter()
        .with_min_len(256)
        .filter_map(|c| {
            let p = c.period as usize;
            let b = c.end.min(s.len());
            let c = Cand { end: b, ..c };
            let (sc, r1) = self_fwd(s, c.start, b, p, true);
            if estimate(sc, p) < MIN_ESTIMATE {
                return None;
            }
            let r0 = self_start(s, c.start, r1, p, true);
            if 10 * (r1 - r0) < 9 * p {
                return None;
            }
            // periods compared on their own diagonal (a band would let p ± 1
            // borrow p's matches)
            let exact = self_fwd(s, c.start, b, p, false).0;
            let adj = estimate_adj(exact, p);
            for q in 1..p {
                if p.is_multiple_of(q) && covers(q, &c) && estimate_adj(self_fwd(s, c.start, b, q, false).0, q) >= adj {
                    return None;
                }
            }
            for q in p.saturating_sub(2).max(1)..=p + 2 {
                if q == p || !covers(q, &c) {
                    continue;
                }
                let qs = self_fwd(s, c.start, b, q, false).0;
                if qs > exact || (qs == exact && q < p) {
                    return None;
                }
            }
            Some(c)
        })
        .collect()
}

// ---------------------------------------------------------------- alignment

pub(crate) const P_NONE: u8 = 0;
pub(crate) const P_START: u8 = 1; // diagonal from nothing: the alignment starts here
pub(crate) const P_DIAG: u8 = 2;
pub(crate) const P_INS: u8 = 3; // text base not in the consensus
pub(crate) const P_DEL: u8 = 4; // consensus base not in the text

/// One alignment step: the text position (or the one before which a
/// deletion falls) and the consensus position.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Step {
    /// text i aligned to consensus j (match when equal)
    Diag(u32, u32),
    /// text i inserted
    Ins(u32),
    /// consensus j deleted before text i
    Del(u32, u32),
}

/// The best local alignment of a text to an endless tandem of a consensus.
#[derive(Clone, Debug)]
pub(crate) struct LocalAln {
    pub score: i32,
    /// text range aligned (half-open, relative to the text)
    pub start: usize,
    pub end: usize,
    pub(crate) steps: Vec<Step>,
}

/// Local wraparound alignment (TRF's scoring by default): any start and end
/// in the text, any phase of the consensus. O(|text|·|cons|) time and
/// traceback bytes. `None` when nothing scores above zero.
pub(crate) fn wrap_local(text: &[u8], cons: &[u8], p: &ShortParams) -> Option<LocalAln> {
    let m = cons.len();
    let n = text.len();
    if m == 0 || n == 0 {
        return None;
    }
    let (ms, mm, gap) = (p.match_score, p.mismatch, p.indel);
    // profile: score of base b against cons[j]
    let mut prof = vec![0i32; 5 * m];
    for b in 0..5u8 {
        for (j, &c) in cons.iter().enumerate() {
            prof[b as usize * m + j] = if b < NB && b == c { ms } else { -mm };
        }
    }
    let mut prev = vec![0i32; m];
    let mut cur = vec![0i32; m];
    let mut tb = vec![P_NONE; n * m];
    let (mut best, mut bi, mut bj) = (0i32, 0usize, 0usize);
    // one cell: the diagonal from `hp` (nothing when it is not positive),
    // an insertion from `up`, a deletion from `left`; local (floor 0)
    #[inline(always)]
    fn cell(hp: i32, up: i32, left: i32, sc: i32, gap: i32) -> (i32, u8) {
        let (mut h, mut ptr) = if hp > 0 { (hp + sc, P_DIAG) } else { (sc, P_START) };
        let ins = up - gap;
        if ins > h {
            h = ins;
            ptr = P_INS;
        }
        let del = left - gap;
        if del > h {
            h = del;
            ptr = P_DEL;
        }
        if h <= 0 { (0, P_NONE) } else { (h, ptr) }
    }
    for (i, &t) in text.iter().enumerate() {
        let pr = &prof[(t.min(NB) as usize) * m..][..m];
        let row = &mut tb[i * m..(i + 1) * m];
        // j = 0: the diagonal comes from the last consensus position; no
        // deletion yet (the wrapped ones follow)
        let (h0, p0) = cell(prev[m - 1], prev[0], i32::MIN / 2, pr[0], gap);
        cur[0] = h0;
        row[0] = p0;
        let mut left = h0;
        for (((c, r), w), &sc) in cur[1..].iter_mut().zip(row[1..].iter_mut()).zip(prev.windows(2)).zip(&pr[1..]) {
            let (h, ptr) = cell(w[0], w[1], left, sc, gap);
            *c = h;
            *r = ptr;
            left = h;
        }
        // deletions wrapping from the last consensus position to the first
        let mut j = 0;
        let mut from = cur[m - 1];
        loop {
            let del = from - gap;
            if del <= cur[j] || del <= 0 {
                break;
            }
            cur[j] = del;
            row[j] = P_DEL;
            from = del;
            j += 1;
            if j == m {
                break;
            }
        }
        let rmax = *cur.iter().max().expect("m > 0");
        if rmax > best {
            best = rmax;
            bi = i;
            bj = cur.iter().position(|&h| h == rmax).expect("present");
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    if best <= 0 {
        return None;
    }
    // traceback
    let mut steps = Vec::new();
    let (mut i, mut j) = (bi, bj);
    loop {
        match tb[i * m + j] {
            P_START => {
                steps.push(Step::Diag(i as u32, j as u32));
                break;
            }
            P_DIAG => {
                steps.push(Step::Diag(i as u32, j as u32));
                i -= 1;
                j = if j == 0 { m - 1 } else { j - 1 };
            }
            P_INS => {
                steps.push(Step::Ins(i as u32));
                i -= 1;
            }
            P_DEL => {
                steps.push(Step::Del(i as u32 + 1, j as u32));
                j = if j == 0 { m - 1 } else { j - 1 };
            }
            _ => unreachable!("traceback reached an empty cell"),
        }
    }
    steps.reverse();
    let start = match steps[0] {
        Step::Diag(i, _) => i as usize,
        _ => unreachable!("alignments start on a diagonal"),
    };
    Some(LocalAln { score: best, start, end: bi + 1, steps })
}

/// Consensus voted from an alignment: per consensus position the majority
/// base, dropped when most copies delete it; an insertion after a position
/// is added when most copies carry one.
pub(crate) fn polish(text: &[u8], cons: &[u8], a: &LocalAln) -> Vec<u8> {
    let m = cons.len();
    let mut counts = vec![[0u32; 4]; m];
    let mut dels = vec![0u32; m];
    let mut ins = vec![[0u32; 4]; m];
    let mut ins_n = vec![0u32; m];
    let mut last = None::<usize>;
    for st in &a.steps {
        match *st {
            Step::Diag(i, j) => {
                let b = text[i as usize];
                if b < NB {
                    counts[j as usize][b as usize] += 1;
                }
                last = Some(j as usize);
            }
            Step::Del(_, j) => {
                dels[j as usize] += 1;
                last = Some(j as usize);
            }
            Step::Ins(i) => {
                if let Some(j) = last {
                    let b = text[i as usize];
                    if b < NB {
                        ins[j][b as usize] += 1;
                    }
                    ins_n[j] += 1;
                }
            }
        }
    }
    let mut out = Vec::with_capacity(m + 2);
    for j in 0..m {
        let aligned: u32 = counts[j].iter().sum();
        let cov = aligned + dels[j];
        if 2 * dels[j] <= cov || cov == 0 {
            out.push(if aligned == 0 { cons[j] } else { argmax(&counts[j], cons[j]) });
        }
        if cov > 0 && 2 * ins_n[j] > cov {
            out.push(argmax(&ins[j], 0));
        }
    }
    if out.is_empty() { cons.to_vec() } else { out }
}

/// Index of the largest count; ties go to `pref` when it is among them,
/// else to the lowest index.
fn argmax(c: &[u32; 4], pref: u8) -> u8 {
    let mx = *c.iter().max().expect("four counts");
    if (pref as usize) < 4 && c[pref as usize] == mx {
        return pref;
    }
    c.iter().position(|&x| x == mx).expect("max present") as u8
}

/// Shorter units `cons` may be a tandem of, shortest first: each divisor q
/// whose copies in `cons` disagree at no more than 40% of positions, as the
/// majority of those copies.
pub(crate) fn shorter_units(cons: &[u8]) -> Vec<Vec<u8>> {
    let m = cons.len();
    (1..m)
        .filter(|&q| m.is_multiple_of(q))
        .filter(|&q| {
            let d = (0..m - q).filter(|&i| cons[i] != cons[i + q]).count();
            5 * d <= 2 * (m - q)
        })
        .map(|q| {
            let mut counts = vec![[0u32; 4]; q];
            for (i, &c) in cons.iter().enumerate() {
                if c < NB {
                    counts[i % q][c as usize] += 1;
                }
            }
            counts.iter().zip(cons).map(|(c, &f)| argmax(c, f)).collect()
        })
        .collect()
}

/// Score for choosing between periods: the alignment score less what a
/// perfect copy of the consensus would score. A long consensus voted from
/// two or three copies of a diverged short-period array memorises their
/// variants and outscores the true unit on the raw score; once the copy it
/// was taken from is discounted it no longer does.
pub(crate) fn adjusted(score: i32, m: usize, p: &ShortParams) -> i32 {
    score - p.match_score * m as i32
}

/// A short array before conversion: copies with their alignment counts.
#[derive(Clone, Debug)]
pub(crate) struct ShortArray {
    pub start: usize,
    pub end: usize,
    pub cons: Vec<u8>,
    pub copies: Vec<CopyStats>,
    pub score: i32,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct CopyStats {
    pub start: usize,
    pub end: usize,
    pub matches: u32,
    pub mismatches: u32,
    pub ins: u32,
    pub dels: u32,
}

impl CopyStats {
    pub(crate) fn score(&self, p: &ShortParams) -> i32 {
        p.match_score * self.matches as i32 - p.mismatch * self.mismatches as i32 - p.indel * (self.ins + self.dels) as i32
    }
}

/// Cuts an alignment into copies at each return to consensus position 0
/// (text offset `off` added to positions).
pub(crate) fn copies_of(text: &[u8], cons: &[u8], a: &LocalAln, off: usize) -> Vec<CopyStats> {
    let mut out: Vec<CopyStats> = Vec::new();
    let mut cur = CopyStats { start: off + a.start, end: off + a.start, ..Default::default() };
    let mut first = true;
    for st in &a.steps {
        let (j, ti) = match *st {
            Step::Diag(i, j) => (Some(j), i as usize),
            Step::Del(i, j) => (Some(j), i as usize),
            Step::Ins(i) => (None, i as usize),
        };
        if j == Some(0) && !first {
            cur.end = off + ti;
            out.push(cur);
            cur = CopyStats { start: off + ti, end: off + ti, ..Default::default() };
        }
        first = false;
        match *st {
            Step::Diag(i, j) => {
                let b = text[i as usize];
                if b < NB && b == cons[j as usize] {
                    cur.matches += 1;
                } else {
                    cur.mismatches += 1;
                }
            }
            Step::Del(..) => cur.dels += 1,
            Step::Ins(_) => cur.ins += 1,
        }
    }
    cur.end = off + a.end;
    out.push(cur);
    // a deletion at the very start of a copy can leave an empty one
    out.retain(|c| c.end > c.start || c.matches + c.mismatches + c.ins > 0);
    out
}

/// Best run of matches at distance `p` in `s[a..b)`: (start, end, score)
/// of the maximal segment with +1 per match and −`mis` per mismatch.
fn best_run(s: &[u8], a: usize, b: usize, p: usize, mis: i32) -> Option<(usize, usize, i32)> {
    let (mut best, mut bs, mut be) = (0i32, 0usize, 0usize);
    let (mut run, mut rs) = (0i32, a + p);
    for i in a + p..b {
        let x = if s[i] == s[i - p] && s[i] < NB { 1 } else { -mis };
        if run <= 0 {
            run = 0;
            rs = i;
        }
        run += x;
        if run > best {
            best = run;
            bs = rs;
            be = i + 1;
        }
    }
    (best > 0).then_some((bs, be, best))
}

/// Seed consensus: the majority base per phase over `s[r0 - p .. r1)`.
fn seed(s: &[u8], r0: usize, r1: usize, p: usize) -> Vec<u8> {
    let a = r0 - p;
    let mut counts = vec![[0u32; 4]; p];
    for (k, &c) in s[a..r1].iter().enumerate() {
        if c < NB {
            counts[k % p][c as usize] += 1;
        }
    }
    let first = &s[a..a + p];
    counts.iter().zip(first).map(|(c, &f)| argmax(c, f)).collect()
}

/// Aligns one candidate interval: seed, align, polish (at most four
/// rounds), shorter unit. Leftover stretches of the interval long enough
/// to hold an array are tried again, at most twice.
fn align_cand(s: &[u8], c: &Cand, p: &ShortParams, out: &mut Vec<ShortArray>, depth: usize) {
    let per = c.period as usize;
    let a = c.start;
    let b = c.end.min(s.len());
    if b < a + 2 * per {
        return;
    }
    let Some((r0, r1, _)) = best_run(s, a, b, per, 2).or_else(|| best_run(s, a, b, per, 1)) else { return };
    let mut cons = seed(s, r0, r1, per);
    // text: the interval with a margin of two periods
    let ta = a.saturating_sub(2 * per + 8);
    let tbnd = (b + 2 * per + 8).min(s.len());
    let text = &s[ta..tbnd];
    // polish on lenient alignments, which reach copies the current guess
    // fits poorly; the final alignment uses the reporting scores
    let lenient = ShortParams { mismatch: POLISH_PENALTY, indel: POLISH_PENALTY, ..p.clone() };
    for _ in 0..4 {
        let Some(la) = wrap_local(text, &cons, &lenient) else { return };
        let nc = polish(text, &cons, &la);
        if nc == cons {
            break;
        }
        cons = nc;
    }
    let Some(mut aln) = wrap_local(text, &cons, p) else { return };
    for short in shorter_units(&cons) {
        if let Some(na) = wrap_local(text, &short, p)
            && adjusted(na.score, short.len(), p) >= adjusted(aln.score, cons.len(), p)
        {
            cons = short;
            aln = na;
            break;
        }
    }
    let copies = copies_of(text, &cons, &aln, ta);
    let (st, en) = (ta + aln.start, ta + aln.end);
    out.push(ShortArray { start: st, end: en, cons, copies, score: aln.score });
    if depth < 2 {
        // what is left of the interval, if it could hold another array
        for (la, lb) in [(a, st), (en, b)] {
            if lb >= la + 2 * per + 8 {
                let (sc, r0, r1) = self_score(s, la, lb, per, true);
                if estimate(sc, per) >= MIN_ESTIMATE && 10 * (r1 - r0) >= 9 * per {
                    align_cand(s, &Cand { period: c.period, start: la, end: lb }, p, out, depth + 1);
                }
            }
        }
    }
}

pub(crate) fn passes(x: &ShortArray, p: &ShortParams) -> bool {
    let m = x.cons.len().max(1) as f64;
    x.score >= p.min_score && (x.end - x.start) as f64 / m >= p.min_copies
}

/// Best [`adjusted`] score first, ties to the shorter period; an array
/// overlapping one already kept loses its copies inside it and keeps its
/// best-scoring run of the rest.
pub(crate) fn resolve(mut v: Vec<ShortArray>, p: &ShortParams) -> Vec<ShortArray> {
    v.sort_by(|a, b| {
        adjusted(b.score, b.cons.len(), p)
            .cmp(&adjusted(a.score, a.cons.len(), p))
            .then(a.cons.len().cmp(&b.cons.len()))
            .then(a.start.cmp(&b.start))
    });
    let mut kept: Vec<ShortArray> = Vec::new();
    let mut occ: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    let hit = |occ: &std::collections::BTreeMap<usize, usize>, s: usize, e: usize| {
        occ.range(..e).next_back().is_some_and(|(_, &oe)| oe > s)
    };
    for x in v {
        if !hit(&occ, x.start, x.end) {
            occ.insert(x.start, x.end);
            kept.push(x);
            continue;
        }
        // the copies clear of kept arrays, in runs
        let mut runs: Vec<Vec<CopyStats>> = Vec::new();
        let mut cur = Vec::new();
        for c in &x.copies {
            if hit(&occ, c.start, c.end.max(c.start + 1)) {
                if !cur.is_empty() {
                    runs.push(std::mem::take(&mut cur));
                }
            } else {
                cur.push(*c);
            }
        }
        if !cur.is_empty() {
            runs.push(cur);
        }
        for r in runs {
            let scores: Vec<f64> = r.iter().map(|c| c.score(p) as f64).collect();
            for (i0, i1) in crate::segment::max_segments(&scores) {
                let cs = r[i0..i1].to_vec();
                let y = ShortArray {
                    start: cs[0].start,
                    end: cs[cs.len() - 1].end,
                    cons: x.cons.clone(),
                    score: cs.iter().map(|c| c.score(p)).sum(),
                    copies: cs,
                };
                if passes(&y, p) {
                    occ.insert(y.start, y.end);
                    kept.push(y);
                }
            }
        }
    }
    kept.sort_by_key(|x| x.start);
    kept
}

pub(crate) fn to_array(x: ShortArray, seq: usize, s: &[u8], detector: Detector) -> Array {
    let per = x.cons.len() as u32;
    let mut st = AlnStats::default();
    for c in &x.copies {
        st.matches += c.matches;
        st.mismatches += c.mismatches;
        st.insertions += c.ins;
        st.deletions += c.dels;
    }
    st.score = x.score;
    Array {
        seq,
        start: x.start,
        end: x.end,
        copies: x
            .copies
            .iter()
            .map(|c| MonomerCopy { start: c.start as u32, end: c.end as u32, cost: c.mismatches + c.ins + c.dels })
            .collect(),
        summary: None,
        consensus: x.cons,
        consensus_family: Vec::new(),
        hor_unit: None,
        period_est: PeriodEst { top: per, fund: per, mult: 1, top_count: 0, n: 0 },
        score: x.score as f64,
        family: usize::MAX,
        strand: true,
        hor: None,
        gc: crate::seq::gc(&s[x.start..x.end]),
        detector,
        stats: Some(st),
    }
}

/// Short-period arrays of one sequence (codes), sorted by start; `seq` is
/// its index. Runs on rayon's current pool.
pub fn find(s: &[u8], seq: usize, p: &ShortParams) -> Vec<Array> {
    let debug = std::env::var_os("MMSAT_DEBUG").is_some();
    let timing = std::env::var_os("MMSAT_TIMING").is_some();
    let t0 = std::time::Instant::now();
    let raw = candidates(s, p);
    let t1 = t0.elapsed().as_secs_f64();
    let n_raw = raw.len();
    let raw_dbg = if debug { raw.clone() } else { Vec::new() };
    let cands = prune(s, raw);
    let t2 = t0.elapsed().as_secs_f64();
    let raw = raw_dbg;
    if debug {
        for c in &raw {
            eprintln!("short_cand\t{seq}\t{}\t{}\t{}\t{}", c.period, c.start, c.end, cands.contains(c));
        }
    }
    let mut found: Vec<ShortArray> = cands
        .par_iter()
        .with_min_len(64)
        .flat_map_iter(|c| {
            let mut out = Vec::new();
            align_cand(s, c, p, &mut out, 0);
            if debug {
                for x in &out {
                    eprintln!(
                        "short_aln\t{seq}\t{}\t{}-{}\t{}-{}\t{}\t{}\t{}",
                        c.period,
                        c.start,
                        c.end,
                        x.start,
                        x.end,
                        crate::seq::decode(&x.cons),
                        x.score,
                        passes(x, p)
                    );
                }
            }
            out.into_iter().filter(|x| passes(x, p))
        })
        .collect();
    let t3 = t0.elapsed().as_secs_f64();
    let n_found = found.len();
    found.sort_by_key(|x| (x.start, x.end, x.cons.len()));
    found.dedup_by(|a, b| a.start == b.start && a.end == b.end && a.cons == b.cons);
    let out: Vec<Array> = resolve(found, p).into_iter().map(|x| to_array(x, seq, s, Detector::Short)).collect();
    if timing {
        eprintln!(
            "short_timing\tseq {seq}\t{} bp\tfilter {t1:.2}s ({n_raw} intervals)\tprune {:.2}s ({} kept)\talign {:.2}s ({n_found} arrays)\tresolve {:.2}s ({} kept)",
            s.len(),
            t2 - t1,
            cands.len(),
            t3 - t2,
            t0.elapsed().as_secs_f64() - t3,
            out.len()
        );
    }
    out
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

    #[test]
    fn pack_matches_scalar() {
        let mut x = 7u64;
        let mut s: Vec<u8> = (0..1000).map(|_| (rng(&mut x) % 5) as u8).collect();
        s[3] = NB;
        let pk = pack(&s);
        for (w, ch) in s.chunks(64).enumerate() {
            assert_eq!((pk.lo[w], pk.hi[w], pk.ok[w]), pack_scalar(ch), "word {w}");
        }
    }

    #[test]
    fn runs_detects_ten() {
        assert_eq!(runs(0b11_1111_1111), 1);
        assert_eq!(runs(0b1_1111_1111), 0);
        assert_ne!(runs(0x3ff << 40), 0);
    }

    /// Smith-Waterman against the consensus repeated enough times: the
    /// wraparound score must equal it.
    fn sw_reference(text: &[u8], cons: &[u8], p: &ShortParams) -> i32 {
        let reps = text.len() / cons.len() + 3;
        let r: Vec<u8> = cons.iter().copied().cycle().take(reps * cons.len()).collect();
        let (n, m) = (text.len(), r.len());
        let mut h = vec![vec![0i32; m + 1]; n + 1];
        let mut best = 0;
        for i in 1..=n {
            for j in 1..=m {
                let s = if text[i - 1] < NB && text[i - 1] == r[j - 1] { p.match_score } else { -p.mismatch };
                let v = (h[i - 1][j - 1] + s).max(h[i - 1][j] - p.indel).max(h[i][j - 1] - p.indel).max(0);
                h[i][j] = v;
                best = best.max(v);
            }
        }
        best
    }

    #[test]
    fn wrap_local_equals_smith_waterman() {
        let p = ShortParams::default();
        let mut x = 99u64;
        for trial in 0..300 {
            let m = 1 + (rng(&mut x) % 12) as usize;
            let cons = random(m, &mut x);
            // a mutated tandem in random flanks
            let mut text = random((rng(&mut x) % 20) as usize, &mut x);
            for _ in 0..(rng(&mut x) % 8) {
                for &c in &cons {
                    match rng(&mut x) % 12 {
                        0 => {}
                        1 => text.push((rng(&mut x) % 4) as u8),
                        2 => {
                            text.push(c);
                            text.push((rng(&mut x) % 4) as u8)
                        }
                        _ => text.push(c),
                    }
                }
            }
            text.extend(random((rng(&mut x) % 20) as usize, &mut x));
            let got = wrap_local(&text, &cons, &p).map_or(0, |a| a.score);
            assert_eq!(got, sw_reference(&text, &cons, &p), "trial {trial} cons {cons:?} text {text:?}");
            if let Some(a) = wrap_local(&text, &cons, &p) {
                // the steps replay to the score
                let cs = copies_of(&text, &cons, &a, 0);
                let sc: i32 = cs.iter().map(|c| c.score(&p)).sum();
                assert_eq!(sc, a.score, "trial {trial}");
                assert_eq!(cs[0].start, a.start);
                assert_eq!(cs[cs.len() - 1].end, a.end);
            }
        }
    }

    fn plant(unit: &[u8], len: usize, flank: usize, seed: u64) -> (Vec<u8>, usize, usize) {
        let mut x = seed;
        let mut s = random(flank, &mut x);
        let a = s.len();
        let u = encode(unit);
        s.extend(u.iter().copied().cycle().take(len));
        let b = s.len();
        s.extend(random(flank, &mut x));
        (s, a, b)
    }

    #[test]
    fn finds_perfect_microsatellites() {
        let p = ShortParams::default();
        for (unit, len) in [(&b"A"[..], 30), (b"CA", 30), (b"CAG", 40), (b"AATGG", 60), (b"TTAGGG", 120), (b"ACGTTGCAAGCTAGCTTACGGT", 70)] {
            let (s, a, b) = plant(unit, len, 3000, 12345 + len as u64);
            let got = find(&s, 0, &p);
            let hit = got.iter().find(|x| x.start < b && x.end > a).unwrap_or_else(|| panic!("{unit:?} not found: {got:?}"));
            assert_eq!(hit.consensus.len(), unit.len(), "{unit:?}");
            assert!(hit.start <= a + 1 && hit.end + 1 >= b, "{unit:?}: {}-{} vs {a}-{b}", hit.start, hit.end);
            assert_eq!(hit.stats.unwrap().score, 2 * (hit.end - hit.start) as i32);
        }
    }

    #[test]
    fn random_sequence_is_quiet() {
        let p = ShortParams::default();
        let mut x = 4242u64;
        let s = random(200_000, &mut x);
        let got = find(&s, 0, &p);
        // chance arrays scoring 50 are rare in 200 kb of uniform sequence
        assert!(got.len() <= 3, "{} arrays: {:?}", got.len(), got.iter().map(|a| (a.start, a.end, a.consensus.len())).collect::<Vec<_>>());
    }

    #[test]
    fn shortest_unit_wins() {
        let p = ShortParams::default();
        let (s, a, b) = plant(b"CA", 200, 2000, 5);
        let got = find(&s, 0, &p);
        let inside: Vec<_> = got.iter().filter(|x| x.start < b && x.end > a).collect();
        assert_eq!(inside.len(), 1, "{inside:?}");
        assert_eq!(inside[0].consensus.len(), 2);
        // (CAGA)n is not (CA)n
        let (s, a, b) = plant(b"CAGA", 200, 2000, 6);
        let got = find(&s, 0, &p);
        let inside: Vec<_> = got.iter().filter(|x| x.start < b && x.end > a).collect();
        assert_eq!(inside.len(), 1);
        assert_eq!(inside[0].consensus.len(), 4);
    }

    /// Copies of `unit` with substitutions at `sub` and 1 bp indels at
    /// `indel` per base (seeded), `len` bp long, in random flanks.
    fn plant_diverged(unit: &[u8], len: usize, sub: u64, indel: u64, seed: u64) -> (Vec<u8>, usize, usize) {
        let mut x = seed;
        let mut s = random(2000, &mut x);
        let a = s.len();
        let u = encode(unit);
        let mut arr = Vec::new();
        while arr.len() < len {
            for &c in &u {
                let r = rng(&mut x) % 1000;
                if r < sub {
                    arr.push((c + 1 + (rng(&mut x) % 3) as u8) % 4);
                } else if r < sub + indel / 2 {
                } else if r < sub + indel {
                    arr.push(c);
                    arr.push((rng(&mut x) % 4) as u8);
                } else {
                    arr.push(c);
                }
            }
        }
        arr.truncate(len);
        s.extend(arr);
        let b = s.len();
        s.extend(random(2000, &mut x));
        (s, a, b)
    }

    fn calls_in(got: &[Array], a: usize, b: usize) -> Vec<(usize, usize, usize)> {
        got.iter().filter(|x| x.start < b && x.end > a).map(|x| (x.start, x.end, x.consensus.len())).collect()
    }

    /// MS-02: the straddling window of a sequence's first word started 32 bp
    /// before position 0 (overflow in debug, a wrapped interval in release).
    #[test]
    fn ms02_array_at_sequence_start() {
        let mut s = encode(&b"CA".repeat(30));
        let mut x = 3u64;
        s.extend(random(3000, &mut x));
        let got = find(&s, 0, &ShortParams::default());
        assert_eq!(calls_in(&got, 0, 60), vec![(0, 60, 2)]);
    }

    /// MS-03: a diverged (CA)n with few copies of a long unit was reported
    /// at a long period (15 to 44 bp): a consensus voted from two or three
    /// copies memorises their variants. Periods are now chosen on the
    /// adjusted score.
    #[test]
    fn ms03_diverged_dinucleotide_keeps_its_period() {
        for seed in 1..=12u64 {
            let (s, a, b) = plant_diverged(b"CA", 80, 80, 20, seed);
            let got = find(&s, 0, &ShortParams::default());
            for (st, en, m) in calls_in(&got, a, b) {
                if 2 * (en.min(b) - st.max(a)) >= b - a {
                    assert_eq!(m, 2, "seed {seed}: {:?}", calls_in(&got, a, b));
                }
            }
        }
    }

    /// MS-04: (AAATTT)n was pruned in favour of period 1 (its unit matches
    /// itself one base on at 4 of 6 positions), and then lost.
    #[test]
    fn ms04_unit_with_homopolymer_runs() {
        let (s, a, b) = plant(b"AAATTT", 60, 3000, 77);
        let got = find(&s, 0, &ShortParams::default());
        let c = calls_in(&got, a, b);
        assert!(c.iter().any(|&(st, en, m)| m == 6 && st <= a + 1 && en + 1 >= b), "{c:?}");
    }

    /// MS-05: a perfect 16 bp unit × 2.5 lost to period 15, whose band
    /// (14, 15, 16) holds the true diagonal; periods are now compared on
    /// their own diagonal.
    #[test]
    fn ms05_band_does_not_steal_the_period() {
        let (s, a, b) = plant(b"ACGTTGCAAGCTAGCT", 40, 3000, 21);
        let got = find(&s, 0, &ShortParams::default());
        let c = calls_in(&got, a, b);
        // the flank may continue the repeat by chance for a base or two
        assert!(c.len() == 1 && c[0].2 == 16 && c[0].0 <= a && c[0].1 >= b && c[0].0 + 4 >= a, "{c:?}");
    }

    #[test]
    fn n_runs_break_arrays() {
        let p = ShortParams::default();
        let mut s = encode(&b"CA".repeat(40));
        s.extend(vec![NB; 100]);
        s.extend(encode(&b"CA".repeat(40)));
        let got = find(&s, 0, &p);
        assert_eq!(got.len(), 2, "{got:?}");
        assert!(got.iter().all(|a| !s[a.start..a.end].contains(&NB)));
    }
}
