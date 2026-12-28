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
    // (period, start) is unique (a chunk's intervals of one period start one
    // after another, and chunks do not share window starts), so the order
    // is the same however it is sorted
    all.par_sort_unstable_by_key(|c| (c.period, c.start));
    debug_assert!(all.windows(2).all(|w| (w[0].period, w[0].start) < (w[1].period, w[1].start)));
    all.dedup_by(|c, l| {
        let join = l.period == c.period && c.start <= l.end + 64;
        if join {
            l.end = l.end.max(c.end);
        }
        join
    });
    all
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
    std::hint::select_unpredictable((c < NB) & (c == s[i - d]), SELF_MATCH, -SELF_MISS)
}

/// First diagonal offset compared: p − 1 with a band, else p.
#[inline(always)]
fn first(p: usize, band: bool) -> usize {
    if band && p >= BAND_FROM / 2 { p + 1 } else { p }
}

/// The bases `s[i]` for i in `from..to` with their partners at p − 1, p
/// and p + 1 back, a base that is not ACGT as 255 (it matches nothing).
/// `from` is at least p + 1.
#[inline(always)]
fn band_bases(s: &[u8], from: usize, to: usize, p: usize) -> impl DoubleEndedIterator<Item = [u8; 4]> + ExactSizeIterator {
    let x = &s[from..to];
    let (d0, d1, d2) = (&s[from - (p - 1)..to - (p - 1)], &s[from - p..to - p], &s[from - p - 1..to - p - 1]);
    x.iter().zip(d0).zip(d1).zip(d2).map(|(((&c, &e0), &e1), &e2)| [if c < NB { c } else { 255 }, e0, e1, e2])
}

/// max(a, b) as a conditional move. The self-alignment scans hover around
/// zero outside repeats, so a branch here mispredicts about half the time;
/// left alone, LLVM turns these maxima into branches (they are on the
/// loop's dependency chain).
#[inline(always)]
fn cmax(a: i32, b: i32) -> i32 {
    std::hint::select_unpredictable(a >= b, a, b)
}

/// max(x, 0) without a branch: x less its negative part (x >> 31 is all
/// ones when x < 0); written so that LLVM does not see a maximum.
#[inline(always)]
fn pos(x: i32) -> i32 {
    x - (x & (x >> 31))
}

/// One step of the banded self-alignment: diagonals p − 1, p and p + 1
/// in `st`, a move between neighbours costing a mismatch; returns the
/// best of the three.
#[inline(always)]
fn band_step(st: &mut [i32; 3], [c, e0, e1, e2]: [u8; 4]) -> i32 {
    let sc = |e: u8| std::hint::select_unpredictable(c == e, SELF_MATCH, -SELF_MISS);
    let [s0, s1, s2] = *st;
    let n0 = pos(cmax(s0, s1 - SELF_MISS)) + sc(e0);
    let n1 = pos(cmax(s1, cmax(s0, s2) - SELF_MISS)) + sc(e1);
    let n2 = pos(cmax(s2, s1 - SELF_MISS)) + sc(e2);
    *st = [n0, n1, n2];
    cmax(cmax(n0, n1), n2)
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
        let (mut st, mut k_best) = ([0i32; 3], usize::MAX);
        for (k, x) in band_bases(s, from, b, p).enumerate() {
            let m = band_step(&mut st, x);
            let better = m > best;
            best = std::hint::select_unpredictable(better, m, best);
            k_best = std::hint::select_unpredictable(better, k, k_best);
        }
        if k_best != usize::MAX {
            end = from + k_best + 1;
        }
    } else {
        let mut r = 0i32;
        for (i, (&c, &e)) in (from..b).zip(s[from..b].iter().zip(&s[from - p..b - p])) {
            r = pos(r) + std::hint::select_unpredictable((c < NB) & (c == e), SELF_MATCH, -SELF_MISS);
            let better = r > best;
            best = std::hint::select_unpredictable(better, r, best);
            end = std::hint::select_unpredictable(better, i + 1, end);
        }
    }
    (best, end)
}

/// [`self_fwd`]'s score without the band (where it ends not wanted), with
/// AVX2 where there is sequence enough ([`self_best_avx2`]).
fn self_best(s: &[u8], a: usize, b: usize, p: usize) -> i32 {
    #[cfg(target_arch = "x86_64")]
    if b >= a + p + 32 && b - a < 1 << 26 && std::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU has AVX2; a + p ≥ p and b ≤ |s| as self_fwd needs
        return unsafe { self_best_avx2(s, a + first(p, false), b, p) };
    }
    self_fwd(s, a, b, p, false).0
}

/// [`self_fwd`]'s score without the band, eight positions at a time: the
/// recurrence r = max(r, 0) + score is the running sum of the scores less
/// its lowest value before (or 0, the sum before `from`). In a block of 8,
/// with x the running sums from the block's start, r = x − min(lowest x
/// before in the block, d), where d is the lowest sum before the block less
/// the sum at its start; d is all that passes from block to block (d' =
/// min(d, lowest x) − last x), so the blocks hardly wait on each other.
///
/// # Safety
/// The CPU must have AVX2; p ≤ `from` ≤ `b` ≤ |s|.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn self_best_avx2(s: &[u8], from: usize, b: usize, p: usize) -> i32 {
    use std::arch::x86_64::*;
    assert!(p <= from && from <= b && b <= s.len());
    let (vmatch, vmiss, nb) = (_mm256_set1_epi32(SELF_MATCH), _mm256_set1_epi32(-SELF_MISS), _mm256_set1_epi32(NB as i32));
    // above any running sum (at most 3 a base, and under 2^26 bases)
    let high = _mm256_set1_epi32(1 << 30);
    let lane7 = _mm256_set1_epi32(7);
    let (mut d, mut best) = (_mm256_setzero_si256(), _mm256_setzero_si256());
    let mut i = from;
    while i + 8 <= b {
        // SAFETY: bytes i − p .. i + 8 are within s
        let (c, e) = unsafe { (_mm256_cvtepu8_epi32(_mm_loadl_epi64(s.as_ptr().add(i) as *const __m128i)), _mm256_cvtepu8_epi32(_mm_loadl_epi64(s.as_ptr().add(i - p) as *const __m128i))) };
        let sc = _mm256_blendv_epi8(vmiss, vmatch, _mm256_and_si256(_mm256_cmpeq_epi32(c, e), _mm256_cmpgt_epi32(nb, c)));
        // running sums: within each half, then the low half's total into
        // the high half
        let x = _mm256_add_epi32(sc, _mm256_slli_si256::<4>(sc));
        let x = _mm256_add_epi32(x, _mm256_slli_si256::<8>(x));
        let t = _mm256_shuffle_epi32::<0xFF>(x);
        let x = _mm256_add_epi32(x, _mm256_permute2x128_si256::<0x08>(t, t));
        // the lowest running sum before each lane in the block: within each
        // half, then the low half's lowest into the high half
        let y = _mm256_alignr_epi8::<12>(x, high);
        let y = _mm256_min_epi32(y, _mm256_alignr_epi8::<12>(y, high));
        let y = _mm256_min_epi32(y, _mm256_alignr_epi8::<8>(y, high));
        let incl = _mm256_min_epi32(y, x);
        let t = _mm256_shuffle_epi32::<0xFF>(incl);
        let y = _mm256_min_epi32(y, _mm256_blend_epi32::<0x0F>(_mm256_permute2x128_si256::<0x08>(t, t), high));
        best = _mm256_max_epi32(best, _mm256_sub_epi32(x, _mm256_min_epi32(y, d)));
        d = _mm256_sub_epi32(_mm256_min_epi32(d, _mm256_permutevar8x32_epi32(_mm256_min_epi32(y, x), lane7)), _mm256_permutevar8x32_epi32(x, lane7));
        i += 8;
    }
    let m = _mm256_max_epi32(best, _mm256_permute2x128_si256::<1>(best, best));
    let m = _mm256_max_epi32(m, _mm256_shuffle_epi32::<0b0100_1110>(m));
    let m = _mm256_max_epi32(m, _mm256_shuffle_epi32::<0b1011_0001>(m));
    // the rest one by one: running sum from 0 here, lowest before at d
    let (mut best, mut low, mut sum) = (_mm256_cvtsi256_si32(m), _mm256_cvtsi256_si32(d), 0i32);
    for i in i..b {
        sum += hit(s, i, p);
        best = best.max(sum - low);
        low = low.min(sum);
    }
    best
}

/// Start of a best self-alignment segment ending by `end`: the same
/// recurrence run from `end` back towards `a`.
fn self_start(s: &[u8], a: usize, end: usize, p: usize, band: bool) -> usize {
    let from = a + first(p, band);
    let (mut best, mut start) = (0i32, end);
    if band && p >= BAND_FROM / 2 {
        if end <= from {
            return start;
        }
        let (mut st, mut k_best) = ([0i32; 3], None);
        for (k, x) in band_bases(s, from, end, p).enumerate().rev() {
            let m = band_step(&mut st, x);
            let better = m > best;
            best = std::hint::select_unpredictable(better, m, best);
            k_best = std::hint::select_unpredictable(better, Some(k), k_best);
        }
        if let Some(k) = k_best {
            start = from + k;
        }
    } else {
        let mut r = 0i32;
        for i in (from..end).rev() {
            r = pos(r) + hit(s, i, p);
            let better = r > best;
            best = std::hint::select_unpredictable(better, r, best);
            start = std::hint::select_unpredictable(better, i, start);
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

/// What [`worth_aligning`] asks of a stretch starting at a, at period p:
/// the scan starts at `from`; a best of `enough` passes at once; otherwise
/// the best needs `need_est` (an [`estimate`] of [`MIN_ESTIMATE`]) and its
/// segment at least `span` bases (0.9 periods).
#[derive(Clone, Copy)]
struct Gate {
    from: usize,
    need_est: i32,
    enough: i32,
    span: usize,
}

impl Gate {
    fn new(a: usize, p: usize) -> Self {
        let need_est = MIN_ESTIMATE - estimate(0, p);
        let span = (9 * p).div_ceil(10);
        let need_len = SELF_MATCH * span as i32;
        Gate { from: a + first(p, true), need_est, enough: need_est.max(need_len), span }
    }

    /// The decision once the scan has reached the end with its best below
    /// `enough`: `best` first reached at `end` (the position after it).
    fn decide(&self, s: &[u8], p: usize, best: i32, end: usize) -> bool {
        best > 0 && best >= self.need_est && spans_enough(s, self.from, end, p, best, self.span)
    }
}

/// Whether the best segment ending at `r1` (score `best` > 0, first reached
/// there by the forward scan from `from`) starts at least `span` bases
/// before r1, where [`self_start`] puts it: at the latest position whose
/// backward scan from r1 reaches `best`. So only the last span − 1
/// positions are scanned back: the start is early enough when none of them
/// reaches `best`.
fn spans_enough(s: &[u8], from: usize, r1: usize, p: usize, best: i32, span: usize) -> bool {
    if r1 < from + span {
        return false;
    }
    let lo = r1 + 1 - span;
    if p >= BAND_FROM / 2 {
        let mut st = [0i32; 3];
        band_bases(s, lo, r1, p).rev().all(|x| band_step(&mut st, x) < best)
    } else {
        let mut r = 0i32;
        (lo..r1).rev().all(|i| {
            r = pos(r) + hit(s, i, p);
            r < best
        })
    }
}

/// Whether `s[a..b)` holds a banded self-alignment (`self_score`) at
/// period p with an [`estimate`] of at least [`MIN_ESTIMATE`] spanning at
/// least 0.9 periods (from [`BAND_FROM`]/2 up; below, on one diagonal).
/// [`band_bound`] first rules out most stretches that cannot pass. A
/// segment scoring sc spans at least sc / 2 bases (no base scores more than
/// 2), so the scan stops as soon as its best score settles both; only
/// weaker stretches are scanned to the end, and their best segment's start
/// checked ([`spans_enough`]).
fn worth_aligning(s: &[u8], a: usize, b: usize, p: usize) -> bool {
    let g = Gate::new(a, p);
    if b <= g.from {
        return false;
    }
    let (mut best, mut end) = (0i32, a);
    if p >= BAND_FROM / 2 {
        if !band_bound(s, g.from, b, p, g.need_est.max(1), g.span) {
            return false;
        }
        let mut st = [0i32; 3];
        for (i, x) in (g.from..b).zip(band_bases(s, g.from, b, p)) {
            let m = band_step(&mut st, x);
            let better = m > best;
            best = std::hint::select_unpredictable(better, m, best);
            end = std::hint::select_unpredictable(better, i + 1, end);
            if best >= g.enough {
                return true;
            }
        }
    } else {
        let mut r = 0i32;
        for (i, (&c, &e)) in (g.from..b).zip(s[g.from..b].iter().zip(&s[g.from - p..b - p])) {
            r = pos(r) + std::hint::select_unpredictable((c < NB) & (c == e), SELF_MATCH, -SELF_MISS);
            let better = r > best;
            best = std::hint::select_unpredictable(better, r, best);
            end = std::hint::select_unpredictable(better, i + 1, end);
            if best >= g.enough {
                return true;
            }
        }
    }
    g.decide(s, p, best, end)
}

/// Whether the banded self-alignment of `s[from..b)` at period p can have
/// a segment scoring at least `need` (> 0) over at least `span` bases: a
/// cheap bound, false only when it cannot.
///
/// No base adds more than u = +2 when it matches its partner on any of the
/// three diagonals, else −3, so the band's best score ending at each base
/// is at most R = max(R before, 0) + u. Where R ≤ 0 every path ending there
/// scores ≤ 0, so a best segment (the latest-starting one, as
/// `self_start` finds) lies within one run of positive R, whose maximum
/// bounds its score and whose length its span.
fn band_bound(s: &[u8], from: usize, b: usize, p: usize, need: i32, span: usize) -> bool {
    let (mut r, mut run_start, mut run_max) = (0i32, 0usize, 0i32);
    for (k, [c, e0, e1, e2]) in band_bases(s, from, b, p).enumerate() {
        let u = std::hint::select_unpredictable((c == e0) | (c == e1) | (c == e2), SELF_MATCH, -SELF_MISS);
        let restart = r <= 0;
        run_start = std::hint::select_unpredictable(restart, k, run_start);
        run_max = std::hint::select_unpredictable(restart, 0, run_max);
        r = pos(r) + u;
        run_max = cmax(run_max, r);
        // one flag, so the three tests are not three branches
        let ok = u8::from(r > 0) & u8::from(run_max >= need) & u8::from(k + 1 - run_start >= span);
        if ok != 0 {
            return true;
        }
    }
    false
}

/// Candidates handed to [`worth_many`] at once by [`prune`].
const PRUNE_CHUNK: usize = 4096;

/// [`worth_aligning`] of every candidate (ends within `s`), appended to
/// `out`: on the AVX2 kernel ([`worth_avx2`]) in runs of candidates within
/// [`RUN_SPAN`] bases, else one at a time.
fn worth_many(s: &[u8], cands: &[Cand], out: &mut Vec<bool>) {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        let mut i = 0;
        while i < cands.len() {
            let (mut lo, mut hi) = (cands[i].start, cands[i].end);
            let mut j = i + 1;
            while j < cands.len() && hi.max(cands[j].end) - lo.min(cands[j].start) <= RUN_SPAN {
                (lo, hi) = (lo.min(cands[j].start), hi.max(cands[j].end));
                j += 1;
            }
            if hi - lo > RUN_SPAN {
                // one candidate longer than a run
                out.push(worth_aligning(s, lo, hi, cands[i].period as usize));
            } else {
                // SAFETY: the CPU has AVX2; cands[i..j] lie within s, from lo
                // to at most RUN_SPAN bases after it
                unsafe { worth_avx2(s, &cands[i..j], lo, out) };
            }
            i = j;
        }
        return;
    }
    out.extend(cands.iter().map(|c| worth_aligning(s, c.start, c.end, c.period as usize)));
}

/// Bits of a lane value of [`worth_avx2`] that hold a position (relative to
/// the run's lowest start); the score sits above them.
#[cfg(target_arch = "x86_64")]
const POS_BITS: u32 = 24;

/// Most bases from the lowest start of a run of candidates to its highest
/// end that [`worth_avx2`] takes at once.
#[cfg(target_arch = "x86_64")]
const RUN_SPAN: usize = (1 << POS_BITS) - 64;

/// The next candidate from `*next` on that needs a lane of [`worth_avx2`]
/// (long enough to scan); the ones before it are decided here.
#[cfg(target_arch = "x86_64")]
fn next_lane(s: &[u8], cands: &[Cand], next: &mut usize, res: &mut [bool]) -> Option<usize> {
    while *next < cands.len() {
        let k = *next;
        *next += 1;
        let c = cands[k];
        let p = c.period as usize;
        if (1..=62).contains(&p) && c.end > c.start + first(p, true) {
            return Some(k);
        }
        res[k] = worth_aligning(s, c.start, c.end, p);
    }
    None
}

/// The matches of positions i .. i + 32 (within `s`; none past its end)
/// with their partners p − 1, p and p + 1 back, as [`band_bases`] compares
/// them (from [`BAND_FROM`]/2 up; below, p back only as [`hit`] does, the
/// others none): position i + t at bit 31 − t. Position i is at least
/// p + 1 (p below BAND_FROM/2: p) into `s`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn match_bits(s: &[u8], i: usize, p: usize) -> [u32; 3] {
    use std::arch::x86_64::*;
    let band = p >= BAND_FROM / 2;
    if i + 32 > s.len() || i <= p {
        let mut m = [0u32; 3];
        for t in 0..(s.len() - i).min(32) {
            let (c, bit) = (s[i + t], 1u32 << (31 - t));
            if band {
                let c = if c < NB { c } else { 255 };
                for (d, e) in [s[i + t + 1 - p], s[i + t - p], s[i + t - p - 1]].into_iter().enumerate() {
                    m[d] |= if c == e { bit } else { 0 };
                }
            } else if c < NB && c == s[i + t - p] {
                m[1] |= bit;
            }
        }
        return m;
    }
    // SAFETY: the loads read s[i − p − 1 ..] (banded; else s[i − p ..]) to
    // s[.. i + 32), within s
    let ld = |k: usize| unsafe { _mm256_loadu_si256(s.as_ptr().add(k) as *const __m256i) };
    let c = ld(i);
    let acgt = _mm256_cmpeq_epi8(_mm256_min_epu8(c, _mm256_set1_epi8(NB as i8 - 1)), c);
    // bytes reversed (each half, then the halves), so byte t lands on bit 31 − t
    let rev = _mm256_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    let bits = |eq: __m256i| {
        let r = _mm256_shuffle_epi8(eq, rev);
        _mm256_movemask_epi8(_mm256_permute2x128_si256::<1>(r, r)) as u32
    };
    if band {
        let c = _mm256_blendv_epi8(_mm256_set1_epi8(-1), c, acgt);
        [bits(_mm256_cmpeq_epi8(c, ld(i + 1 - p))), bits(_mm256_cmpeq_epi8(c, ld(i - p))), bits(_mm256_cmpeq_epi8(c, ld(i - p - 1)))]
    } else {
        [0, bits(_mm256_and_si256(_mm256_cmpeq_epi8(c, ld(i - p)), acgt)), 0]
    }
}

/// [`worth_aligning`] of candidates within `s`, starting at `lo` or after
/// and ending at most [`RUN_SPAN`] bases after it, appended to `out`: eight
/// scans at a time, each AVX2 lane scanning one candidate and taking the
/// next one when its scan ends (stretches too short to scan are decided as
/// they come; when no candidate is left, an idle lane repeats a busy one).
/// A lane's matches come from [`match_bits`], 32 positions at a time.
///
/// Each of a lane's three diagonal scores carries, in its [`POS_BITS`] low
/// bits, where the segment ending there starts: a maximum of such values
/// keeps the higher score and, of equal scores, the later start, as a fresh
/// start (score 0 at the current position) does over a segment scoring 0.
/// So the value that first reaches the best score carries the start
/// [`self_start`] would find (the latest start of a best segment; they all
/// end there), with no backward scan. [`band_bound`] is left out: where it
/// says no the scan says no too, as its runs bound the scan's scores and a
/// best segment (with its start) lies within one of them. Below
/// [`BAND_FROM`]/2 the side diagonals never match, so they stay below the
/// middle one or a fresh start and never reach it: the middle one is the
/// one-diagonal scan, and the best is taken from it alone.
///
/// # Safety
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn worth_avx2(s: &[u8], cands: &[Cand], lo: usize, out: &mut Vec<bool>) {
    use std::arch::x86_64::*;
    const NONE: usize = usize::MAX;
    let o = out.len();
    out.resize(o + cands.len(), false);
    let res = &mut out[o..];
    let sh = |x: i32| x << POS_BITS;
    let (zero, one, low) = (_mm256_setzero_si256(), _mm256_set1_epi32(1), _mm256_set1_epi32((1 << POS_BITS) - 1));
    let ps = |x: i32| _mm256_castsi256_ps(_mm256_set1_epi32(x));
    let (hit, miss, step) = (ps(sh(SELF_MATCH)), ps(sh(-SELF_MISS)), _mm256_set1_epi32(sh(SELF_MISS)));
    let lane_of = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let lane_mask: [__m256i; 8] = std::array::from_fn(|l| _mm256_cmpeq_epi32(lane_of, _mm256_set1_epi32(l as i32)));
    // per lane: position (relative to lo), end, enough (shifted) − 1,
    // banded or not; the three scores; the best's value and the position
    // after it; the next positions' matches on the three diagonals
    let (mut vi, mut vend, mut venough, mut vband) = (zero, zero, zero, zero);
    let (mut s0, mut s1, mut s2, mut vbest, mut vr1) = (zero, zero, zero, zero, zero);
    let (mut m0, mut m1, mut m2) = (zero, zero, zero);
    let (mut lane_c, mut lane_p) = ([NONE; 8], [1usize; 8]);
    let mut next = 0usize;
    macro_rules! assign {
        ($l:expr, $k:expr) => {{
            let c = cands[$k];
            let p = c.period as usize;
            let g = Gate::new(c.start, p);
            let mb = match_bits(s, g.from, p);
            let m = lane_mask[$l];
            let set = |v: __m256i, x: i32| _mm256_blendv_epi8(v, _mm256_set1_epi32(x), m);
            vi = set(vi, (g.from - lo) as i32);
            vend = set(vend, (c.end - lo) as i32);
            venough = set(venough, sh(g.enough) - 1);
            vband = set(vband, -i32::from(p >= BAND_FROM / 2));
            (m0, m1, m2) = (set(m0, mb[0] as i32), set(m1, mb[1] as i32), set(m2, mb[2] as i32));
            s0 = _mm256_andnot_si256(m, s0);
            s1 = _mm256_andnot_si256(m, s1);
            s2 = _mm256_andnot_si256(m, s2);
            vbest = _mm256_andnot_si256(m, vbest);
            (lane_c[$l], lane_p[$l]) = ($k, p);
        }};
    }
    // idle lanes (no candidate) repeat lane `busy`, ending when it does
    macro_rules! mirror {
        ($busy:expr) => {{
            let from: [i32; 8] = std::array::from_fn(|l| if lane_c[l] == NONE { $busy as i32 } else { l as i32 });
            // SAFETY: 8 lanes
            let idx = unsafe { _mm256_loadu_si256(from.as_ptr() as *const __m256i) };
            for v in [&mut vi, &mut vend, &mut venough, &mut vband, &mut s0, &mut s1, &mut s2, &mut vbest, &mut vr1, &mut m0, &mut m1, &mut m2] {
                *v = _mm256_permutevar8x32_epi32(*v, idx);
            }
            for l in 0..8 {
                lane_p[l] = lane_p[from[l] as usize];
            }
        }};
    }
    for l in 0..8 {
        match next_lane(s, cands, &mut next, res) {
            Some(k) => assign!(l, k),
            None => break,
        }
    }
    if lane_c[0] == NONE {
        return;
    }
    if lane_c[7] == NONE {
        mirror!(0);
    }
    'scan: loop {
        // every lane's matches from its position on, for 32 steps
        let mut pos = [0i32; 8];
        // SAFETY: 8 lanes
        unsafe { _mm256_storeu_si256(pos.as_mut_ptr() as *mut __m256i, vi) };
        let mut mk = [[0i32; 8]; 3];
        for l in 0..8 {
            let mb = match_bits(s, lo + pos[l] as usize, lane_p[l]);
            for d in 0..3 {
                mk[d][l] = mb[d] as i32;
            }
        }
        // SAFETY: 8 lanes each
        (m0, m1, m2) = unsafe { (_mm256_loadu_si256(mk[0].as_ptr() as *const __m256i), _mm256_loadu_si256(mk[1].as_ptr() as *const __m256i), _mm256_loadu_si256(mk[2].as_ptr() as *const __m256i)) };
        for _ in 0..32 {
            // the scores of this position's matches (bit 31) on diagonals
            // p − 1, p and p + 1
            let sc0 = _mm256_castps_si256(_mm256_blendv_ps(miss, hit, _mm256_castsi256_ps(m0)));
            let sc1 = _mm256_castps_si256(_mm256_blendv_ps(miss, hit, _mm256_castsi256_ps(m1)));
            let sc2 = _mm256_castps_si256(_mm256_blendv_ps(miss, hit, _mm256_castsi256_ps(m2)));
            (m0, m1, m2) = (_mm256_slli_epi32::<1>(m0), _mm256_slli_epi32::<1>(m1), _mm256_slli_epi32::<1>(m2));
            // band_step, a fresh start being score 0 at this position (vi)
            let t = _mm256_sub_epi32(s1, step);
            let n0 = _mm256_add_epi32(_mm256_max_epi32(_mm256_max_epi32(s0, t), vi), sc0);
            let n2 = _mm256_add_epi32(_mm256_max_epi32(_mm256_max_epi32(s2, t), vi), sc2);
            let u = _mm256_sub_epi32(_mm256_max_epi32(s0, s2), step);
            let n1 = _mm256_add_epi32(_mm256_max_epi32(_mm256_max_epi32(s1, u), vi), sc1);
            (s0, s1, s2) = (n0, n1, n2);
            let m = _mm256_max_epi32(n1, _mm256_and_si256(_mm256_max_epi32(n0, n2), vband));
            vi = _mm256_add_epi32(vi, one);
            // a better score (the start bits aside) is a new best
            let better = _mm256_cmpgt_epi32(m, _mm256_or_si256(vbest, low));
            vbest = _mm256_blendv_epi8(vbest, m, better);
            vr1 = _mm256_blendv_epi8(vr1, vi, better);
            let done = _mm256_or_si256(_mm256_cmpgt_epi32(vbest, venough), _mm256_cmpeq_epi32(vi, vend));
            let mut bits = _mm256_movemask_ps(_mm256_castsi256_ps(done)) as u32;
            if bits == 0 {
                continue;
            }
            let (mut best, mut r1) = ([0i32; 8], [0i32; 8]);
            // SAFETY: 8 lanes each
            unsafe {
                _mm256_storeu_si256(best.as_mut_ptr() as *mut __m256i, vbest);
                _mm256_storeu_si256(r1.as_mut_ptr() as *mut __m256i, vr1);
            }
            let mut idle = false;
            while bits != 0 {
                let l = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let k = lane_c[l];
                if k == NONE {
                    idle = true;
                    continue;
                }
                let c = cands[k];
                let g = Gate::new(c.start, c.period as usize);
                let sc = best[l] >> POS_BITS;
                let span = (r1[l] - (best[l] & ((1 << POS_BITS) - 1))) as usize;
                res[k] = sc >= g.enough || (sc > 0 && sc >= g.need_est && span >= g.span);
                match next_lane(s, cands, &mut next, res) {
                    Some(k) => assign!(l, k),
                    None => {
                        lane_c[l] = NONE;
                        idle = true;
                    }
                }
            }
            if idle {
                let Some(busy) = lane_c.iter().position(|&k| k != NONE) else { break 'scan };
                mirror!(busy);
            }
        }
    }
}

/// Candidates worth aligning. A candidate needs an estimated score of
/// [`MIN_ESTIMATE`] over at least 0.9 periods beyond its first copy, and is
/// dropped when another period explains it as well:
/// - a divisor q of p whose interval covers at least half of it and whose
///   [`estimate_adj`] over it is at least as high ((CA)n also repeats at 4,
///   6, 8 ... bp);
/// - a period within 2 of p (indels move matches to p ± 1) whose interval
///   covers at least half of it and whose self-alignment scores higher
///   (ties to the shorter period).
fn prune(s: &[u8], mut cands: Vec<Cand>) -> Vec<Cand> {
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
    // another period explains a candidate worth aligning as well
    let explained = |c: &Cand| -> bool {
        let (p, b) = (c.period as usize, c.end);
        // periods compared on their own diagonal (a band would let p ± 1
        // borrow p's matches); p's own score only when another period
        // covers the candidate
        let mut exact = None;
        let mut exact = || *exact.get_or_insert_with(|| self_best(s, c.start, b, p));
        for q in 1..p {
            if p.is_multiple_of(q) && covers(q, c) && estimate_adj(self_best(s, c.start, b, q), q) >= estimate_adj(exact(), p) {
                return true;
            }
        }
        for q in p.saturating_sub(2).max(1)..=p + 2 {
            if q == p || !covers(q, c) {
                continue;
            }
            let qs = self_best(s, c.start, b, q);
            let e = exact();
            if qs > e || (qs == e && q < p) {
                return true;
            }
        }
        false
    };
    for c in &mut cands {
        c.end = c.end.min(s.len());
    }
    cands
        .par_chunks(PRUNE_CHUNK)
        .flat_map_iter(|ch| {
            let mut worth = Vec::with_capacity(ch.len());
            worth_many(s, ch, &mut worth);
            ch.iter().zip(worth).filter(|&(c, w)| w && !explained(c)).map(|(&c, _)| c).collect::<Vec<_>>()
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
/// traceback bytes. `None` when nothing scores above zero. Ties prefer the
/// diagonal, then the insertion, then the deletion; the best cell is the
/// first row's first one reaching the best score.
pub(crate) fn wrap_local(text: &[u8], cons: &[u8], p: &ShortParams) -> Option<LocalAln> {
    wrap_local_by(text, cons, p, simd_ok(p))
}

/// Whether the AVX2 kernel can run: the CPU has AVX2, and the indel
/// penalty is positive (the deletions wrapping into a row's first positions
/// then stay below the row's maximum).
fn simd_ok(p: &ShortParams) -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        p.indel > 0 && std::is_x86_feature_detected!("avx2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = p;
        false
    }
}

/// [`wrap_local`] on the AVX2 kernel (`simd`) or the serial one.
fn wrap_local_by(text: &[u8], cons: &[u8], p: &ShortParams, simd: bool) -> Option<LocalAln> {
    let m = cons.len();
    let n = text.len();
    if m == 0 || n == 0 {
        return None;
    }
    // rows padded to a multiple of 8 for the striped kernel; 8 spare bytes:
    // the AVX2 kernels store pointers 8 at a time
    let mut tb = vec![P_NONE; n * m.div_ceil(8) * 8 + 8];
    #[cfg(target_arch = "x86_64")]
    // SAFETY: simd is only set when the CPU has AVX2 (simd_ok)
    let ((best, bi, bj), lay) = if simd { (unsafe { fill_avx2_any(text, cons, p, &mut tb) }, avx2_layout(m, n, p)) } else { (fill_serial(text, cons, p, &mut tb), Layout::Rows) };
    #[cfg(not(target_arch = "x86_64"))]
    let ((best, bi, bj), lay) = {
        let _ = simd;
        (fill_serial(text, cons, p, &mut tb), Layout::Rows)
    };
    if best <= 0 {
        return None;
    }
    Some(traceback(&tb, m, lay, best, bi, bj))
}

/// Where a fill leaves the pointer of cell (i, j) for a consensus of m
/// bases: row after row (row i at i·m), or as [`fill_avx2_striped`] keeps
/// them: row i at i·8K, position l·K + b (lane l of block b) in the group
/// of blocks b − b % 4 .. (4 blocks, or the 1 to 3 left), each group
/// holding lanes 0–3 of its blocks in block order, then lanes 4–7.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
enum Layout {
    Rows,
    Striped(usize),
}

impl Layout {
    #[inline]
    fn at(self, m: usize, i: usize, j: usize) -> usize {
        match self {
            Layout::Rows => i * m + j,
            Layout::Striped(k) => {
                let (b, l) = (j % k, j / k);
                let g = b - b % 4;
                i * 8 * k + 8 * g + (l / 4) * 4 * (k - g).min(4) + 4 * (b % 4) + l % 4
            }
        }
    }
}

/// The layout [`fill_avx2_any`] leaves its pointers in, for a consensus of
/// m bases and a text of n.
#[cfg(target_arch = "x86_64")]
fn avx2_layout(m: usize, n: usize, p: &ShortParams) -> Layout {
    let k = m.div_ceil(8);
    if p.indel <= 0 || p.match_score <= 0 {
        return Layout::Rows;
    }
    let v = (n as u64) * (p.match_score as u64);
    if (1..=STRIPED_MAX).contains(&k) && v < STRIPED_VALUES || (STRIPED_MAX + 1..=STRIPED_DYN_MAX).contains(&k) && v < STRIPED_DYN_VALUES { Layout::Striped(k) } else { Layout::Rows }
}

/// Score profile: the score of base b against `cons[j]` at b·`stride` + j
/// (positions from |cons| to `stride` score a mismatch).
fn profile(cons: &[u8], p: &ShortParams, stride: usize) -> Vec<i32> {
    let mut prof = vec![-p.mismatch; 5 * stride];
    for b in 0..5u8 {
        for (j, &c) in cons.iter().enumerate() {
            prof[b as usize * stride + j] = if b < NB && b == c { p.match_score } else { -p.mismatch };
        }
    }
    prof
}

/// Fills the traceback pointers `tb` (row i at i·|cons|) one cell at a
/// time; returns the best score and its cell.
fn fill_serial(text: &[u8], cons: &[u8], p: &ShortParams, tb: &mut [u8]) -> (i32, usize, usize) {
    let m = cons.len();
    let gap = p.indel;
    let prof = profile(cons, p, m);
    let mut prev = vec![0i32; m];
    let mut cur = vec![0i32; m];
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
        wrap_deletions(&mut cur, row, gap);
        let rmax = *cur.iter().max().expect("m > 0");
        if rmax > best {
            best = rmax;
            bi = i;
            bj = cur.iter().position(|&h| h == rmax).expect("present");
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    (best, bi, bj)
}

/// Deletions wrapping from a row's last consensus position to its first
/// ones (`cur` and `row` hold positions 0..m).
#[inline(always)]
fn wrap_deletions(cur: &mut [i32], row: &mut [u8], gap: i32) {
    let m = cur.len();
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
}

// The AVX2 kernels avoid vpermd/vpermq on their dependency chains: on
// AMD Zen 3 (EPYC 7713, the farm's nodes) they take 8.5 and 6.5 cycles,
// vperm2i128 3.8, and the shuffles within 128-bit halves 1.

/// Lanes of `v` moved up one (lane j gets lane j − 1), lane 0 getting lane 7
/// of `before`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn shift_in(v: std::arch::x86_64::__m256i, before: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    // [before's high half | v's low half], then each half of v shifted in
    _mm256_alignr_epi8::<12>(v, _mm256_permute2x128_si256::<0x03>(v, before))
}

/// Running maximum along the 8 lanes of `g` (all ≥ 0), and the maximum of
/// all 8 in every lane.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn prefix_max(g: std::arch::x86_64::__m256i) -> (std::arch::x86_64::__m256i, std::arch::x86_64::__m256i) {
    use std::arch::x86_64::*;
    // within each half (zeros shifted in), then the low half's top into the high half
    let g = _mm256_max_epi32(g, _mm256_slli_si256::<4>(g));
    let g = _mm256_max_epi32(g, _mm256_slli_si256::<8>(g));
    let tops = _mm256_shuffle_epi32::<0xFF>(g);
    let g = _mm256_max_epi32(g, _mm256_permute2x128_si256::<0x08>(tops, tops));
    (g, _mm256_max_epi32(tops, _mm256_permute2x128_si256::<0x01>(tops, tops)))
}

/// Lane `l` (< 8) of `v` in every lane; `sel` is [`lane_sel`]`(l)`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn bcast_lane(v: std::arch::x86_64::__m256i, l: usize, sel: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    let x = _mm256_shuffle_epi8(v, sel);
    if l < 4 { _mm256_permute2x128_si256::<0x00>(x, x) } else { _mm256_permute2x128_si256::<0x11>(x, x) }
}

/// The byte shuffle that copies lane `l % 4` of each half to all of it.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn lane_sel(l: usize) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    let q = 4 * (l % 4) as i32;
    _mm256_set1_epi32(q | (q + 1) << 8 | (q + 2) << 16 | (q + 3) << 24)
}

/// Most blocks of 8 consensus positions [`fill_avx2_striped`] takes: its
/// row is unrolled, and past 10 blocks it outgrows the registers and is
/// slower than [`fill_avx2_striped_dyn`].
#[cfg(target_arch = "x86_64")]
const STRIPED_MAX: usize = 10;

/// Over the 8 lanes of `g` (all ≥ 0): the maximum of the lanes below
/// each lane (0 in lane 0), and the maximum of all 8 in every lane.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn excl_max(g: std::arch::x86_64::__m256i) -> (std::arch::x86_64::__m256i, std::arch::x86_64::__m256i) {
    use std::arch::x86_64::*;
    // within each half (zeros shifted in), then the low half's top into
    // the high half
    let y = _mm256_slli_si256::<4>(g);
    let y = _mm256_max_epi32(y, _mm256_slli_si256::<4>(y));
    let y = _mm256_max_epi32(y, _mm256_slli_si256::<8>(y));
    let tops = _mm256_shuffle_epi32::<0xFF>(_mm256_max_epi32(y, g));
    (_mm256_max_epi32(y, _mm256_permute2x128_si256::<0x08>(tops, tops)), _mm256_max_epi32(tops, _mm256_permute2x128_si256::<0x01>(tops, tops)))
}

/// The AVX2 fill: [`fill_avx2_striped`] for a consensus of up to 8 ·
/// [`STRIPED_MAX`] bases, [`fill_avx2_striped_dyn`] for one of up to 8 ·
/// [`STRIPED_DYN_MAX`] (and texts short enough for their keys), else
/// [`fill_avx2`]. Pointers in [`avx2_layout`].
///
/// # Safety
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fill_avx2_any(text: &[u8], cons: &[u8], p: &ShortParams, tb: &mut [u8]) -> (i32, usize, usize) {
    // SAFETY: the caller's AVX2 guarantee carries over
    unsafe {
        match avx2_layout(cons.len(), text.len(), p) {
            Layout::Striped(1) => fill_avx2_striped::<1>(text, cons, p, tb),
            Layout::Striped(2) => fill_avx2_striped::<2>(text, cons, p, tb),
            Layout::Striped(3) => fill_avx2_striped::<3>(text, cons, p, tb),
            Layout::Striped(4) => fill_avx2_striped::<4>(text, cons, p, tb),
            Layout::Striped(5) => fill_avx2_striped::<5>(text, cons, p, tb),
            Layout::Striped(6) => fill_avx2_striped::<6>(text, cons, p, tb),
            Layout::Striped(7) => fill_avx2_striped::<7>(text, cons, p, tb),
            Layout::Striped(8) => fill_avx2_striped::<8>(text, cons, p, tb),
            Layout::Striped(9) => fill_avx2_striped::<9>(text, cons, p, tb),
            Layout::Striped(10) => fill_avx2_striped::<10>(text, cons, p, tb),
            Layout::Striped(_) => fill_avx2_striped_dyn(text, cons, p, tb),
            Layout::Rows => fill_avx2(text, cons, p, tb),
        }
    }
}

/// [`fill_avx2`] striped: lane l of block b holds consensus position
/// l·K + b (positions from m on are padding: they come after every real
/// one and never feed one). A position's sources one position back, its
/// diagonal and its deletion, are then in the block before in the same
/// lane, and only block 0 takes them from the lane below. So the row's
/// deletions are a running maximum of h + gap·j down the blocks and one
/// scan across the lanes of the last block, where the row-major kernels
/// scan every block.
///
/// The row's chain is short, and the same for any K: position m − 1 ends
/// with the maximum of h + gap·j over the row (real positions only), so
/// the deletions wrapping from it are known from the scan's total, and
/// with them every position's value after its deletions (the running
/// maximum, the lanes below, or the wrap) and the next row's diagonal into
/// block 0, which is position l·K − 1 (the lanes below, or the wrap).
/// The best cell is kept per lane: the first row reaching the lane's best
/// value, with its first block there (a key: value · 16 + 15 − block),
/// and the lanes are compared at the end (best value, then first row, then
/// first position). Values, pointers (stored as [`Layout::Striped`]) and
/// the best cell are [`fill_avx2`]'s.
///
/// # Safety
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fill_avx2_striped<const K: usize>(text: &[u8], cons: &[u8], p: &ShortParams, tb: &mut [u8]) -> (i32, usize, usize) {
    use std::arch::x86_64::*;
    let (m, n) = (cons.len(), text.len());
    assert!((1..=STRIPED_MAX).contains(&K) && m.div_ceil(8) == K);
    let (gap, w) = (p.indel, 8 * K);
    // values (at most n · match) times 16 stay far under 2^30
    assert!(gap > 0 && p.match_score > 0 && (n as u64) * (p.match_score as u64) < STRIPED_VALUES);
    assert!(tb.len() >= n * w + 8);
    // score profile, striped: base t against position j at t·8K + (j % K)·8 +
    // j / K (padding scores a mismatch)
    let mut prof = vec![-p.mismatch; 5 * w];
    for t in 0..5u8 {
        for (j, &c) in cons.iter().enumerate() {
            prof[t as usize * w + (j % K) * 8 + j / K] = if t < NB && t == c { p.match_score } else { -p.mismatch };
        }
    }
    let zero = _mm256_setzero_si256();
    let vgap = _mm256_set1_epi32(gap);
    let lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let far = _mm256_set1_epi32(-(1 << 30));
    // per block: its positions j, gap·j, which are real; gap·j where h +
    // gap·j is taken (far below any value at padding); a key's low bits
    // (far below any key at padding)
    let pos: [__m256i; K] = std::array::from_fn(|b| _mm256_add_epi32(_mm256_mullo_epi32(lane, _mm256_set1_epi32(K as i32)), _mm256_set1_epi32(b as i32)));
    let ramp = pos.map(|v| _mm256_mullo_epi32(v, vgap));
    let real = pos.map(|v| _mm256_cmpgt_epi32(_mm256_set1_epi32(m as i32), v));
    let rampe: [__m256i; K] = std::array::from_fn(|b| _mm256_blendv_epi8(far, ramp[b], real[b]));
    let low: [__m256i; K] = std::array::from_fn(|b| _mm256_blendv_epi8(far, _mm256_set1_epi32(15 - b as i32), real[b]));
    // gap·(l·K − 1): position l·K − 1, before block 0 of lane l
    let rs = _mm256_sub_epi32(_mm256_mullo_epi32(lane, _mm256_set1_epi32((K as i32) * gap)), vgap);
    let (gm1, gm) = (_mm256_set1_epi32(gap * (m as i32 - 1)), _mm256_set1_epi32(gap * m as i32));
    let (vstart, vins, vdel) = (_mm256_set1_epi32(P_START as i32), _mm256_set1_epi32(P_INS as i32), _mm256_set1_epi32(P_DEL as i32));
    // the previous row (after its deletions) and its diagonal into block 0;
    // per lane, the best value, its key and row; the row
    let mut up = [zero; K];
    let mut hp0 = zero;
    let (mut bval, mut bkey, mut brow, mut vi) = (zero, zero, zero, zero);
    let one = _mm256_set1_epi32(1);
    for (i, &t) in text.iter().enumerate() {
        // SAFETY: profile loads stay within its row (8K values); pointer
        // stores stay within tb's n·8K + 8 bytes (store_striped)
        unsafe {
            let pr = prof.as_ptr().add(t.min(NB) as usize * w);
            // per block: h (diagonal and insertion, floored at 0), the
            // running maximum of h + gap·j down the blocks, the pointers
            // but the deletion; the maximum over blocks 1.. apart, so that
            // block 0 (behind the shift into it) joins last
            let (mut h, mut run, mut code) = ([zero; K], [zero; K], [zero; K]);
            let mut rest = zero;
            for b in 0..K {
                let hp = if b == 0 { hp0 } else { up[b - 1] };
                let d = _mm256_add_epi32(hp, _mm256_loadu_si256(pr.add(8 * b) as *const __m256i));
                let ins = _mm256_sub_epi32(up[b], vgap);
                h[b] = _mm256_max_epi32(_mm256_max_epi32(d, ins), zero);
                let e = _mm256_add_epi32(h[b], rampe[b]);
                run[b] = if b == 0 { e } else { _mm256_max_epi32(e, run[b - 1]) };
                if b > 0 {
                    rest = _mm256_max_epi32(rest, e);
                }
                // pointers: start or diagonal, insertion, none
                let k = _mm256_sub_epi32(vstart, _mm256_cmpgt_epi32(hp, zero));
                let k = _mm256_blendv_epi8(k, vins, _mm256_cmpgt_epi32(ins, d));
                code[b] = _mm256_andnot_si256(_mm256_cmpeq_epi32(h[b], zero), k);
            }
            // the lanes below and the row's maximum, the value at m − 1
            // and what the deletions wrapping from it bring (to position j:
            // that less gap·(j + 1)), taken with the lanes below
            let (below, top) = excl_max(_mm256_max_epi32(run[0], rest));
            let bp = _mm256_max_epi32(below, _mm256_sub_epi32(top, gm));
            let mut vkey = zero;
            for b in 0..K {
                up[b] = _mm256_sub_epi32(_mm256_max_epi32(run[b], bp), ramp[b]);
                // a deletion when the value is not h's (it is never below)
                code[b] = _mm256_blendv_epi8(code[b], vdel, _mm256_cmpgt_epi32(up[b], h[b]));
                vkey = _mm256_max_epi32(vkey, _mm256_add_epi32(_mm256_slli_epi32::<4>(up[b]), low[b]));
            }
            // position l·K − 1 after its deletions; position m − 1 in lane 0
            hp0 = _mm256_blend_epi32::<1>(_mm256_sub_epi32(bp, rs), _mm256_sub_epi32(top, gm1));
            let vval = _mm256_srai_epi32::<4>(vkey);
            let better = _mm256_cmpgt_epi32(vval, bval);
            bval = _mm256_max_epi32(bval, vval);
            bkey = _mm256_blendv_epi8(bkey, vkey, better);
            brow = _mm256_blendv_epi8(brow, vi, better);
            vi = _mm256_add_epi32(vi, one);
            store_striped(tb.as_mut_ptr().add(i * w), &code);
        }
    }
    let mut lanes = [[0i32; 8]; 3];
    for (a, v) in lanes.iter_mut().zip([bval, bkey, brow]) {
        // SAFETY: 8 lanes into an [i32; 8]
        unsafe { _mm256_storeu_si256(a.as_mut_ptr() as *mut __m256i, v) };
    }
    let [bval, bkey, brow] = lanes;
    let best = bval.iter().copied().max().unwrap_or(0);
    if best <= 0 {
        return (0, 0, 0);
    }
    // the first row reaching the best, then its first position there
    let bi = (0..8).filter(|&l| bval[l] == best).map(|l| brow[l]).min().unwrap_or(0);
    let bj = (0..8).filter(|&l| bval[l] == best && brow[l] == bi).map(|l| l * K + 15 - (bkey[l] & 15) as usize).min().unwrap_or(0);
    (best, bi as usize, bj)
}

/// Most blocks [`fill_avx2_striped_dyn`] takes (a key's low 6 bits hold
/// the block).
#[cfg(target_arch = "x86_64")]
const STRIPED_DYN_MAX: usize = 64;

/// Bound on text length · match score for [`fill_avx2_striped_dyn`]
/// (values times 64 stay under 2^30).
#[cfg(target_arch = "x86_64")]
const STRIPED_DYN_VALUES: u64 = 1 << 24;

/// [`fill_avx2_striped`] for any number of blocks up to
/// [`STRIPED_DYN_MAX`], in two loops over the row, which is kept in memory
/// (h, the running maximum and the pointers between the loops, the row
/// after its deletions for the next row); a key's low 6 bits hold 63 −
/// block. The same values, pointers and best cell.
///
/// # Safety
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fill_avx2_striped_dyn(text: &[u8], cons: &[u8], p: &ShortParams, tb: &mut [u8]) -> (i32, usize, usize) {
    use std::arch::x86_64::*;
    let (m, n) = (cons.len(), text.len());
    let k = m.div_ceil(8);
    let (gap, w) = (p.indel, 8 * k);
    assert!((1..=STRIPED_DYN_MAX).contains(&k) && gap > 0 && p.match_score > 0 && (n as u64) * (p.match_score as u64) < STRIPED_DYN_VALUES);
    assert!(tb.len() >= n * w + 8);
    let mut prof = vec![-p.mismatch; 5 * w];
    for t in 0..5u8 {
        for (j, &c) in cons.iter().enumerate() {
            prof[t as usize * w + (j % k) * 8 + j / k] = if t < NB && t == c { p.match_score } else { -p.mismatch };
        }
    }
    let zero = _mm256_setzero_si256();
    let vgap = _mm256_set1_epi32(gap);
    let lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let far = _mm256_set1_epi32(-(1 << 30));
    // per block, as fill_avx2_striped's: gap·j, then gap·j where h + gap·j
    // is taken, then a key's low bits
    let mut cst = vec![zero; 3 * k];
    for b in 0..k {
        let pos = _mm256_add_epi32(_mm256_mullo_epi32(lane, _mm256_set1_epi32(k as i32)), _mm256_set1_epi32(b as i32));
        let ramp = _mm256_mullo_epi32(pos, vgap);
        let real = _mm256_cmpgt_epi32(_mm256_set1_epi32(m as i32), pos);
        cst[b] = ramp;
        cst[k + b] = _mm256_blendv_epi8(far, ramp, real);
        cst[2 * k + b] = _mm256_blendv_epi8(far, _mm256_set1_epi32(63 - b as i32), real);
    }
    let rs = _mm256_sub_epi32(_mm256_mullo_epi32(lane, _mm256_set1_epi32((k as i32) * gap)), vgap);
    let (gm1, gm) = (_mm256_set1_epi32(gap * (m as i32 - 1)), _mm256_set1_epi32(gap * m as i32));
    let (vstart, vins, vdel) = (_mm256_set1_epi32(P_START as i32), _mm256_set1_epi32(P_INS as i32), _mm256_set1_epi32(P_DEL as i32));
    // the previous row (after its deletions), then this row's h, running
    // maximum and pointers
    let mut rowv = vec![zero; 4 * k];
    let mut hp0 = zero;
    let (mut bval, mut bkey, mut brow, mut vi) = (zero, zero, zero, zero);
    let one = _mm256_set1_epi32(1);
    let (cp, rp) = (cst.as_ptr(), rowv.as_mut_ptr());
    for (i, &t) in text.iter().enumerate() {
        // SAFETY: block indices stay below k within each k-long part of
        // rowv and cst; profile loads stay within its row (8k values);
        // pointer stores stay within tb's n·8k + 8 bytes (store_striped)
        unsafe {
            let pr = prof.as_ptr().add(t.min(NB) as usize * w);
            let (up, h, run, code) = (rp, rp.add(k), rp.add(2 * k), rp.add(3 * k));
            let (ramp, rampe, low) = (cp, cp.add(k), cp.add(2 * k));
            let (mut hp, mut r) = (hp0, far);
            for b in 0..k {
                let u = *up.add(b);
                let d = _mm256_add_epi32(hp, _mm256_loadu_si256(pr.add(8 * b) as *const __m256i));
                let ins = _mm256_sub_epi32(u, vgap);
                let hb = _mm256_max_epi32(_mm256_max_epi32(d, ins), zero);
                r = _mm256_max_epi32(_mm256_add_epi32(hb, *rampe.add(b)), r);
                *h.add(b) = hb;
                *run.add(b) = r;
                let kk = _mm256_sub_epi32(vstart, _mm256_cmpgt_epi32(hp, zero));
                let kk = _mm256_blendv_epi8(kk, vins, _mm256_cmpgt_epi32(ins, d));
                *code.add(b) = _mm256_andnot_si256(_mm256_cmpeq_epi32(hb, zero), kk);
                hp = u;
            }
            // the row's maximum floored at 0, as fill_avx2_striped takes it
            let (below, top) = excl_max(_mm256_max_epi32(r, zero));
            let bp = _mm256_max_epi32(below, _mm256_sub_epi32(top, gm));
            let mut vkey = zero;
            for b in 0..k {
                let u = _mm256_sub_epi32(_mm256_max_epi32(*run.add(b), bp), *ramp.add(b));
                *up.add(b) = u;
                *code.add(b) = _mm256_blendv_epi8(*code.add(b), vdel, _mm256_cmpgt_epi32(u, *h.add(b)));
                vkey = _mm256_max_epi32(vkey, _mm256_add_epi32(_mm256_slli_epi32::<6>(u), *low.add(b)));
            }
            hp0 = _mm256_blend_epi32::<1>(_mm256_sub_epi32(bp, rs), _mm256_sub_epi32(top, gm1));
            let vval = _mm256_srai_epi32::<6>(vkey);
            let better = _mm256_cmpgt_epi32(vval, bval);
            bval = _mm256_max_epi32(bval, vval);
            bkey = _mm256_blendv_epi8(bkey, vkey, better);
            brow = _mm256_blendv_epi8(brow, vi, better);
            vi = _mm256_add_epi32(vi, one);
            store_striped(tb.as_mut_ptr().add(i * w), std::slice::from_raw_parts(code, k));
        }
    }
    let mut lanes = [[0i32; 8]; 3];
    for (a, v) in lanes.iter_mut().zip([bval, bkey, brow]) {
        // SAFETY: 8 lanes into an [i32; 8]
        unsafe { _mm256_storeu_si256(a.as_mut_ptr() as *mut __m256i, v) };
    }
    let [bval, bkey, brow] = lanes;
    let best = bval.iter().copied().max().unwrap_or(0);
    if best <= 0 {
        return (0, 0, 0);
    }
    let bi = (0..8).filter(|&l| bval[l] == best).map(|l| brow[l]).min().unwrap_or(0);
    let bj = (0..8).filter(|&l| bval[l] == best && brow[l] == bi).map(|l| l * k + 63 - (bkey[l] & 63) as usize).min().unwrap_or(0);
    (best, bi as usize, bj)
}

/// Bound on text length · match score for [`fill_avx2_striped`].
#[cfg(target_arch = "x86_64")]
const STRIPED_VALUES: u64 = 1 << 25;

/// Stores a row's pointers (one per lane of each block) as
/// [`Layout::Striped`] at `row`: 4 blocks to 32 bytes, and the 1 to 3
/// left over packed as tightly. 3 left over write 8 bytes past the row:
/// into the next row, written after it, or tb's 8 spare bytes.
///
/// # Safety
/// The CPU must have AVX2, and row … row + 8·|code| + 8 must be writable.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn store_striped(row: *mut u8, code: &[std::arch::x86_64::__m256i]) {
    use std::arch::x86_64::*;
    // SAFETY: the caller's guarantees
    unsafe {
        let (k, mut g) = (code.len(), 0);
        while g + 4 <= k {
            let ab = _mm256_packs_epi32(code[g], code[g + 1]);
            let cd = _mm256_packs_epi32(code[g + 2], code[g + 3]);
            _mm256_storeu_si256(row.add(8 * g) as *mut __m256i, _mm256_packs_epi16(ab, cd));
            g += 4;
        }
        match k - g {
            3 => {
                let ab = _mm256_packs_epi32(code[g], code[g + 1]);
                let c = _mm256_packs_epi32(code[g + 2], _mm256_setzero_si256());
                let x = _mm256_permutevar8x32_epi32(_mm256_packs_epi16(ab, c), _mm256_setr_epi32(0, 1, 2, 4, 5, 6, 3, 7));
                _mm256_storeu_si256(row.add(8 * g) as *mut __m256i, x);
            }
            2 => {
                let ab = _mm256_packs_epi32(code[g], code[g + 1]);
                let x = _mm256_permute4x64_epi64::<0b1000>(_mm256_packs_epi16(ab, ab));
                _mm_storeu_si128(row.add(8 * g) as *mut __m128i, _mm256_castsi256_si128(x));
            }
            1 => {
                let a = _mm256_packs_epi32(code[g], code[g]);
                let x = _mm256_permutevar8x32_epi32(_mm256_packs_epi16(a, a), _mm256_setr_epi32(0, 4, 0, 0, 0, 0, 0, 0));
                _mm_storel_epi64(row.add(8 * g) as *mut __m128i, _mm256_castsi256_si128(x));
            }
            _ => {}
        }
    }
}

/// [`fill_serial`] eight consensus positions at a time. Per block of a
/// row: the diagonal and insertion (floored at 0; values are never
/// negative, so the diagonal is hp + sc whether or not it starts the
/// alignment); then the deletions along the row as a running maximum (a
/// chain from k reaches j with h_k − gap·(j − k), so the value at j is the
/// maximum over k <= j of h_k + gap·k, less gap·j), carried from block to
/// block; then the pointers, chosen as `fill_serial` chooses them. Then the
/// deletions wrapping from the last position m − 1 into the first ones: as
/// the row's values fall by at most gap a position, the serial chain is
/// max(c_j, c_{m−1} − gap·(j + 1)) up to where that first fails to improve.
/// They stay below the row maximum (gap > 0), so the best cell is found
/// from the blocks alone. The diagonal's source, one position back, is
/// shifted in registers (loads match the stores before them).
///
/// # Safety
/// The CPU must have AVX2; `tb` holds |text|·|cons| + 8 bytes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fill_avx2(text: &[u8], cons: &[u8], p: &ShortParams, tb: &mut [u8]) -> (i32, usize, usize) {
    use std::arch::x86_64::*;
    let m = cons.len();
    let nb = m.div_ceil(8);
    let mp = 8 * nb;
    let gap = p.indel;
    assert!(gap > 0 && tb.len() >= text.len() * m + 8);
    let prof = profile(cons, p, mp);
    let ramp: Vec<i32> = (0..mp as i32).map(|j| gap * j).collect();
    let ramp1: Vec<i32> = (1..=mp as i32).map(|j| gap * j).collect();
    // positions m.. of a row are padding: computed, never read by a real
    // position (values only move to higher positions within a row)
    let mut prev = vec![0i32; mp];
    let mut cur = vec![0i32; mp];
    let (mut best, mut bi, mut bj) = (0i32, 0usize, 0usize);
    let zero = _mm256_setzero_si256();
    let vgap = _mm256_set1_epi32(gap);
    let (lpos, lsel) = ((m - 1) % 8, lane_sel((m - 1) % 8));
    let (vstart, vins, vdel) = (_mm256_set1_epi32(P_START as i32), _mm256_set1_epi32(P_INS as i32), _mm256_set1_epi32(P_DEL as i32));
    let del8 = _mm_set1_epi8(P_DEL as i8);
    // byte 0 of each 32-bit lane to the front of its 128-bit half
    let pick = _mm256_setr_epi8(0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1);
    let valid = (m - 8 * (nb - 1)) as i32;
    let tail = _mm256_cmpgt_epi32(_mm256_set1_epi32(valid), _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7));
    // the previous row's position m − 1, in every lane
    let mut prev_last = zero;
    for (i, &t) in text.iter().enumerate() {
        // SAFETY: loads and stores stay within prev, cur, the profile row
        // and the ramps (mp each); pointer stores write bytes i·m + j ..
        // i·m + j + 8 for j < mp, within tb's n·m + 8 bytes (mp < m + 8)
        unsafe {
            let pack = |v: __m256i| {
                let bytes = _mm256_shuffle_epi8(v, pick);
                _mm_unpacklo_epi32(_mm256_castsi256_si128(bytes), _mm256_extracti128_si256::<1>(bytes))
            };
            let pr = prof.as_ptr().add(t.min(NB) as usize * mp);
            let row = tb.as_mut_ptr().add(i * m);
            let (pp, cp) = (prev.as_ptr(), cur.as_mut_ptr());
            let mut carry = zero;
            let mut vmax = zero;
            let mut before = prev_last;
            let mut c = zero;
            for b in 0..nb {
                let j = 8 * b;
                let up = _mm256_loadu_si256(pp.add(j) as *const __m256i);
                let hp = shift_in(up, before);
                before = up;
                let sc = _mm256_loadu_si256(pr.add(j) as *const __m256i);
                let r = _mm256_loadu_si256(ramp.as_ptr().add(j) as *const __m256i);
                let d = _mm256_add_epi32(hp, sc);
                let ins = _mm256_sub_epi32(up, vgap);
                let h = _mm256_max_epi32(_mm256_max_epi32(d, ins), zero);
                // running maximum of h + gap·j: within the block, then the
                // blocks before (the carry chain is one max a block)
                let (g, top) = prefix_max(_mm256_add_epi32(h, r));
                let g = _mm256_max_epi32(g, carry);
                carry = _mm256_max_epi32(carry, top);
                c = _mm256_sub_epi32(g, r);
                _mm256_storeu_si256(cp.add(j) as *mut __m256i, c);
                // pointers: start or diagonal, insertion, none, deletion
                let mut code = _mm256_sub_epi32(vstart, _mm256_cmpgt_epi32(hp, zero));
                code = _mm256_blendv_epi8(code, vins, _mm256_cmpgt_epi32(ins, d));
                code = _mm256_andnot_si256(_mm256_cmpeq_epi32(h, zero), code);
                code = _mm256_blendv_epi8(code, vdel, _mm256_cmpgt_epi32(c, h));
                _mm_storel_epi64(row.add(j) as *mut __m128i, pack(code));
                vmax = _mm256_max_epi32(vmax, if b + 1 == nb { _mm256_and_si256(c, tail) } else { c });
            }
            let cm1 = bcast_lane(c, lpos, lsel);
            let m1 = _mm256_max_epi32(vmax, _mm256_permute2x128_si256::<1>(vmax, vmax));
            let m2 = _mm256_max_epi32(m1, _mm256_shuffle_epi32::<0b0100_1110>(m1));
            let m3 = _mm256_max_epi32(m2, _mm256_shuffle_epi32::<0b1011_0001>(m2));
            let rmax = _mm256_cvtsi256_si32(m3);
            if rmax > best {
                best = rmax;
                bi = i;
                let want = _mm256_set1_epi32(rmax);
                for b in 0..nb {
                    let c = _mm256_loadu_si256(cp.add(8 * b) as *const __m256i);
                    let hit = _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(c, want)));
                    if hit != 0 {
                        bj = 8 * b + hit.trailing_zeros() as usize;
                        break;
                    }
                }
            }
            // deletions wrapping from position m − 1 (never reaching it)
            for b in 0..nb {
                let j = 8 * b;
                let cv = _mm256_loadu_si256(cp.add(j) as *const __m256i);
                let w = _mm256_sub_epi32(cm1, _mm256_loadu_si256(ramp1.as_ptr().add(j) as *const __m256i));
                let up = _mm256_cmpgt_epi32(w, cv);
                let bits = _mm256_movemask_ps(_mm256_castsi256_ps(up));
                if bits == 0 {
                    break;
                }
                _mm256_storeu_si256(cp.add(j) as *mut __m256i, _mm256_blendv_epi8(cv, w, up));
                let old = _mm_loadl_epi64(row.add(j) as *const __m128i);
                _mm_storel_epi64(row.add(j) as *mut __m128i, _mm_blendv_epi8(old, del8, pack(up)));
                if bits != 0xFF {
                    break;
                }
            }
            prev_last = cm1;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    (best, bi, bj)
}

/// The alignment ending at cell (`bi`, `bj`), read back from the pointers
/// (in layout `lay`).
fn traceback(tb: &[u8], m: usize, lay: Layout, best: i32, bi: usize, bj: usize) -> LocalAln {
    // where each position sits in a row (striped: worked out once, not a
    // division a step)
    let (row, off): (usize, Vec<u32>) = match lay {
        Layout::Rows => (m, Vec::new()),
        Layout::Striped(k) => (8 * k, (0..m).map(|j| lay.at(m, 0, j) as u32).collect()),
    };
    let at = |i: usize, j: usize| i * row + if off.is_empty() { j } else { off[j] as usize };
    // a step a row, and a few deletions
    let mut steps = Vec::with_capacity(bi + 9);
    let (mut i, mut j) = (bi, bj);
    loop {
        match tb[at(i, j)] {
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
    LocalAln { score: best, start, end: bi + 1, steps }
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
    let timing = crate::timing::on();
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
        crate::timing::line(format_args!(
            "short_timing\tseq {seq}\t{} bp\tfilter {t1:.2}s ({n_raw} intervals)\tprune {:.2}s ({} kept)\talign {:.2}s ({n_found} arrays)\tresolve {:.2}s ({} kept)",
            s.len(),
            t2 - t1,
            cands.len(),
            t3 - t2,
            t0.elapsed().as_secs_f64() - t3,
            out.len()
        ));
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

    /// The AVX2 kernels give the serial kernel's alignments exactly (score,
    /// range and every step, so the same tie-breaks), and the striped ones
    /// the general one's pointers cell for cell, on random texts with
    /// planted arrays, Ns, both score sets and consensus lengths 1 to 140,
    /// and in one trial of 20 up to 600 (every striped width, and the
    /// general kernel past them). The looped striped kernel is also run at
    /// every width the unrolled one takes.
    #[test]
    #[cfg(target_arch = "x86_64")]
    fn wrap_local_avx2_matches_serial() {
        if !simd_ok(&ShortParams::default()) {
            eprintln!("no AVX2 here: nothing to compare");
            return;
        }
        let mut x = 0x5eed_0004u64;
        let rng = |x: &mut u64| {
            *x ^= *x << 13;
            *x ^= *x >> 7;
            *x ^= *x << 17;
            *x
        };
        let (mut n_aln, mut n_del) = (0, 0);
        for trial in 0..3000 {
            let p = if trial % 2 == 0 {
                ShortParams::default()
            } else {
                ShortParams { mismatch: POLISH_PENALTY, indel: POLISH_PENALTY, ..ShortParams::default() }
            };
            let long = trial % 20 == 19;
            let m = 1 + (rng(&mut x) % if long { 600 } else { 140 }) as usize;
            let cons: Vec<u8> = (0..m).map(|_| (rng(&mut x) % 4) as u8).collect();
            let mut text: Vec<u8> = (0..rng(&mut x) % 30).map(|_| (rng(&mut x) % 5) as u8).collect();
            let copies = rng(&mut x) % if long { 4 } else { 8 };
            let rate = 1 + rng(&mut x) % 12;
            for _ in 0..copies {
                for &c in &cons {
                    match rng(&mut x) % (6 * rate) {
                        0 => {}
                        1 => text.push((rng(&mut x) % 4) as u8),
                        2 => text.extend([c, (rng(&mut x) % 4) as u8]),
                        3 => text.push(4),
                        _ => text.push(c),
                    }
                }
            }
            text.extend((0..rng(&mut x) % 30).map(|_| (rng(&mut x) % 5) as u8));
            let want = wrap_local_by(&text, &cons, &p, false);
            let got = wrap_local_by(&text, &cons, &p, true);
            // the register and striped kernels leave the general one's
            // pointers (in their layout)
            let n = text.len();
            let (mut t1, mut t2) = (vec![P_NONE; n * m + 8], vec![P_NONE; n * m.div_ceil(8) * 8 + 8]);
            // SAFETY: simd_ok said the CPU has AVX2
            let (r1, r2) = unsafe { (fill_avx2(&text, &cons, &p, &mut t1), fill_avx2_any(&text, &cons, &p, &mut t2)) };
            assert_eq!(r1, r2, "trial {trial}: m {m}");
            let lay = avx2_layout(m, n, &p);
            assert!((0..n).all(|i| (0..m).all(|j| t1[i * m + j] == t2[lay.at(m, i, j)])), "trial {trial}: m {m}");
            if lay != Layout::Rows && m <= 8 * STRIPED_MAX {
                let mut t3 = vec![P_NONE; t2.len()];
                // SAFETY: as above
                assert_eq!(unsafe { fill_avx2_striped_dyn(&text, &cons, &p, &mut t3) }, r1, "trial {trial}: m {m}, looped");
                assert!(t2 == t3, "trial {trial}: m {m}, looped");
            }
            match (&want, &got) {
                (None, None) => {}
                (Some(a), Some(b)) => {
                    assert_eq!((a.score, a.start, a.end), (b.score, b.start, b.end), "trial {trial}");
                    assert_eq!(a.steps, b.steps, "trial {trial}");
                    n_aln += 1;
                    n_del += a.steps.iter().filter(|s| matches!(s, Step::Del(..))).count();
                }
                _ => panic!("trial {trial}: {:?} vs {:?}", want.map(|a| a.score), got.map(|a| a.score)),
            }
        }
        assert!(n_aln > 2000 && n_del > 100, "{n_aln} alignments, {n_del} deletions");
    }

    /// Kernel timings by consensus length (run with --ignored --nocapture).
    #[test]
    #[ignore]
    #[cfg(target_arch = "x86_64")]
    fn bench_wrap_local() {
        let mut x = 0x5eed_0005u64;
        let rng = |x: &mut u64| {
            *x ^= *x << 13;
            *x ^= *x >> 7;
            *x ^= *x << 17;
            *x
        };
        let p = ShortParams::default();
        type Fill = fn(&[u8], &[u8], &ShortParams, &mut [u8]) -> (i32, usize, usize);
        // SAFETY (both): only run when simd_ok said the CPU has AVX2
        let general: Fill = |t, c, p, tb| unsafe { fill_avx2(t, c, p, tb) };
        let any: Fill = |t, c, p, tb| unsafe { fill_avx2_any(t, c, p, tb) };
        let looped: Fill = |t, c, p, tb| unsafe { fill_avx2_striped_dyn(t, c, p, tb) };
        let kernels: [(&str, Fill); 4] = [("serial", fill_serial), ("avx2", general), ("avx2 striped", any), ("looped", looped)];
        for m in [1usize, 2, 4, 6, 8, 12, 16, 24, 32, 33, 40, 48, 50, 56, 64, 65, 72, 80, 88, 96, 104, 112, 128, 200, 256, 320, 399, 512] {
            let cons: Vec<u8> = (0..m).map(|_| (rng(&mut x) % 4) as u8).collect();
            let mut text = Vec::new();
            while text.len() < 20_000 {
                for &c in &cons {
                    text.push(if rng(&mut x) % 10 == 0 { (rng(&mut x) % 4) as u8 } else { c });
                }
            }
            let mut tb = vec![P_NONE; text.len() * m.div_ceil(8) * 8 + 8];
            let reps = (20_000_000 / (text.len() * m.div_ceil(8) * 8)).max(1);
            let mut line = format!("m {m:3}:");
            for (name, f) in kernels {
                if name != "serial" && !simd_ok(&p) {
                    continue;
                }
                let mut ns = f64::MAX;
                for _ in 0..3 {
                    let t0 = std::time::Instant::now();
                    for _ in 0..reps {
                        std::hint::black_box(f(&text, &cons, &p, &mut tb));
                    }
                    ns = ns.min(t0.elapsed().as_secs_f64() / (reps * text.len()) as f64 * 1e9);
                }
                line += &format!("  {name} {ns:.1} ns/row");
            }
            eprintln!("{line}");
        }
    }

    /// The banded self-alignment as it was written before (indexing `s`),
    /// to check `band_bases`/`band_step` against.
    fn self_band_reference(s: &[u8], a: usize, b: usize, p: usize) -> (i32, usize, usize) {
        let from = a + p + 1;
        let (mut best, mut end) = (0i32, a);
        let (mut s0, mut s1, mut s2) = (0i32, 0i32, 0i32);
        for i in from..b {
            let n0 = s0.max(s1 - SELF_MISS).max(0) + hit(s, i, p - 1);
            let n1 = s1.max(s0.max(s2) - SELF_MISS).max(0) + hit(s, i, p);
            let n2 = s2.max(s1 - SELF_MISS).max(0) + hit(s, i, p + 1);
            (s0, s1, s2) = (n0, n1, n2);
            let m = n0.max(n1).max(n2);
            if m > best {
                best = m;
                end = i + 1;
            }
        }
        let (mut sb, mut start) = (0i32, end);
        let (mut s0, mut s1, mut s2) = (0i32, 0i32, 0i32);
        for i in (from..end).rev() {
            let n0 = s0.max(s1 - SELF_MISS).max(0) + hit(s, i, p - 1);
            let n1 = s1.max(s0.max(s2) - SELF_MISS).max(0) + hit(s, i, p);
            let n2 = s2.max(s1 - SELF_MISS).max(0) + hit(s, i, p + 1);
            (s0, s1, s2) = (n0, n1, n2);
            let m = n0.max(n1).max(n2);
            if m > sb {
                sb = m;
                start = i;
            }
        }
        (best, start, end)
    }

    #[test]
    fn banded_self_alignment_matches_reference() {
        let mut x = 0x5eed_0006u64;
        let rng = |x: &mut u64| {
            *x ^= *x << 13;
            *x ^= *x >> 7;
            *x ^= *x << 17;
            *x
        };
        let mut hits = 0;
        for trial in 0..4000 {
            let p = BAND_FROM / 2 + (rng(&mut x) % 50) as usize;
            let unit: Vec<u8> = (0..p).map(|_| (rng(&mut x) % 4) as u8).collect();
            let mut s: Vec<u8> = (0..rng(&mut x) % 40).map(|_| (rng(&mut x) % 5) as u8).collect();
            let rate = 2 + rng(&mut x) % 10;
            for _ in 0..rng(&mut x) % 6 {
                for &c in &unit {
                    match rng(&mut x) % (5 * rate) {
                        0 => {}
                        1 => s.push((rng(&mut x) % 4) as u8),
                        2 => s.extend([c, (rng(&mut x) % 4) as u8]),
                        3 => s.push(4),
                        _ => s.push(c),
                    }
                }
            }
            s.extend((0..rng(&mut x) % 40).map(|_| (rng(&mut x) % 5) as u8));
            let a = (rng(&mut x) % 8) as usize;
            let b = s.len().saturating_sub((rng(&mut x) % 8) as usize).max(a);
            let want = self_band_reference(&s, a, b, p);
            let (sc, end) = self_fwd(&s, a, b, p, true);
            let start = if sc > 0 { self_start(&s, a, end, p, true) } else { end };
            assert_eq!((sc, start, end), want, "trial {trial} p {p}");
            assert_eq!(self_score(&s, a, b, p, true), if sc > 0 { want } else { (0, a, a) }, "trial {trial}");
            hits += (sc > 20) as usize;
        }
        assert!(hits > 1000, "{hits} with a score over 20");
    }

    /// The early-exit check gives the full scan's decision, on every period
    /// (banded or not) and on stretches near the thresholds.
    #[test]
    fn worth_aligning_matches_full_scan() {
        let mut x = 0x5eed_0007u64;
        let rng = |x: &mut u64| {
            *x ^= *x << 13;
            *x ^= *x >> 7;
            *x ^= *x << 17;
            *x
        };
        let (mut yes, mut no) = (0, 0);
        for trial in 0..20000 {
            let p = 1 + (rng(&mut x) % 50) as usize;
            let unit: Vec<u8> = (0..p).map(|_| (rng(&mut x) % 4) as u8).collect();
            let mut s: Vec<u8> = (0..rng(&mut x) % 30).map(|_| (rng(&mut x) % 5) as u8).collect();
            let rate = 1 + rng(&mut x) % 6;
            let len = (rng(&mut x) % (3 * p as u64 + 40)) as usize;
            for &c in unit.iter().cycle().take(len) {
                match rng(&mut x) % (4 * rate) {
                    0 => {}
                    1 => s.push((rng(&mut x) % 4) as u8),
                    2 => s.extend([c, (rng(&mut x) % 4) as u8]),
                    3 => s.push(4),
                    _ => s.push(c),
                }
            }
            s.extend((0..rng(&mut x) % 30).map(|_| (rng(&mut x) % 5) as u8));
            let a = (rng(&mut x) % 5) as usize;
            let b = s.len().saturating_sub((rng(&mut x) % 5) as usize).max(a);
            assert_eq!(worth_aligning(&s, a, b, p), worth_reference(&s, a, b, p), "trial {trial} p {p}");
            if worth_reference(&s, a, b, p) { yes += 1 } else { no += 1 }
        }
        assert!(yes > 2000 && no > 2000, "{yes} worth aligning, {no} not");
    }

    /// `worth_aligning` by its definition: the full forward scan and the
    /// backward one from its best (as it was first written).
    fn worth_reference(s: &[u8], a: usize, b: usize, p: usize) -> bool {
        let (sc, r1) = self_fwd(s, a, b, p, true);
        estimate(sc, p) >= MIN_ESTIMATE && 10 * (r1 - self_start(s, a, r1, p, true)) >= 9 * p
    }

    /// Arrays of periods 1 to 62, from perfect to barely there (substitutions,
    /// 1 bp indels, Ns), between random stretches; and candidates over them,
    /// sorted as `prune` gets them: half on an array (its period, a multiple
    /// or a neighbour, its ends moved), half anywhere, of any length, some
    /// running to the end of the sequence.
    fn lane_test_set(seed: u64, n: usize) -> (Vec<u8>, Vec<Cand>) {
        let mut x = seed;
        let (mut s, mut arrays) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let p = 1 + (rng(&mut x) % 62) as usize;
            let unit = random(p, &mut x);
            s.extend((0..rng(&mut x) % 60).map(|_| (rng(&mut x) % 5) as u8));
            let (rate, len, a) = (1 + rng(&mut x) % 8, (rng(&mut x) % (6 * p as u64 + 100)) as usize, s.len());
            for &c in unit.iter().cycle().take(len) {
                match rng(&mut x) % (4 * rate) {
                    0 => {}
                    1 => s.push((rng(&mut x) % 4) as u8),
                    2 => s.extend([c, (rng(&mut x) % 4) as u8]),
                    3 => s.push(4),
                    _ => s.push(c),
                }
            }
            arrays.push((p, a, s.len()));
        }
        s.extend(random(50, &mut x));
        let mut cands = Vec::new();
        for _ in 0..4 * n {
            let (p, start, len) = if rng(&mut x).is_multiple_of(2) {
                let (p, a, b) = arrays[(rng(&mut x) % n as u64) as usize];
                let p = match rng(&mut x) % 6 {
                    0 => 2 * p,
                    1 => p + 1,
                    2 => p.max(2) - 1,
                    _ => p,
                };
                let start = (a + (rng(&mut x) % 40) as usize).saturating_sub(20);
                (p.min(62), start, (b - a + (rng(&mut x) % 40) as usize).saturating_sub(20))
            } else {
                let len = match rng(&mut x) % 8 {
                    0 => rng(&mut x) % 20,
                    1 => rng(&mut x) % 3000,
                    _ => rng(&mut x) % 400,
                };
                (1 + (rng(&mut x) % 62) as usize, (rng(&mut x) % s.len() as u64) as usize, len as usize)
            };
            let end = if rng(&mut x).is_multiple_of(16) { s.len() } else { (start + len).min(s.len()) };
            cands.push(Cand { period: p as u32, start: start.min(end), end });
        }
        cands.sort_unstable_by_key(|c| (c.period, c.start));
        (s, cands)
    }

    /// The batched check (`worth_many`: AVX2 lanes where the CPU has them)
    /// and the serial one decide as the full scan does, on periods 1 to 62
    /// and stretches of any length; and the AVX2 kernel alone does, in runs
    /// of every size (lanes left idle when fewer than eight).
    #[test]
    fn worth_many_matches_full_scan() {
        let (mut yes, mut n) = (0, 0);
        for seed in 1..=6u64 {
            let (s, cands) = lane_test_set(0x5eed_0100 + seed, 300);
            let want: Vec<bool> = cands.iter().map(|c| worth_reference(&s, c.start, c.end, c.period as usize)).collect();
            for (k, c) in cands.iter().enumerate() {
                assert_eq!(worth_aligning(&s, c.start, c.end, c.period as usize), want[k], "seed {seed}: {c:?}");
            }
            let mut got = Vec::new();
            worth_many(&s, &cands, &mut got);
            for (k, c) in cands.iter().enumerate() {
                assert_eq!(got[k], want[k], "seed {seed}: {c:?}");
            }
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") {
                for len in [1usize, 2, 7, 8, 9, 31, 500, cands.len()] {
                    for (i, ch) in cands.chunks(len).enumerate() {
                        let lo = ch.iter().map(|c| c.start).min().expect("not empty");
                        let mut got = vec![true; 3];
                        // SAFETY: the CPU has AVX2; the candidates lie within s, from lo
                        unsafe { worth_avx2(&s, ch, lo, &mut got) };
                        assert_eq!(got.len(), 3 + ch.len());
                        for (k, c) in ch.iter().enumerate() {
                            assert_eq!(got[3 + k], want[i * len + k], "seed {seed}, runs of {len}: {c:?}");
                        }
                    }
                }
            }
            yes += want.iter().filter(|&&w| w).count();
            n += want.len();
        }
        assert!(yes > n / 10 && yes < n * 9 / 10, "{yes} of {n} worth aligning");
    }

    /// `self_best` gives `self_fwd`'s score (no band) for every period and
    /// span, over arrays, Ns and random sequence: the AVX2 scan (blocks of
    /// 8, then the rest one by one) from 0 to 300 bases, and through
    /// `self_best` the scalar one under 32.
    #[test]
    fn self_best_matches_self_fwd() {
        let (s, _) = lane_test_set(0x5eed_0400, 300);
        let mut x = 0x5eed_0401u64;
        let mut n_pos = 0;
        for trial in 0..20_000u32 {
            let p = 1 + (rng(&mut x) % 62) as usize;
            let len = (rng(&mut x) % 300) as usize;
            let a = (rng(&mut x) as usize) % (s.len() - len - p);
            let b = if trial.is_multiple_of(50) { s.len() } else { a + p + len };
            let want = self_fwd(&s, a, b, p, false).0;
            assert_eq!(self_best(&s, a, b, p), want, "p {p}, {a}..{b}");
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") {
                // SAFETY: the CPU has AVX2; a + p >= p, b <= |s|
                assert_eq!(unsafe { self_best_avx2(&s, a + p, b, p) }, want, "p {p}, {a}..{b}, AVX2");
            }
            n_pos += usize::from(want > 0);
        }
        assert!(n_pos > 10_000, "{n_pos} positive");
    }

    /// Candidates at the start of the sequence, where the AVX2 kernel reads
    /// its first match bits base by base (it once took every base to the
    /// end of the sequence there, and folded those past 32 into the first
    /// 32: release builds decided some of these wrongly, debug builds
    /// panicked).
    #[test]
    fn worth_many_at_sequence_start() {
        let mut x = 0x5eed_0300u64;
        let mut n_worth = 0;
        for p in 1..=62usize {
            for array in [false, true] {
                let unit = random(p, &mut x);
                let mut s: Vec<u8> = if array { unit.iter().cycle().take(5 * p + 30).copied().collect() } else { random(5 * p + 30, &mut x) };
                for b in s.iter_mut() {
                    if rng(&mut x).is_multiple_of(9) {
                        *b = (rng(&mut x) % 4) as u8;
                    }
                }
                s.extend(random(300, &mut x));
                let cands: Vec<Cand> = [p + 40, 3 * p + 20, 5 * p + 30, 5 * p + 200, s.len()].iter().map(|&end| Cand { period: p as u32, start: 0, end: end.min(s.len()) }).collect();
                let want: Vec<bool> = cands.iter().map(|c| worth_reference(&s, c.start, c.end, p)).collect();
                let mut got = Vec::new();
                worth_many(&s, &cands, &mut got);
                assert_eq!(got, want, "p {p}, array {array}");
                n_worth += want.iter().filter(|&&w| w).count();
            }
        }
        assert!(n_worth > 100, "{n_worth} worth aligning");
    }

    /// `worth_many` cuts runs of candidates that would span more than the
    /// AVX2 kernel's positions hold (2^24 bases), and decides a longer
    /// candidate alone.
    #[test]
    fn worth_many_cuts_long_runs() {
        let mut x = 0x5eed_0200u64;
        let n = (1 << 24) + 300_000;
        let unit = random(23, &mut x);
        let mut s = random(n, &mut x);
        for at in [1000, n / 2, n - 3000] {
            for (k, b) in s[at..at + 2000].iter_mut().enumerate() {
                *b = unit[k % 23];
            }
        }
        let cands = [
            Cand { period: 23, start: 900, end: 3100 },
            Cand { period: 23, start: n - 3100, end: n },
            Cand { period: 22, start: 950, end: 3100 },
            Cand { period: 23, start: 2000, end: n - 2000 },
            Cand { period: 23, start: n / 2 - 50, end: n / 2 + 2100 },
            Cand { period: 24, start: 1100, end: 2500 },
            Cand { period: 23, start: n - 2500, end: n },
        ];
        let want: Vec<bool> = cands.iter().map(|c| worth_reference(&s, c.start, c.end, c.period as usize)).collect();
        assert_eq!(want, [true, true, true, true, true, true, true]);
        let mut got = Vec::new();
        worth_many(&s, &cands, &mut got);
        assert_eq!(got, want);
    }

    #[test]
    #[ignore]
    fn bench_worth_aligning() {
        let mut x = 0x5eed_000au64;
        let mut rng = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let s: Vec<u8> = (0..2_000_000).map(|_| (rng() % 4) as u8).collect();
        for p in [1usize, 2, 3, 4, 8, 20, 50] {
            let cands: Vec<Cand> = (100..s.len() - 300).step_by(150).map(|a| Cand { period: p as u32, start: a, end: a + 160 }).collect();
            let bases: usize = cands.iter().map(|c| c.end - c.start).sum();
            let t0 = std::time::Instant::now();
            let n = cands.iter().filter(|c| worth_aligning(&s, c.start, c.end, p)).count();
            let t = t0.elapsed().as_secs_f64();
            let t0 = std::time::Instant::now();
            let mut w = Vec::new();
            worth_many(&s, &cands, &mut w);
            let tm = t0.elapsed().as_secs_f64();
            assert_eq!(w.iter().filter(|&&x| x).count(), n);
            eprintln!("p {p:2}: {:.2} ns/base, batched {:.2} ns/base ({n} pass)", t / bases as f64 * 1e9, tm / bases as f64 * 1e9);
        }
    }

    /// `self_best` against the scalar scan on random sequence (run with
    /// --ignored --nocapture).
    #[test]
    #[ignore]
    fn bench_self_best() {
        let mut x = 0x5eed_000bu64;
        let s = random(2_000_000, &mut x);
        for (p, len) in [(1usize, 100usize), (2, 200), (7, 160), (20, 500), (50, 2000)] {
            let starts: Vec<usize> = (100..s.len() - len - 100).step_by(len / 2).collect();
            let t0 = std::time::Instant::now();
            let a: i64 = starts.iter().map(|&a| self_fwd(&s, a, a + len, p, false).0 as i64).sum();
            let t = t0.elapsed().as_secs_f64();
            let t0 = std::time::Instant::now();
            let b: i64 = starts.iter().map(|&a| self_best(&s, a, a + len, p) as i64).sum();
            let tb = t0.elapsed().as_secs_f64();
            assert_eq!(a, b);
            let bases = (starts.len() * len) as f64;
            eprintln!("p {p:2}, {len:4} bp: scalar {:.2} ns/base, self_best {:.2} ns/base", t / bases * 1e9, tb / bases * 1e9);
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
