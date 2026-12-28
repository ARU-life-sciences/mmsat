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
//!    copies or more; its span masks later clusters. An extension past
//!    100,000 rows goes on only while each block of 20,000 rows shows
//!    copies (its pieces align with each other better than with their bases
//!    shuffled); of a self-alignment cut short, only the parts whose pieces
//!    show copies go on. In AT-rich sequence the score climbs without
//!    copies.
//! 4. **Consensus.** The first copy is polished into a consensus on
//!    lenient wraparound alignments (match +2, mismatch and indel −3), as
//!    in the short-period detector, and the final alignment gives the
//!    array's ends, its copies and their statistics.
//! 5. **Periodicity.** Each copy is aligned with the copy before it (in
//!    phase) and with two backgrounds: as many bases half a period further
//!    on (out of phase, sequence of the same composition and local
//!    structure with no common descent) and its neighbour's bases shuffled.
//!    The in-phase score less the higher background score is the pair's
//!    contrast (less the shuffle alone when the consensus resembles itself
//!    half a period on, being built of a short unit or of two similar
//!    halves, so that the out-of-phase stretch aligns as a copy would). The
//!    array becomes the runs of copies whose contrasts clear 0.08 a base
//!    and, summed, clear the background by three standard deviations; the
//!    rest is dropped. Low-complexity and AT-rich sequence aligns to any
//!    consensus at a profit, which this step discounts.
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
static T_PAIRS: AtomicU64 = AtomicU64::new(0);
static CELLS_PAIRS: AtomicU64 = AtomicU64::new(0);
static N_CUT: AtomicU64 = AtomicU64::new(0);
static N_CUT_PARTS: AtomicU64 = AtomicU64::new(0);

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
/// to the self-alignment's span and `END_SLACK` bases either side.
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
/// Rows an extension runs before it must keep showing copies: past them,
/// every [`BLOCK`] rows the block is cut into pieces one offset long (its
/// rows' median), and the pieces, each aligned with the piece before, must
/// score [`MIN_Z`] standard deviations of background more than each aligned
/// with its neighbour's bases shuffled ([`block_clears`]), or the extension
/// is cut short where the block began. In random sequence from about 85% AT
/// two unrelated stretches agree often enough for the self-alignment's score
/// to climb without end (at 80% AT, extensions of 211 kb occur), so an
/// extension ran to the ends of the unmasked stretch, from every chunk, and
/// the whole of it was refined as one candidate. On *A. thaliana* Kew-1 the
/// longest extension ran 11,690 rows, on human CHM13 73,332 (a 98 kb array
/// of 146 bp on chr2), on three *Viscum album* chromosomes 132,962 (a 111 kb
/// array of 46 bp); arrays whose blocks all show copies are left as they
/// were, whatever their length.
#[cfg(not(test))]
const LONG: usize = 100_000;
/// In unit tests a tenth, so that their sequences are short enough for
/// debug builds.
#[cfg(test)]
const LONG: usize = 10_000;
/// Rows of one such block.
#[cfg(not(test))]
const BLOCK: usize = 20_000;
#[cfg(test)]
const BLOCK: usize = 2_000;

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
    /// whether a block past [`LONG`] rows showed no copies and ended it
    cut: bool,
}

/// One row of [`extend`]: the band's cells x < `wv` from the row before
/// (`prev`, with x = 0's diagonal at `po`), the base `cm` (255 for N) and
/// the X-drop floor.
struct Row<'a> {
    prev: &'a [i32],
    po: usize,
    wv: usize,
    cm: u8,
    fwd: bool,
    floor: i32,
}

/// Cell value for "nothing" (outside the band or under the floor).
const NEG: i32 = i32::MIN / 4;

/// Whether [`row_avx2`] can run.
#[cfg(target_arch = "x86_64")]
fn row_simd_ok() -> bool {
    std::is_x86_feature_detected!("avx2")
}

/// A row's cells into `out[..wv]`: the diagonal and insertion moves, the
/// deletions along the row (from higher offsets forwards, lower ones
/// backwards; flooring after the run changes nothing, as a cell under the
/// floor hands on less than the floor too), cells under the floor as NEG.
/// Returns the row's best value and its offset: ties to the offset met
/// first in the old serial order (highest forwards, lowest backwards), 0
/// when the row is empty. `part` holds the partners, x's at wv − 1 − x.
fn row_scalar(r: &Row, part: &[u8], out: &mut [i32]) -> (i32, usize) {
    let (wv, po) = (r.wv, r.po);
    let h = &mut out[..wv];
    let diag = &r.prev[po..po + wv];
    let ins = if r.fwd { &r.prev[po - 1..po - 1 + wv] } else { &r.prev[po + 1..po + 1 + wv] };
    for (((h, &d), &g), &b) in h.iter_mut().zip(diag).zip(ins).zip(part.iter().rev()) {
        let sg = if b == r.cm { S_MATCH } else { -S_MISS };
        *h = (d + sg).max(g - S_GAP);
    }
    let mut run = NEG;
    if r.fwd {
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
    for h in h.iter_mut() {
        if *h < r.floor {
            *h = NEG;
        }
    }
    let rmax = h.iter().copied().max().unwrap_or(NEG);
    let rx = if rmax <= NEG {
        0
    } else if r.fwd {
        h.iter().rposition(|&v| v == rmax).unwrap_or(0)
    } else {
        h.iter().position(|&v| v == rmax).unwrap_or(0)
    };
    (rmax, rx)
}

// No vpermd on the dependency chains: on AMD Zen 3 (EPYC 7713, the farm's
// nodes) it takes 8.5 cycles, vperm2i128 3.8, shuffles within 128-bit
// halves 1.

/// Running maximum up the 8 lanes of `g` (lane j: max over lanes <= j),
/// `low` (a broadcast below every value) shifted in, and the maximum of
/// all 8 in every lane.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn prefix_max_low(g: std::arch::x86_64::__m256i, low: std::arch::x86_64::__m256i) -> (std::arch::x86_64::__m256i, std::arch::x86_64::__m256i) {
    use std::arch::x86_64::*;
    let g = _mm256_max_epi32(g, _mm256_alignr_epi8::<12>(g, low));
    let g = _mm256_max_epi32(g, _mm256_alignr_epi8::<8>(g, low));
    let tops = _mm256_shuffle_epi32::<0xFF>(g);
    // [low | low half's top]
    let g = _mm256_max_epi32(g, _mm256_permute2x128_si256::<0x02>(tops, low));
    (g, _mm256_max_epi32(tops, _mm256_permute2x128_si256::<0x01>(tops, tops)))
}

/// Running maximum down the 8 lanes of `g` (lane j: max over lanes >= j),
/// `low` shifted in, and the maximum of all 8 in every lane.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn suffix_max_low(g: std::arch::x86_64::__m256i, low: std::arch::x86_64::__m256i) -> (std::arch::x86_64::__m256i, std::arch::x86_64::__m256i) {
    use std::arch::x86_64::*;
    let g = _mm256_max_epi32(g, _mm256_alignr_epi8::<4>(low, g));
    let g = _mm256_max_epi32(g, _mm256_alignr_epi8::<8>(low, g));
    let bots = _mm256_shuffle_epi32::<0x00>(g);
    // [high half's bottom | low]
    let g = _mm256_max_epi32(g, _mm256_permute2x128_si256::<0x21>(bots, low));
    (g, _mm256_max_epi32(bots, _mm256_permute2x128_si256::<0x01>(bots, bots)))
}

/// [`row_scalar`] eight offsets at a time. The deletions along the row are
/// a running maximum: backwards, cell x gets the maximum over y <= x of
/// h_y − gap·(x − y) (a prefix maximum of h_y + gap·y, less gap·x),
/// forwards the same over y >= x (a suffix maximum). The partner of x is
/// `s[top − x]`.
///
/// # Safety
/// The CPU must have AVX2; `r.prev` holds 8 cells past `po + wv`, and
/// `out` 8 past `wv`; `top >= wv − 1`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn row_avx2(r: &Row, s: &[u8], top: usize, out: &mut [i32]) -> (i32, usize) {
    use std::arch::x86_64::*;
    const LOW: i32 = i32::MIN / 2;
    let (wv, po) = (r.wv, r.po);
    let nb = wv.div_ceil(8);
    assert!(wv >= 1 && po >= 1 && po + 1 + 8 * nb <= r.prev.len() && out.len() >= 8 * nb && top + 1 >= wv);
    let lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let vlow = _mm256_set1_epi32(LOW);
    let vneg = _mm256_set1_epi32(NEG);
    let vcm = _mm256_set1_epi32(r.cm as i32);
    let (one, two) = (_mm256_set1_epi32(1), _mm256_set1_epi32(2));
    let vgap = _mm256_set1_epi32(S_GAP);
    let floor = _mm256_set1_epi32(r.floor);
    let rev8 = _mm_setr_epi8(7, 6, 5, 4, 3, 2, 1, 0, -1, -1, -1, -1, -1, -1, -1, -1);
    debug_assert!(S_MATCH == 1 && S_MISS == 1);
    // SAFETY: loads read prev[po − 1 .. po + 1 + 8·nb] and 8 bytes of s
    // ending at top − 8b (or a copy when that would start before 0);
    // stores write out[..8·nb]
    unsafe {
        let pp = r.prev.as_ptr();
        let op = out.as_mut_ptr();
        let gp = if r.fwd { pp.add(po - 1) } else { pp.add(po + 1) };
        // diagonal and insertion; lanes x >= wv get LOW
        for b in 0..nb {
            let x0 = 8 * b;
            let d = _mm256_loadu_si256(pp.add(po + x0) as *const __m256i);
            let g = _mm256_loadu_si256(gp.add(x0) as *const __m256i);
            let hi = top - x0; // partner of lane 0 (x0 < wv <= top + 1)
            let bytes = if hi >= 7 {
                _mm_shuffle_epi8(_mm_loadl_epi64(s.as_ptr().add(hi - 7) as *const __m128i), rev8)
            } else {
                let mut t = [255u8; 16];
                for (l, v) in t.iter_mut().take(hi + 1).enumerate() {
                    *v = s[hi - l];
                }
                _mm_loadu_si128(t.as_ptr() as *const __m128i)
            };
            let eq = _mm256_cmpeq_epi32(_mm256_cvtepu8_epi32(bytes), vcm);
            let sg = _mm256_sub_epi32(_mm256_and_si256(eq, two), one);
            let h = _mm256_max_epi32(_mm256_add_epi32(d, sg), _mm256_sub_epi32(g, vgap));
            let valid = _mm256_cmpgt_epi32(_mm256_set1_epi32((wv - x0) as i32), lane);
            _mm256_storeu_si256(op.add(x0) as *mut __m256i, _mm256_blendv_epi8(vlow, h, valid));
        }
        // deletions along the row, then the floor
        let mut vmax = vlow;
        if r.fwd {
            let mut carry = vlow;
            for b in (0..nb).rev() {
                let x0 = 8 * b;
                let ramp = _mm256_mullo_epi32(_mm256_add_epi32(lane, _mm256_set1_epi32(x0 as i32)), vgap);
                // suffix maximum within the block, then the blocks after
                // (the carry chain is one max a block)
                let (g, top) = suffix_max_low(_mm256_sub_epi32(_mm256_loadu_si256(op.add(x0) as *const __m256i), ramp), vlow);
                let g = _mm256_max_epi32(g, carry);
                carry = _mm256_max_epi32(carry, top);
                let mut v = _mm256_add_epi32(g, ramp);
                v = _mm256_blendv_epi8(v, vneg, _mm256_cmpgt_epi32(floor, v));
                _mm256_storeu_si256(op.add(x0) as *mut __m256i, v);
                let valid = _mm256_cmpgt_epi32(_mm256_set1_epi32((wv - x0) as i32), lane);
                vmax = _mm256_max_epi32(vmax, _mm256_blendv_epi8(vlow, v, valid));
            }
        } else {
            let mut carry = vlow;
            for b in 0..nb {
                let x0 = 8 * b;
                let ramp = _mm256_mullo_epi32(_mm256_add_epi32(lane, _mm256_set1_epi32(x0 as i32)), vgap);
                // prefix maximum within the block, then the blocks before
                let (g, top) = prefix_max_low(_mm256_add_epi32(_mm256_loadu_si256(op.add(x0) as *const __m256i), ramp), vlow);
                let g = _mm256_max_epi32(g, carry);
                carry = _mm256_max_epi32(carry, top);
                let mut v = _mm256_sub_epi32(g, ramp);
                v = _mm256_blendv_epi8(v, vneg, _mm256_cmpgt_epi32(floor, v));
                _mm256_storeu_si256(op.add(x0) as *mut __m256i, v);
                let valid = _mm256_cmpgt_epi32(_mm256_set1_epi32((wv - x0) as i32), lane);
                vmax = _mm256_max_epi32(vmax, _mm256_blendv_epi8(vlow, v, valid));
            }
        }
        let m1 = _mm256_max_epi32(vmax, _mm256_permute2x128_si256::<1>(vmax, vmax));
        let m2 = _mm256_max_epi32(m1, _mm256_shuffle_epi32::<0b0100_1110>(m1));
        let m3 = _mm256_max_epi32(m2, _mm256_shuffle_epi32::<0b1011_0001>(m2));
        let rmax = _mm256_cvtsi256_si32(m3);
        if rmax <= NEG {
            return (rmax, 0);
        }
        let want = _mm256_set1_epi32(rmax);
        let hits = |b: usize| {
            let v = _mm256_loadu_si256(op.add(8 * b) as *const __m256i);
            let valid = (1u32 << (wv - 8 * b).min(8)) - 1;
            _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(v, want))) as u32 & valid
        };
        if r.fwd {
            for b in (0..nb).rev() {
                let m = hits(b);
                if m != 0 {
                    return (rmax, 8 * b + 31 - m.leading_zeros() as usize);
                }
            }
        } else {
            for b in 0..nb {
                let m = hits(b);
                if m != 0 {
                    return (rmax, 8 * b + m.trailing_zeros() as usize);
                }
            }
        }
        unreachable!("the maximum is in the row")
    }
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

fn extend(s: &[u8], bounds: (usize, usize), i0: usize, k0: usize, half: usize, fwd: bool) -> Ext {
    #[cfg(target_arch = "x86_64")]
    if row_simd_ok() {
        // SAFETY: the CPU has AVX2
        return unsafe { extend_avx2(s, bounds, i0, k0, half, fwd) };
    }
    extend_with::<false>(s, bounds, i0, k0, half, fwd)
}

/// [`extend`] compiled for AVX2, its rows by [`row_avx2`] inlined.
///
/// # Safety
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn extend_avx2(s: &[u8], bounds: (usize, usize), i0: usize, k0: usize, half: usize, fwd: bool) -> Ext {
    extend_with::<true>(s, bounds, i0, k0, half, fwd)
}

/// [`extend`]'s loop, its rows by [`row_avx2`] (`SIMD`, only from
/// [`extend_avx2`]) or [`row_scalar`].
#[inline(always)]
fn extend_with<const SIMD: bool>(s: &[u8], (lo, hi): (usize, usize), i0: usize, k0: usize, half: usize, fwd: bool) -> Ext {
    let w = 2 * half + 1;
    let mut rows = 0u64;
    // cells by x = k − kb, stored at O + x; margins of w NEG cells either
    // side, as the band moves by at most `half` a row
    const_assert_half(half);
    let o = w + 1;
    // 16 spare cells: the AVX2 row reads up to 7 cells past the band
    let mut prev = vec![NEG; 3 * w + 2 + 16];
    let mut cur = vec![NEG; 3 * w + 2 + 16];
    let mut h0 = vec![NEG; w + 8];
    let mut pkb = k0.saturating_sub(half).max(1);
    prev[o + k0 - pkb] = 0;
    let mut kb = pkb;
    let (mut best, mut bi, mut bk) = (0i32, i0, k0);
    // the best cell where the current block began (past LONG rows)
    let mut snap = (best, bi, bk);
    let mut cut = false;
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
        let rw = Row { prev: &prev, po, wv, cm, fwd, floor };
        #[cfg(target_arch = "x86_64")]
        // SAFETY: SIMD only from extend_avx2 (the CPU has AVX2); prev has
        // 16 spare cells and h0 8; the partners s[i − kb − x] (x < wv) are
        // at lo or later
        let (rmax, rx) = if SIMD { unsafe { row_avx2(&rw, s, i - kb, &mut h0) } } else { row_scalar(&rw, part, &mut h0) };
        #[cfg(not(target_arch = "x86_64"))]
        let (rmax, rx) = row_scalar(&rw, part, &mut h0);
        cur[o..o + wv].copy_from_slice(&h0[..wv]);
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
        let r = row_k.len();
        if r >= LONG && (r - LONG).is_multiple_of(BLOCK) {
            if r > LONG && !block_clears(s, lo, i, fwd, &row_k[r - BLOCK..]) {
                (best, bi, bk) = snap;
                cut = true;
                break;
            }
            snap = (best, bi, bk);
        }
        std::mem::swap(&mut prev, &mut cur);
        pkb = kb;
        kb = rk.saturating_sub(half).max(1);
    }
    CELLS_SELF.fetch_add(rows * w as u64, Relaxed);
    row_k.truncate(bi.abs_diff(i0));
    Ext { score: best, i: bi, k: bk, row_k, cut }
}

/// Whether the last rows of an extension, which ends at row `i` and whose
/// rows' best offsets are `ks` (in row order), hold copies: cut into pieces
/// of their median offset k, each piece aligned with the k bases before it
/// ([`pair_score`]) scores, summed, [`MIN_Z`] standard deviations of
/// background ([`NULL_SD`]) more than each aligned with those bases
/// shuffled. The shuffle keeps the composition, so AT-rich sequence gains
/// nothing; copies 30% diverged gain 0.2 to 0.4 a base, tens of standard
/// deviations over a block. Pieces start where their partners are at `lo`
/// or later; with no whole piece the rows clear.
fn block_clears(s: &[u8], lo: usize, i: usize, fwd: bool, ks: &[u32]) -> bool {
    let mut v = ks.to_vec();
    v.sort_unstable();
    let k = v[v.len() / 2] as usize;
    let a = if fwd { i + 1 - ks.len() } else { i };
    let b = a + ks.len();
    let h = pair_band(k);
    let (mut d, mut n) = (0i64, 0usize);
    let mut t = a.max(lo + k);
    while t + k <= b {
        let (x, y) = (&s[t - k..t], &s[t..t + k]);
        d += i64::from(pair_score(x, y, h) - pair_score(x, &shuffled(y, t as u64), h));
        n += k;
        t += k;
    }
    CELLS_PAIRS.fetch_add((2 * n * (2 * h + 1)) as u64, Relaxed);
    n == 0 || d as f64 >= MIN_Z * NULL_SD * (n as f64).sqrt()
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
    /// an extension was cut short: a block past [`LONG`] rows showed no
    /// copies
    cut: bool,
}

/// Self-alignment through the seed `(i, d)` (the 8-mer ending at i recurs
/// d earlier), in a band of ±max(3, min(d/10, 24)) offsets that follows the
/// best one. The period is the rows' median offset, or `d` when an extension
/// was cut short ([`LONG`]): in AT-rich sequence the band then wanders far
/// from the offset of any copies.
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
    let cut = f.cut || r.cut;
    let period = if cut {
        d
    } else {
        let mut ks: Vec<u32> = r.row_k.iter().chain(f.row_k.iter()).copied().collect();
        ks.push(d as u32);
        ks.sort_unstable();
        ks[ks.len() / 2] as usize
    };
    let start = lo.checked_sub(r.k)?;
    Some(SelfAln { start, end: hi + 1, period, score, span: hi + 1 - lo, cut })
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
            // a gap: keep the better side; the array ends at the gap when
            // that is the side before it (going on from its end would align
            // this window again, for ever)
            let a_sc: i32 = copies.iter().map(|c| c.score(p)).sum();
            let b_sc: i32 = cs.iter().map(|c| c.score(p)).sum();
            if b_sc <= a_sc {
                break;
            }
            copies = cs;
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

/// Per base of a copy, how much better it must align with its neighbour one
/// period away (in phase) than with background, in the self-alignment
/// scores (match +1, mismatch -1, indel -2), for the pair to extend a run of
/// copies. There are two backgrounds, and the copy must beat both: the
/// sequence half a period further on (out of phase: the same composition
/// and local structure, but no common descent), and the neighbour's own
/// bases shuffled (the same composition, no structure). The first misses
/// composition that changes along the unit, which puts an AT-rich half of
/// one copy against a GC-rich half of the next out of phase; the second
/// misses short-range structure that both copies share by chance. Copies
/// 30% diverged clear them by 0.2 to 0.4 a base.
const CONTRAST: f64 = 0.08;
/// Points a pair of neighbouring copies gains in contrast against either
/// background in sequence with no repeat (the mean on random sequence of 50
/// to 90% AT, whatever the period): the copies are cut where the consensus
/// alignment found them.
const PAIR_BIAS: f64 = 2.0;
/// Standard deviation of a pair's contrast against either background in
/// sequence with no repeat, per square root of the bases compared (measured
/// as for [`PAIR_BIAS`], periods 20 to 500).
const NULL_SD: f64 = 0.9;
/// How many standard deviations of background a run of pairs must clear,
/// its contrast summed less [`PAIR_BIAS`] a pair. Against the higher of the
/// two backgrounds the contrast's mean is lower than against either, so the
/// test is stricter than three standard deviations.
const MIN_Z: f64 = 3.0;

/// Global alignment score of `x` with `y` (match +1, mismatch -1, indel -2),
/// in a band of `h` columns either side of the line from (0, 0) to the far
/// corner (widened so that rows overlap when the lengths differ much).
fn pair_score(x: &[u8], y: &[u8], h: usize) -> i32 {
    let (n, m) = (x.len(), y.len());
    if n == 0 || m == 0 {
        return -S_GAP * (n + m) as i32;
    }
    let h = h.max(m.div_ceil(n) + 1);
    let lo_of = |i: usize| (i * m / n).saturating_sub(h);
    let hi_of = |i: usize| (i * m / n + h).min(m);
    let mut prev = vec![NEG; 2 * h + 1];
    let mut cur = vec![NEG; 2 * h + 1];
    let (mut plo, mut phi) = (0, hi_of(0));
    for (j, v) in prev.iter_mut().enumerate().take(phi + 1) {
        *v = -S_GAP * j as i32;
    }
    for i in 1..=n {
        let (lo, hi) = (lo_of(i), hi_of(i));
        let xi = x[i - 1];
        let mut left = NEG;
        for j in lo..=hi {
            let up = if j >= plo && j <= phi { prev[j - plo] } else { NEG };
            let diag = if j > plo && j <= phi + 1 {
                prev[j - 1 - plo] + if xi == y[j - 1] && xi < NB { S_MATCH } else { -S_MISS }
            } else {
                NEG
            };
            let v = if j == 0 { -S_GAP * i as i32 } else { (up - S_GAP).max(diag).max(left - S_GAP) };
            cur[j - lo] = v;
            left = v;
        }
        std::mem::swap(&mut prev, &mut cur);
        (plo, phi) = (lo, hi);
    }
    prev[m - plo]
}

/// Half-width of the band of a copy pair's alignments for a consensus of
/// `m` bases.
fn pair_band(m: usize) -> usize {
    (m / 10).clamp(4, 32)
}

/// `y` shuffled (Fisher-Yates), the same way for the same `seed`.
fn shuffled(y: &[u8], seed: u64) -> Vec<u8> {
    let mut t = y.to_vec();
    let mut r = seed ^ 0x9e37_79b9_7f4a_7c15;
    for i in (1..t.len()).rev() {
        r ^= r << 13;
        r ^= r >> 7;
        r ^= r << 17;
        t.swap(i, (r % (i as u64 + 1)) as usize);
    }
    t
}

/// Scores of copy `b` against copy `a` before it: in phase (their
/// alignment), out of phase (`a` against as many bases half a period on
/// from the start of `b`, or half a period before `a` near the end of the
/// sequence) and shuffled (`a` against the bases of `b` shuffled, the same
/// shuffle on every run), and the bases compared. Copies are cut where the
/// consensus starts again, so a first copy short of a whole one is the end
/// of a unit and is set against the end of `b`, and a last one, the start
/// of a unit, against the start of `a`. None when the out-of-phase stretch
/// would run off the sequence.
fn pair_scores(s: &[u8], a: &CopyStats, b: &CopyStats, first: bool, last: bool, m: usize) -> Option<(i32, i32, i32, usize)> {
    let (xa, mut xb, mut ya, yb) = (a.start, a.end, b.start, b.end);
    if first && xb - xa < yb - ya {
        ya = yb - (xb - xa);
    }
    if last && yb - ya < xb - xa {
        xb = xa + (yb - ya);
    }
    let ny = yb - ya;
    let c0 = if ya + m / 2 + ny <= s.len() { ya + m / 2 } else { xa.checked_sub(m / 2)? };
    if c0 + ny > s.len() {
        return None;
    }
    let h = pair_band(m);
    let x = &s[xa..xb];
    let t = shuffled(&s[ya..yb], ya as u64);
    CELLS_PAIRS.fetch_add((3 * (xb - xa) * (2 * h + 1)) as u64, Relaxed);
    Some((pair_score(x, &s[ya..yb], h), pair_score(x, &s[c0..c0 + ny], h), pair_score(x, &t, h), ny))
}

/// Whether consensus `c` resembles itself half a period on: aligned with
/// its own rotation by half its length, in a pair's band, it scores at least
/// halfway from its bases shuffled to itself. A unit built of a short unit
/// (as human HSat2 and HSat3's are of (GGAAT)n) or of two similar halves
/// does; its copies then align with the stretch half a period on much as
/// they do with each other, and only the shuffle can be background.
fn self_similar(c: &[u8]) -> bool {
    let m = c.len();
    let h = pair_band(m);
    let rot: Vec<u8> = c[m / 2..].iter().chain(&c[..m / 2]).copied().collect();
    2 * pair_score(c, &rot, h) >= m as i32 + pair_score(c, &shuffled(c, m as u64), h)
}

/// The runs of copies of `x` that resemble their neighbours more than
/// background does, each as an array (a run of pairs keeps both copies of
/// each pair). A pair's contrast is its in-phase score less the higher of
/// its two backgrounds (the shuffle alone when the consensus resembles
/// itself half a period on, see [`self_similar`]). The ends are those of the
/// maximal segments of the contrasts less [`CONTRAST`] a base and
/// [`PAIR_BIAS`]; a segment is kept when its contrast less [`PAIR_BIAS`] a
/// pair is [`MIN_Z`] standard deviations of background or more. Random
/// AT-rich sequence aligns to a consensus at a profit, so without this
/// whole stretches of it were called, and true arrays ran on into AT-rich
/// flanks.
fn periodic(s: &[u8], x: &ShortArray, sp: &ShortParams, debug: Option<usize>) -> Vec<ShortArray> {
    let (m, n) = (x.cons.len(), x.copies.len());
    if n < 2 {
        return Vec::new();
    }
    let pairs: Vec<Option<(i32, i32, i32, usize)>> =
        (1..n).map(|i| pair_scores(s, &x.copies[i - 1], &x.copies[i], i == 1, i == n - 1, m)).collect();
    let sub = self_similar(&x.cons);
    // a pair whose out-of-phase stretch ran off the sequence counts as its
    // bases with no contrast
    let dn: Vec<(f64, f64)> = pairs
        .iter()
        .zip(&x.copies[1..])
        .map(|(pc, c)| match *pc {
            Some((o, f, u, ny)) => ((o - if sub { u } else { f.max(u) }) as f64, ny as f64),
            None => (0.0, (c.end - c.start) as f64),
        })
        .collect();
    let w: Vec<f64> = dn.iter().map(|&(d, ny)| d - CONTRAST * ny - PAIR_BIAS).collect();
    let mut out = Vec::new();
    for (a, e) in crate::segment::max_segments(&w) {
        let (sd, sn) = dn[a..e].iter().fold((0.0, 0.0), |(sd, sn), &(d, ny)| (sd + d - PAIR_BIAS, sn + ny));
        if sd < MIN_Z * NULL_SD * sn.sqrt() {
            continue;
        }
        // pairs a..e join copies a..=e
        let cs = x.copies[a..=e].to_vec();
        out.push(ShortArray {
            start: cs[0].start,
            end: cs[cs.len() - 1].end,
            cons: x.cons.clone(),
            score: cs.iter().map(|c| c.score(sp)).sum(),
            copies: cs,
        });
    }
    if let Some(seq) = debug {
        // per pair: in-phase, out-of-phase and shuffled scores and bases;
        // per copy: score, matches and columns against the consensus
        let pv: Vec<String> = pairs.iter().map(|pc| pc.map_or("-".to_string(), |(o, f, u, ny)| format!("{o}/{f}/{u}/{ny}"))).collect();
        let cv: Vec<String> =
            x.copies.iter().map(|c| format!("{}/{}/{}", c.score(sp), c.matches, c.matches + c.mismatches + c.ins + c.dels)).collect();
        let kept: Vec<String> = out.iter().map(|y| format!("{}-{}", y.start, y.end)).collect();
        eprintln!("diverged_pairs\t{seq}\t{}-{}\t{m}\t{}\t{}\t{}\t{}", x.start, x.end, pv.join(","), cv.join(","), kept.join(","), sub as u8);
    }
    out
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
        // a self-alignment cut short: only its parts that show copies
        let parts = if sa.cut {
            let t3 = std::time::Instant::now();
            let v = cut_parts(s, &sa);
            T_PAIRS.fetch_add(t3.elapsed().as_nanos() as u64, Relaxed);
            N_CUT.fetch_add(1, Relaxed);
            N_CUT_PARTS.fetch_add(v.len() as u64, Relaxed);
            v
        } else {
            vec![sa]
        };
        for sa in parts {
            let t2 = std::time::Instant::now();
            let rx = refine(s, &sa, sp, p.min_period);
            T_REFINE.fetch_add(t2.elapsed().as_nanos() as u64, Relaxed);
            N_REFINE.fetch_add(1, Relaxed);
            let Some(x) = rx else { continue };
            // the runs of copies that repeat more than background (worth
            // looking for only when the whole array has the score and copies)
            let t3 = std::time::Instant::now();
            let runs = if short::passes(&x, sp) { periodic(s, &x, sp, debug) } else { Vec::new() };
            T_PAIRS.fetch_add(t3.elapsed().as_nanos() as u64, Relaxed);
            if let Some(seq) = debug {
                eprintln!("diverged_aln\t{seq}\t{}-{}\t{}\t{}\t{:.3}\t{}", x.start, x.end, x.cons.len(), x.score, identity(&x), runs.len());
            }
            for y in runs {
                if passes(&y, sp, p) {
                    done.push((y.start, y.end));
                    out.push(y);
                }
            }
        }
    }
    out
}

/// The parts worth a consensus of a self-alignment cut short (a block past
/// [`LONG`] rows of one of its extensions showed no copies). The span is cut
/// into pieces of the period; a piece's contrast is its score against the
/// piece before ([`pair_score`]) less its score against that piece's bases
/// shuffled. The parts are the maximal segments of the contrasts less
/// [`CONTRAST`] a base whose contrast is [`MIN_Z`] standard deviations of
/// background ([`NULL_SD`]) or more, with a period's margin either side.
/// Refining all of such a self-alignment takes time in proportion to its
/// length; in AT-rich sequence nearly none of it is an array, and
/// [`periodic`] would drop it after.
fn cut_parts(s: &[u8], sa: &SelfAln) -> Vec<SelfAln> {
    let per = sa.period;
    let h = pair_band(per);
    // piece j: [start + (j + 1)·per, start + (j + 2)·per) against the per before
    let mut dv: Vec<f64> = Vec::new();
    let mut t = sa.start + per;
    while t + per <= sa.end {
        let (x, y) = (&s[t - per..t], &s[t..t + per]);
        dv.push(f64::from(pair_score(x, y, h) - pair_score(x, &shuffled(y, t as u64), h)));
        t += per;
    }
    CELLS_PAIRS.fetch_add((2 * dv.len() * per * (2 * h + 1)) as u64, Relaxed);
    let w: Vec<f64> = dv.iter().map(|&d| d - CONTRAST * per as f64).collect();
    let mut out = Vec::new();
    for (a, e) in crate::segment::max_segments(&w) {
        let sd: f64 = dv[a..e].iter().sum();
        if sd < MIN_Z * NULL_SD * (((e - a) * per) as f64).sqrt() {
            continue;
        }
        // pieces a..e and the piece before the first, a period either side
        let start = (sa.start + a * per).saturating_sub(per).max(sa.start);
        let end = (sa.start + (e + 2) * per).min(sa.end);
        out.push(SelfAln { start, end, span: end - start - per.min(end - start), ..*sa });
    }
    out
}

/// Diverged and short arrays of one sequence (codes), sorted by start,
/// outside the sorted, disjoint intervals `mask`; `seq` is its index. Runs
/// on rayon's current pool.
pub fn find(s: &[u8], seq: usize, p: &DivergedParams, mask: &[(usize, usize)]) -> Vec<Array> {
    let debug = std::env::var_os("MMSAT_DEBUG").is_some().then_some(seq);
    let timing = crate::timing::on();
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
        crate::timing::line(format_args!(
            "diverged_timing\tseq {seq}\t{} bp\t{:.2}s\t{n_found} arrays\t{} kept",
            s.len(),
            t0.elapsed().as_secs_f64(),
            out.len()
        ));
    }
    out
}

/// Totals of the stage timers since the start (a timing line: `MMSAT_TIMING`, or `-vv` in the
/// command).
pub fn timing_summary() -> String {
    let f = |a: &AtomicU64| a.load(Relaxed) as f64 / 1e9;
    format!(
        "diverged stages (thread-seconds): seeds+clusters {:.2}s ({} clusters), self-align {:.2}s ({} runs, {:.0}M cells), refine {:.2}s ({} runs, {} polish rounds, {:.0}M polish cells, {:.0}M final cells; shorter units {:.2}s, {} tried, {} won), copy contrasts {:.2}s ({:.0}M cells); {} self-alignments cut short, {} parts refined",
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
        N_UNITS_WON.load(Relaxed),
        f(&T_PAIRS),
        CELLS_PAIRS.load(Relaxed) as f64 / 1e6,
        N_CUT.load(Relaxed),
        N_CUT_PARTS.load(Relaxed)
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Extension timings, scalar and AVX2 (run with --ignored --nocapture).
    #[test]
    #[ignore]
    fn bench_extend() {
        let mut x = 0x5eed_0009u64;
        let mut rng = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for d in [40usize, 120, 171, 400] {
            let unit: Vec<u8> = (0..d).map(|_| (rng() % 4) as u8).collect();
            let mut s = Vec::new();
            while s.len() < 200_000 {
                for &c in &unit {
                    match rng() % 100 {
                        0..=9 => s.push((rng() % 4) as u8),
                        10..=11 => {}
                        12..=13 => s.extend([c, (rng() % 4) as u8]),
                        _ => s.push(c),
                    }
                }
            }
            let half = (d / 10).clamp(3, 24);
            let i0 = s.len() / 2;
            let mut t = [0f64; 2];
            let mut cells = [0usize; 2];
            for round in 0..2 {
                for (k, simd) in [false, true].into_iter().enumerate() {
                    let t0 = std::time::Instant::now();
                    let mut n = 0;
                    for rep in 0..40 {
                        let e = if simd { extend(&s, (0, s.len()), i0 + rep, d, half, rep % 2 == 0) } else { extend_with::<false>(&s, (0, s.len()), i0 + rep, d, half, rep % 2 == 0) };
                        n += e.row_k.len() + e.score as usize;
                    }
                    std::hint::black_box(n);
                    if round == 1 {
                        t[k] = t0.elapsed().as_secs_f64();
                        cells[k] = n;
                    }
                }
            }
            assert_eq!(cells[0], cells[1]);
            eprintln!("d {d:3} (w {}): scalar {:.3}s, avx2 {:.3}s", 2 * half + 1, t[0], t[1]);
        }
    }

    /// The AVX2 row gives the scalar row's cells, maximum and offset, on
    /// random rows with NEG cells, Ns, floors and both directions.
    #[test]
    #[cfg(target_arch = "x86_64")]
    fn row_avx2_matches_scalar() {
        if !row_simd_ok() {
            eprintln!("no AVX2 here: nothing to compare");
            return;
        }
        let mut x = 0x5eed_0008u64;
        let mut rng = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut ties = 0;
        for trial in 0..20000 {
            let half = 3 + (rng() % 22) as usize;
            let w = 2 * half + 1;
            let o = w + 1;
            let prev: Vec<i32> = (0..3 * w + 2 + 16)
                .map(|_| if rng() % 4 == 0 { NEG } else { (rng() % 40) as i32 - 5 + if rng() % 3 == 0 { 1000 } else { 0 } })
                .collect();
            let po = o - half + (rng() % (2 * half as u64 + 1)) as usize;
            let wv = 1 + (rng() % w as u64) as usize;
            let top = wv - 1 + (rng() % 20) as usize;
            let seq: Vec<u8> = (0..top + 1).map(|_| if rng() % 10 == 0 { 4 } else { (rng() % 4) as u8 }).collect();
            let cm = if rng() % 10 == 0 { 255 } else { (rng() % 4) as u8 };
            let floor = (rng() % 60) as i32 - 20 + if rng() % 3 == 0 { 1000 } else { 0 };
            let fwd = rng() % 2 == 0;
            let r = Row { prev: &prev, po, wv, cm, fwd, floor };
            let part = &seq[top + 1 - wv..=top];
            let mut a = vec![NEG; w + 8];
            let mut b = vec![NEG; w + 8];
            let want = row_scalar(&r, part, &mut a);
            // SAFETY: AVX2 checked above; sizes as extend makes them
            let got = unsafe { row_avx2(&r, &seq, top, &mut b) };
            assert_eq!(got, want, "trial {trial}");
            assert_eq!(a[..wv], b[..wv], "trial {trial}");
            ties += (a[..wv].iter().filter(|&&v| v == want.0).count() > 1) as usize;
        }
        assert!(ties > 100, "{ties} rows with tied maxima");
    }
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

    /// Random bases, A or T at `at` per thousand.
    fn random_at(n: usize, at: u64, x: &mut u64) -> Vec<u8> {
        (0..n).map(|_| if rng(x) % 1000 < at { [0, 3][(rng(x) % 2) as usize] } else { [1, 2][(rng(x) % 2) as usize] }).collect()
    }

    /// As [`plant`], with the unit and the flanks A or T at `at` per thousand.
    fn plant_at(per: usize, copies: usize, sub: u64, indel: u64, at: u64, seed: u64) -> (Vec<u8>, usize, usize) {
        let mut x = seed;
        let unit = random_at(per, at, &mut x);
        let mut s = random_at(3000, at, &mut x);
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
        s.extend(random_at(3000, at, &mut x));
        (s, a, b)
    }

    /// Copies align with each other by their length, and better than with
    /// either background; random sequence of any composition does about as
    /// well against its neighbour as against the backgrounds. A consensus
    /// built of a short unit, even with variants, or of two similar halves
    /// resembles itself half a period on; random sequence of any composition
    /// does not.
    #[test]
    fn pair_contrast_marks_copies_not_composition() {
        let mut x = 21u64;
        let u = random(100, &mut x);
        assert_eq!(pair_score(&u, &u, 10), 100);
        assert_eq!(pair_score(&u, &u[..90], 10), 90 - 2 * 10);
        let (s, a, _) = plant(100, 4, 0, 0, 5);
        let c = |i: usize| CopyStats { start: a + 100 * i, end: a + 100 * (i + 1), matches: 100, mismatches: 0, ins: 0, dels: 0 };
        let (o, f, u, n) = pair_scores(&s, &c(0), &c(1), false, false, 100).expect("in the sequence");
        assert_eq!((o, n), (100, 100));
        assert!(o - f.max(u) >= 80, "{o} {f} {u}");
        for at in [500, 800, 900] {
            let s = random_at(20_000, at, &mut x);
            let (mut sd, mut sn) = (0.0, 0.0);
            for i in 0..150 {
                let c = |k: usize| CopyStats { start: 100 * (i + k), end: 100 * (i + k + 1), matches: 0, mismatches: 0, ins: 0, dels: 0 };
                let (o, f, u, n) = pair_scores(&s, &c(0), &c(1), false, false, 100).expect("in the sequence");
                sd += (o - f.max(u)) as f64 - PAIR_BIAS;
                sn += n as f64;
            }
            // under the threshold a base, and inside the background's spread
            assert!(sd < CONTRAST * sn && sd < MIN_Z * NULL_SD * sn.sqrt(), "AT {at}: {sd} over {sn} bases");
        }
        assert!(self_similar(&encode(b"GGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAT")));
        assert!(self_similar(&encode(b"GGAATGGAACGGAATGGTATGGAATGCAATGGAATGGAAT")));
        let half = random(150, &mut x);
        let mut two = half.clone();
        two.extend(half.iter().map(|&c| if rng(&mut x).is_multiple_of(10) { (c + 1) % 4 } else { c }));
        assert!(self_similar(&two));
        for _ in 0..20 {
            assert!(!self_similar(&random(171, &mut x)));
            assert!(!self_similar(&random_at(40, 800, &mut x)));
            assert!(!self_similar(&random_at(300, 900, &mut x)));
        }
    }

    /// AT-rich random sequence aligns to a consensus at a profit: no arrays
    /// may come of it.
    #[test]
    fn at_rich_random_sequence_is_quiet() {
        let mut x = 7u64;
        for at in [750, 850, 900] {
            let s = random_at(30_000, at, &mut x);
            let got = find(&s, 0, &DivergedParams::default(), &[]);
            assert!(got.is_empty(), "AT {at}: {:?}", got.iter().map(|x| (x.start, x.end, x.consensus.len())).collect::<Vec<_>>());
        }
    }

    /// Random sequence of 85% AT is in the linear phase of the self-alignment
    /// score: the extensions ran to the ends of the sequence from every chunk
    /// and the whole was refined as one candidate (20 Mb took over 2 hours).
    /// An extension is now cut short at the first block past [`LONG`] rows
    /// that shows no copies, and of such a self-alignment only the parts
    /// whose pieces show copies are refined: here none, and nothing is
    /// called.
    #[test]
    fn long_at_rich_random_sequence_is_quick_and_quiet() {
        let mut x = 17u64;
        let s = random_at(4 * LONG, 850, &mut x);
        let sa = self_align(&s, (0, s.len()), 2 * LONG, 300).expect("aligned");
        assert!(sa.cut && sa.period == 300, "{sa:?}");
        assert!(sa.end - sa.start <= 2 * (LONG + BLOCK), "{sa:?}");
        assert!(cut_parts(&s, &sa).is_empty());
        let got = find(&s, 0, &DivergedParams::default(), &[]);
        assert!(got.is_empty(), "{:?}", got.iter().map(|x| (x.start, x.end, x.consensus.len())).collect::<Vec<_>>());
    }

    /// A block of copies clears background; AT-rich random sequence, cut at
    /// any offset, does not.
    #[test]
    fn blocks_of_copies_clear_background() {
        let mut x = 37u64;
        let ks = vec![300u32; BLOCK];
        for at in [500, 800, 850, 900, 950] {
            let s = random_at(BLOCK + 1000, at, &mut x);
            assert!(!block_clears(&s, 0, s.len() - 1, true, &ks), "AT {at}");
        }
        let (s, a, _) = plant_at(300, 12, 200, 40, 850, 41);
        assert!(block_clears(&s, 0, a + 300 + BLOCK - 1, true, &ks));
        assert!(block_clears(&s, 0, a + 300, false, &ks));
    }

    /// A diverged array in long AT-rich random sequence is found: the
    /// self-alignment through it, cut short in the flanks, is refined where
    /// its pieces show copies.
    #[test]
    fn diverged_array_in_long_at_rich_sequence() {
        let mut x = 19u64;
        let (arr, a, b) = plant_at(300, 10, 150, 30, 850, 23);
        let mut s = random_at(2 * LONG, 850, &mut x);
        let off = s.len();
        s.extend_from_slice(&arr);
        s.extend(random_at(2 * LONG, 850, &mut x));
        let got = find(&s, 0, &DivergedParams::default(), &[]);
        assert!(found(&got, off + a, off + b, 300), "{:?} vs {}-{}", got.iter().map(|x| (x.start, x.end, x.consensus.len())).collect::<Vec<_>>(), off + a, off + b);
    }

    /// In windowed alignment of a long array, a gap with the better side
    /// before it ends the array there. Going on from that side's end aligned
    /// the same window again, for ever: a 1 Mb sequence of 85% AT never
    /// finished.
    #[test]
    fn windowed_alignment_ends_at_a_gap() {
        let mut x = 29u64;
        let cons = random(1000, &mut x);
        let mut text = Vec::new();
        for _ in 0..16 {
            text.extend_from_slice(&cons);
        }
        text.extend(random(10_000, &mut x));
        let b = text.len();
        while text.len() < 40_000 {
            text.extend_from_slice(&cons);
        }
        let sp = DivergedParams::default().aln();
        let (st, en, copies, _) = wrap_chain(&text, &cons, &sp, 0).expect("aligned");
        assert!(st == 0 && en <= 16_000 && copies.len() >= 14, "{st}-{en}, {} copies (second side from {b})", copies.len());
    }

    /// A diverged AT-rich array in AT-rich flanks is found, and ends near
    /// where the copies end: a flank copy's contrast clears the threshold by
    /// chance about one time in eight, so a run can take in one or two (it
    /// ran on for kilobases before). The last two arrays are not found (the
    /// consensus is polished on copies that are mostly flank), but nothing is
    /// called in their flanks either (arrays of the wrong period were).
    #[test]
    fn diverged_array_in_at_rich_flanks() {
        let p = DivergedParams::default();
        let mut bad = Vec::new();
        for (i, &(per, copies, sub, indel, must)) in
            [(120usize, 10usize, 200u64, 50u64, true), (250, 6, 220, 40, true), (90, 12, 150, 40, false), (400, 5, 200, 50, false)].iter().enumerate()
        {
            let (s, a, b) = plant_at(per, copies, sub, indel, 800, 31 + i as u64);
            let got = find(&s, 0, &p, &[]);
            let spans: Vec<_> = got.iter().map(|x| (x.start, x.end, x.consensus.len())).collect();
            if (must && !found(&got, a, b, per)) || got.iter().any(|x| x.start + 3 * per < a || x.end > b + 3 * per) {
                bad.push(format!("period {per}: {spans:?} vs {a}-{b}"));
            }
        }
        assert!(bad.is_empty(), "{bad:?}");
    }

    /// Copies laid end to end at `a`, `n` of `m` bases, as an array of
    /// consensus `cons`.
    fn laid(a: usize, n: usize, m: usize, cons: Vec<u8>) -> ShortArray {
        let copies: Vec<CopyStats> = (0..n).map(|i| CopyStats { start: a + m * i, end: a + m * (i + 1), matches: m as u32, ..Default::default() }).collect();
        ShortArray { start: a, end: a + n * m, cons, copies, score: 0 }
    }

    /// Copies of a unit that is itself a tandem of a short unit, as human
    /// HSat3's are of (GGAAT)n, align as well half a period on as in phase,
    /// so the shuffle alone is background for them, and the array is kept.
    #[test]
    fn copies_of_a_short_unit_are_kept() {
        let mut x = 41u64;
        let unit = encode(b"GGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAT");
        let mut s = random(1000, &mut x);
        let a = s.len();
        for _ in 0..30 {
            for &c in &unit {
                s.push(if rng(&mut x) % 100 < 10 { (c + 1 + (rng(&mut x) % 3) as u8) % 4 } else { c });
            }
        }
        s.extend(random(1000, &mut x));
        let got = periodic(&s, &laid(a, 30, 40, unit), &DivergedParams::default().aln(), None);
        let kept: usize = got.iter().map(|y| y.end - y.start).sum();
        assert!(2 * kept >= 30 * 40, "{kept} of 1200 bp kept");
    }

    /// Copies of a unit of two halves closer to each other than the copies
    /// are (a higher-order repeat of two monomers) align half a period on
    /// nearly as well as in phase, so the shuffle alone is background for
    /// them, and the array is kept.
    #[test]
    fn copies_of_a_unit_of_two_halves_are_kept() {
        let mut x = 47u64;
        let half = random(200, &mut x);
        let mut unit = half.clone();
        unit.extend(half.iter().map(|&c| if rng(&mut x) % 100 < 1 { (c + 1) % 4 } else { c }));
        let mut s = random(2000, &mut x);
        let a = s.len();
        for _ in 0..6 {
            for &c in &unit {
                s.push(if rng(&mut x) % 100 < 10 { (c + 1 + (rng(&mut x) % 3) as u8) % 4 } else { c });
            }
        }
        s.extend(random(2000, &mut x));
        let got = periodic(&s, &laid(a, 6, 400, unit), &DivergedParams::default().aln(), None);
        let kept: usize = got.iter().map(|y| y.end - y.start).sum();
        assert!(2 * kept >= 6 * 400, "{kept} of 2400 bp kept");
    }

    /// Two unrelated AT-rich stretches before GC-rich sequence are not
    /// copies, though half a period on the second meets GC-rich bases and
    /// aligns worse than with the first: the shuffle keeps the composition.
    #[test]
    fn copies_beside_a_change_in_composition_are_not_kept() {
        let mut x = 43u64;
        let sp = DivergedParams::default().aln();
        let mut bad = Vec::new();
        for m in [100usize, 200, 400] {
            let mut s = random_at(1000, 900, &mut x);
            let a = s.len();
            s.extend(random_at(2 * m, 900, &mut x));
            s.extend(random_at(1000, 100, &mut x));
            let cons = s[a..a + m].to_vec();
            let got = periodic(&s, &laid(a, 2, m, cons), &sp, None);
            if !got.is_empty() {
                bad.push(m);
            }
        }
        assert!(bad.is_empty(), "copies of {bad:?} bp kept");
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
