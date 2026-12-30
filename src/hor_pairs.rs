//! HOR pairs: runs of monomers that match another run one to one, in the
//! same order on the same strand (parallel, a direct copy) or in reverse
//! order on the other strand (inverted, as an inversion leaves them),
//! within an array, between arrays and between sequences.
//!
//! Monomers are compared on their family consensus's coordinates: each
//! copy's alignment to the family consensus ([`crate::analyses`]) puts a
//! base, a deletion or nothing known (N, or outside a partial copy) at
//! every consensus position; bases inserted relative to the consensus are
//! left out. Two monomers *pair* when they differ at no more than
//! t = ⌊max_div · L⌋ of the L positions (a deletion matches a deletion; an
//! unknown position differs from everything). A *run* is a maximal series
//! of pairs (i, j), (i+1, j+1), … between monomers on the same strand
//! (parallel) or (i, j), (i+1, j−1), … between monomers on opposite strands
//! (inverted, while i+k < j−k), each step between neighbouring copies of one
//! array; runs of at least `min_run` pairs are reported, i < j.
//!
//! An inversion reverses both the order of the monomers and their strand,
//! so reversed order on one strand is not looked for: in a homogeneous
//! array, where every monomer pairs with every other, it would be found
//! along every anti-diagonal (CHM13: 4.97 million such runs within single
//! arrays, at `min_run` 3) and means nothing.
//!
//! Monomers are packed as four bit-planes (two bits of base, deletion,
//! unknown), so a pair's differences are a few XOR/OR words and popcounts
//! (AVX2 where the CPU has it). No n × n matrix is built, and most pairs
//! are never compared:
//!
//! - **Anchors.** A run of at least r = `min_run` pairs has, on its first
//!   side, a monomer whose index is a multiple of r. Only pairs (i, j) with
//!   such an i are searched; from each one that pairs, the run is walked
//!   back (stopping at the previous anchor, r steps back, which reports the
//!   run itself) and on to its end. So each run is reported once, and only
//!   1/r of the pairs are candidates.
//! - **Bands.** The L positions are cut into t + 1 bands; two monomers
//!   within t differences agree exactly on at least one band
//!   (pigeonhole), so only monomers that share a band's contents are
//!   compared, each pair once, in the first band they share. Band edges
//!   follow the family's variability (conserved positions widen a band) to
//!   keep buckets small. Human alpha satellite (CHM13, 478,808 monomers):
//!   3% of pairs share a band.
//! - **Every pair**, when the bands would offer more than half of all
//!   pairs: a homogeneous satellite without HOR shares a band in most pairs
//!   (A. thaliana CEN178 in Kew-1: 56%), and a contiguous scan is then as
//!   fast. There a sizeable fraction of all pairs really do pair (1.9% of
//!   CEN178's), so the work is quadratic in the family's size whatever the
//!   method.
//!
//! The work is the candidates plus the pairs in runs; the result equals
//! comparing every pair (the unit tests check both ways against that).
//!
//! The idea of inverted and between-array HOR pairs comes from TRASH_2
//! (MIT licence, © 2024 TRASH); the method here is mmsat's own.

use rayon::prelude::*;

/// A consensus position no base is known for: N, or outside a partial copy.
pub const UNKNOWN: u8 = 4;
/// A consensus position deleted in the monomer.
pub const DELETED: u8 = 5;

/// Settings for HOR pairs ([`crate::Analyses::hor_pairs`]).
#[derive(Clone, Debug)]
pub struct HorPairParams {
    /// Most differences between two paired monomers, as a fraction of the
    /// family consensus length (default 0.03: 5 of 171 bp). Below 1.
    pub max_div: f64,
    /// Fewest pairs in a run (default 10).
    pub min_run: usize,
    /// Families whose consensus is shorter are skipped (default 50 bp).
    pub min_unit: usize,
    /// Families whose consensus is longer are skipped (default 5,000 bp).
    pub max_unit: usize,
}

impl Default for HorPairParams {
    fn default() -> Self {
        Self { max_div: 0.03, min_run: 10, min_unit: 50, max_unit: 5_000 }
    }
}

/// Most differences for a pair of monomers of length `len`: ⌊max_div · len⌋.
pub fn max_mismatches(len: usize, max_div: f64) -> u32 {
    (max_div * len as f64 + 1e-9).floor().max(0.0) as u32
}

/// Monomers of one family on its consensus coordinates, in order; a
/// monomer and the next are neighbours when they share a track (an array).
#[derive(Clone, Debug, Default)]
pub struct MonomerSet {
    unit: usize,
    /// words per bit-plane (a multiple of 4)
    w: usize,
    /// per monomer: base low bits, base high bits, deleted, unknown
    data: Vec<u64>,
    track: Vec<u32>,
    /// per monomer: on the family consensus's strand
    strand: Vec<bool>,
    unknown: Vec<u32>,
}

impl MonomerSet {
    /// An empty set for consensus length `unit`.
    pub fn new(unit: usize) -> Self {
        Self { unit, w: unit.div_ceil(64).div_ceil(4) * 4, ..Self::default() }
    }

    /// Consensus length.
    pub fn unit_len(&self) -> usize {
        self.unit
    }

    /// Number of monomers.
    pub fn len(&self) -> usize {
        self.track.len()
    }

    /// True when empty.
    pub fn is_empty(&self) -> bool {
        self.track.is_empty()
    }

    /// Adds a monomer: `syms[p]` is the base (0–3), [`DELETED`] or
    /// [`UNKNOWN`] at consensus position p; `strand` is false when the
    /// monomer lies on the other strand from the family consensus (its
    /// symbols are still in the consensus's orientation). Monomers of one
    /// track are in sequence order, on one strand.
    ///
    /// # Panics
    /// If `syms` is not as long as the consensus.
    pub fn push(&mut self, syms: &[u8], track: u32, strand: bool) {
        assert_eq!(syms.len(), self.unit, "one symbol per consensus position");
        assert!(self.track.len() < u32::MAX as usize, "fewer than 2^32 monomers");
        let w = self.w;
        let at = self.data.len();
        self.data.resize(at + 4 * w, 0);
        let d = &mut self.data[at..];
        let mut unk = 0;
        for (p, &s) in syms.iter().enumerate() {
            let (k, bit) = (p / 64, 1u64 << (p % 64));
            match s {
                0..=3 => {
                    if s & 1 != 0 {
                        d[k] |= bit;
                    }
                    if s & 2 != 0 {
                        d[w + k] |= bit;
                    }
                }
                DELETED => d[2 * w + k] |= bit,
                _ => {
                    d[3 * w + k] |= bit;
                    unk += 1;
                }
            }
        }
        self.track.push(track);
        self.strand.push(strand);
        self.unknown.push(unk);
    }

    /// Appends all of `other` (same consensus length), keeping its tracks.
    pub fn append(&mut self, other: &MonomerSet) {
        assert_eq!(self.unit, other.unit);
        assert!(self.track.len() + other.track.len() < u32::MAX as usize, "fewer than 2^32 monomers");
        self.data.extend_from_slice(&other.data);
        self.track.extend_from_slice(&other.track);
        self.strand.extend_from_slice(&other.strand);
        self.unknown.extend_from_slice(&other.unknown);
    }

    /// The symbol at position p of monomer i.
    pub fn symbol(&self, i: usize, p: usize) -> u8 {
        let (w, d) = (self.w, self.planes(i));
        let (k, s) = (p / 64, p % 64);
        if (d[3 * w + k] >> s) & 1 != 0 {
            UNKNOWN
        } else if (d[2 * w + k] >> s) & 1 != 0 {
            DELETED
        } else {
            ((d[k] >> s) & 1 | ((d[w + k] >> s) & 1) << 1) as u8
        }
    }

    /// Track of monomer i.
    pub fn track(&self, i: usize) -> u32 {
        self.track[i]
    }

    /// Strand of monomer i: true on the family consensus's strand.
    pub fn strand(&self, i: usize) -> bool {
        self.strand[i]
    }

    fn planes(&self, i: usize) -> &[u64] {
        &self.data[4 * self.w * i..4 * self.w * (i + 1)]
    }

    /// Positions where monomers i and j differ.
    pub fn mismatches(&self, i: usize, j: usize) -> u32 {
        ham::<false>(self.planes(i), self.planes(j), self.w, u32::MAX)
    }

    /// Positions where monomer i of this set and monomer j of `other` (of
    /// the same consensus length) differ.
    pub fn mismatches_with(&self, i: usize, other: &MonomerSet, j: usize) -> u32 {
        assert_eq!(self.unit, other.unit);
        ham::<false>(self.planes(i), other.planes(j), self.w, u32::MAX)
    }

    /// Unknown positions of monomer i.
    pub fn unknown(&self, i: usize) -> u32 {
        self.unknown[i]
    }

    /// Positions known in both monomers i and j where they differ (a
    /// deletion against a base counts; an unknown position in either does
    /// not, where [`MonomerSet::mismatches`] counts it).
    pub fn mismatches_known(&self, i: usize, j: usize) -> u32 {
        ham_known::<false>(self.planes(i), self.planes(j), self.w, u32::MAX)
    }

    /// The fewest differences at positions known in both
    /// ([`MonomerSet::mismatches_known`]) between monomer `q` and any of
    /// the monomers `targets`, leaving out those whose index is in `skip`;
    /// `u32::MAX` when none is left. One XOR/popcount pass per target (AVX2
    /// where the CPU has it).
    pub fn nearest(&self, q: usize, targets: &[u32], skip: std::ops::Range<usize>) -> u32 {
        #[cfg(target_arch = "x86_64")]
        if simd_ok() {
            // SAFETY: the CPU has AVX2 and POPCNT
            return unsafe { nearest_avx2(self, q, targets, skip, u32::MAX) };
        }
        nearest_with::<false>(self, q, targets, skip, u32::MAX)
    }

    /// [`MonomerSet::nearest`] when it is under `bound`, else `bound`: each
    /// comparison stops once over `bound` or the fewest so far, so a
    /// distant group of targets costs less.
    pub fn nearest_under(&self, q: usize, targets: &[u32], bound: u32) -> u32 {
        #[cfg(target_arch = "x86_64")]
        if simd_ok() {
            // SAFETY: the CPU has AVX2 and POPCNT
            return unsafe { nearest_avx2(self, q, targets, 0..0, bound) };
        }
        nearest_with::<false>(self, q, targets, 0..0, bound)
    }

    /// The fewest differences at positions known in both, summed over the
    /// `q.len()` pairs in order, between the monomers `q` and a stretch of
    /// as many consecutive monomers of `run` starting at any of `starts`,
    /// among the stretches with at most `max_unknown` unknown positions
    /// (`unknown_before[s]` counts those of `run[..s]`: one entry more than
    /// `run`): `Some` of it when under `bound`, else `Some(bound)`; `None`
    /// when no stretch qualifies. Compare's HOR units use it.
    ///
    /// Each stretch stops once at the fewest so far (AVX2 where the CPU has
    /// it). With `shift` = `(p, shift_before)`, where `shift_before[t]` sums
    /// [`MonomerSet::mismatches_known`] between `run[i]` and `run[i + p]` over
    /// `i < t` (one entry more than `run`; terms past the end 0), the stretch
    /// p monomers on is skipped when it cannot be nearer: its differences to
    /// `q` are at least those of this stretch, less the differences between
    /// the two stretches and the unknown positions of the later one. Where
    /// the stretches p apart are alike (an array of HORs of p monomers), a
    /// stretch is summed in full so that the stretches after it can be
    /// skipped. The result is the same with and without `shift`.
    pub fn nearest_run(&self, q: &[u32], run: &[u32], unknown_before: &[u32], shift: Option<(usize, &[u32])>, max_unknown: u32, starts: std::ops::Range<usize>, bound: u32) -> Option<u32> {
        #[cfg(target_arch = "x86_64")]
        if simd_ok() {
            // SAFETY: the CPU has AVX2 and POPCNT
            return unsafe { nearest_run_avx2(self, q, run, unknown_before, shift, max_unknown, starts, bound) };
        }
        nearest_run_with::<false>(self, q, run, unknown_before, shift, max_unknown, starts, bound)
    }

    /// i and i + 1 are neighbours.
    fn next_to(&self, i: usize) -> bool {
        i + 1 < self.track.len() && self.track[i] == self.track[i + 1]
    }
}

/// Differences between two monomers' planes, stopping once over `t` (the
/// count returned is then some value over t).
#[inline(always)]
fn ham<const SIMD: bool>(a: &[u64], b: &[u64], w: usize, t: u32) -> u32 {
    #[cfg(target_arch = "x86_64")]
    if SIMD {
        // SAFETY: SIMD is only set inside functions compiled for AVX2 and
        // POPCNT, called once the CPU is known to have them
        return unsafe { ham_avx2(a, b, w, t) };
    }
    let mut s = 0;
    let (a, b) = (&a[..4 * w], &b[..4 * w]);
    for k in 0..w {
        let d = (a[k] ^ b[k]) | (a[w + k] ^ b[w + k]) | (a[2 * w + k] ^ b[2 * w + k]) | a[3 * w + k] | b[3 * w + k];
        s += d.count_ones();
        if s > t {
            break;
        }
    }
    s
}

/// [`ham`] at positions known in both monomers only: an unknown position
/// in either is left out instead of counted.
#[inline(always)]
fn ham_known<const SIMD: bool>(a: &[u64], b: &[u64], w: usize, t: u32) -> u32 {
    #[cfg(target_arch = "x86_64")]
    if SIMD {
        // SAFETY: as in `ham`
        return unsafe { ham_known_avx2(a, b, w, t) };
    }
    let mut s = 0;
    let (a, b) = (&a[..4 * w], &b[..4 * w]);
    for k in 0..w {
        let d = (a[k] ^ b[k]) | (a[w + k] ^ b[w + k]) | (a[2 * w + k] ^ b[2 * w + k]);
        s += (d & !(a[3 * w + k] | b[3 * w + k])).count_ones();
        if s > t {
            break;
        }
    }
    s
}

/// [`ham_known`] four words at a time.
///
/// # Safety
/// As [`ham_avx2`].
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
#[inline]
unsafe fn ham_known_avx2(a: &[u64], b: &[u64], w: usize, t: u32) -> u32 {
    use std::arch::x86_64::*;
    assert!(a.len() >= 4 * w && b.len() >= 4 * w && w.is_multiple_of(4));
    let (pa, pb) = (a.as_ptr(), b.as_ptr());
    let mut s = 0u32;
    let mut k = 0;
    while k < w {
        // SAFETY: k + 4 <= w, and every plane offset plus k + 4 is within 4w
        let d = unsafe {
            let ld = |p: *const u64, off: usize| _mm256_loadu_si256(p.add(off) as *const __m256i);
            let lo = _mm256_xor_si256(ld(pa, k), ld(pb, k));
            let hi = _mm256_xor_si256(ld(pa, w + k), ld(pb, w + k));
            let de = _mm256_xor_si256(ld(pa, 2 * w + k), ld(pb, 2 * w + k));
            let un = _mm256_or_si256(ld(pa, 3 * w + k), ld(pb, 3 * w + k));
            // differing positions, and not unknown in either
            _mm256_andnot_si256(un, _mm256_or_si256(_mm256_or_si256(lo, hi), de))
        };
        let x = [
            _mm256_extract_epi64::<0>(d),
            _mm256_extract_epi64::<1>(d),
            _mm256_extract_epi64::<2>(d),
            _mm256_extract_epi64::<3>(d),
        ];
        s += x.iter().map(|&v| _popcnt64(v) as u32).sum::<u32>();
        if s > t {
            break;
        }
        k += 4;
    }
    s
}

/// [`MonomerSet::nearest`] on kernel `SIMD`, counting only below `best`.
#[inline(always)]
fn nearest_with<const SIMD: bool>(set: &MonomerSet, q: usize, targets: &[u32], skip: std::ops::Range<usize>, mut best: u32) -> u32 {
    let pq = set.planes(q);
    for &j in targets {
        let j = j as usize;
        if skip.contains(&j) {
            continue;
        }
        // stops once over `best`: only a smaller count, exact, matters
        let d = ham_known::<SIMD>(pq, set.planes(j), set.w, best);
        if d < best {
            best = d;
        }
    }
    best
}

/// [`nearest_with`] compiled for AVX2 and POPCNT.
///
/// # Safety
/// The CPU must have AVX2 and POPCNT.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
unsafe fn nearest_avx2(set: &MonomerSet, q: usize, targets: &[u32], skip: std::ops::Range<usize>, best: u32) -> u32 {
    nearest_with::<true>(set, q, targets, skip, best)
}

/// Longest shift [`MonomerSet::nearest_run`] carries lower bounds over.
const MAX_SHIFT: usize = 64;

/// [`MonomerSet::nearest_run`] on kernel `SIMD`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn nearest_run_with<const SIMD: bool>(set: &MonomerSet, q: &[u32], run: &[u32], before: &[u32], shift: Option<(usize, &[u32])>, max_unknown: u32, starts: std::ops::Range<usize>, mut best: u32) -> Option<u32> {
    let h = q.len();
    if h == 0 || run.len() < h {
        return None;
    }
    assert_eq!(before.len(), run.len() + 1, "one count more than monomers");
    let (p, sb) = match shift {
        Some((p, sb)) if (1..=MAX_SHIFT).contains(&p) => {
            assert_eq!(sb.len(), run.len() + 1, "one sum more than monomers");
            (p, sb)
        }
        _ => (0, &[][..]),
    };
    // stretches p apart that differ at no more than 1/16 of their positions
    // are summed in full
    let alike = (h * set.unit) as u32 / 16;
    let (lo, hi) = (starts.start, starts.end.min(run.len() - h + 1));
    // lb[(s - lo) % p]: a lower bound on stretch s's differences, from s - p
    let mut lb = [0u32; MAX_SHIFT];
    let mut any = false;
    for s in lo..hi {
        let slot = if p > 0 { (s - lo) % p } else { 0 };
        let carried = if p > 0 && s >= lo + p { lb[slot] } else { 0 };
        // the next stretch's bound from a lower bound x on this one's
        let next = |x: u32| {
            let ahead = if s + p + h <= run.len() { before[s + p + h] - before[s + p] } else { 0 };
            x.saturating_sub(sb[s + h] - sb[s]).saturating_sub(ahead)
        };
        if before[s + h] - before[s] > max_unknown {
            if p > 0 {
                lb[slot] = next(carried);
            }
            continue;
        }
        any = true;
        if best == 0 {
            break;
        }
        if carried >= best {
            lb[slot] = next(carried);
            continue;
        }
        // stops once at `stop`: only a smaller sum matters, unless the sum
        // in full lets the stretches after this one be skipped
        let stop = if p > 0 && sb[s + h] - sb[s] <= alike { u32::MAX } else { best };
        let mut acc = 0u32;
        for (j, &qi) in q.iter().enumerate() {
            acc = acc.saturating_add(ham_known::<SIMD>(set.planes(qi as usize), set.planes(run[s + j] as usize), set.w, stop - acc - 1));
            if acc >= stop {
                break;
            }
        }
        best = best.min(acc);
        if p > 0 {
            lb[slot] = next(acc);
        }
    }
    any.then_some(best)
}

/// [`nearest_run_with`] compiled for AVX2 and POPCNT.
///
/// # Safety
/// The CPU must have AVX2 and POPCNT.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
#[allow(clippy::too_many_arguments)]
unsafe fn nearest_run_avx2(set: &MonomerSet, q: &[u32], run: &[u32], before: &[u32], shift: Option<(usize, &[u32])>, max_unknown: u32, starts: std::ops::Range<usize>, best: u32) -> Option<u32> {
    nearest_run_with::<true>(set, q, run, before, shift, max_unknown, starts, best)
}

/// [`ham`] four words at a time.
///
/// # Safety
/// The CPU must have AVX2 and POPCNT; `w` is a multiple of 4 and the
/// slices hold `4 * w` words.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
#[inline]
unsafe fn ham_avx2(a: &[u64], b: &[u64], w: usize, t: u32) -> u32 {
    use std::arch::x86_64::*;
    assert!(a.len() >= 4 * w && b.len() >= 4 * w && w % 4 == 0);
    let (pa, pb) = (a.as_ptr(), b.as_ptr());
    let mut s = 0u32;
    let mut k = 0;
    while k < w {
        // SAFETY: k + 4 <= w, and every plane offset plus k + 4 is within 4w
        let d = unsafe {
            let ld = |p: *const u64, off: usize| _mm256_loadu_si256(p.add(off) as *const __m256i);
            let lo = _mm256_xor_si256(ld(pa, k), ld(pb, k));
            let hi = _mm256_xor_si256(ld(pa, w + k), ld(pb, w + k));
            let de = _mm256_xor_si256(ld(pa, 2 * w + k), ld(pb, 2 * w + k));
            let un = _mm256_or_si256(ld(pa, 3 * w + k), ld(pb, 3 * w + k));
            _mm256_or_si256(_mm256_or_si256(lo, hi), _mm256_or_si256(de, un))
        };
        let x = [
            _mm256_extract_epi64::<0>(d),
            _mm256_extract_epi64::<1>(d),
            _mm256_extract_epi64::<2>(d),
            _mm256_extract_epi64::<3>(d),
        ];
        s += x.iter().map(|&v| _popcnt64(v) as u32).sum::<u32>();
        if s > t {
            break;
        }
        k += 4;
    }
    s
}

/// A run of monomer pairs ([`find_runs`]): (i + k, j + k) for k < `len`, or
/// (i + k, j − k) when `inverted` (i and j on opposite strands); i < j. Indices are u32 (a set holds
/// fewer than 2³² monomers) to keep runs at 32 bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct PairRun {
    /// First monomer of the first block.
    pub i: u32,
    /// The monomer paired with `i`.
    pub j: u32,
    /// Pairs in the run.
    pub len: u32,
    /// Second block in reverse order.
    pub inverted: bool,
    /// Differences summed over the pairs.
    pub mismatches: u64,
    /// Most differences in one pair.
    pub max_mismatches: u32,
}

impl PairRun {
    /// The pairs, in order.
    pub fn pairs(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let (i, j) = (self.i as usize, self.j as usize);
        (0..self.len as usize).map(move |k| (i + k, if self.inverted { j - k } else { j + k }))
    }

    /// Differences per compared position: mismatches / (len · unit).
    pub fn divergence(&self, unit: usize) -> f64 {
        self.mismatches as f64 / (self.len as usize * unit).max(1) as f64
    }
}

/// All runs of at least `p.min_run` pairs among the monomers of `set`, in
/// order of (i, j, parallel before inverted). The same as comparing every
/// pair of monomers.
pub fn find_runs(set: &MonomerSet, p: &HorPairParams) -> Vec<PairRun> {
    find_runs_on(set, p, simd_ok())
}

/// [`find_runs`] for the runs between groups only: the set holds its
/// groups' monomers one group after another, group k from `starts[k]`
/// (increasing, `starts[0]` = 0), and only runs whose two blocks lie in
/// different groups are found and returned (those of [`find_runs`] with i
/// and j in different groups, in the same order). Pairs within a group are
/// never compared, so the work is that of the pairs between groups.
///
/// # Panics
/// If `starts` is not increasing from 0, or a group's start lies past the
/// set's end.
pub fn find_runs_between(set: &MonomerSet, p: &HorPairParams, starts: &[usize]) -> Vec<PairRun> {
    find_runs_with(set, p, simd_ok(), Strategy::Auto, Some(&next_starts(set.len(), starts)))
}

/// For each monomer, the first monomer of the next group (`n` for the last
/// group), from the groups' starts.
fn next_starts(n: usize, starts: &[usize]) -> Vec<u32> {
    assert!(starts.first().is_none_or(|&s| s == 0), "the first group starts at 0");
    assert!(starts.windows(2).all(|w| w[0] < w[1]) && starts.last().is_none_or(|&s| s <= n), "group starts increase within the set");
    let mut next = vec![n as u32; n];
    for (k, &s) in starts.iter().enumerate() {
        let e = starts.get(k + 1).copied().unwrap_or(n);
        next[s..e].fill(e as u32);
    }
    next
}

/// Band edges: `m` contiguous non-empty bands over the positions, cut so
/// each carries about the same information, −ln P(two monomers agree), from
/// the symbol frequencies at each position (plus a little per position, so
/// conserved stretches still split).
fn bands(set: &MonomerSet, m: usize, live: &[usize]) -> Vec<(usize, usize)> {
    let l = set.unit;
    let mut cost = vec![0f64; l];
    for (p, c) in cost.iter_mut().enumerate() {
        let mut n = [0u64; 6];
        for &i in live {
            n[set.symbol(i, p) as usize] += 1;
        }
        let known: u64 = n[0] + n[1] + n[2] + n[3] + n[5];
        let agree = if known == 0 {
            1.0
        } else {
            [0, 1, 2, 3, 5].iter().map(|&s| (n[s] as f64 / known as f64).powi(2)).sum::<f64>()
        };
        *c = -agree.max(1e-6).ln() + 0.01;
    }
    let total: f64 = cost.iter().sum();
    let mut out = Vec::with_capacity(m);
    let (mut start, mut acc) = (0usize, 0f64);
    for (p, &c) in cost.iter().enumerate() {
        acc += c;
        let left = m - out.len();
        // close the band when it reaches its share, keeping a position for
        // each band still to come
        let target = total * (out.len() + 1) as f64 / m as f64;
        if left > 1 && (acc >= target || l - (p + 1) < left) && l - (p + 1) >= left - 1 {
            out.push((start, p + 1));
            start = p + 1;
        }
    }
    out.push((start, l));
    debug_assert_eq!(out.len(), m);
    out
}

/// Hash of monomer i over positions [s, e); 0 when any is unknown.
fn band_key(set: &MonomerSet, i: usize, (s, e): (usize, usize)) -> u64 {
    const SEED: u64 = 0x51_7c_c1_b7_27_22_0a_95;
    let (w, d) = (set.w, set.planes(i));
    let mut h = 0u64;
    for k in s / 64..e.div_ceil(64) {
        let lo = if k == s / 64 { s % 64 } else { 0 };
        let hi = if k == (e - 1) / 64 { (e - 1) % 64 + 1 } else { 64 };
        let mask = (if hi == 64 { !0u64 } else { (1u64 << hi) - 1 }) & !((1u64 << lo) - 1);
        if d[3 * w + k] & mask != 0 {
            return 0;
        }
        for plane in 0..3 {
            h = (h.rotate_left(5) ^ (d[plane * w + k] & mask)).wrapping_mul(SEED);
        }
    }
    // never 0, which marks "unknown in this band"
    h | 1
}

/// What the pair loops share.
struct Ctx<'a> {
    set: &'a MonomerSet,
    t: u32,
    min_run: usize,
    /// between groups only ([`find_runs_between`]): each monomer's first
    /// partner, the first monomer of the next group
    next: Option<&'a [u32]>,
}

impl Ctx<'_> {
    /// The first monomer that `i` is compared with.
    #[inline(always)]
    fn first_col(&self, i: usize) -> usize {
        match self.next {
            Some(v) => v[i] as usize,
            None => i + 1,
        }
    }

    /// The first member after `x` in bucket `v[..e]` (in monomer order)
    /// that `v[x]` is compared with.
    #[inline(always)]
    fn first_in_bucket(&self, v: &[(u64, u32)], x: usize, e: usize) -> usize {
        match self.next {
            Some(nx) => {
                let f = nx[v[x].1 as usize];
                x + 1 + v[x + 1..e].partition_point(|y| y.1 < f)
            }
            None => x + 1,
        }
    }

    #[inline(always)]
    fn pairs<const SIMD: bool>(&self, i: usize, j: usize) -> u32 {
        ham::<SIMD>(self.set.planes(i), self.set.planes(j), self.set.w, self.t)
    }

    /// The run through pair (i, j), which has `d0` differences and whose i
    /// is an anchor (a multiple of `min_run`), when i is the first anchor
    /// of the run: walk back along the diagonal (same strand: parallel) or
    /// anti-diagonal (opposite strands: inverted) while the pairs go on,
    /// and stop once the walk reaches the previous anchor, which reports
    /// the run itself; then on to the run's end. Every run of at least
    /// `min_run` pairs has an anchor on its i side, so each is reported
    /// once.
    #[inline(always)]
    fn follow<const SIMD: bool>(&self, i: usize, j: usize, d0: u32, out: &mut Vec<PairRun>) {
        let (set, t, r) = (self.set, self.t, self.min_run);
        let same = set.strand[i] == set.strand[j];
        // parallel: (i − k, j − k) back, (i + k, j + k) on
        'par: {
            if !same {
                break 'par;
            }
            let (mut back, mut sum, mut max) = (0usize, d0 as u64, d0);
            while back < i && set.next_to(i - back - 1) && set.next_to(j - back - 1) {
                let d = self.pairs::<SIMD>(i - back - 1, j - back - 1);
                if d > t {
                    break;
                }
                back += 1;
                if back == r {
                    break 'par;
                }
                (sum, max) = (sum + d as u64, max.max(d));
            }
            let mut on = 1usize;
            while set.next_to(i + on - 1) && set.next_to(j + on - 1) {
                let d = self.pairs::<SIMD>(i + on, j + on);
                if d > t {
                    break;
                }
                (on, sum, max) = (on + 1, sum + d as u64, max.max(d));
            }
            if back + on >= r {
                out.push(PairRun { i: (i - back) as u32, j: (j - back) as u32, len: (back + on) as u32, inverted: false, mismatches: sum, max_mismatches: max });
            }
        }
        // inverted: (i − k, j + k) back, (i + k, j − k) on while i + k < j − k
        'inv: {
            if same {
                break 'inv;
            }
            let (mut back, mut sum, mut max) = (0usize, d0 as u64, d0);
            while back < i && set.next_to(i - back - 1) && set.next_to(j + back) {
                let d = self.pairs::<SIMD>(i - back - 1, j + back + 1);
                if d > t {
                    break;
                }
                back += 1;
                if back == r {
                    break 'inv;
                }
                (sum, max) = (sum + d as u64, max.max(d));
            }
            let mut on = 1usize;
            // j − on > i + on >= 0 keeps the subtraction in range
            while i + on < j - on && set.next_to(i + on - 1) && set.next_to(j - on) {
                let d = self.pairs::<SIMD>(i + on, j - on);
                if d > t {
                    break;
                }
                (on, sum, max) = (on + 1, sum + d as u64, max.max(d));
            }
            if back + on >= r {
                out.push(PairRun { i: (i - back) as u32, j: (j + back) as u32, len: (back + on) as u32, inverted: true, mismatches: sum, max_mismatches: max });
            }
        }
    }

    /// Every pair (i, j > i) with i an anchor in `rows`, a tile of columns
    /// at a time (the columns' planes are contiguous).
    #[inline(always)]
    fn all_pairs<const SIMD: bool>(&self, rows: std::ops::Range<usize>, out: &mut Vec<PairRun>) {
        let (set, n, r) = (self.set, self.set.len(), self.min_run);
        let first = rows.start.next_multiple_of(r);
        if first >= rows.end {
            return;
        }
        let pw = 4 * set.w;
        let mut c0 = first + 1;
        while c0 < n {
            let c1 = (c0 + TILE).min(n);
            for i in (first..rows.end).step_by(r) {
                let from = c0.max(self.first_col(i));
                if from >= c1 {
                    continue;
                }
                let pi = set.planes(i);
                for (k, pj) in set.data[pw * from..pw * c1].chunks_exact(pw).enumerate() {
                    let d = ham::<SIMD>(pi, pj, set.w, self.t);
                    if d <= self.t {
                        self.follow::<SIMD>(i, from + k, d, out);
                    }
                }
            }
            c0 = c1;
        }
    }

    /// Pairs within one bucket (monomers `v[..e]` sharing band `b`, in
    /// order): rows `r0..r1` that are anchors against every later member, a
    /// tile of columns at a time, each pair only if `b` is the first band
    /// the two share.
    #[inline(always)]
    fn bucket<const SIMD: bool>(&self, w: &Work, b: usize, (e, r0, r1): (usize, usize, usize), out: &mut Vec<PairRun>) {
        let (v, keys, m, r) = (&w.sorted[b], &w.keys, w.m, self.min_run);
        // each anchor row and the first member it is compared with
        let mut rows = [(0usize, 0usize); ROWS];
        let mut nr = 0;
        for x in r0..r1 {
            if v[x].1 as usize % r == 0 {
                rows[nr] = (x, self.first_in_bucket(v, x, e));
                nr += 1;
            }
        }
        let rows = &rows[..nr];
        let Some(mut c0) = rows.iter().map(|x| x.1).min() else { return };
        while c0 < e {
            let c1 = (c0 + TILE).min(e);
            for &(x, y0) in rows {
                let i = v[x].1 as usize;
                let ki = &keys[i * m..i * m + b];
                for y in &v[c0.max(y0).min(c1)..c1] {
                    let j = y.1 as usize;
                    let kj = &keys[j * m..j * m + b];
                    if ki.iter().zip(kj).any(|(&a, &c)| a == c && a != 0) {
                        continue;
                    }
                    let d = self.pairs::<SIMD>(i, j);
                    if d <= self.t {
                        self.follow::<SIMD>(i, j, d, out);
                    }
                }
            }
            c0 = c1;
        }
    }
}

/// Columns compared against a unit's rows before moving on, so they stay
/// in cache.
const TILE: usize = 256;

/// The band keys and buckets.
struct Work {
    m: usize,
    /// keys[i * m + b]: monomer i's hash over band b (0: unknown there)
    keys: Vec<u64>,
    /// per band, (key, monomer) sorted: buckets of equal keys
    sorted: Vec<Vec<(u64, u32)>>,
}

/// A unit of work: every pair from rows `r0..r1` (`band` None), or bucket
/// rows in band `band`.
#[derive(Clone, Copy)]
struct Unit {
    band: Option<usize>,
    e: usize,
    r0: usize,
    r1: usize,
}

#[inline(always)]
fn unit_with<const SIMD: bool>(c: &Ctx, w: &Work, u: Unit, out: &mut Vec<PairRun>) {
    match u.band {
        None => c.all_pairs::<SIMD>(u.r0..u.r1, out),
        Some(b) => c.bucket::<SIMD>(w, b, (u.e, u.r0, u.r1), out),
    }
}

/// [`unit_with`] compiled for AVX2 and POPCNT.
///
/// # Safety
/// The CPU must have AVX2 and POPCNT.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
unsafe fn unit_avx2(c: &Ctx, w: &Work, u: Unit, out: &mut Vec<PairRun>) {
    unit_with::<true>(c, w, u, out)
}

/// One unit of work, on the fastest kernel the CPU has (`simd`).
fn unit(c: &Ctx, simd: bool, w: &Work, u: Unit) -> Vec<PairRun> {
    let mut out = Vec::new();
    #[cfg(target_arch = "x86_64")]
    if simd {
        // SAFETY: `simd` is only set when the CPU has AVX2 and POPCNT
        unsafe { unit_avx2(c, w, u, &mut out) };
        return out;
    }
    let _ = simd;
    unit_with::<false>(c, w, u, &mut out);
    out
}

fn simd_ok() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
    }
    #[cfg(not(target_arch = "x86_64"))]
    false
}

/// Rows of a bucket (or of the whole set) to a unit of work.
const ROWS: usize = 64;

/// How candidate pairs are found: [`Strategy::Auto`] picks the cheaper.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Strategy {
    Auto,
    /// pairs sharing a band, whatever their number (tests)
    #[cfg_attr(not(test), allow(dead_code))]
    Bands,
    /// every pair with an anchor
    AllPairs,
}

/// A pair from a band's bucket costs about this many times a pair in the
/// all-pairs loop (key check, scattered monomers): on A. thaliana CEN178
/// (Kew-1, 80,024 monomers, 56% of pairs in a bucket) the two took the
/// same time.
const BAND_COST: u64 = 2;

fn find_runs_on(set: &MonomerSet, p: &HorPairParams, simd: bool) -> Vec<PairRun> {
    find_runs_with(set, p, simd, Strategy::Auto, None)
}

fn find_runs_with(set: &MonomerSet, p: &HorPairParams, simd: bool, strategy: Strategy, next: Option<&[u32]>) -> Vec<PairRun> {
    let n = set.len();
    let l = set.unit;
    if n < 2 || l == 0 {
        return Vec::new();
    }
    let t = max_mismatches(l, p.max_div);
    let c = Ctx { set, t, min_run: p.min_run.max(1), next };
    let m = t as usize + 1;
    let mut work = Work { m, keys: Vec::new(), sorted: Vec::new() };
    let mut units: Vec<Unit> = Vec::new();
    let every = || (0..n.div_ceil(ROWS)).map(|k| Unit { band: None, e: n, r0: k * ROWS, r1: ((k + 1) * ROWS).min(n) });
    // more bands than positions (max_div 1, from the library) leaves only
    // every pair
    if l < m || strategy == Strategy::AllPairs {
        units.extend(every());
    } else {
        // monomers with more unknown positions than t pair with nothing
        let live: Vec<usize> = (0..n).filter(|&i| set.unknown[i] <= t).collect();
        let edges = bands(set, m, &live);
        let mut keys = vec![0u64; n * m];
        keys.par_chunks_mut(m).enumerate().for_each(|(i, k)| {
            if set.unknown[i] <= t {
                for (b, &e) in edges.iter().enumerate() {
                    k[b] = band_key(set, i, e);
                }
            }
        });
        work.sorted = (0..m)
            .into_par_iter()
            .map(|b| {
                let mut v: Vec<(u64, u32)> =
                    live.iter().filter(|&&i| keys[i * m + b] != 0).map(|&i| (keys[i * m + b], i as u32)).collect();
                v.par_sort_unstable();
                v
            })
            .collect();
        work.keys = keys;
        for (b, v) in work.sorted.iter().enumerate() {
            let mut s = 0;
            while s < v.len() {
                let mut e = s + 1;
                while e < v.len() && v[e].0 == v[s].0 {
                    e += 1;
                }
                let mut r = s;
                while r + 1 < e {
                    let re = (r + ROWS).min(e - 1);
                    units.push(Unit { band: Some(b), e, r0: r, r1: re });
                    r = re;
                }
                s = e;
            }
        }
        // the bands' candidates (pairs in a bucket, a pair once per band it
        // shares) against every pair: CEN178-like satellites, homogeneous
        // without a HOR, share a band in most pairs
        let all = match next {
            None => (n as u64) * (n as u64 - 1) / 2,
            Some(nx) => (0..n).map(|i| (n - nx[i] as usize) as u64).sum(),
        };
        let in_buckets: u64 = units
            .iter()
            .map(|u| {
                let v = &work.sorted[u.band.expect("bucket units")];
                (u.r0..u.r1).map(|x| (u.e - c.first_in_bucket(v, x, u.e)) as u64).sum::<u64>()
            })
            .sum();
        if strategy == Strategy::Auto && in_buckets.saturating_mul(BAND_COST) > all {
            work = Work { m, keys: Vec::new(), sorted: Vec::new() };
            units.clear();
            units.extend(every());
        }
    }
    let t0 = std::time::Instant::now();
    // an eighth of the units at a time: rayon collects each part in pieces
    // before moving them to `runs`, so only a part is ever held twice
    let mut runs: Vec<PairRun> = Vec::new();
    for part in units.chunks(units.len().div_ceil(8).max(1)) {
        runs.par_extend(part.par_iter().flat_map_iter(|&u| unit(&c, simd, &work, u)));
    }
    runs.sort_unstable();
    if n >= 10_000 {
        crate::timing::timing!("hor_pairs: unit {l} bp, {n} monomers, t {t}, {} runs in {:.2}s", runs.len(), t0.elapsed().as_secs_f64());
    }
    runs
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
    }

    /// Every pair compared position by position, runs by definition.
    pub(crate) fn naive(syms: &[Vec<u8>], tracks: &[u32], strands: &[bool], p: &HorPairParams) -> Vec<PairRun> {
        let n = syms.len();
        let l = syms.first().map_or(0, |s| s.len());
        let t = max_mismatches(l, p.max_div);
        let d = |i: usize, j: usize| -> u32 {
            (0..l).filter(|&q| syms[i][q] == UNKNOWN || syms[j][q] == UNKNOWN || syms[i][q] != syms[j][q]).count() as u32
        };
        let next = |i: usize| i + 1 < n && tracks[i] == tracks[i + 1];
        let mut out = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if d(i, j) > t {
                    continue;
                }
                // by definition: same strand parallel, opposite inverted
                {
                    let inverted = strands[i] != strands[j];
                    let before = if inverted {
                        i > 0 && next(i - 1) && next(j) && d(i - 1, j + 1) <= t
                    } else {
                        i > 0 && next(i - 1) && next(j - 1) && d(i - 1, j - 1) <= t
                    };
                    if before {
                        continue;
                    }
                    let mut r = PairRun { i: i as u32, j: j as u32, len: 0, inverted, mismatches: 0, max_mismatches: 0 };
                    loop {
                        let k = r.len as usize;
                        let (x, y) = if inverted { (i + k, j.wrapping_sub(k)) } else { (i + k, j + k) };
                        if k > 0 {
                            let ok = if inverted { x < y && next(x - 1) && next(y) } else { next(x - 1) && next(y - 1) };
                            if !ok {
                                break;
                            }
                        }
                        let dd = d(x, y);
                        if dd > t {
                            break;
                        }
                        r.len += 1;
                        r.mismatches += dd as u64;
                        r.max_mismatches = r.max_mismatches.max(dd);
                    }
                    if r.len as usize >= p.min_run {
                        out.push(r);
                    }
                }
            }
        }
        out.sort_unstable();
        out
    }

    fn set_of(syms: &[Vec<u8>], tracks: &[u32], strands: &[bool]) -> MonomerSet {
        let mut s = MonomerSet::new(syms[0].len());
        for ((x, &t), &st) in syms.iter().zip(tracks).zip(strands) {
            s.push(x, t, st);
        }
        s
    }

    /// Monomers from a few HOR units with variants, deletions and unknown
    /// stretches, on a few tracks, each on a random strand. A track on the
    /// other strand holds its blocks in reverse order, as an inversion
    /// leaves them; some blocks are also reversed on their own strand,
    /// which must not give inverted runs.
    fn planted(g: &mut Rng, l: usize, n: usize) -> (Vec<Vec<u8>>, Vec<u32>, Vec<bool>) {
        let units: Vec<Vec<u8>> = (0..5).map(|_| (0..l).map(|_| (g.next() % 4) as u8).collect()).collect();
        let mut syms: Vec<Vec<u8>> = Vec::new();
        let mut tracks = Vec::new();
        let mut strands = Vec::new();
        let mut track = 0u32;
        let mut strand = true;
        while syms.len() < n {
            let mult = 1 + (g.next() % 4) as usize;
            let reps = 1 + (g.next() % 5) as usize;
            let mut block: Vec<usize> = (0..mult).map(|_| (g.next() % 5) as usize).collect();
            if !strand {
                block.reverse();
            }
            for _ in 0..reps {
                if g.next() % 6 == 0 {
                    block.reverse();
                }
                for &u in &block {
                    let mut s = units[u].clone();
                    for q in s.iter_mut() {
                        match g.next() % 200 {
                            0..=2 => *q = (g.next() % 4) as u8,
                            3 => *q = DELETED,
                            4 => *q = UNKNOWN,
                            _ => {}
                        }
                    }
                    if g.next() % 23 == 0 {
                        // a partial copy
                        let cut = (g.next() as usize) % l;
                        s[..cut].fill(UNKNOWN);
                    }
                    syms.push(s);
                    tracks.push(track);
                    strands.push(strand);
                }
            }
            if g.next() % 3 == 0 {
                track += 1;
                strand = g.next() % 2 == 0;
            }
        }
        (syms, tracks, strands)
    }

    #[test]
    fn runs_match_every_pair() {
        let mut g = Rng(0x40e_9a12);
        let mut seen = [0usize; 4];
        let mut seen_between = 0usize;
        for case in 0..126 {
            let l = if case < 120 { [20usize, 64, 65, 100, 171, 300][case % 6] } else { 64 };
            // the last few longer than a tile of columns
            let n = if case < 120 { 10 + (g.next() % 150) as usize } else { 2 * TILE + 1 + (g.next() % 300) as usize };
            let (syms, tracks, strands) = planted(&mut g, l, n);
            let set = set_of(&syms, &tracks, &strands);
            for i in 0..syms.len().min(20) {
                for j in 0..syms.len().min(20) {
                    let want = (0..l)
                        .filter(|&q| syms[i][q] == UNKNOWN || syms[j][q] == UNKNOWN || syms[i][q] != syms[j][q])
                        .count() as u32;
                    assert_eq!(set.mismatches(i, j), want);
                    for q in 0..l {
                        assert_eq!(set.symbol(i, q), syms[i][q]);
                    }
                }
            }
            // max_div 1 (from the library: the command refuses it) pairs
            // everything, with more bands than positions
            for (max_div, min_run) in [(0.0, 1), (0.03, 3), (0.05, 2), (0.1, 3), (0.2, 4), (0.995, 2), (1.0, 3)] {
                let p = HorPairParams { max_div, min_run, ..HorPairParams::default() };
                let want = naive(&syms, &tracks, &strands, &p);
                assert_eq!(find_runs(&set, &p), want, "case {case}, l {l}, {max_div} {min_run}");
                assert_eq!(find_runs_on(&set, &p, false), want, "case {case} scalar");
                for st in [Strategy::Bands, Strategy::AllPairs] {
                    assert_eq!(find_runs_with(&set, &p, simd_ok(), st, None), want, "case {case} {st:?}");
                }
                // between groups: tracks in groups of three, in order
                let starts: Vec<usize> =
                    (0..set.len()).filter(|&i| i == 0 || tracks[i] / 3 != tracks[i - 1] / 3).collect();
                let between: Vec<PairRun> =
                    want.iter().filter(|r| tracks[r.i as usize] / 3 != tracks[r.j as usize] / 3).copied().collect();
                assert_eq!(find_runs_between(&set, &p, &starts), between, "case {case} between");
                let next = next_starts(set.len(), &starts);
                for st in [Strategy::Bands, Strategy::AllPairs] {
                    assert_eq!(find_runs_with(&set, &p, simd_ok(), st, Some(&next)), between, "case {case} between {st:?}");
                    assert_eq!(find_runs_with(&set, &p, false, st, Some(&next)), between, "case {case} between scalar");
                }
                seen_between += between.len();
                seen[0] += want.iter().filter(|r| !r.inverted).count();
                seen[1] += want.iter().filter(|r| r.inverted).count();
                seen[2] += want.iter().filter(|r| tracks[r.i as usize] != tracks[r.j as usize]).count();
                seen[3] += want.iter().filter(|r| r.mismatches > 0).count();
            }
        }
        // the inputs exercise every kind of run
        assert!(seen.iter().all(|&x| x > 100), "{seen:?}");
        assert!(seen_between > 100, "{seen_between} runs between groups");
    }

    #[test]
    fn nearest_is_the_least_count() {
        let mut g = Rng(0x0ea7);
        for l in [20usize, 64, 171, 300] {
            let (syms, tracks, strands) = planted(&mut g, l, 200);
            let set = set_of(&syms, &tracks, &strands);
            let targets: Vec<u32> = (0..set.len() as u32).filter(|i| i % 3 != 1).collect();
            for q in (0..set.len()).step_by(7) {
                let skip = q.saturating_sub(5)..q + 5;
                let want = targets
                    .iter()
                    .map(|&j| j as usize)
                    .filter(|j| !skip.contains(j))
                    .map(|j| set.mismatches_known(q, j))
                    .min()
                    .unwrap_or(u32::MAX);
                assert_eq!(set.nearest(q, &targets, skip.clone()), want, "l {l}, q {q}");
                assert_eq!(nearest_with::<false>(&set, q, &targets, skip, u32::MAX), want);
                // under a bound: the least count below it, else the bound
                let all = targets.iter().map(|&j| set.mismatches_known(q, j as usize)).min().unwrap_or(u32::MAX);
                for bound in [0, 1, all.saturating_sub(1), all, all.saturating_add(1), u32::MAX] {
                    let got = set.nearest_under(q, &targets, bound);
                    assert_eq!(got, all.min(bound), "l {l}, q {q}, bound {bound}");
                    assert_eq!(nearest_with::<false>(&set, q, &targets, 0..0, bound), got);
                }
            }
            assert_eq!(set.nearest(0, &[], 0..0), u32::MAX);
        }
    }

    /// A run of monomers against the stretches of another: the least sum
    /// of known differences over the stretches with few enough unknown
    /// positions, under a bound, on whichever kernel the CPU has and on the
    /// scalar one alike, and the same with stretches skipped by a shift.
    #[test]
    fn nearest_run_is_the_least_sum_over_stretches() {
        let mut g = Rng(0x0ea9);
        for l in [20usize, 171, 300] {
            let (syms, tracks, strands) = planted(&mut g, l, 150);
            let set = set_of(&syms, &tracks, &strands);
            // every other monomer, backwards; and all in order, whose blocks
            // of 1 to 4 monomers repeat 1.5% apart, so that shifts skip
            let runs: [Vec<u32>; 2] = [(0..set.len() as u32).rev().step_by(2).collect(), (0..set.len() as u32).collect()];
            for run in &runs {
                let mut before = vec![0u32];
                for &i in run {
                    before.push(before[before.len() - 1] + set.unknown(i as usize));
                }
                let sums: Vec<(usize, Vec<u32>)> = (1..=4)
                    .map(|p| {
                        let mut v = vec![0u32];
                        for i in 0..run.len() {
                            let d = if i + p < run.len() { set.mismatches_known(run[i] as usize, run[i + p] as usize) } else { 0 };
                            v.push(v[i] + d);
                        }
                        (p, v)
                    })
                    .collect();
                for h in [1usize, 3, 7] {
                    for start in (0..set.len() - h).step_by(23) {
                        let q: Vec<u32> = (start as u32..(start + h) as u32).collect();
                        for max_unk in [0, (l / 10 * h) as u32, u32::MAX] {
                            // all starts, some, none; a range past the last start is cut there
                            for range in [0..run.len(), 5..run.len() / 2, run.len() / 2..run.len() + 9, 4..4] {
                                let want = (range.start..range.end.min(run.len() - h + 1))
                                    .filter(|&s| before[s + h] - before[s] <= max_unk)
                                    .map(|s| (0..h).map(|j| set.mismatches_known(q[j] as usize, run[s + j] as usize)).sum::<u32>())
                                    .min();
                                let w = want.unwrap_or(5);
                                for bound in [0, 1, w.saturating_sub(1), w, w + 1, u32::MAX] {
                                    let got = set.nearest_run(&q, run, &before, None, max_unk, range.clone(), bound);
                                    assert_eq!(got, want.map(|x| x.min(bound)), "l {l}, h {h}, start {start}, max {max_unk}, {range:?}, bound {bound}");
                                    assert_eq!(nearest_run_with::<false>(&set, &q, run, &before, None, max_unk, range.clone(), bound), got);
                                    for (p, v) in &sums {
                                        let shift = Some((*p, &v[..]));
                                        assert_eq!(set.nearest_run(&q, run, &before, shift, max_unk, range.clone(), bound), got, "shift {p}");
                                        assert_eq!(nearest_run_with::<false>(&set, &q, run, &before, shift, max_unk, range.clone(), bound), got, "shift {p}");
                                    }
                                }
                            }
                        }
                    }
                }
                assert_eq!(set.nearest_run(&[], run, &before, None, u32::MAX, 0..run.len(), u32::MAX), None);
            }
            assert_eq!(set.nearest_run(&[0, 1], &[2], &[0, 0], None, u32::MAX, 0..1, u32::MAX), None);
        }
    }

    /// The masked kernel ([`ham_known`]) counts, scalar and AVX2 alike,
    /// the positions known in both monomers where they differ, and stops
    /// past its threshold the same way; the unmasked one ([`ham`]) still
    /// counts unknown positions.
    #[test]
    fn masked_kernels_agree_and_leave_out_unknown_positions() {
        let mut g = Rng(0x0ea8);
        for l in [20usize, 64, 171, 300, 1000] {
            // a fifth of positions unknown, a tenth deleted
            let syms: Vec<Vec<u8>> = (0..60)
                .map(|_| {
                    (0..l)
                        .map(|_| match g.next() % 10 {
                            0 | 1 => UNKNOWN,
                            2 => DELETED,
                            _ => (g.next() % 4) as u8,
                        })
                        .collect()
                })
                .collect();
            let set = set_of(&syms, &vec![0; syms.len()], &vec![true; syms.len()]);
            for i in 0..set.len() {
                for j in 0..set.len() {
                    let known = (0..l)
                        .filter(|&p| {
                            let (a, b) = (syms[i][p], syms[j][p]);
                            a != UNKNOWN && b != UNKNOWN && a != b
                        })
                        .count() as u32;
                    let any = (0..l).filter(|&p| syms[i][p] == UNKNOWN || syms[j][p] == UNKNOWN || syms[i][p] != syms[j][p]).count() as u32;
                    assert_eq!(set.mismatches_known(i, j), known, "l {l}");
                    assert_eq!(set.mismatches(i, j), any, "l {l}");
                    let (pi, pj) = (set.planes(i), set.planes(j));
                    for t in [u32::MAX, 0, 3, known.saturating_sub(1), known, known + 1, (g.next() % (l as u64)) as u32] {
                        let s = ham_known::<false>(pi, pj, set.w, t);
                        assert!(if known <= t { s == known } else { s > t }, "l {l}, t {t}: {s} for {known}");
                        #[cfg(target_arch = "x86_64")]
                        if simd_ok() {
                            // SAFETY: the CPU has AVX2 and POPCNT
                            let v = unsafe { ham_known_avx2(pi, pj, set.w, t) };
                            assert!(if known <= t { v == known } else { v > t }, "l {l}, t {t}: avx2 {v} for {known}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn exact_runs_on_a_planted_layout() {
        // track 0: A B C A B C (a 3-monomer HOR, two copies)
        // track 1: C B A on the other strand, as an inversion leaves it
        // track 2: A B C again, one variant per monomer
        // track 3: C B A on the same strand as track 0: reversed order
        //   without a change of strand is no inversion, so no runs
        let mut g = Rng(0xbeef);
        let l = 100;
        let u: Vec<Vec<u8>> = (0..3).map(|_| (0..l).map(|_| (g.next() % 4) as u8).collect()).collect();
        let var = |s: &Vec<u8>, q: usize| {
            let mut s = s.clone();
            s[q] = (s[q] + 1) % 4;
            s
        };
        let syms = vec![
            u[0].clone(),
            u[1].clone(),
            u[2].clone(),
            u[0].clone(),
            u[1].clone(),
            u[2].clone(),
            u[2].clone(),
            u[1].clone(),
            u[0].clone(),
            var(&u[0], 5),
            var(&u[1], 6),
            var(&u[2], 7),
            u[2].clone(),
            u[1].clone(),
            u[0].clone(),
        ];
        let tracks = vec![0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3];
        let mut strands = vec![true; 15];
        strands[6..9].fill(false);
        let set = set_of(&syms, &tracks, &strands);
        let p = HorPairParams { max_div: 0.03, min_run: 3, ..HorPairParams::default() };
        let r = |i: u32, j: u32, len: u32, inverted, mismatches, max_mismatches| PairRun { i, j, len, inverted, mismatches, max_mismatches };
        let want = vec![
            r(0, 3, 3, false, 0, 0),
            r(0, 8, 3, true, 0, 0),
            r(0, 9, 3, false, 3, 1),
            r(3, 8, 3, true, 0, 0),
            r(3, 9, 3, false, 3, 1),
            r(6, 11, 3, true, 3, 1),
        ];
        assert_eq!(find_runs(&set, &p), want);
        assert_eq!(naive(&syms, &tracks, &strands, &p), want);
    }

    #[test]
    #[ignore = "timing: cargo test --release -- --ignored bench_hamming --nocapture"]
    fn bench_hamming() {
        let mut g = Rng(7);
        for l in [171usize, 178, 340, 1000] {
            let n = 4096;
            let syms: Vec<Vec<u8>> = (0..n).map(|_| (0..l).map(|_| (g.next() % 4) as u8).collect()).collect();
            let set = set_of(&syms, &vec![0; n], &vec![true; n]);
            let w = set.w;
            let t0 = std::time::Instant::now();
            let mut s = 0u64;
            for i in 0..n {
                for j in 0..n {
                    s += ham::<false>(set.planes(i), set.planes(j), w, u32::MAX) as u64;
                }
            }
            let scalar = t0.elapsed().as_secs_f64();
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "popcnt")]
                unsafe fn pop(set: &MonomerSet, n: usize) -> u64 {
                    let mut s = 0u64;
                    for i in 0..n {
                        for j in 0..n {
                            s += ham::<false>(set.planes(i), set.planes(j), set.w, u32::MAX) as u64;
                        }
                    }
                    s
                }
                #[target_feature(enable = "avx2,popcnt")]
                unsafe fn simd(set: &MonomerSet, n: usize) -> u64 {
                    let mut s = 0u64;
                    for i in 0..n {
                        for j in 0..n {
                            s += ham::<true>(set.planes(i), set.planes(j), set.w, u32::MAX) as u64;
                        }
                    }
                    s
                }
                let t1 = std::time::Instant::now();
                let s1 = unsafe { pop(&set, n) };
                let popcnt = t1.elapsed().as_secs_f64();
                let t2 = std::time::Instant::now();
                let s2 = unsafe { simd(&set, n) };
                let avx2 = t2.elapsed().as_secs_f64();
                assert_eq!((s, s1), (s2, s2));
                let per = |x: f64| x / (n * n) as f64 * 1e9;
                eprintln!("L {l}: scalar {:.2} ns, popcnt {:.2} ns, avx2 {:.2} ns per pair", per(scalar), per(popcnt), per(avx2));
            }
            #[cfg(not(target_arch = "x86_64"))]
            eprintln!("L {l}: scalar {:.2} ns per pair (sum {s})", scalar / (n * n) as f64 * 1e9);
        }
    }

    /// A homogeneous satellite without HOR, as A. thaliana CEN178: copies
    /// made by duplicating short blocks with a few new variants, so random
    /// pairs differ at ~3–20 of 178 positions. Times the run finder (MMSAT_BENCH_N
    /// monomers, default 40,000).
    #[test]
    #[ignore]
    fn bench_homogeneous() {
        let n: usize = std::env::var("MMSAT_BENCH_N").ok().and_then(|s| s.parse().ok()).unwrap_or(40_000);
        let l = 178;
        let mut g = Rng(0x178);
        let mut syms: Vec<Vec<u8>> = vec![(0..l).map(|_| (g.next() % 4) as u8).collect()];
        while syms.len() < n {
            // copy a block of 1–20 monomers from the last 2,000 to the end
            let k = 1 + (g.next() % 20) as usize;
            let from = syms.len().saturating_sub(2000) + (g.next() as usize % syms.len().min(2000));
            for x in from..(from + k).min(syms.len()) {
                let mut s = syms[x].clone();
                // ~0.5% new variants per copy, some recurrent positions
                for _ in 0..(g.next() % 3) {
                    let p = if g.next() % 10 != 0 { (g.next() % 40) as usize * 4 } else { (g.next() % l as u64) as usize };
                    s[p] = (s[p] + 1 + (g.next() % 3) as u8) % 4;
                }
                syms.push(s);
            }
        }
        syms.truncate(n);
        let mut tracks: Vec<u32> = (0..n).map(|i| (i / 5000) as u32).collect();
        // or a real family's monomers, as MMSAT_DUMP_SET writes them
        if let Some(f) = std::env::var_os("MMSAT_BENCH_SET") {
            let b = std::fs::read(f).unwrap();
            let u = |o: usize| u32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize;
            let (n, l) = (u(0), u(4));
            tracks = (0..n).map(|i| u(8 + 4 * i) as u32).collect();
            let s0 = 8 + 4 * n;
            syms = (0..n).map(|i| b[s0 + i * l..s0 + (i + 1) * l].to_vec()).collect();
        }
        let n = syms.len();
        let set = set_of(&syms, &tracks, &vec![true; n]);
        let mut rnd = [0u32; 21];
        for _ in 0..20_000 {
            let (i, j) = ((g.next() % n as u64) as usize, (g.next() % n as u64) as usize);
            rnd[(set.mismatches(i, j) as usize).min(20)] += 1;
        }
        let le5: u32 = rnd[..6].iter().sum();
        let p = HorPairParams::default();
        let st = match std::env::var("MMSAT_BENCH_STRATEGY").as_deref() {
            Ok("bands") => Strategy::Bands,
            Ok("all") => Strategy::AllPairs,
            _ => Strategy::Auto,
        };
        let t0 = std::time::Instant::now();
        let runs = find_runs_with(&set, &p, simd_ok(), st, None);
        let el = t0.elapsed().as_secs_f64();
        let h = runs.iter().fold(0u64, |h, r| (h ^ (r.i as u64 * 31 + r.j as u64 * 7 + r.len as u64)).wrapping_mul(0x100_0000_01b3));
        eprintln!(
            "homogeneous: {n} monomers, random pairs <= 5: {:.4}, {} runs (hash {h:x}) in {el:.2}s",
            le5 as f64 / 20_000.0,
            runs.len()
        );
    }
}
