//! Pass 2: from a candidate region to tandem arrays.
//!
//! 1. Distances to the previous k-mer occurrence for every position.
//! 2. Windows whose distances cluster at one period; runs of windows with
//!    compatible periods (equal or a multiple, for HOR vs monomer) are rough
//!    arrays.
//! 3. Per rough array: period estimate, de Bruijn seed, polished monomer
//!    consensus.
//! 4. Wraparound decomposition of the padded rough array into monomer
//!    copies, each scored `(1 − θ)·length − edits`; maximal scoring runs of
//!    copies are the arrays (so flanks, and insertions such as TEs inside an
//!    array, fall outside them).

use crate::consensus;
use crate::engine::Params;
use crate::hor::Hor;
use crate::kmer::with_scanner;
use crate::period::{self, PeriodEst};
use crate::segment::max_segments;
use crate::wrap;
use std::collections::BTreeMap;

/// One monomer copy, in sequence coordinates, with its edit cost to the
/// array consensus.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MonomerCopy {
    /// Start in the sequence (0-based).
    pub start: u32,
    /// End in the sequence (exclusive).
    pub end: u32,
    /// Edit distance to the array consensus.
    pub cost: u32,
}

impl MonomerCopy {
    /// Length in bp.
    pub fn len(&self) -> u32 {
        self.end - self.start
    }
    /// True for a zero-length copy.
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }
    /// 1 − edits / max(copy length, consensus length).
    pub fn identity(&self, cons_len: usize) -> f64 {
        let l = (self.len() as usize).max(cons_len).max(1);
        (1.0 - self.cost as f64 / l as f64).max(0.0)
    }
}

/// Statistics of an array's copies, kept when [`Array::drop_copies`] frees
/// them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CopySummary {
    /// Number of copies.
    pub n: usize,
    /// [`Array::period`].
    pub period: u32,
    /// [`Array::identity`].
    pub identity: f64,
    /// [`Array::identity_median`].
    pub identity_median: f64,
}

/// Which detector found an array.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Detector {
    /// The satellite engine (k-mer recurrence, any period, long arrays).
    #[default]
    Satellite,
    /// The short-period detector ([`crate::short`]).
    Short,
    /// The neighbour-copy detector ([`crate::diverged`]): diverged arrays
    /// and arrays too short for the satellite engine.
    Diverged,
}

impl Detector {
    /// Lower-case name, as in the arrays table.
    pub fn as_str(self) -> &'static str {
        match self {
            Detector::Satellite => "satellite",
            Detector::Short => "short",
            Detector::Diverged => "diverged",
        }
    }
}

/// Alignment counts of an array against its consensus (TRF's statistics).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AlnStats {
    /// Alignment score (match +2, mismatch and indel −7 by default).
    pub score: i32,
    /// Aligned positions where the base equals the consensus.
    pub matches: u32,
    /// Aligned positions where it does not.
    pub mismatches: u32,
    /// Bases in the array not in the consensus.
    pub insertions: u32,
    /// Consensus bases missing from the array.
    pub deletions: u32,
}

impl AlnStats {
    /// Matches over all alignment columns.
    pub fn pct_match(&self) -> f64 {
        let n = self.matches + self.mismatches + self.insertions + self.deletions;
        if n == 0 { 0.0 } else { 100.0 * self.matches as f64 / n as f64 }
    }
    /// Indels over all alignment columns.
    pub fn pct_indel(&self) -> f64 {
        let n = self.matches + self.mismatches + self.insertions + self.deletions;
        if n == 0 { 0.0 } else { 100.0 * (self.insertions + self.deletions) as f64 / n as f64 }
    }
}

/// A tandem array.
#[derive(Clone, Debug)]
pub struct Array {
    /// Index of the sequence (into [`crate::Report::seqs`] or the input slice).
    pub seq: usize,
    /// 0-based, half-open
    pub start: usize,
    /// End (0-based, exclusive).
    pub end: usize,
    /// monomer consensus as codes, in the array's own orientation and phase
    pub consensus: Vec<u8>,
    /// the consensus turned to its family's strand and roughly its phase
    pub consensus_family: Vec<u8>,
    /// the de Bruijn HOR-unit consensus, when the distances pointed to one
    pub hor_unit: Option<Vec<u8>>,
    /// Periods estimated from k-mer recurrence distances over the rough array.
    pub period_est: PeriodEst,
    /// The monomer copies, contiguous and in sequence order; empty once
    /// [`Array::drop_copies`] has freed them.
    pub copies: Vec<MonomerCopy>,
    /// The copies' statistics once [`Array::drop_copies`] has freed them;
    /// `None` while `copies` holds them.
    pub summary: Option<CopySummary>,
    /// Sum of copy scores, `(1 - min_identity) * length - edits`; ranks overlapping arrays.
    pub score: f64,
    /// index into the report's families
    pub family: usize,
    /// same orientation as the family consensus
    pub strand: bool,
    /// Higher-order repeat structure, if any.
    pub hor: Option<Hor>,
    /// GC fraction of the array (over A, C, G, T)
    pub gc: f64,
    /// The detector that found it.
    pub detector: Detector,
    /// Alignment counts against the consensus, where the detector keeps them.
    pub stats: Option<AlnStats>,
}

impl Array {
    /// Length in bp.
    pub fn len(&self) -> usize {
        self.end - self.start
    }
    /// True for a zero-length array.
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }
    fn interior(&self) -> &[MonomerCopy] {
        if self.copies.len() > 2 { &self.copies[1..self.copies.len() - 1] } else { &self.copies }
    }
    /// Number of monomer copies.
    pub fn n_copies(&self) -> usize {
        self.summary.map_or(self.copies.len(), |s| s.n)
    }
    /// Median length of the interior copies.
    pub fn period(&self) -> u32 {
        if let Some(s) = &self.summary {
            return s.period;
        }
        let mut v: Vec<u32> = self.interior().iter().map(|c| c.len()).collect();
        v.sort_unstable();
        v.get(v.len() / 2).copied().unwrap_or(0)
    }
    /// Length-weighted mean identity of the copies to the consensus.
    pub fn identity(&self) -> f64 {
        if let Some(s) = &self.summary {
            return s.identity;
        }
        let m = self.consensus.len();
        let (mut w, mut s) = (0f64, 0f64);
        for c in &self.copies {
            w += c.len() as f64;
            s += c.len() as f64 * c.identity(m);
        }
        if w > 0.0 { s / w } else { 0.0 }
    }
    /// Median identity of the interior copies to the consensus.
    pub fn identity_median(&self) -> f64 {
        if let Some(s) = &self.summary {
            return s.identity_median;
        }
        let m = self.consensus.len();
        let mut v: Vec<f64> = self.interior().iter().map(|c| c.identity(m)).collect();
        v.sort_by(f64::total_cmp);
        v.get(v.len() / 2).copied().unwrap_or(0.0)
    }
    /// The monomer consensus as bases (`ACGTN`), in the array's own
    /// orientation and phase.
    pub fn consensus_seq(&self) -> String {
        crate::seq::decode(&self.consensus)
    }

    /// The monomer consensus as bases turned to its family's strand and
    /// phase (the arrays table's `consensus` column).
    pub fn consensus_family_seq(&self) -> String {
        crate::seq::decode(&self.consensus_family)
    }

    /// Frees the copies, keeping their count, period and identities
    /// ([`CopySummary`]): the array reports as before, but
    /// [`crate::report::write_monomers`] has no copies to write for it.
    pub fn drop_copies(&mut self) {
        if self.summary.is_none() {
            self.summary = Some(CopySummary {
                n: self.copies.len(),
                period: self.period(),
                identity: self.identity(),
                identity_median: self.identity_median(),
            });
        }
        self.copies = Vec::new();
    }
}

fn copy_score(c: &MonomerCopy, p: &Params) -> f64 {
    (1.0 - p.min_identity) * c.len() as f64 - c.cost as f64
}

/// Densest 2% cluster of sorted distances: (its median, its size).
fn mode(v: &[u32]) -> (u32, u32) {
    let (mut bl, mut br) = (0usize, 0usize);
    let mut r = 0usize;
    for l in 0..v.len() {
        r = r.max(l);
        let lim = v[l] + v[l] / 50;
        while r < v.len() && v[r] <= lim {
            r += 1;
        }
        if r - l > br - bl {
            bl = l;
            br = r;
        }
    }
    if br == bl { (0, 0) } else { (v[(bl + br) / 2], (br - bl) as u32) }
}

/// HOR-scale periods: windows of one complex HOR array report many
/// different multiples of the monomer, so any two at least this long may
/// share a run (peeling re-estimates the period of anything left over).
const HOR_SCALE: u32 = 300;

/// Periods equal within 4%, one a multiple (≤64×) of the other, or both
/// HOR-scale.
pub(crate) fn compatible(a: u32, b: u32) -> bool {
    let (lo, hi) = if a <= b { (a as f64, b as f64) } else { (b as f64, a as f64) };
    if lo <= 0.0 {
        return false;
    }
    if a.min(b) >= HOR_SCALE {
        return true;
    }
    let r = (hi / lo).round();
    if !(1.0..=64.0).contains(&r) {
        return false;
    }
    (hi - r * lo).abs() <= 0.04 * hi + 1.0
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Win {
    /// distances cluster at this period
    Periodic(u32),
    /// most k-mers recur nearby but at no single distance (a complex HOR,
    /// a degraded array, or a dense dispersed repeat)
    Repetitive,
    Quiet,
}

/// Rough arrays (region-relative half-open ranges) from per-position
/// distances: runs of periodic windows with compatible periods. Repetitive
/// windows carry a run across without starting one; more than three quiet
/// windows, or an incompatible period, end it. Consensus, decomposition and
/// peeling later decide what in a run is array.
fn rough_arrays(ds: &[u32], p: &Params) -> Vec<(usize, usize)> {
    let (w, n) = (p.win2, ds.len());
    let mut wins: Vec<Win> = Vec::with_capacity(n.div_ceil(w));
    let mut buf: Vec<u32> = Vec::with_capacity(w);
    for a in (0..n).step_by(w) {
        let b = (a + w).min(n);
        let wl = (b - a) as f64;
        buf.clear();
        buf.extend(ds[a..b].iter().copied().filter(|&d| d > 0));
        let hits = buf.len() as f64;
        if hits < 0.2 * wl {
            wins.push(Win::Quiet);
            continue;
        }
        buf.sort_unstable();
        let (per, cnt) = mode(&buf);
        wins.push(if cnt as f64 >= 0.1 * wl {
            Win::Periodic(per)
        } else if hits >= 0.5 * wl {
            Win::Repetitive
        } else {
            Win::Quiet
        });
    }
    let mut out = Vec::new();
    // (first window, last periodic window, reference period, quiet windows since)
    let mut run: Option<(usize, usize, u32, usize)> = None;
    for (i, wv) in wins.iter().enumerate() {
        run = match (*wv, run) {
            (Win::Periodic(pw), Some((a, _, rp, quiet))) if quiet <= 3 && compatible(rp, pw) => Some((a, i, rp, 0)),
            (Win::Periodic(pw), Some((a, b, _, _))) => {
                out.push((a, b));
                Some((i, i, pw, 0))
            }
            (Win::Periodic(pw), None) => Some((i, i, pw, 0)),
            (Win::Repetitive, r) => r,
            (Win::Quiet, Some((a, b, rp, quiet))) => {
                if quiet + 1 > 3 {
                    out.push((a, b));
                    None
                } else {
                    Some((a, b, rp, quiet + 1))
                }
            }
            (Win::Quiet, None) => None,
        };
    }
    if let Some((a, b, _, _)) = run {
        out.push((a, b));
    }
    out.into_iter()
        .map(|(a, b)| (a * w, ((b + 1) * w).min(n)))
        .filter(|(a, b)| b - a >= (p.min_len / 2).max(1))
        .collect()
}

/// Rough copy count of a long-period candidate: positions (in the rough
/// array padded by a period on the left, where the first copy sits) whose
/// k-mer recurs one to three periods back, in periods, plus the first copy.
/// A dispersed pair (two LTRs, a duplicated TE) scores about 2, however its
/// window runs were cut.
fn tandem_copies(ds: &[u32], ra: usize, rb: usize, top: u32, pad: usize) -> f64 {
    let a = ra.saturating_sub(top as usize + pad);
    let b = (rb + pad).min(ds.len());
    let t = period::tol(top as usize) as i64 + 2;
    let covered = ds[a..b]
        .iter()
        .filter(|&&d| d > 0 && (1..=3i64).any(|j| (d as i64 - j * top as i64).abs() <= j * t))
        .count();
    covered as f64 / top as f64 + 1.0
}

/// A rough array waiting for consensus and decomposition.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RoughJob {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub est: PeriodEst,
}

impl RoughJob {
    /// Expected decomposition work: the order jobs' arrays are taken in
    /// (scheduling goes by [`RoughJob::run_cost`]).
    pub fn cost(&self) -> u64 {
        (self.end - self.start) as u64 * self.est.fund.max(1) as u64
    }

    /// Expected run time, for scheduling: length times the top period.
    pub fn run_cost(&self) -> u64 {
        (self.end - self.start) as u64 * self.est.top.max(1) as u64
    }
}

/// Rough arrays in `s[start..end)` (sequence `seq`) that could hold an
/// array of `min_copies`.
pub(crate) fn rough_jobs(s: &[u8], seq: usize, start: usize, end: usize, p: &Params) -> Vec<RoughJob> {
    let mut ds = vec![0u32; end - start];
    let ctx = start.saturating_sub(p.max_period as usize);
    with_scanner(p.k, |sc| sc.scan(s, ctx, start, end, p.max_period, |i, d| ds[i - start] = d));
    let mut out = Vec::new();
    let debug = std::env::var_os("SATIN_DEBUG").is_some();
    for (ra, rb) in rough_arrays(&ds, p) {
        let Some(est) = period::estimate(&ds[ra..rb], p.max_period) else {
            if debug {
                eprintln!("cand\t{seq}\t{}\t{}\tno-period", start + ra, rb - ra);
            }
            continue;
        };
        if est.top >= 1_000 {
            let tc = tandem_copies(&ds, ra, rb, est.top, p.win2);
            if debug {
                eprintln!("cand\t{seq}\t{}\t{}\t{:?}\ttc={tc:.1}", start + ra, rb - ra, est);
            }
            if tc < p.min_copies as f64 - 0.5 {
                continue;
            }
        }
        out.push(RoughJob { seq, start: start + ra, end: start + rb, est });
    }
    out
}

/// [`build`] for a job, with a timing line on stderr when `SATIN_DEBUG` is set.
pub(crate) fn run_job(s: &[u8], j: &RoughJob, p: &Params) -> Vec<Array> {
    let t = std::time::Instant::now();
    let got = build(s, j.seq, j.start, j.end, j.est, p);
    if std::env::var_os("SATIN_DEBUG").is_some() {
        eprintln!(
            "rough\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}",
            j.seq,
            j.start,
            j.end - j.start,
            j.est.top,
            j.est.fund,
            got.len(),
            got.iter().map(|a| a.len()).sum::<usize>(),
            t.elapsed().as_secs_f64()
        );
    }
    got
}

/// Rounds of peeling: stretches of a rough array left uncovered get their
/// own consensus this many times at most.
const MAX_PEEL: usize = 3;

/// Consensus, decomposition and segmentation of one rough array
/// `s[ra..rb)`.
pub(crate) fn build(s: &[u8], seq: usize, ra: usize, rb: usize, est: PeriodEst, p: &Params) -> Vec<Array> {
    build_at(s, seq, ra, rb, est, p, 0)
}

/// [`build`], then peel: a long stretch of the rough array that no array
/// covers (monomers of another subfamily, too unlike this consensus) is
/// built again with a consensus of its own.
fn build_at(s: &[u8], seq: usize, ra: usize, rb: usize, est: PeriodEst, p: &Params, depth: usize) -> Vec<Array> {
    let mut out = build_one(s, seq, ra, rb, est, p);
    if depth >= MAX_PEEL {
        return out;
    }
    let min_gap = p.min_len.max(5 * est.fund as usize).max(3_000);
    let cov: Vec<(usize, usize)> = out.iter().map(|a| (a.start, a.end)).collect();
    // the whole rough array failed: one more try would see the same sequence
    if cov.is_empty() {
        return out;
    }
    let gaps = uncovered(ra, rb, cov, min_gap);
    for (ga, gb) in gaps {
        // the gap's own period: it may be another satellite altogether
        let mut ds = vec![0u32; gb - ga];
        let ctx = ga.saturating_sub(p.max_period as usize);
        with_scanner(p.k, |sc| sc.scan(s, ctx, ga, gb, p.max_period, |i, d| ds[i - ga] = d));
        let Some(gest) = period::estimate(&ds, p.max_period) else { continue };
        if gest.top >= 1_000 && tandem_copies(&ds, 0, gb - ga, gest.top, p.win2) < p.min_copies as f64 - 0.5 {
            continue;
        }
        out.extend(build_at(s, seq, ga, gb, gest, p, depth + 1));
    }
    out
}

/// Stretches of `ra..rb` at least `min_gap` long that no range in `cov`
/// covers. Ranges may reach past either end (decomposition runs on padded
/// text).
fn uncovered(ra: usize, rb: usize, mut cov: Vec<(usize, usize)>, min_gap: usize) -> Vec<(usize, usize)> {
    cov.sort_unstable();
    let mut gaps = Vec::new();
    let mut cur = ra;
    for &(x, y) in &cov {
        let x = x.min(rb);
        if x > cur && x - cur >= min_gap {
            gaps.push((cur, x));
        }
        cur = cur.max(y);
    }
    if rb > cur && rb - cur >= min_gap {
        gaps.push((cur, rb));
    }
    gaps
}

fn build_one(s: &[u8], seq: usize, ra: usize, rb: usize, est: PeriodEst, p: &Params) -> Vec<Array> {
    let (top, fund) = (est.top as usize, est.fund as usize);
    let rl = rb - ra;
    let mid = ra + rl / 2;
    let sl = (30 * top).clamp(5_000, 300_000).min(rl);
    let sa = mid - sl / 2;
    let near = |x: usize, y: usize| (x as f64 - y as f64).abs() <= 0.1 * y as f64 + 1.0;
    let mut hor_unit = None;
    // A cycle at the fundamental is the monomer. A cycle at the top period
    // of a multiple is a HOR unit (or a mixed run fooled the histogram):
    // polish it whole and let `sub_period` find its monomer from sequence.
    let seed: Vec<u8> = match consensus::debruijn_cycle(&s[sa..sa + sl], p.cons_k, top) {
        Some(c) if near(c.len(), fund) => c,
        Some(c) if est.mult >= 2 && near(c.len(), top) => {
            hor_unit = Some(c.clone());
            c
        }
        _ => s[mid..(mid + top).min(s.len())].to_vec(),
    };
    if seed.is_empty() {
        return Vec::new();
    }
    // polish on up to four stretches spread along the rough array
    // enough copies for one polishing round, at most 40 periods per stretch
    let m0 = seed.len();
    let seg_len = ((consensus::copies_for(m0) / 4 + 3) * m0).min(40 * m0).max(2_000).min(rl);
    let nseg = if rl >= 4 * seg_len { 4 } else { 1 };
    let segs: Vec<&[u8]> = if nseg == 1 {
        let a = mid.saturating_sub(seg_len / 2).max(ra);
        vec![&s[a..(a + seg_len).min(rb)]]
    } else {
        (0..nseg)
            .map(|i| {
                let a = ra + i * (rl - seg_len) / (nseg - 1);
                &s[a..a + seg_len]
            })
            .collect()
    };
    let mut cons = consensus::refine(seed, &segs, consensus::copies_for(m0), 4);
    if let Some(q) = consensus::sub_period(&cons, p.min_identity + 0.05) {
        // a dimer or HOR-unit consensus: polish its monomer instead
        if hor_unit.is_none() {
            hor_unit = Some(cons.clone());
        }
        let seed = cons[..q].to_vec();
        cons = consensus::refine(seed, &segs, consensus::copies_for(q), 4);
    }
    if cons.is_empty() {
        return Vec::new();
    }
    let a = ra.saturating_sub(top + p.win2);
    let b = (rb + p.win2).min(s.len());
    let copies: Vec<MonomerCopy> = wrap::decompose_par(&s[a..b], &cons)
        .into_iter()
        .map(|c| MonomerCopy { start: c.start + a as u32, end: c.end + a as u32, cost: c.cost })
        .collect();
    let scores: Vec<f64> = copies.iter().map(|c| copy_score(c, p)).collect();
    let mut out = Vec::new();
    for (i0, i1) in max_segments(&scores) {
        let mut cs = copies[i0..i1].to_vec();
        if p.trim_ends {
            trim_edges(s, &mut cs, &cons);
        }
        let Some((st, en)) = segment_span(&cs, p) else {
            continue;
        };
        out.push(Array {
            seq,
            start: st,
            end: en,
            consensus: cons.clone(),
            consensus_family: Vec::new(),
            hor_unit: hor_unit.clone(),
            period_est: est,
            score: cs.iter().map(|c| copy_score(c, p)).sum(),
            copies: cs,
            summary: None,
            family: usize::MAX,
            strand: true,
            hor: None,
            gc: 0.0,
            detector: Detector::Satellite,
            stats: None,
        });
    }
    out
}

/// Trims the first and last copies to where they stop matching the
/// consensus. Copies are cut at consensus position 0, so the second copy's
/// start and the last copy's start are anchors: a banded X-drop alignment
/// (match +2, mismatch and indel −3) runs from each through the edge copy,
/// backwards and forwards, and the copy ends where it scores best.
/// The span of a run of copies kept as an array, or `None` when it has
/// too few copies or is too short. Trimming can leave no copies at all.
fn segment_span(cs: &[MonomerCopy], p: &Params) -> Option<(usize, usize)> {
    if cs.len() < p.min_copies.max(1) {
        return None;
    }
    let (st, en) = (cs[0].start as usize, cs[cs.len() - 1].end as usize);
    (en - st >= p.min_len).then_some((st, en))
}

fn trim_edges(s: &[u8], cs: &mut Vec<MonomerCopy>, cons: &[u8]) {
    let m = cons.len();
    let half = crate::diverged::half_band(m);
    if cs.len() < 2 || 2 * half + 1 >= m {
        return;
    }
    let sp = crate::short::ShortParams {
        match_score: 2,
        mismatch: crate::short::POLISH_PENALTY,
        indel: crate::short::POLISH_PENALTY,
        ..Default::default()
    };
    let edits = |steps: &[crate::short::Step], text: &[u8], cons: &[u8]| -> u32 {
        steps
            .iter()
            .filter(|st| match **st {
                crate::short::Step::Diag(i, j) => text[i as usize] != cons[j as usize],
                _ => true,
            })
            .count() as u32
    };
    // first copy: backwards from the second copy's start
    let (a, b) = (cs[0].start as usize, cs[1].start as usize);
    if b > a {
        let rt: Vec<u8> = s[a..b].iter().rev().copied().collect();
        let rc: Vec<u8> = cons.iter().rev().copied().collect();
        let (_, steps) = crate::diverged::wrap_extend(&rt, &rc, &sp, half);
        let ext = steps.iter().filter(|st| !matches!(st, crate::short::Step::Del(..))).count();
        cs[0].start = (b - ext) as u32;
        cs[0].cost = edits(&steps, &rt, &rc);
    }
    // last copy: forwards from its start
    let l = cs.len() - 1;
    let (a, b) = (cs[l].start as usize, cs[l].end as usize);
    if b > a {
        let (_, steps) = crate::diverged::wrap_extend(&s[a..b], cons, &sp, half);
        let ext = steps.iter().filter(|st| !matches!(st, crate::short::Step::Del(..))).count();
        cs[l].end = (a + ext) as u32;
        cs[l].cost = edits(&steps, &s[a..b], cons);
    }
    // an edge copy with nothing left goes
    if cs.last().is_some_and(|c| c.end <= c.start) {
        cs.pop();
    }
    if cs.first().is_some_and(|c| c.end <= c.start) {
        cs.remove(0);
    }
}

fn overlaps(o: &BTreeMap<usize, usize>, s: usize, e: usize) -> bool {
    o.range(..e).next_back().is_some_and(|(_, &oe)| oe > s)
}

/// Makes arrays disjoint: best-scoring first; a later array loses the
/// copies that overlap ones already kept and splits at the holes.
pub(crate) fn resolve_overlaps(mut arrays: Vec<Array>, nseq: usize, p: &Params) -> Vec<Array> {
    arrays.sort_by(|a, b| b.score.total_cmp(&a.score).then(a.seq.cmp(&b.seq)).then(a.start.cmp(&b.start)));
    let mut occ: Vec<BTreeMap<usize, usize>> = vec![BTreeMap::new(); nseq];
    let mut out = Vec::with_capacity(arrays.len());
    for arr in arrays {
        let o = &occ[arr.seq];
        if !overlaps(o, arr.start, arr.end) {
            occ[arr.seq].insert(arr.start, arr.end);
            out.push(arr);
            continue;
        }
        let mut runs: Vec<Vec<MonomerCopy>> = Vec::new();
        let mut cur: Vec<MonomerCopy> = Vec::new();
        for c in &arr.copies {
            if overlaps(o, c.start as usize, c.end as usize) {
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
        let mut kept = Vec::new();
        for r in runs {
            // trim low-scoring ends left by the cut
            let scores: Vec<f64> = r.iter().map(|c| copy_score(c, p)).collect();
            for (i0, i1) in max_segments(&scores) {
                let cs = &r[i0..i1];
                let Some((st, en)) = segment_span(cs, p) else {
                    continue;
                };
                kept.push(Array {
                    start: st,
                    end: en,
                    copies: cs.to_vec(),
                    score: scores[i0..i1].iter().sum(),
                    ..arr.clone()
                });
            }
        }
        for k in kept {
            occ[k.seq].insert(k.start, k.end);
            out.push(k);
        }
    }
    out.sort_by_key(|a| (a.seq, a.start));
    out
}

#[cfg(test)]
impl Array {
    /// An array for unit tests: `consensus` (codes), its copies one consensus length each.
    pub(crate) fn for_test(seq: usize, start: usize, end: usize, consensus: Vec<u8>, detector: Detector) -> Array {
        let m = consensus.len().max(1);
        let est = PeriodEst { top: m as u32, fund: m as u32, mult: 1, top_count: 0, n: 0 };
        let copies =
            (start..end).step_by(m).map(|b| MonomerCopy { start: b as u32, end: (b + m).min(end) as u32, cost: 0 }).collect();
        Array {
            seq,
            start,
            end,
            consensus,
            consensus_family: Vec::new(),
            hor_unit: None,
            period_est: est,
            copies,
            summary: None,
            score: 0.0,
            family: 0,
            strand: true,
            hor: None,
            gc: 0.0,
            detector,
            stats: None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compatible_periods() {
        assert!(compatible(178, 180));
        assert!(compatible(171, 2052));
        assert!(compatible(2720, 3232));
        assert!(!compatible(178, 250));
        assert!(!compatible(0, 5));
    }

    /// MS-01: an array ending past the rough array's end, then another
    /// beyond it, underflowed the gap length (`--min-len 10` on the
    /// planted-array bench: capacity overflow in release).
    #[test]
    fn ms01_uncovered_ranges_past_the_end() {
        assert_eq!(uncovered(1000, 5000, vec![(900, 5100), (5200, 5300)], 100), vec![]);
        assert_eq!(uncovered(1000, 5000, vec![(2000, 3000)], 100), vec![(1000, 2000), (3000, 5000)]);
        assert_eq!(uncovered(1000, 5000, vec![(1000, 4950), (6000, 7000)], 100), vec![]);
    }

    /// MS-07: edge trimming removed both copies of a two-copy run whose
    /// edges match nothing of the consensus, and the array was then read
    /// from an empty list (`cs[0]`: Viscum album, 94 Gb, after 4.5 h).
    #[test]
    fn ms07_trimming_can_leave_no_copies() {
        let cons = vec![0u8; 120];
        let s = vec![1u8; 240];
        let mut cs = vec![
            MonomerCopy { start: 0, end: 120, cost: 120 },
            MonomerCopy { start: 120, end: 240, cost: 120 },
        ];
        trim_edges(&s, &mut cs, &cons);
        assert!(cs.is_empty());
        let p = Params::default();
        assert_eq!(segment_span(&cs, &p), None);
        assert_eq!(segment_span(&cs, &Params { min_copies: 0, ..p.clone() }), None);
        let three = [
            MonomerCopy { start: 0, end: 600, cost: 0 },
            MonomerCopy { start: 600, end: 1200, cost: 0 },
            MonomerCopy { start: 1200, end: 1800, cost: 0 },
        ];
        assert_eq!(segment_span(&three, &p), Some((0, 1800)));
        assert_eq!(segment_span(&three[..2], &p), None);
    }

    #[test]
    fn mode_finds_cluster() {
        let mut v = vec![178, 179, 178, 177, 356, 12, 178, 180, 5000];
        v.sort_unstable();
        assert_eq!(mode(&v), (178, 6));
    }
}
