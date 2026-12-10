//! The whole pipeline: scan, regions, arrays, overlaps, HORs, families.

use crate::array::{self, Array};
use crate::diverged::{self, DivergedParams};
use crate::family::{self, Family};
use crate::hor;
use crate::scan;
use crate::seq::Sequence;
use crate::short::{self, ShortParams};
use rayon::prelude::*;
use std::time::Instant;

/// Engine settings. [`Params::default`] suits plant and animal assemblies.
#[derive(Clone, Debug)]
pub struct Params {
    /// k-mer size for the previous-occurrence scan (4..=13)
    pub k: usize,
    /// longest period looked for (bp)
    pub max_period: u32,
    /// pass-1 window (bp)
    pub scan_window: usize,
    /// pass-1: fraction of recurring positions that makes a window repetitive
    pub min_hit_frac: f64,
    /// pass-2 window (bp)
    pub win2: usize,
    /// shortest array reported (bp)
    pub min_len: usize,
    /// fewest copies in an array
    pub min_copies: usize,
    /// θ: copies below this identity to the consensus count against an array
    pub min_identity: f64,
    /// k-mer size for the de Bruijn consensus seed
    pub cons_k: usize,
    /// k-mer size for HOR detection
    pub hor_k: usize,
    /// consensus identity for two arrays to share a family
    pub family_identity: f64,
    /// pass-1 chunk (bp)
    pub chunk: usize,
    /// the short-period detector's settings; `None` turns it off (cdet runs
    /// the satellite engine alone)
    pub short: Option<ShortParams>,
    /// trim the satellite engine's first and last copies to where they stop
    /// matching the consensus (0.1 kept edge copies whole, which could add
    /// up to a period of flank); cdet sets false to keep 0.1's tables
    pub trim_ends: bool,
    /// the neighbour-copy detector's settings (diverged arrays, and arrays
    /// too short for the satellite engine); `None` turns it off
    pub diverged: Option<DivergedParams>,
    /// keep every array's monomer copies once its batch is done, for
    /// [`crate::report::write_monomers`]; when false each array keeps only
    /// their count, period and identities ([`crate::CopySummary`]),
    /// which saves about 0.3 GB on a human genome
    pub keep_copies: bool,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            k: 11,
            max_period: 10_000,
            scan_window: 1_000,
            min_hit_frac: 0.1,
            win2: 500,
            min_len: 1_000,
            min_copies: 3,
            min_identity: 0.65,
            cons_k: 13,
            hor_k: 12,
            family_identity: 0.7,
            chunk: 8_000_000,
            short: Some(ShortParams::default()),
            trim_ends: true,
            diverged: Some(DivergedParams::default()),
            keep_copies: true,
        }
    }
}

/// Wall-clock seconds per stage, and how much sequence pass 2 looked at.
#[derive(Clone, Debug, Default)]
pub struct Timings {
    /// Pass 1: k-mer scan and candidate regions.
    pub scan_s: f64,
    /// Pass 2: rough arrays, consensus, decomposition, overlaps.
    pub arrays_s: f64,
    /// HOR analysis and GC.
    pub hor_s: f64,
    /// The short-period detector.
    pub short_s: f64,
    /// Short arrays kept (before the merge with satellite arrays).
    pub short_arrays: usize,
    /// The neighbour-copy detector.
    pub diverged_s: f64,
    /// Diverged arrays kept (before the merges).
    pub diverged_arrays: usize,
    /// Family clustering.
    pub families_s: f64,
    /// Candidate regions from pass 1.
    pub regions: usize,
    /// Total length of the candidate regions.
    pub region_bp: usize,
    /// rough arrays given consensus and decomposition
    pub rough: usize,
}

/// Name and length of a sequence the engine has seen (its codes may be gone).
#[derive(Clone, Debug, Default)]
pub struct SeqInfo {
    /// Sequence name (FASTA ID).
    pub name: String,
    /// Length in bp.
    pub len: usize,
}

/// Everything the engine found: sequences, arrays and families.
#[derive(Clone, Debug)]
pub struct Report {
    /// every sequence pushed, in order; `Array::seq` indexes this
    pub seqs: Vec<SeqInfo>,
    /// sorted by sequence, then start
    pub arrays: Vec<Array>,
    /// largest first
    pub families: Vec<Family>,
    /// Wall-clock time per stage.
    pub timings: Timings,
}

impl Timings {
    fn add(&mut self, o: &Timings) {
        self.scan_s += o.scan_s;
        self.arrays_s += o.arrays_s;
        self.hor_s += o.hor_s;
        self.short_s += o.short_s;
        self.short_arrays += o.short_arrays;
        self.diverged_s += o.diverged_s;
        self.diverged_arrays += o.diverged_arrays;
        self.regions += o.regions;
        self.region_bp += o.region_bp;
        self.rough += o.rough;
    }
}

/// Arrays of one batch of sequences: everything that needs the sequence
/// itself (scan, arrays, overlaps, HORs, GC). `offset` is the index of the
/// batch's first sequence among all sequences.
fn batch(seqs: &[Sequence], offset: usize, p: &Params) -> (Vec<Array>, Timings) {
    let mut t = Timings::default();
    let t0 = Instant::now();
    let hits = scan::window_hits(seqs, p.k, p.max_period, p.scan_window, p.chunk);
    let regions = scan::candidate_regions(seqs, &hits, p.scan_window, p.min_hit_frac);
    drop(hits);
    t.regions = regions.len();
    t.region_bp = regions.iter().map(|r| r.end - r.start).sum();
    t.scan_s = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let mut jobs: Vec<array::RoughJob> = regions
        .par_iter()
        .flat_map_iter(|r| array::rough_jobs(&seqs[r.seq].codes, r.seq, r.start, r.end, p))
        .collect();
    jobs.sort_by_key(|j| std::cmp::Reverse(j.cost()));
    t.rough = jobs.len();
    let arrays: Vec<Array> =
        jobs.par_iter().with_max_len(1).flat_map_iter(|j| array::run_job(&seqs[j.seq].codes, j, p)).collect();
    let mut arrays = array::resolve_overlaps(arrays, seqs.len(), p);
    t.arrays_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    arrays.par_iter_mut().for_each(|a| {
        let s = &seqs[a.seq].codes;
        a.hor = hor::analyse(s, &a.copies, p.hor_k);
        a.gc = crate::seq::gc(&s[a.start..a.end]);
    });
    t.hor_s = t2.elapsed().as_secs_f64();

    if let Some(dp) = &p.diverged {
        let t3 = Instant::now();
        let dp = DivergedParams { max_period: dp.max_period.min(p.max_period as usize), ..dp.clone() };
        let mut masks: Vec<Vec<(usize, usize)>> = vec![Vec::new(); seqs.len()];
        for a in &arrays {
            masks[a.seq].push((a.start, a.end));
        }
        for m in masks.iter_mut() {
            m.sort_unstable();
            // disjoint for the mask's binary search
            let mut out: Vec<(usize, usize)> = Vec::with_capacity(m.len());
            for &(a, b) in m.iter() {
                match out.last_mut() {
                    Some(l) if a <= l.1 => l.1 = l.1.max(b),
                    _ => out.push((a, b)),
                }
            }
            *m = out;
        }
        let div: Vec<Array> =
            seqs.par_iter().enumerate().flat_map_iter(|(i, s)| diverged::find(&s.codes, i, &dp, &masks[i])).collect();
        t.diverged_arrays = div.len();
        arrays = merge_diverged(arrays, div, &masks);
        t.diverged_s = t3.elapsed().as_secs_f64();
    }
    if let Some(sp) = &p.short {
        let t3 = Instant::now();
        let shorts: Vec<Array> =
            seqs.par_iter().enumerate().flat_map_iter(|(i, s)| short::find(&s.codes, i, sp)).collect();
        t.short_arrays = shorts.len();
        arrays = merge_short(arrays, shorts, seqs.len());
        t.short_s = t3.elapsed().as_secs_f64();
    }
    for a in arrays.iter_mut() {
        a.seq += offset;
    }
    (arrays, t)
}

/// Satellite arrays and diverged arrays together: a diverged array at
/// least half inside satellite arrays is dropped (seeds inside satellite
/// arrays were masked, so only edges overlap).
fn merge_diverged(mut sat: Vec<Array>, div: Vec<Array>, masks: &[Vec<(usize, usize)>]) -> Vec<Array> {
    for x in div {
        let v = &masks[x.seq];
        let i = v.partition_point(|&(_, e)| e <= x.start);
        let cov: usize = v[i..].iter().take_while(|&&(s, _)| s < x.end).map(|&(s, e)| e.min(x.end) - s.max(x.start)).sum();
        if 2 * cov < x.end - x.start {
            sat.push(x);
        }
    }
    sat.sort_by_key(|a| (a.seq, a.start, a.end));
    sat
}

/// Satellite arrays and short arrays together, sorted by sequence and
/// start. A short array is dropped when a satellite array with the same
/// period, or a consensus of at most four of its units (within 4%), covers
/// at least half of it: the
/// satellite engine's copy carries the HORs and the family. Short arrays
/// of other periods inside a satellite array are kept (a microsatellite in
/// a satellite monomer, say).
fn merge_short(sat: Vec<Array>, shorts: Vec<Array>, nseq: usize) -> Vec<Array> {
    // diverged arrays whose unit is a tandem of a short array's unit give
    // way to the short arrays when these cover half of them: the short
    // detector's TRF scoring places the ends and finds the unit
    let mut short_by_seq: Vec<Vec<(usize, usize, u32)>> = vec![Vec::new(); nseq];
    for a in &shorts {
        short_by_seq[a.seq].push((a.start, a.end, a.consensus.len() as u32));
    }
    for v in short_by_seq.iter_mut() {
        v.sort_unstable();
    }
    let sat: Vec<Array> = sat
        .into_iter()
        .filter(|x| {
            if x.detector != crate::array::Detector::Diverged {
                return true;
            }
            let v = &short_by_seq[x.seq];
            let m = x.consensus.len() as f64;
            let i = v.partition_point(|&(_, e, _)| e <= x.start);
            let mut cov = 0usize;
            let mut last = x.start;
            for &(s, e, sp) in &v[i..] {
                if s >= x.end {
                    break;
                }
                let k = (m / sp as f64).round().max(1.0);
                if (m - k * sp as f64).abs() <= 0.04 * m + 0.5 {
                    let (a, b) = (s.max(last), e.min(x.end));
                    if b > a {
                        cov += b - a;
                        last = b;
                    }
                }
            }
            2 * cov < x.end - x.start
        })
        .collect();
    let mut by_seq: Vec<Vec<(usize, usize, u32)>> = vec![Vec::new(); nseq];
    for a in &sat {
        by_seq[a.seq].push((a.start, a.end, a.period().max(a.consensus.len() as u32)));
    }
    for v in by_seq.iter_mut() {
        v.sort_unstable();
    }
    let keep = |x: &Array| {
        let v = &by_seq[x.seq];
        let per = x.consensus.len() as u32;
        let len = x.end - x.start;
        // satellite and diverged arrays barely overlap, so those
        // overlapping x are about a run
        let i = v.partition_point(|&(_, e, _)| e <= x.start);
        let mut cov = 0usize;
        for &(s, e, sp) in &v[i..] {
            if s >= x.end {
                break;
            }
            if same_unit(sp, per) {
                cov += e.min(x.end) - s.max(x.start);
            }
        }
        2 * cov < len
    };
    let mut out: Vec<Array> = shorts.into_iter().filter(keep).collect();
    fn same_unit(sat: u32, per: u32) -> bool {
        (1..=4).any(|k| (sat as f64 - (k * per) as f64).abs() <= 0.04 * sat as f64 + 0.5)
    }
    out.extend(sat);
    out.sort_by_key(|a| (a.seq, a.start, a.end));
    out
}

/// Longest sequence the engine takes: copy coordinates are 32-bit.
pub const MAX_SEQ: usize = u32::MAX as usize;

/// Streams sequences through the engine in batches, so only one batch of
/// sequence is held at a time: push batches, then [`Engine::finish`].
pub struct Engine {
    p: Params,
    seqs: Vec<SeqInfo>,
    arrays: Vec<Array>,
    timings: Timings,
}

impl Engine {
    /// An engine with these settings and nothing pushed yet.
    pub fn new(p: Params) -> Self {
        Self { p, seqs: Vec::new(), arrays: Vec::new(), timings: Timings::default() }
    }

    /// Finds the arrays of a batch of sequences (on rayon's current pool).
    ///
    /// # Panics
    /// If a sequence is longer than [`MAX_SEQ`].
    pub fn push(&mut self, batch_seqs: &[Sequence]) {
        if let Some(s) = batch_seqs.iter().find(|s| s.len() > MAX_SEQ) {
            panic!("{} is {} bp: mmsat handles sequences of up to {MAX_SEQ} bp", s.name, s.len());
        }
        let offset = self.seqs.len();
        self.seqs.extend(batch_seqs.iter().map(|s| SeqInfo { name: s.name.clone(), len: s.len() }));
        let (mut arrays, t) = batch(batch_seqs, offset, &self.p);
        if std::env::var_os("MMSAT_TIMING").is_some() {
            let bp: usize = batch_seqs.iter().map(|s| s.len()).sum();
            eprintln!(
                "batch: {} sequences, {bp} bp, {} arrays; scan {:.1}s, arrays {:.1}s, HOR {:.1}s, diverged {:.1}s, short {:.1}s",
                batch_seqs.len(),
                arrays.len(),
                t.scan_s,
                t.arrays_s,
                t.hor_s,
                t.diverged_s,
                t.short_s
            );
        }
        for a in arrays.iter_mut() {
            if self.p.keep_copies {
                a.copies.shrink_to_fit();
            } else {
                a.drop_copies();
            }
        }
        self.arrays.extend(arrays);
        self.timings.add(&t);
    }

    /// Groups all arrays into families.
    pub fn finish(self) -> Report {
        let mut arrays = self.arrays;
        arrays.sort_by_key(|a| (a.seq, a.start));
        let mut t = self.timings;
        let t3 = Instant::now();
        let families = family::cluster_all(&mut arrays, self.p.family_identity);
        t.families_s = t3.elapsed().as_secs_f64();
        Report { seqs: self.seqs, arrays, families, timings: t }
    }
}

/// Finds the tandem arrays in `seqs` in one go, on rayon's current pool.
pub fn find_arrays(seqs: &[Sequence], p: &Params) -> Report {
    let mut e = Engine::new(p.clone());
    e.push(seqs);
    e.finish()
}
