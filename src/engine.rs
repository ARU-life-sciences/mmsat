//! The whole pipeline: scan, regions, arrays, overlaps, HORs, families.

use crate::analyses::{self, Analyses, ArrayDivergence, HorPairs};
use crate::array::{self, Array};
use crate::diverged::{self, DivergedParams};
use crate::family::{self, Family};
use crate::hor;
use crate::packed::Packed;
use crate::scan;
use crate::seq::Sequence;
use crate::short::{self, ShortParams};
use crate::superfamilies::Superfamily;
use crate::templates::TemplateHit;
use crate::trf::{self, TandemStats};
use rayon::prelude::*;
use std::time::{Duration, Instant};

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
    /// the short-period detector's settings; `None` turns it off
    /// ([`Params::satellites_only`] runs the satellite engine alone)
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
    /// batches [`Engine::push_owned`] works on at once: 2 lets the threads
    /// a batch's last stages leave idle start on the next batch, at the
    /// cost of holding two batches and their work (results never change)
    pub batches_in_flight: usize,
    /// analyses run once families are known (family identity of every
    /// copy, names from known repeats, HOR pairs, superfamilies); none by
    /// default, and none changes the arrays or families
    pub analyses: Analyses,
    /// TRF's statistics of every array ([`Report::tandem_stats`], see
    /// [`crate::trf`]), and every array's bases kept in [`Report::bases`]
    /// (two bits a base) to write them out; off by default, and it changes
    /// no array or family
    pub tandem_stats: bool,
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
            batches_in_flight: 1,
            analyses: Analyses::default(),
            tandem_stats: false,
        }
    }
}

impl Params {
    /// The satellite engine alone, as in mmsat 0.1: no short-period or
    /// diverged-array detector, and edge copies kept whole
    /// (`trim_ends: false`). It gives 0.1's arrays and families (the arrays
    /// table has 0.2's extra `detector` column); other settings are the
    /// defaults.
    pub fn satellites_only() -> Self {
        Self { short: None, diverged: None, trim_ends: false, ..Self::default() }
    }
}

/// Counts over a [`Report`] ([`Report::summary`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Summary {
    /// Sequences read.
    pub sequences: usize,
    /// Their total length (bp).
    pub bp: usize,
    /// Arrays found.
    pub arrays: usize,
    /// Sum of their lengths (bp). Arrays of different detectors can
    /// overlap (a microsatellite inside a satellite monomer, say), so bases
    /// in two arrays count twice here; see `covered_bp`.
    pub array_bp: usize,
    /// Bases inside at least one array.
    pub covered_bp: usize,
    /// Arrays from the satellite engine.
    pub satellite: usize,
    /// Arrays from the short-period detector.
    pub short: usize,
    /// Arrays from the diverged-array detector.
    pub diverged: usize,
    /// Arrays with higher-order structure ([`crate::Hor`]).
    pub with_hor: usize,
    /// Families.
    pub families: usize,
}

/// Wall-clock seconds per stage, and how much sequence pass 2 looked at.
#[derive(Clone, Debug, Default)]
pub struct Timings {
    /// Pass 1: k-mer scan and candidate regions.
    pub scan_s: f64,
    /// Pass 2: rough arrays, consensus, decomposition, overlaps.
    pub arrays_s: f64,
    /// HOR analysis and GC: from the stage's start until its last array is
    /// done. The stage runs alongside the diverged detector on the same pool,
    /// and the thread that runs it may take up diverged work while it waits
    /// for the other threads' arrays; that time is not counted here.
    pub hor_s: f64,
    /// HOR analysis and GC: thread-seconds of work, summed over arrays.
    pub hor_thread_s: f64,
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
    /// [`Analyses`]: copies aligned to their family consensus (family
    /// identity, and the projection for HOR pairs).
    pub divergence_s: f64,
    /// [`Analyses`]: families named after templates.
    pub templates_s: f64,
    /// [`Analyses`]: HOR pairs.
    pub hor_pairs_s: f64,
    /// [`Analyses`]: superfamilies.
    pub superfamilies_s: f64,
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
    /// With [`Analyses::family_divergence`]: each array's copies against its
    /// family's consensus, parallel to `arrays`.
    pub divergence: Option<Vec<ArrayDivergence>>,
    /// With [`Analyses::templates`]: each family's best template, parallel
    /// to `families` (None where none matches).
    pub templates: Option<Vec<Option<TemplateHit>>>,
    /// With [`Analyses::hor_pairs`]: runs of monomers that pair with another
    /// run, by family, then in order of the first block.
    pub hor_pairs: Option<HorPairs>,
    /// With [`Analyses::superfamilies`]: each family's place in its
    /// superfamily, parallel to `families` (None for a family in none).
    pub superfamilies: Option<Vec<Option<Superfamily>>>,
    /// With [`Params::tandem_stats`]: TRF's statistics of each array,
    /// parallel to `arrays`.
    pub tandem_stats: Option<Vec<TandemStats>>,
    /// With [`Params::tandem_stats`]: each array's bases (the sequence's +
    /// strand), parallel to `arrays`.
    pub bases: Option<Vec<Packed>>,
}

#[cfg(test)]
impl Report {
    /// A report of `arrays` on sequences named `names` (10 kb each), for unit tests.
    pub(crate) fn for_test(names: &[&str], arrays: Vec<Array>) -> Report {
        Report {
            seqs: names.iter().map(|n| SeqInfo { name: n.to_string(), len: 10_000 }).collect(),
            arrays,
            families: Vec::new(),
            timings: Timings::default(),
            divergence: None,
            templates: None,
            hor_pairs: None,
            superfamilies: None,
            tandem_stats: None,
            bases: None,
        }
    }
}

impl Report {
    /// Name of the sequence an array lies on.
    pub fn seq_name(&self, a: &Array) -> &str {
        &self.seqs[a.seq].name
    }

    /// The family an array belongs to.
    pub fn family_of(&self, a: &Array) -> &Family {
        &self.families[a.family]
    }

    /// The template an array's family is named after ([`Analyses::templates`]).
    pub fn template_of(&self, a: &Array) -> Option<&TemplateHit> {
        self.templates.as_ref()?.get(a.family)?.as_ref()
    }

    /// The arrays a detector found, in sequence order.
    pub fn arrays_by(&self, d: crate::Detector) -> impl Iterator<Item = &Array> {
        self.arrays.iter().filter(move |a| a.detector == d)
    }

    /// The arrays on one sequence (by name), in order of start.
    pub fn arrays_on<'a>(&'a self, seq_name: &str) -> impl Iterator<Item = &'a Array> {
        let i = self.seqs.iter().position(|s| s.name == seq_name);
        self.arrays.iter().filter(move |a| Some(a.seq) == i)
    }

    /// Counts of sequences, arrays (by detector) and families.
    pub fn summary(&self) -> Summary {
        let mut s = Summary {
            sequences: self.seqs.len(),
            bp: self.seqs.iter().map(|x| x.len).sum(),
            arrays: self.arrays.len(),
            families: self.families.len(),
            ..Summary::default()
        };
        // arrays are sorted by sequence, then start
        let (mut seq, mut end) = (usize::MAX, 0);
        for a in &self.arrays {
            if a.seq != seq {
                (seq, end) = (a.seq, 0);
            }
            s.covered_bp += a.end.saturating_sub(a.start.max(end));
            end = end.max(a.end);
            s.array_bp += a.len();
            s.with_hor += usize::from(a.hor.is_some());
            match a.detector {
                crate::Detector::Satellite => s.satellite += 1,
                crate::Detector::Short => s.short += 1,
                crate::Detector::Diverged => s.diverged += 1,
            }
        }
        s
    }
}

impl Timings {
    fn add(&mut self, o: &Timings) {
        self.scan_s += o.scan_s;
        self.arrays_s += o.arrays_s;
        self.hor_s += o.hor_s;
        self.hor_thread_s += o.hor_thread_s;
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
/// batch's first sequence among all sequences. The short-period detector
/// needs nothing but the sequence, so it runs alongside the satellite
/// engine and the diverged detector (all on the same pool: one stage's
/// tail leaves threads to the other), and HOR analysis alongside the
/// diverged detector; the merges then go in the same order as ever. Stage
/// times overlap.
fn batch(seqs: &[Sequence], offset: usize, p: &Params) -> (Vec<Array>, Timings) {
    let ((mut arrays, mut t), shorts) = rayon::join(
        || satellite_and_diverged(seqs, p),
        || {
            p.short.as_ref().map(|sp| {
                let t0 = Instant::now();
                let v: Vec<Array> =
                    seqs.par_iter().enumerate().flat_map_iter(|(i, s)| short::find(&s.codes, i, sp)).collect();
                (v, t0.elapsed().as_secs_f64())
            })
        },
    );
    if let Some((shorts, secs)) = shorts {
        let t0 = Instant::now();
        t.short_arrays = shorts.len();
        arrays = merge_short(arrays, shorts, seqs.len());
        t.short_s = secs + t0.elapsed().as_secs_f64();
    }
    for a in arrays.iter_mut() {
        a.seq += offset;
    }
    (arrays, t)
}

/// The satellite engine's arrays (with HORs and GC) and the diverged
/// detector's, merged; sequence indices within the batch.
fn satellite_and_diverged(seqs: &[Sequence], p: &Params) -> (Vec<Array>, Timings) {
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
    // the order the arrays come out in (resolve_overlaps keeps it on ties)
    jobs.sort_by_key(|j| std::cmp::Reverse(j.cost()));
    t.rough = jobs.len();
    // run the slowest first: a job's time goes more with its top period
    // than with its fundamental (a 195 kb array with periods 7556 and 5 bp
    // took 3.2 s, as long as the largest by the order above)
    let mut sched: Vec<usize> = (0..jobs.len()).collect();
    sched.sort_by_key(|&i| std::cmp::Reverse(jobs[i].run_cost()));
    let mut done: Vec<(usize, Vec<Array>)> =
        sched.par_iter().with_max_len(1).map(|&i| (i, array::run_job(&seqs[jobs[i].seq].codes, &jobs[i], p))).collect();
    done.sort_unstable_by_key(|x| x.0);
    let arrays: Vec<Array> = done.into_iter().flat_map(|x| x.1).collect();
    let mut arrays = array::resolve_overlaps(arrays, seqs.len(), p);
    t.arrays_s = t1.elapsed().as_secs_f64();

    // the diverged detector's masks: the satellite arrays, merged per sequence
    let mut masks: Vec<Vec<(usize, usize)>> = vec![Vec::new(); seqs.len()];
    if p.diverged.is_some() {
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
    }
    let masks = &masks;
    let ((hor_work, hor_span), div) = rayon::join(
        || {
            // the stage ends when its last array is done: the thread that runs
            // it may take up diverged work while it waits for the others, and
            // finish that first
            let t2 = Instant::now();
            arrays
                .par_iter_mut()
                .map(|a| {
                    let t = Instant::now();
                    let s = &seqs[a.seq].codes;
                    a.hor = hor::analyse(s, &a.copies, p.hor_k);
                    a.gc = crate::seq::gc(&s[a.start..a.end]);
                    let end = Instant::now();
                    (end - t, end - t2)
                })
                .reduce(|| (Duration::ZERO, Duration::ZERO), |x, y| (x.0 + y.0, x.1.max(y.1)))
        },
        || {
            p.diverged.as_ref().map(|dp| {
                let t3 = Instant::now();
                let dp = DivergedParams { max_period: dp.max_period.min(p.max_period as usize), ..dp.clone() };
                let div: Vec<Array> =
                    seqs.par_iter().enumerate().flat_map_iter(|(i, s)| diverged::find(&s.codes, i, &dp, &masks[i])).collect();
                (div, t3.elapsed().as_secs_f64())
            })
        },
    );
    t.hor_s = hor_span.as_secs_f64();
    t.hor_thread_s = hor_work.as_secs_f64();
    if let Some((div, secs)) = div {
        let t3 = Instant::now();
        t.diverged_arrays = div.len();
        arrays = merge_diverged(arrays, div, masks);
        t.diverged_s = secs + t3.elapsed().as_secs_f64();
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

/// Seconds since the first call (or since the first [`Engine`] was made),
/// for timing lines.
pub fn since_start() -> f64 {
    static T0: std::sync::OnceLock<Instant> = std::sync::OnceLock::new();
    T0.get_or_init(Instant::now).elapsed().as_secs_f64()
}

/// Streams sequences through the engine in batches, so only one batch of
/// sequence is held at a time: push batches, then [`Engine::finish`].
pub struct Engine {
    p: Params,
    seqs: Vec<SeqInfo>,
    arrays: Vec<Array>,
    /// with [`Analyses::needs_bases`] or [`Params::tandem_stats`]: each
    /// array's bases, parallel to `arrays`
    bases: Vec<Packed>,
    /// with [`Params::tandem_stats`]: each array's statistics, parallel to `arrays`
    stats: Vec<TandemStats>,
    timings: Timings,
    /// batches pushed by [`Engine::push_owned`] and not yet taken in
    done_tx: std::sync::mpsc::Sender<Done>,
    done_rx: std::sync::mpsc::Receiver<Done>,
    in_flight: usize,
    /// for [`crate::compare`]: keep the bases and copies of arrays whose
    /// consensus length is in this range ([`Engine::keep_bases`])
    keep: Option<(usize, usize)>,
}

/// A batch's results: its arrays, timings, sequence count and length, and
/// the arrays' bases and statistics when asked for.
type Done = (Vec<Array>, Timings, usize, usize, (Vec<Packed>, Vec<TandemStats>));

/// The bases of every array (sequence indices offset by `offset`), packed,
/// when `p`'s analyses or TRF's statistics need them; else, with `keep` (a
/// range of consensus lengths, for [`crate::compare`]), those of the arrays
/// whose consensus length is in it (others empty); else nothing. And the
/// statistics, when asked for.
fn pack_bases(
    arrays: &[Array],
    seqs: &[Sequence],
    offset: usize,
    p: &Params,
    keep: Option<(usize, usize)>,
) -> (Vec<Packed>, Vec<TandemStats>) {
    let codes = |a: &Array| &seqs[a.seq - offset].codes[a.start..a.end];
    let pack = |a: &Array| Packed::new(codes(a));
    let stats = if p.tandem_stats { arrays.par_iter().map(|a| trf::tandem_stats(a, codes(a))).collect() } else { Vec::new() };
    if p.analyses.needs_bases() || p.tandem_stats {
        return (arrays.par_iter().map(pack).collect(), stats);
    }
    let bases = match keep {
        Some((lo, hi)) => {
            arrays.par_iter().map(|a| if (lo..=hi).contains(&a.consensus.len()) { pack(a) } else { Packed::default() }).collect()
        }
        None => Vec::new(),
    };
    (bases, stats)
}

impl Engine {
    /// An engine with these settings and nothing pushed yet.
    pub fn new(p: Params) -> Self {
        let (done_tx, done_rx) = std::sync::mpsc::channel();
        since_start();
        Self {
            p,
            seqs: Vec::new(),
            arrays: Vec::new(),
            bases: Vec::new(),
            stats: Vec::new(),
            timings: Timings::default(),
            done_tx,
            done_rx,
            in_flight: 0,
            keep: None,
        }
    }

    /// Keeps the bases and copies of every array whose consensus length is
    /// in `lo..=hi`, for [`Engine::finish_with_bases`] ([`crate::compare`]).
    pub(crate) fn keep_bases(&mut self, lo: usize, hi: usize) {
        self.keep = Some((lo, hi));
    }

    /// Records a batch's sequences; returns the index of its first one.
    ///
    /// # Panics
    /// If a sequence is longer than [`MAX_SEQ`].
    fn register(&mut self, batch_seqs: &[Sequence]) -> usize {
        if let Some(s) = batch_seqs.iter().find(|s| s.len() > MAX_SEQ) {
            panic!("{} is {} bp: mmsat handles sequences of up to {MAX_SEQ} bp", s.name, s.len());
        }
        let offset = self.seqs.len();
        self.seqs.extend(batch_seqs.iter().map(|s| SeqInfo { name: s.name.clone(), len: s.len() }));
        offset
    }

    /// Finds the arrays of a batch of sequences (on rayon's current pool).
    ///
    /// # Panics
    /// If a sequence is longer than [`MAX_SEQ`].
    pub fn push(&mut self, batch_seqs: &[Sequence]) {
        let offset = self.register(batch_seqs);
        let (arrays, t) = batch(batch_seqs, offset, &self.p);
        let bp: usize = batch_seqs.iter().map(|s| s.len()).sum();
        let bases = pack_bases(&arrays, batch_seqs, offset, &self.p, self.keep);
        self.take_in((arrays, t, batch_seqs.len(), bp, bases));
    }

    /// [`Engine::push`] for a batch handed over: it runs as a task on
    /// rayon's current pool while the caller goes on (reading the next
    /// batch, say), up to [`Params::batches_in_flight`] at once; this waits
    /// for one to finish when that many are running. Results are the same
    /// as from [`Engine::push`].
    ///
    /// # Panics
    /// If a sequence is longer than [`MAX_SEQ`].
    pub fn push_owned(&mut self, batch_seqs: Vec<Sequence>) {
        let offset = self.register(&batch_seqs);
        while self.in_flight >= self.p.batches_in_flight.max(1) {
            self.wait_one();
        }
        let (p, tx, keep) = (self.p.clone(), self.done_tx.clone(), self.keep);
        self.in_flight += 1;
        rayon::spawn(move || {
            let t0 = since_start();
            let (mut arrays, t) = batch(&batch_seqs, offset, &p);
            crate::timing::timing!("batch_span\t{t0:.1}s\t{:.1}s\tseq {offset}", since_start());
            arrays.shrink_to_fit();
            let bp: usize = batch_seqs.iter().map(|s| s.len()).sum();
            let n = batch_seqs.len();
            let bases = pack_bases(&arrays, &batch_seqs, offset, &p, keep);
            drop(batch_seqs);
            // the receiver lives as long as the engine, which waits for
            // every batch in flight
            let _ = tx.send((arrays, t, n, bp, bases));
        });
    }

    fn wait_one(&mut self) {
        let done = self.done_rx.recv().expect("a batch in flight reports back");
        self.in_flight -= 1;
        self.take_in(done);
    }

    fn take_in(&mut self, (mut arrays, t, n, bp, (bases, stats)): Done) {
        crate::timing::timing!(
            "batch: {n} sequences, {bp} bp, {} arrays; scan {:.1}s, arrays {:.1}s, HOR {:.1}s ({:.1} thread-s), diverged {:.1}s, short {:.1}s",
            arrays.len(),
            t.scan_s,
            t.arrays_s,
            t.hor_s,
            t.hor_thread_s,
            t.diverged_s,
            t.short_s
        );
        // the analyses need the copies until finish, as compare does those
        // of the arrays whose bases it keeps
        let keep = self.p.keep_copies || self.p.analyses.needs_copies();
        let kept = |a: &Array| self.keep.is_some_and(|(lo, hi)| (lo..=hi).contains(&a.consensus.len()));
        for a in arrays.iter_mut() {
            if keep || kept(a) {
                a.copies.shrink_to_fit();
            } else {
                a.drop_copies();
            }
        }
        self.arrays.extend(arrays);
        self.bases.extend(bases);
        self.stats.extend(stats);
        self.timings.add(&t);
    }

    /// Groups all arrays into families (once every batch is in).
    pub fn finish(self) -> Report {
        self.finish_with_bases().0
    }

    /// [`Engine::finish`], with the bases [`Engine::keep_bases`] kept,
    /// parallel to the report's arrays (empty for the others; all gone when
    /// the analyses took them, and in [`Report::bases`] instead with
    /// [`Params::tandem_stats`]).
    pub(crate) fn finish_with_bases(mut self) -> (Report, Vec<Packed>) {
        while self.in_flight > 0 {
            self.wait_one();
        }
        crate::timing::timing!("families_start\t{:.1}s", since_start());
        let mut arrays = self.arrays;
        let mut bases = self.bases;
        let mut stats = self.stats;
        if bases.is_empty() {
            arrays.sort_by_key(|a| (a.seq, a.start));
        } else {
            // the same stable order, bases (and statistics) alongside
            let mut idx: Vec<usize> = (0..arrays.len()).collect();
            idx.sort_by_key(|&i| (arrays[i].seq, arrays[i].start));
            let mut a: Vec<Option<Array>> = arrays.into_iter().map(Some).collect();
            let mut b: Vec<Option<Packed>> = bases.into_iter().map(Some).collect();
            arrays = idx.iter().map(|&i| a[i].take().expect("each array once")).collect();
            bases = idx.iter().map(|&i| b[i].take().expect("each array once")).collect();
            if !stats.is_empty() {
                stats = idx.iter().map(|&i| stats[i]).collect();
            }
        }
        let mut t = self.timings;
        let t3 = Instant::now();
        let families = family::cluster_all(&mut arrays, self.p.family_identity);
        t.families_s = t3.elapsed().as_secs_f64();
        let mut r = Report {
            seqs: self.seqs,
            arrays,
            families,
            timings: t,
            divergence: None,
            templates: None,
            hor_pairs: None,
            superfamilies: None,
            tandem_stats: None,
            bases: None,
        };
        if self.p.analyses.any() {
            crate::timing::timing!("analyses_start\t{:.1}s", since_start());
            let x = analyses::run(&r.arrays, &r.families, &bases, &self.p.analyses, self.p.keep_copies);
            // the bases and copies compare keeps stay for a saved run (`mmsat find --save-run`)
            if !self.p.tandem_stats && self.keep.is_none() {
                bases = Vec::new();
            }
            (r.divergence, r.templates, r.hor_pairs, r.superfamilies) = (x.divergence, x.templates, x.hor_pairs, x.superfamilies);
            (r.timings.divergence_s, r.timings.templates_s, r.timings.hor_pairs_s, r.timings.superfamilies_s) =
                (x.divergence_s, x.templates_s, x.hor_pairs_s, x.superfamilies_s);
            if !self.p.keep_copies {
                let keep = self.keep;
                let kept = move |a: &Array| keep.is_some_and(|(lo, hi)| (lo..=hi).contains(&a.consensus.len()));
                r.arrays.par_iter_mut().filter(|a| !kept(a)).for_each(|a| a.drop_copies());
            }
        }
        if self.p.tandem_stats {
            crate::timing::timing!("{}", trf::timing_summary());
            (r.tandem_stats, r.bases) = (Some(stats), Some(std::mem::take(&mut bases)));
        }
        (r, bases)
    }
}

/// Finds the tandem arrays in `seqs` in one go, on rayon's current pool.
pub fn find_arrays(seqs: &[Sequence], p: &Params) -> Report {
    let mut e = Engine::new(p.clone());
    e.push(seqs);
    e.finish()
}
