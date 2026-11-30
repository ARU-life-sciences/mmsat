//! The whole pipeline: scan, regions, arrays, overlaps, HORs, families.

use crate::array::{self, Array};
use crate::family::{self, Family};
use crate::hor;
use crate::scan;
use crate::seq::Sequence;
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
        }
    }
}

/// Wall-clock seconds per stage, and how much sequence pass 2 looked at.
#[derive(Clone, Debug, Default)]
pub struct Timings {
    pub scan_s: f64,
    pub arrays_s: f64,
    pub hor_s: f64,
    pub families_s: f64,
    pub regions: usize,
    pub region_bp: usize,
    /// rough arrays given consensus and decomposition
    pub rough: usize,
}

#[derive(Clone, Debug)]
pub struct Report {
    /// sorted by sequence, then start
    pub arrays: Vec<Array>,
    /// largest first
    pub families: Vec<Family>,
    pub timings: Timings,
}

/// Finds the tandem arrays in `seqs`, on rayon's current thread pool.
pub fn find_arrays(seqs: &[Sequence], p: &Params) -> Report {
    let mut t = Timings::default();
    let t0 = Instant::now();
    let hits = scan::window_hits(seqs, p.k, p.max_period, p.scan_window, p.chunk);
    let regions = scan::candidate_regions(seqs, &hits, p.scan_window, p.min_hit_frac);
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
    if std::env::var_os("SATIN_DEBUG").is_some() {
        eprintln!("stage\trough_jobs\t{:.2}", t1.elapsed().as_secs_f64());
    }
    let arrays: Vec<Array> =
        jobs.par_iter().with_max_len(1).flat_map_iter(|j| array::run_job(&seqs[j.seq].codes, j, p)).collect();
    if std::env::var_os("SATIN_DEBUG").is_some() {
        eprintln!("stage\tbuild\t{:.2}", t1.elapsed().as_secs_f64());
    }
    let mut arrays = array::resolve_overlaps(arrays, seqs.len(), p);
    t.arrays_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    arrays.par_iter_mut().for_each(|a| a.hor = hor::analyse(&seqs[a.seq].codes, &a.copies, p.hor_k));
    t.hor_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let families = family::cluster(&mut arrays, p.family_identity);
    t.families_s = t3.elapsed().as_secs_f64();
    Report { arrays, families, timings: t }
}
