//! Pass 1: count positions per window whose k-mer recurs within
//! `max_period`, and keep runs of repetitive windows as candidate regions.

use crate::kmer::with_scanner;
use crate::seq::Sequence;
use rayon::prelude::*;

/// A stretch of one sequence worth a closer look.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Region {
    /// Index of the sequence.
    pub seq: usize,
    /// Start (0-based).
    pub start: usize,
    /// End (exclusive).
    pub end: usize,
}

/// Per sequence, per window of `win` bp: positions whose k-mer last
/// occurred at most `dmax` bp before. Sequences are cut into chunks of about
/// `chunk` bp (each primed with the `dmax` bp before it) and scanned on all
/// threads.
pub fn window_hits(seqs: &[Sequence], k: usize, dmax: u32, win: usize, chunk: usize) -> Vec<Vec<u16>> {
    assert!(win > 0 && win <= u16::MAX as usize);
    let chunk = (chunk / win).max(1) * win;
    let mut jobs = Vec::new();
    for (si, s) in seqs.iter().enumerate() {
        let n = s.len();
        let mut cs = 0;
        while cs < n {
            let ce = (cs + chunk).min(n);
            jobs.push((si, cs, ce));
            cs = ce;
        }
    }
    let results: Vec<(usize, usize, Vec<u16>)> = jobs
        .par_iter()
        .map(|&(si, cs, ce)| {
            let s = &seqs[si].codes;
            let mut counts = vec![0u16; (ce - cs).div_ceil(win)];
            let ctx = cs.saturating_sub(dmax as usize);
            with_scanner(k, |sc| {
                sc.scan(s, ctx, cs, ce, dmax, |i, _| counts[(i - cs) / win] += 1);
            });
            (si, cs, counts)
        })
        .collect();
    let mut out: Vec<Vec<u16>> = seqs.iter().map(|s| vec![0u16; s.len().div_ceil(win)]).collect();
    for (si, cs, counts) in results {
        let w0 = cs / win;
        out[si][w0..w0 + counts.len()].copy_from_slice(&counts);
    }
    out
}

/// Runs of windows with at least `min_frac` of positions recurring (one
/// quiet window may sit inside a run), padded by a window on each side.
pub fn candidate_regions(seqs: &[Sequence], hits: &[Vec<u16>], win: usize, min_frac: f64) -> Vec<Region> {
    let mut out: Vec<Region> = Vec::new();
    for (si, h) in hits.iter().enumerate() {
        let n = seqs[si].len();
        let push = |a: usize, b: usize, out: &mut Vec<Region>| {
            let start = a.saturating_sub(1) * win;
            let end = ((b + 2) * win).min(n);
            if let Some(last) = out.last_mut()
                && last.seq == si
                && start <= last.end
            {
                last.end = last.end.max(end);
                return;
            }
            out.push(Region { seq: si, start, end });
        };
        let mut run: Option<(usize, usize)> = None;
        for (w, &c) in h.iter().enumerate() {
            let wlen = (n - w * win).min(win);
            if wlen == 0 || (c as f64) < min_frac * wlen as f64 {
                continue;
            }
            run = match run {
                Some((a, b)) if w <= b + 2 => Some((a, w)),
                Some((a, b)) => {
                    push(a, b, &mut out);
                    Some((w, w))
                }
                None => Some((w, w)),
            };
        }
        if let Some((a, b)) = run {
            push(a, b, &mut out);
        }
    }
    out
}
