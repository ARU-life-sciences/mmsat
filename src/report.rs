//! TSV output.

use crate::engine::Report;
use crate::seq::decode;
use rayon::prelude::*;
use std::io::{self, Write};

/// Rows of `items` formatted on all threads, `piece` items to a task and
/// `window` items at a time (bounding the memory held), written in order:
/// the same bytes as formatting them one by one. `row` gets the item's
/// index.
fn rows<W: Write, T: Sync>(
    w: &mut W,
    items: &[T],
    window: usize,
    piece: usize,
    row: impl Fn(&mut Vec<u8>, usize, &T) -> io::Result<()> + Sync,
) -> io::Result<()> {
    for (wi, win) in items.chunks(window).enumerate() {
        let bufs: Vec<io::Result<Vec<u8>>> = win
            .par_chunks(piece)
            .enumerate()
            .map(|(pi, ch)| {
                let mut b = Vec::with_capacity(ch.len() * 128);
                for (j, x) in ch.iter().enumerate() {
                    row(&mut b, wi * window + pi * piece + j, x)?;
                }
                Ok(b)
            })
            .collect();
        for b in bufs {
            w.write_all(&b?)?;
        }
    }
    Ok(())
}

/// Window and piece sizes of [`rows`] for one row per item.
const WINDOW: usize = 1 << 16;
const PIECE: usize = 1 << 11;

/// Header line of [`write_arrays`].
pub const ARRAYS_HEADER: &str = "#seq\tstart\tend\tlength\tarray\tfamily\tstrand\tperiod\tcons_len\tcopies\tidentity\tidentity_median\thor_mult\thor_unit_bp\thor_fraction\thor_identity\tgc\tconsensus\tdetector";

/// One row per array (BED-like: 0-based half-open). `consensus` is the
/// monomer in its family's strand and phase; `detector` says which
/// detector found the array (satellite, short or diverged).
pub fn write_arrays<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{ARRAYS_HEADER}")?;
    rows(w, &r.arrays, WINDOW, PIECE, |w, i, a| {
        let (hm, hu, hf, hi) = match &a.hor {
            Some(h) => (h.mult, h.unit_bp, h.fraction, h.copy_identity()),
            None => (0, 0, 0.0, 0.0),
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\tA{}\tF{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{:.3}\t{:.4}\t{:.3}\t{}\t{}",
            seqs[a.seq].name,
            a.start,
            a.end,
            a.len(),
            i + 1,
            a.family + 1,
            if a.strand { '+' } else { '-' },
            a.period(),
            a.consensus.len(),
            a.n_copies(),
            a.identity(),
            a.identity_median(),
            hm,
            hu,
            hf,
            hi,
            a.gc,
            decode(&a.consensus_family),
            a.detector.as_str(),
        )
    })
}

/// Header line of [`write_families`].
pub const FAMILIES_HEADER: &str =
    "#family\tcons_len\tarrays\ttotal_bp\tseqs\tlargest_bp\tlargest_seq\tidentity\thor_arrays\tconsensus";

/// One row per family, largest first.
pub fn write_families<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{FAMILIES_HEADER}")?;
    rows(w, &r.families, WINDOW, PIECE, |w, i, f| {
        let largest = f.members.iter().max_by_key(|&&m| r.arrays[m].len()).map(|&m| &r.arrays[m]);
        let (lbp, lseq) = largest.map(|a| (a.len(), seqs[a.seq].name.as_str())).unwrap_or((0, "-"));
        let (mut w_, mut s) = (0f64, 0f64);
        for &m in &f.members {
            let a = &r.arrays[m];
            w_ += a.len() as f64;
            s += a.len() as f64 * a.identity();
        }
        let hor = f.members.iter().filter(|&&m| r.arrays[m].hor.is_some()).count();
        writeln!(
            w,
            "F{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}",
            i + 1,
            f.consensus.len(),
            f.members.len(),
            f.total_bp,
            f.n_seqs,
            lbp,
            lseq,
            if w_ > 0.0 { s / w_ } else { 0.0 },
            hor,
            decode(&f.consensus),
        )
    })
}

/// Header line of [`write_monomers`].
pub const MONOMERS_HEADER: &str = "#seq\tstart\tend\tarray\tidentity";

/// One row per monomer copy (none for arrays whose copies were dropped:
/// [`crate::Params::keep_copies`]).
pub fn write_monomers<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{MONOMERS_HEADER}")?;
    // many rows per array: smaller windows
    rows(w, &r.arrays, 1 << 11, 1 << 6, |w, i, a| {
        let m = a.consensus.len();
        for c in &a.copies {
            writeln!(w, "{}\t{}\t{}\tA{}\t{:.4}", seqs[a.seq].name, c.start, c.end, i + 1, c.identity(m))?;
        }
        Ok(())
    })
}

/// Header line of [`write_bed`] (BED6, then period, copies, identity to the
/// consensus and consensus length).
pub const BED_HEADER: &str = "#seq\tstart\tend\tname\tscore\tstrand\tperiod\tcopies\tidentity\tcons_len";

/// One BED line per array, in sequence order: BED6 (name = family, score =
/// the array score capped at 1000, strand = the family's), then period,
/// copies, identity and consensus length. Sorts and merges as plain BED.
pub fn write_bed<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{BED_HEADER}")?;
    rows(w, &r.arrays, WINDOW, PIECE, |w, _, a| {
        writeln!(
            w,
            "{}\t{}\t{}\tF{}\t{}\t{}\t{}\t{}\t{:.4}\t{}",
            seqs[a.seq].name,
            a.start,
            a.end,
            a.family + 1,
            a.score.round().clamp(0.0, 1000.0) as u32,
            if a.strand { '+' } else { '-' },
            a.period(),
            a.n_copies(),
            a.identity(),
            a.consensus.len(),
        )
    })
}
