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

/// Header line of [`write_monomers_family`].
pub const MONOMERS_FAMILY_HEADER: &str = "#seq\tstart\tend\tarray\tidentity\tfamily_identity";

/// [`write_monomers`] with one more column: each copy's identity to its
/// family's consensus ([`crate::Report::divergence`]; `NA` where the
/// report has none).
pub fn write_monomers_family<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{MONOMERS_FAMILY_HEADER}")?;
    rows(w, &r.arrays, 1 << 11, 1 << 6, |w, i, a| {
        let m = a.consensus.len();
        let d = r.divergence.as_ref().map(|v| &v[i]);
        for (k, c) in a.copies.iter().enumerate() {
            write!(w, "{}\t{}\t{}\tA{}\t{:.4}\t", seqs[a.seq].name, c.start, c.end, i + 1, c.identity(m))?;
            match d.and_then(|d| Some(d.identity_of(c, *d.costs.get(k)?))) {
                Some(x) => writeln!(w, "{x:.4}")?,
                None => writeln!(w, "NA")?,
            }
        }
        Ok(())
    })
}

/// Header line of [`write_divergence`].
pub const DIVERGENCE_HEADER: &str = "#seq\tstart\tend\tarray\tfamily\tstrand\tcopies\tidentity\tidentity_median\tcons_identity\tfamily_identity\tfamily_identity_median";

/// One row per array: its copies against its own consensus (`identity`,
/// `identity_median`, as in the arrays table) and against its family's
/// (`family_identity`, `family_identity_median`), and the identity of the
/// two consensuses (`cons_identity`). Only the header when the report has
/// no [`crate::Report::divergence`].
pub fn write_divergence<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{DIVERGENCE_HEADER}")?;
    let Some(div) = &r.divergence else { return Ok(()) };
    rows(w, &r.arrays, WINDOW, PIECE, |w, i, a| {
        let d = &div[i];
        writeln!(
            w,
            "{}\t{}\t{}\tA{}\tF{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
            seqs[a.seq].name,
            a.start,
            a.end,
            i + 1,
            a.family + 1,
            if a.strand { '+' } else { '-' },
            a.n_copies(),
            a.identity(),
            a.identity_median(),
            d.consensus_identity,
            d.identity,
            d.identity_median,
        )
    })
}

/// Header line of [`write_templates`].
pub const TEMPLATES_HEADER: &str =
    "#family\ttemplate\tidentity\tdistance\tstrand\toffset\tcons_len\ttemplate_len\tarrays\ttotal_bp";

/// One row per family named after a template ([`crate::Report::templates`]),
/// largest family first: the template, the identity and circular edit
/// distance between the family consensus and it, the strand (`-`: the
/// consensus matches the template's reverse complement) and the rotation.
pub fn write_templates<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    writeln!(w, "{TEMPLATES_HEADER}")?;
    let Some(t) = &r.templates else { return Ok(()) };
    for (i, (f, h)) in r.families.iter().zip(t).enumerate() {
        let Some(h) = h else { continue };
        writeln!(
            w,
            "F{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            i + 1,
            h.name,
            h.identity,
            h.cost,
            if h.strand { '+' } else { '-' },
            h.offset,
            f.consensus.len(),
            h.template_len,
            f.members.len(),
            f.total_bp,
        )?;
    }
    Ok(())
}

/// Header line of [`write_hor_pairs`].
pub const HOR_PAIRS_HEADER: &str = "#family\tseq1\tstart1\tend1\tarray1\tstrand1\tseq2\tstart2\tend2\tarray2\tstrand2\torientation\tmonomers\tmismatches\tmax_mismatches\tdivergence";

/// One row per HOR pair ([`crate::Report::hor_pairs`]): the two blocks
/// (each from its first copy's start to its last copy's end on the forward
/// strand, with its array and the array's strand relative to the family),
/// `parallel` or `inverted`, monomers per block, differences summed over
/// the pairs, the most in one pair, and differences per position compared.
pub fn write_hor_pairs<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{HOR_PAIRS_HEADER}")?;
    let Some(hp) = &r.hor_pairs else { return Ok(()) };
    let sign = |s: bool| if s { '+' } else { '-' };
    for f in hp.families() {
        rows(w, f.runs(), WINDOW, PIECE, |w, _, x| {
            let x = f.pair(x);
            writeln!(
            w,
            "F{}\t{}\t{}\t{}\tA{}\t{}\t{}\t{}\t{}\tA{}\t{}\t{}\t{}\t{}\t{}\t{:.4}",
            x.family + 1,
            seqs[x.a.seq].name,
            x.a.start,
            x.a.end,
            x.a.array + 1,
            sign(x.a.strand),
            seqs[x.b.seq].name,
            x.b.start,
            x.b.end,
            x.b.array + 1,
            sign(x.b.strand),
            if x.inverted { "inverted" } else { "parallel" },
            x.monomers,
            x.mismatches,
            x.max_mismatches,
            x.divergence(),
        )
        })?;
    }
    Ok(())
}

/// Header line of [`write_hor_summary`].
pub const HOR_SUMMARY_HEADER: &str = "#family\tseq1\tstart1\tend1\tarray1\tstrand1\tseq2\tstart2\tend2\tarray2\tstrand2\torientation\tshift\truns\tmonomers\tlongest\tmismatches\tdivergence";

/// One row per array pair, orientation and shift
/// ([`crate::HorPairs::summary`], computed here): the span of each array's
/// monomers in the runs, the shift in monomers, the runs, monomer pairs
/// summed over them, the longest run, the differences summed and per
/// position compared.
pub fn write_hor_summary<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let seqs = &r.seqs;
    writeln!(w, "{HOR_SUMMARY_HEADER}")?;
    let Some(hp) = &r.hor_pairs else { return Ok(()) };
    let sign = |s: bool| if s { '+' } else { '-' };
    rows(w, &hp.summary(), WINDOW, PIECE, |w, _, x| {
        writeln!(
            w,
            "F{}\t{}\t{}\t{}\tA{}\t{}\t{}\t{}\t{}\tA{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}",
            x.family + 1,
            seqs[x.a.seq].name,
            x.a.start,
            x.a.end,
            x.a.array + 1,
            sign(x.a.strand),
            seqs[x.b.seq].name,
            x.b.start,
            x.b.end,
            x.b.array + 1,
            sign(x.b.strand),
            if x.inverted { "inverted" } else { "parallel" },
            x.shift,
            x.runs,
            x.monomers,
            x.longest,
            x.mismatches,
            x.divergence(),
        )
    })
}

/// Header line of [`write_superfamilies`].
pub const SUPERFAMILIES_HEADER: &str =
    "#superfamily\tfamily\trelation\tstrand\tidentity\tarray_identity\tcons_len\tfounder_len\tarrays\ttotal_bp";

/// One row per family in a superfamily of two families or more
/// ([`crate::Report::superfamilies`]), by superfamily (named after its
/// founder, the largest family), founder first, then in family order: the
/// family's unit against the founder's consensus (`1` for the founder, `k`
/// for k times it, `1/k` for a fraction), the strand of its consensus
/// against the founder's, the identity of the two consensuses (the
/// family's to the founder's repeated k times; for a fraction, the
/// family's repeated k times to the founder's), for a fraction the
/// identity of its arrays to the founder's consensus (`NA` otherwise), the
/// two consensus lengths, and the family's arrays and bases. Only the
/// header when the report has no superfamilies.
pub fn write_superfamilies<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    writeln!(w, "{SUPERFAMILIES_HEADER}")?;
    let Some(sf) = &r.superfamilies else { return Ok(()) };
    // each founder's members, in family order (the founder is the first)
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); sf.len()];
    for (i, s) in sf.iter().enumerate() {
        if let Some(s) = s {
            members[s.founder].push(i);
        }
    }
    for (fi, ms) in members.iter().enumerate() {
        for &i in ms {
            let (s, f) = (sf[i].as_ref().expect("in a superfamily"), &r.families[i]);
            write!(
                w,
                "F{}\tF{}\t{}\t{}\t{:.4}\t",
                fi + 1,
                i + 1,
                s.relation.as_string(),
                if s.strand { '+' } else { '-' },
                s.identity,
            )?;
            match s.array_identity {
                Some(x) => write!(w, "{x:.4}")?,
                None => write!(w, "NA")?,
            }
            writeln!(w, "\t{}\t{}\t{}\t{}", f.consensus.len(), r.families[fi].consensus.len(), f.members.len(), f.total_bp)?;
        }
    }
    Ok(())
}
