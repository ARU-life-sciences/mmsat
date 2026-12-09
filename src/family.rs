//! Satellite families: arrays whose monomer consensuses match, allowing any
//! rotation and either strand.
//!
//! Greedy, largest array first: each array joins the most similar existing
//! family at or above the identity threshold, or founds one. A family's
//! consensus is its founder's, in canonical form (least rotation over both
//! strands), so the same satellite reads the same in every genome.

use crate::align::circular;
use crate::array::{Array, Detector};
use std::collections::HashMap;
use crate::seq::{canonical_rotation, revcomp, rotate};
use rayon::prelude::*;

/// Arrays whose monomer consensuses match (any rotation, either strand).
#[derive(Clone, Debug)]
pub struct Family {
    /// canonical monomer consensus (codes)
    pub consensus: Vec<u8>,
    /// indices into the report's arrays, largest first
    pub members: Vec<usize>,
    /// Total length of the member arrays.
    pub total_bp: usize,
    /// distinct sequences carrying the family
    pub n_seqs: usize,
}

/// Assigns `family`, `strand` and `consensus_family` on every array and
/// returns the families, numbered by total length (largest first).
pub fn cluster(arrays: &mut [Array], min_identity: f64) -> Vec<Family> {
    let mut order: Vec<usize> = (0..arrays.len()).collect();
    order.sort_by(|&a, &b| {
        arrays[b]
            .len()
            .cmp(&arrays[a].len())
            .then(arrays[a].seq.cmp(&arrays[b].seq))
            .then(arrays[a].start.cmp(&arrays[b].start))
    });
    let mut fams: Vec<Family> = Vec::new();
    for &ai in &order {
        let c = arrays[ai].consensus.clone();
        let rc = revcomp(&c);
        let la = c.len() as f64;
        // best family at or above the threshold; ties to the older family
        let best: Option<(usize, f64, bool, usize)> = fams
            .par_iter()
            .enumerate()
            .filter_map(|(fi, f)| {
                let lb = f.consensus.len() as f64;
                if la.max(lb) / la.min(lb).max(1.0) > 1.3 {
                    return None;
                }
                let (cf, of) = circular(&c, &f.consensus);
                let (cr, or) = circular(&rc, &f.consensus);
                let (cost, strand, off) = if cf <= cr { (cf, true, of) } else { (cr, false, or) };
                let id = 1.0 - cost as f64 / la.max(lb);
                (id >= min_identity).then_some((fi, id, strand, off))
            })
            .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)));
        match best {
            Some((fi, _, strand, off)) => {
                let lb = fams[fi].consensus.len();
                let oriented = if strand { c } else { rc };
                // `oriented[0]` sits at `off` in the family consensus
                let shift = ((lb - off % lb) % lb) as f64 * oriented.len() as f64 / lb as f64;
                let a = &mut arrays[ai];
                a.consensus_family = rotate(&oriented, shift.round() as usize);
                a.family = fi;
                a.strand = strand;
                fams[fi].members.push(ai);
            }
            None => {
                let (canon, strand) = canonical_rotation(&c);
                let a = &mut arrays[ai];
                a.consensus_family = canon.clone();
                a.family = fams.len();
                a.strand = strand;
                fams.push(Family { consensus: canon, members: vec![ai], total_bp: 0, n_seqs: 0 });
            }
        }
    }
    for f in fams.iter_mut() {
        f.total_bp = f.members.iter().map(|&i| arrays[i].len()).sum();
        let mut seqs: Vec<usize> = f.members.iter().map(|&i| arrays[i].seq).collect();
        seqs.sort_unstable();
        seqs.dedup();
        f.n_seqs = seqs.len();
    }
    // renumber by total length
    let mut idx: Vec<usize> = (0..fams.len()).collect();
    idx.sort_by(|&a, &b| fams[b].total_bp.cmp(&fams[a].total_bp).then(a.cmp(&b)));
    let mut new_id = vec![0usize; fams.len()];
    for (new, &old) in idx.iter().enumerate() {
        new_id[old] = new;
    }
    for a in arrays.iter_mut() {
        if a.family != usize::MAX {
            a.family = new_id[a.family];
        }
    }
    let mut slots: Vec<Option<Family>> = fams.into_iter().map(Some).collect();
    idx.iter().map(|&old| slots[old].take().expect("family")).collect()
}

/// Families of all arrays: satellite arrays by [`cluster`]; short-period
/// arrays by their canonical unit (least rotation over both strands, exact),
/// so (CA)n and (TG)n share one family. Families are numbered by total
/// length, largest first, and `members` index `arrays`.
pub fn cluster_all(arrays: &mut [Array], min_identity: f64) -> Vec<Family> {
    let (sat_idx, short_idx): (Vec<usize>, Vec<usize>) =
        (0..arrays.len()).partition(|&i| arrays[i].detector == Detector::Satellite);
    // satellite families on a compact copy, then mapped back
    let mut sat: Vec<Array> = sat_idx.iter().map(|&i| arrays[i].clone()).collect();
    let mut fams = cluster(&mut sat, min_identity);
    for (k, a) in sat.into_iter().enumerate() {
        arrays[sat_idx[k]] = a;
    }
    for f in fams.iter_mut() {
        for m in f.members.iter_mut() {
            *m = sat_idx[*m];
        }
    }
    let mut by_unit: HashMap<Vec<u8>, usize> = HashMap::new();
    for &i in &short_idx {
        let (canon, strand) = canonical_rotation(&arrays[i].consensus);
        let fi = *by_unit.entry(canon.clone()).or_insert_with(|| {
            fams.push(Family { consensus: canon.clone(), members: Vec::new(), total_bp: 0, n_seqs: 0 });
            fams.len() - 1
        });
        let a = &mut arrays[i];
        a.consensus_family = canon;
        a.family = fi;
        a.strand = strand;
        fams[fi].members.push(i);
    }
    for f in fams.iter_mut() {
        f.members.sort_by(|&x, &y| arrays[y].len().cmp(&arrays[x].len()).then(x.cmp(&y)));
        f.total_bp = f.members.iter().map(|&i| arrays[i].len()).sum();
        let mut seqs: Vec<usize> = f.members.iter().map(|&i| arrays[i].seq).collect();
        seqs.sort_unstable();
        seqs.dedup();
        f.n_seqs = seqs.len();
    }
    let mut idx: Vec<usize> = (0..fams.len()).collect();
    idx.sort_by(|&a, &b| fams[b].total_bp.cmp(&fams[a].total_bp).then(a.cmp(&b)));
    let mut new_id = vec![0usize; fams.len()];
    for (new, &old) in idx.iter().enumerate() {
        new_id[old] = new;
    }
    for a in arrays.iter_mut() {
        if a.family != usize::MAX {
            a.family = new_id[a.family];
        }
    }
    let mut slots: Vec<Option<Family>> = fams.into_iter().map(Some).collect();
    idx.iter().map(|&old| slots[old].take().expect("family")).collect()
}
