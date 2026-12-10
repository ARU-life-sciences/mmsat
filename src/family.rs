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

/// Families' k-mers (circular, distinct), for finding the families an
/// array's consensus may join without aligning it to every one: k = 6 for
/// consensuses under 64 bp, 8 under 512 bp, 10 from there.
struct KmerIndex {
    /// posting lists by k-mer: k = 6 and 8 in flat tables, k = 10 hashed
    p6: Vec<Vec<u32>>,
    p8: Vec<Vec<u32>>,
    p10: HashMap<u32, Vec<u32>>,
    /// shared k-mers per family for the query in hand, and the families
    /// touched (reset after each strand)
    counts: Vec<u32>,
    touched: Vec<u32>,
}

/// Longest posting list followed (low-complexity k-mers shared by very
/// many families carry little signal).
const MAX_POST: usize = 5_000;

fn index_k(len: usize) -> usize {
    match len {
        0..64 => 6,
        64..512 => 8,
        _ => 10,
    }
}

/// Most candidate families aligned per array (those sharing the most
/// k-mers).
const MAX_CANDIDATES: usize = 16;

/// Distinct k-mers of `c` read circularly (k-mers over N skipped).
fn circ_kmers(c: &[u8], k: usize) -> Vec<u32> {
    let n = c.len();
    if n < k {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(n);
    'pos: for i in 0..n {
        let mut x = 0u32;
        for t in 0..k {
            let b = c[(i + t) % n];
            if b > 3 {
                continue 'pos;
            }
            x = (x << 2) | b as u32;
        }
        out.push(x);
    }
    out.sort_unstable();
    out.dedup();
    out
}

impl KmerIndex {
    fn new() -> Self {
        Self {
            p6: vec![Vec::new(); 1 << 12],
            p8: vec![Vec::new(); 1 << 16],
            p10: HashMap::new(),
            counts: Vec::new(),
            touched: Vec::new(),
        }
    }

    fn list(&self, k: usize, x: u32) -> Option<&Vec<u32>> {
        match k {
            6 => Some(&self.p6[x as usize]),
            8 => Some(&self.p8[x as usize]),
            _ => self.p10.get(&x),
        }
    }

    /// Indexes family `fi` in the tables whose queries it could match:
    /// a query of length la uses k = [`index_k`](la) and matches families
    /// within the length ratio 1.3, so a family of length lb only goes
    /// where some la in [lb / 1.3, 1.3 lb] uses that k. (A long consensus
    /// holds most 6-mers: in every list it would only be filtered out.)
    fn add(&mut self, fi: usize, cons: &[u8]) {
        let lb = cons.len() as f64;
        let reach = |lo: f64, hi: f64| lb * 1.3 >= lo && lb / 1.3 < hi;
        if reach(0.0, 64.0) {
            for x in circ_kmers(cons, 6) {
                self.p6[x as usize].push(fi as u32);
            }
        }
        if reach(64.0, 512.0) {
            for x in circ_kmers(cons, 8) {
                self.p8[x as usize].push(fi as u32);
            }
        }
        if reach(512.0, f64::INFINITY) {
            for x in circ_kmers(cons, 10) {
                self.p10.entry(x).or_default().push(fi as u32);
            }
        }
    }

    /// Families sharing enough k-mers with either strand of the consensus
    /// `c` (`rc` its reverse complement), within the length ratio
    /// [`cluster`] allows, most shared first, each on the strand sharing
    /// more. The floor is half the k-mers two consensuses 70% alike share,
    /// but no more than twice those two random ones share.
    fn candidates(&mut self, c: &[u8], rc: &[u8], fams: &[Family]) -> Vec<(usize, bool)> {
        let la = c.len();
        let k = index_k(la);
        let (mut counts, mut touched) = (std::mem::take(&mut self.counts), std::mem::take(&mut self.touched));
        if counts.len() < fams.len() {
            counts.resize(fams.len(), 0);
        }
        let mut out: Vec<(u32, usize, bool)> = Vec::new();
        for (fwd, strand) in [(true, c), (false, rc)] {
            for x in circ_kmers(strand, k) {
                let Some(v) = self.list(k, x) else { continue };
                if v.len() > MAX_POST {
                    continue;
                }
                for &fi in v {
                    let n = &mut counts[fi as usize];
                    if *n == 0 {
                        touched.push(fi);
                    }
                    *n += 1;
                }
            }
            for &fi in &touched {
                let n = std::mem::take(&mut counts[fi as usize]);
                let lb = fams[fi as usize].consensus.len();
                let (lo, hi) = (la.min(lb) as f64, la.max(lb) as f64);
                if hi / lo.max(1.0) > 1.3 {
                    continue;
                }
                let expect = 0.7f64.powi(k as i32) * lo;
                let random = la as f64 * lb as f64 / 4f64.powi(k as i32);
                let thr = ((0.5 * expect).floor()).min((2.0 * random + 1.0).ceil()).max(1.0);
                if n as f64 >= thr {
                    out.push((n, fi as usize, fwd));
                }
            }
            touched.clear();
        }
        (self.counts, self.touched) = (counts, touched);
        // most shared k-mers first (ties to the older family, then the
        // forward strand); each family once
        out.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)).then(b.2.cmp(&a.2)));
        let mut seen = std::collections::HashSet::new();
        out.into_iter().filter(|x| seen.insert(x.1)).take(MAX_CANDIDATES).map(|x| (x.1, x.2)).collect()
    }
}

/// Puts the arrays `idx` (largest first) into the families `fams` by
/// [`cluster`]'s rule, founding new ones as needed; candidates from a
/// `KmerIndex`.
fn assign_indexed(arrays: &mut [Array], idx: &[usize], fams: &mut Vec<Family>, min_identity: f64) {
    let mut order = idx.to_vec();
    order.sort_by(|&a, &b| {
        arrays[b]
            .len()
            .cmp(&arrays[a].len())
            .then(arrays[a].seq.cmp(&arrays[b].seq))
            .then(arrays[a].start.cmp(&arrays[b].start))
    });
    let mut index = KmerIndex::new();
    for (fi, f) in fams.iter().enumerate() {
        index.add(fi, &f.consensus);
    }
    let (mut t_cand, mut n_cand) = (std::time::Duration::ZERO, 0usize);
    for &ai in &order {
        let c = arrays[ai].consensus.clone();
        let rc = revcomp(&c);
        let la = c.len() as f64;
        let t0 = std::time::Instant::now();
        let cands = index.candidates(&c, &rc, fams);
        t_cand += t0.elapsed();
        n_cand += cands.len();
        // both strands: the k-mer counts pick the strand wrongly now and
        // then for consensuses near the identity floor
        let best: Option<(usize, f64, bool, usize)> = cands
            .par_iter()
            .filter_map(|&(fi, _)| {
                let f = &fams[fi];
                let lb = f.consensus.len() as f64;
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
                index.add(fams.len(), &canon);
                fams.push(Family { consensus: canon, members: vec![ai], total_bp: 0, n_seqs: 0 });
            }
        }
    }
    if std::env::var_os("MMSAT_TIMING").is_some() {
        eprintln!("families: k-mer candidates {:.2}s ({n_cand} aligned)", t_cand.as_secs_f64());
    }
}

/// Families of all arrays: satellite arrays by [`cluster`]; diverged
/// arrays then join those families or found new ones by the same rule, the
/// candidates picked by shared k-mers (`KmerIndex`); short-period
/// arrays by their canonical unit (least rotation over both strands, exact),
/// so (CA)n and (TG)n share one family. Families are numbered by total
/// length, largest first, and `members` index `arrays`.
pub fn cluster_all(arrays: &mut [Array], min_identity: f64) -> Vec<Family> {
    let sat_idx: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].detector == Detector::Satellite).collect();
    let div_idx: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].detector == Detector::Diverged).collect();
    let short_idx: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].detector == Detector::Short).collect();
    // satellite families on a compact copy, then mapped back
    let mut sat: Vec<Array> = sat_idx.iter().map(|&i| arrays[i].clone()).collect();
    let timing = std::env::var_os("MMSAT_TIMING").is_some();
    let t0 = std::time::Instant::now();
    let mut fams = cluster(&mut sat, min_identity);
    if timing {
        eprintln!("families: {} satellite arrays into {} families in {:.2}s", sat.len(), fams.len(), t0.elapsed().as_secs_f64());
    }
    let t1 = std::time::Instant::now();
    for (k, a) in sat.into_iter().enumerate() {
        arrays[sat_idx[k]] = a;
    }
    for f in fams.iter_mut() {
        for m in f.members.iter_mut() {
            *m = sat_idx[*m];
        }
    }
    let nf = fams.len();
    assign_indexed(arrays, &div_idx, &mut fams, min_identity);
    if timing {
        eprintln!("families: {} diverged arrays, {} new families in {:.2}s", div_idx.len(), fams.len() - nf, t1.elapsed().as_secs_f64());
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::period::PeriodEst;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn seq(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| (self.next() % 4) as u8).collect()
        }
        /// substitutions and 1-bp indels at rate `pct`%
        fn mutate(&mut self, s: &[u8], pct: u64) -> Vec<u8> {
            let mut out = Vec::new();
            for &b in s {
                match self.next() % 100 {
                    r if r < pct * 8 / 10 => out.push((self.next() % 4) as u8),
                    r if r < pct * 9 / 10 => {}
                    r if r < pct => out.extend([b, (self.next() % 4) as u8]),
                    _ => out.push(b),
                }
            }
            out
        }
    }

    fn array(i: usize, consensus: Vec<u8>) -> Array {
        let est = PeriodEst { top: consensus.len() as u32, fund: consensus.len() as u32, mult: 1, top_count: 0, n: 0 };
        Array {
            seq: 0,
            start: i * 100_000,
            end: i * 100_000 + 3 * consensus.len(),
            consensus,
            consensus_family: Vec::new(),
            hor_unit: None,
            period_est: est,
            copies: Vec::new(),
            summary: None,
            score: 0.0,
            family: usize::MAX,
            strand: true,
            hor: None,
            gc: 0.0,
            detector: Detector::Diverged,
            stats: None,
        }
    }

    /// Partition of array indices by family, comparable between runs.
    fn partition(arrays: &[Array]) -> Vec<Vec<usize>> {
        let mut by: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, a) in arrays.iter().enumerate() {
            by.entry(a.family).or_default().push(i);
        }
        let mut v: Vec<Vec<usize>> = by.into_values().collect();
        v.sort();
        v
    }

    /// Diverged arrays found through the k-mer index fall into the same
    /// families as the exhaustive search puts them in: five copies each of
    /// six units (40 bp to 2 kb, 8% mutated, rotated, either strand), and
    /// eight unrelated consensuses on their own.
    #[test]
    fn indexed_assignment_matches_exhaustive() {
        let mut r = Rng(0xfa_0001);
        let mut cons = Vec::new();
        let mut truth = Vec::new();
        for (u, len) in [40usize, 90, 171, 300, 1000, 2000].into_iter().enumerate() {
            let unit = r.seq(len);
            for _ in 0..5 {
                let mut c = r.mutate(&unit, 8);
                let rot = (r.next() % c.len() as u64) as usize;
                c.rotate_left(rot);
                if r.next() % 2 == 1 {
                    c = revcomp(&c);
                }
                cons.push(c);
                truth.push(u);
            }
        }
        for (u, len) in [40usize, 60, 90, 150, 171, 300, 700, 1500].into_iter().enumerate() {
            cons.push(r.seq(len));
            truth.push(100 + u);
        }
        let mut exh: Vec<Array> = cons.iter().enumerate().map(|(i, c)| array(i, c.clone())).collect();
        let fams = cluster(&mut exh, 0.7);
        let mut idx: Vec<Array> = cons.iter().enumerate().map(|(i, c)| array(i, c.clone())).collect();
        let all: Vec<usize> = (0..idx.len()).collect();
        let mut ifams = Vec::new();
        assign_indexed(&mut idx, &all, &mut ifams, 0.7);
        assert_eq!(fams.len(), 6 + 8);
        assert_eq!(partition(&exh), partition(&idx));
        // and the partition is the planted one
        let mut want: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, &u) in truth.iter().enumerate() {
            want.entry(u).or_default().push(i);
        }
        let mut want: Vec<Vec<usize>> = want.into_values().collect();
        want.sort();
        assert_eq!(partition(&idx), want);
        // members' family consensuses share one orientation and phase
        for f in &ifams {
            for &m in &f.members {
                let (cost, _) = circular(&idx[m].consensus_family, &f.consensus);
                assert!(cost as f64 <= 0.3 * f.consensus.len() as f64);
            }
        }
    }
}
