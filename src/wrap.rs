//! Wraparound dynamic programming (Fischetti et al. 1993): align a text to
//! an unbounded tandem repetition of a consensus, with unit costs and a free
//! phase at the start, and cut the text into copies of the consensus.
//!
//! Row 0 of each column is row m of the same column (a copy has just ended).
//! That makes each column cyclic; it is solved in two passes, the second
//! only propagating deletions down from the new row 0 (a whole-cycle
//! deletion never helps, so two passes are exact). Instead of a traceback
//! matrix, each cell carries a link to the last copy boundary on its path;
//! boundaries are kept in an arena (one per column), so memory is O(n + m).

use rayon::prelude::*;

/// One copy of the consensus in the text: `start..end` (relative to the text
/// given) and its edit cost.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WCopy {
    /// Start in the text given.
    pub start: u32,
    /// End (exclusive).
    pub end: u32,
    /// Edit distance to the consensus.
    pub cost: u32,
}

impl WCopy {
    /// Length in bp.
    pub fn len(&self) -> u32 {
        self.end - self.start
    }
    /// True for a zero-length copy.
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }
}

const NONE: u32 = u32::MAX;

struct Node {
    end: u32,
    cost: u32,
    prev: u32,
}

/// Decomposes `text` into consecutive copies of `cons`. The first and last
/// copies may be partial. Codes above 3 never match.
pub fn decompose(text: &[u8], cons: &[u8]) -> Vec<WCopy> {
    decompose_bp(text, cons)
}

/// One Myers/Hyyrö column step over `w` words with top-row horizontal
/// delta `hin`; returns the horizontal delta out of the last row.
#[inline(always)]
fn step(pv: &mut [u64], mv: &mut [u64], eq: &[u64], hin: i32, high: u64) -> i32 {
    let w = pv.len();
    let mut h = hin;
    for b in 0..w {
        let e = eq[b];
        let (p, mm) = (pv[b], mv[b]);
        let xv = e | mm;
        let eh = if h < 0 { e | 1 } else { e };
        let xh = ((eh & p).wrapping_add(p) ^ p) | eh;
        let mut ph = mm | !(xh | p);
        let mut mh = p & xh;
        let top = if b + 1 == w { high } else { 1u64 << 63 };
        let hout = if ph & top != 0 {
            1
        } else if mh & top != 0 {
            -1
        } else {
            0
        };
        ph <<= 1;
        mh <<= 1;
        if h > 0 {
            ph |= 1;
        } else if h < 0 {
            mh |= 1;
        }
        pv[b] = mh | !(xv | ph);
        mv[b] = ph & xv;
        h = hout;
    }
    h
}

/// Sum of vertical deltas over rows 1..=i of a column.
#[inline]
fn prefix(pv: &[u64], mv: &[u64], i: usize) -> i64 {
    let (full, rem) = (i / 64, i % 64);
    let mut s = 0i64;
    for b in 0..full {
        s += pv[b].count_ones() as i64 - mv[b].count_ones() as i64;
    }
    if rem > 0 {
        let mask = (1u64 << rem) - 1;
        s += (pv[full] & mask).count_ones() as i64 - (mv[full] & mask).count_ones() as i64;
    }
    s
}

/// Vertical delta at row i (1-based) of a column.
#[inline]
fn dv(pv: &[u64], mv: &[u64], i: usize) -> i64 {
    let (b, bit) = ((i - 1) / 64, (i - 1) % 64);
    ((pv[b] >> bit) & 1) as i64 - ((mv[b] >> bit) & 1) as i64
}

/// Columns between stored checkpoints in [`decompose_bp`].
const CHECK: usize = 512;

/// Bit-parallel wraparound decomposition, any consensus length.
///
/// Columns hold vertical deltas below row 0, whose value is the row-m
/// score `R[j]`. Each column is stepped with the top delta set to +1 (an upper
/// bound on `R[j] − R[j−1]`), which already gives `R[j]` exactly; if the true
/// delta differs the column is stepped again from the previous one with it.
/// Only every 512th column is stored: the traceback recomputes a
/// segment at a time from its checkpoint (one step per column, the top
/// deltas now known from R), and recovers cell values from R and prefix
/// popcounts. Memory is O((n/CHECK + CHECK)·⌈m/64⌉ + n) words.
pub fn decompose_bp(text: &[u8], cons: &[u8]) -> Vec<WCopy> {
    let (n, m) = (text.len(), cons.len());
    if n == 0 || m == 0 {
        return Vec::new();
    }
    assert!(n < u32::MAX as usize - 1);
    let w = m.div_ceil(64);
    let high = 1u64 << ((m - 1) % 64);
    let mut peq = vec![0u64; 5 * w]; // row 4 (N) stays empty
    for (i, &c) in cons.iter().enumerate() {
        if c < 4 {
            peq[c as usize * w + i / 64] |= 1u64 << (i % 64);
        }
    }
    let eq_of = |j: usize| -> &[u64] {
        let c = text[j - 1].min(4) as usize;
        &peq[c * w..(c + 1) * w]
    };
    // forward: R and checkpoints (free phase: column 0 is all zeros)
    let nchk = n / CHECK + 1;
    let mut chk_p = vec![0u64; nchk * w];
    let mut chk_m = vec![0u64; nchk * w];
    let mut r = vec![0i64; n + 1];
    let (mut cp, mut cm) = (vec![0u64; w], vec![0u64; w]);
    let (mut tp, mut tm) = (vec![0u64; w], vec![0u64; w]);
    for j in 1..=n {
        let eq = eq_of(j);
        tp.copy_from_slice(&cp);
        tm.copy_from_slice(&cm);
        let h1 = step(&mut tp, &mut tm, eq, 1, high);
        if h1 != 1 {
            tp.copy_from_slice(&cp);
            tm.copy_from_slice(&cm);
            let h2 = step(&mut tp, &mut tm, eq, h1, high);
            debug_assert_eq!(h2, h1);
        }
        r[j] = r[j - 1] + h1 as i64;
        std::mem::swap(&mut cp, &mut tp);
        std::mem::swap(&mut cm, &mut tm);
        if j % CHECK == 0 {
            let c = j / CHECK;
            chk_p[c * w..(c + 1) * w].copy_from_slice(&cp);
            chk_m[c * w..(c + 1) * w].copy_from_slice(&cm);
        }
    }
    // best final row (row 0 wins ties: a completed copy); cp/cm = column n
    let (mut bi, mut bv) = (0usize, r[n]);
    let mut acc = r[n];
    for i in 1..=m {
        acc += dv(&cp, &cm, i);
        if acc < bv {
            bv = acc;
            bi = i;
        }
    }
    // segment buffer: columns seg*CHECK ..= seg*CHECK + CHECK
    let mut bp_ = vec![0u64; (CHECK + 1) * w];
    let mut bm_ = vec![0u64; (CHECK + 1) * w];
    let mut seg = usize::MAX;
    let load = |sg: usize, bp_: &mut [u64], bm_: &mut [u64]| {
        let a = sg * CHECK;
        let b = (a + CHECK).min(n);
        bp_[..w].copy_from_slice(&chk_p[sg * w..(sg + 1) * w]);
        bm_[..w].copy_from_slice(&chk_m[sg * w..(sg + 1) * w]);
        for j in a + 1..=b {
            let k = j - a;
            let (prev, cur) = bp_.split_at_mut(k * w);
            let (prevm, curm) = bm_.split_at_mut(k * w);
            cur[..w].copy_from_slice(&prev[(k - 1) * w..]);
            curm[..w].copy_from_slice(&prevm[(k - 1) * w..]);
            let hin = (r[j] - r[j - 1]) as i32;
            let h = step(&mut cur[..w], &mut curm[..w], eq_of(j), hin, high);
            debug_assert_eq!(h, hin);
        }
    };
    let (mut i, mut j, mut v) = (bi, n, bv);
    let mut bounds: Vec<usize> = Vec::new();
    while j > 0 {
        if i == 0 {
            bounds.push(j);
            i = m;
            continue;
        }
        let sg = (j - 1) / CHECK;
        if sg != seg {
            load(sg, &mut bp_, &mut bm_);
            seg = sg;
        }
        let k = j - sg * CHECK; // column j at buffer index k, j-1 at k-1
        let (cp_, cm_) = (&bp_[k * w..(k + 1) * w], &bm_[k * w..(k + 1) * w]);
        let (lp, lm) = (&bp_[(k - 1) * w..k * w], &bm_[(k - 1) * w..k * w]);
        let left = r[j - 1] + prefix(lp, lm, i);
        let diag = if i == 1 { r[j - 1] } else { left - dv(lp, lm, i) };
        let t = text[j - 1];
        let mis = (t != cons[i - 1] || t > 3) as i64;
        if diag + mis == v {
            i -= 1;
            j -= 1;
            v = diag;
        } else {
            let up = v - dv(cp_, cm_, i);
            if up + 1 == v {
                i -= 1;
                v = up;
            } else {
                debug_assert_eq!(left + 1, v);
                j -= 1;
                v = left;
            }
        }
    }
    bounds.reverse();
    let mut out = Vec::with_capacity(bounds.len() + 1);
    let mut prev = 0usize;
    for &b in &bounds {
        if b > prev {
            out.push(WCopy { start: prev as u32, end: b as u32, cost: (r[b] - r[prev]) as u32 });
        }
        prev = b;
    }
    if n > prev {
        out.push(WCopy { start: prev as u32, end: n as u32, cost: (bv - r[prev]) as u32 });
    }
    out
}

/// Scalar wraparound decomposition with copy-boundary links (O(n·m) time,
/// O(n + m) memory).
pub fn decompose_scalar(text: &[u8], cons: &[u8]) -> Vec<WCopy> {
    let (n, m) = (text.len(), cons.len());
    if n == 0 || m == 0 {
        return Vec::new();
    }
    assert!(n < u32::MAX as usize - 1);
    let mut pc = vec![0u32; m];
    let mut pl = vec![NONE; m];
    let mut cc = vec![0u32; m];
    let mut cl = vec![NONE; m];
    let (mut p0c, mut p0l) = (0u32, NONE);
    let mut nodes: Vec<Node> = Vec::with_capacity(n);
    for j in 1..=n {
        let c = text[j - 1];
        {
            let mut best = p0c + (c != cons[0] || c > 3) as u32;
            let mut link = p0l;
            let left = pc[0] + 1;
            if left < best {
                best = left;
                link = pl[0];
            }
            cc[0] = best;
            cl[0] = link;
        }
        for i in 1..m {
            let mut best = pc[i - 1] + (c != cons[i] || c > 3) as u32;
            let mut link = pl[i - 1];
            let up = cc[i - 1] + 1;
            if up < best {
                best = up;
                link = cl[i - 1];
            }
            let left = pc[i] + 1;
            if left < best {
                best = left;
                link = pl[i];
            }
            cc[i] = best;
            cl[i] = link;
        }
        let r0c = cc[m - 1];
        let r0l = nodes.len() as u32;
        nodes.push(Node { end: j as u32, cost: r0c, prev: cl[m - 1] });
        // second pass: deletions down from the new row 0
        let mut up = r0c + 1;
        let mut ul = r0l;
        for i in 0..m - 1 {
            if up < cc[i] {
                cc[i] = up;
                cl[i] = ul;
                up += 1;
                ul = cl[i];
            } else {
                break;
            }
        }
        std::mem::swap(&mut pc, &mut cc);
        std::mem::swap(&mut pl, &mut cl);
        p0c = r0c;
        p0l = r0l;
    }
    // best final state; a completed copy wins ties
    let (mut bc, mut bl) = (p0c, p0l);
    for i in 0..m {
        if pc[i] < bc {
            bc = pc[i];
            bl = pl[i];
        }
    }
    let mut out = Vec::new();
    let (mut end, mut endc, mut link) = (n as u32, bc, bl);
    loop {
        if link == NONE {
            if end > 0 {
                out.push(WCopy { start: 0, end, cost: endc });
            }
            break;
        }
        let nd = &nodes[link as usize];
        if end > nd.end {
            out.push(WCopy { start: nd.end, end, cost: endc - nd.cost });
        }
        end = nd.end;
        endc = nd.cost;
        link = nd.prev;
    }
    out.reverse();
    out
}

/// [`decompose`] in overlapping blocks on all threads, stitched at copy
/// boundaries both blocks agree on. Long texts only; short ones go straight
/// to [`decompose`].
pub fn decompose_par(text: &[u8], cons: &[u8]) -> Vec<WCopy> {
    let m = cons.len().max(1);
    // blocks only for parallelism (memory no longer grows with them); the
    // overlap lets both neighbours settle into the same phase
    let ov = 2_000usize.max(4 * m);
    let block = 200_000usize.max(10 * ov);
    let n = text.len();
    if n <= block + 2 * ov {
        return decompose(text, cons);
    }
    let starts: Vec<usize> = (0..n).step_by(block).collect();
    let parts: Vec<(usize, Vec<WCopy>)> = starts
        .par_iter()
        .map(|&s| {
            let e = (s + block).min(n);
            let a = s.saturating_sub(ov);
            let b = (e + ov).min(n);
            let mut cs = decompose(&text[a..b], cons);
            for c in cs.iter_mut() {
                c.start += a as u32;
                c.end += a as u32;
            }
            (s, cs)
        })
        .collect();
    let mut out: Vec<WCopy> = Vec::new();
    for (s, cs) in parts {
        if out.is_empty() {
            out = cs;
            continue;
        }
        if cs.is_empty() {
            continue;
        }
        // boundary in `out` nearest the block start
        let s = s as i64;
        let ia = out
            .iter()
            .enumerate()
            .min_by_key(|(_, c)| (c.end as i64 - s).abs())
            .map(|(i, _)| i)
            .unwrap_or(out.len() - 1);
        let xa = out[ia].end;
        out.truncate(ia + 1);
        // copy start in the new block nearest that boundary
        let jb = cs
            .iter()
            .enumerate()
            .min_by_key(|(_, c)| (c.start as i64 - xa as i64).abs())
            .map(|(i, _)| i)
            .unwrap_or(0);
        let mut rest: Vec<WCopy> = cs[jb..].iter().copied().filter(|c| c.end > xa).collect();
        if let Some(f) = rest.first_mut() {
            f.start = xa;
        }
        out.extend(rest);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::encode;

    #[test]
    fn exact_copies() {
        let cons = encode(b"ACGTTGCAAG");
        let text = encode(&b"ACGTTGCAAG".repeat(5));
        let cs = decompose(&text, &cons);
        assert_eq!(cs.len(), 5);
        assert!(cs.iter().all(|c| c.cost == 0 && c.len() == 10));
    }

    #[test]
    fn phase_offset_and_indels() {
        let cons = encode(b"ACGTTGCAAGTCCA");
        // starts mid-copy, one copy with an insertion, one with a deletion
        let mut t = b"GCAAGTCCA".to_vec();
        t.extend_from_slice(b"ACGTTGCAAGTCCA");
        t.extend_from_slice(b"ACGTTGTCAAGTCCA"); // +T
        t.extend_from_slice(b"ACGTGCAAGTCCA"); // -T
        t.extend_from_slice(b"ACGTTGCAAGTCCA");
        let text = encode(&t);
        let cs = decompose(&text, &cons);
        let total: u32 = cs.iter().map(|c| c.cost).sum();
        assert_eq!(total, 2, "{cs:?}");
        assert_eq!(cs.len(), 5);
        assert_eq!(cs[0].end, 9);
        assert_eq!(cs.last().unwrap().end as usize, text.len());
        // contiguous
        for w in cs.windows(2) {
            assert_eq!(w[0].end, w[1].start);
        }
    }

    fn total(cs: &[WCopy]) -> u32 {
        cs.iter().map(|c| c.cost).sum()
    }

    #[test]
    fn bit_parallel_matches_scalar() {
        let mut x = 11u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for &m in &[1usize, 2, 7, 63, 64, 65, 128, 178, 300, 1100] {
            for trial in 0..6 {
                let cons: Vec<u8> = (0..m).map(|_| (rnd() % 4) as u8).collect();
                let mut text = Vec::new();
                let target = 50 + (rnd() % 3000) as usize + 3 * m;
                // mostly copies with errors; some trials pure noise or with Ns
                while text.len() < target {
                    for &b in &cons {
                        let r = rnd() % 100;
                        if trial == 5 || r < 5 {
                            text.push((rnd() % 5) as u8);
                        } else if r < 7 {
                            continue;
                        } else if r < 9 {
                            text.push(b);
                            text.push((rnd() % 4) as u8);
                        } else {
                            text.push(b);
                        }
                    }
                }
                let a = decompose_scalar(&text, &cons);
                let b = decompose_bp(&text, &cons);
                assert_eq!(total(&a), total(&b), "m={m} trial={trial}");
                assert_eq!(b.first().unwrap().start, 0);
                assert_eq!(b.last().unwrap().end as usize, text.len());
                for w in b.windows(2) {
                    assert_eq!(w[0].end, w[1].start);
                }
            }
        }
    }

    #[test]
    fn blocks_agree_with_single_pass() {
        let mut x = 7u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let cons: Vec<u8> = (0..150).map(|_| (rnd() % 4) as u8).collect();
        let mut text = Vec::new();
        while text.len() < 700_000 {
            for &b in &cons {
                let r = rnd() % 100;
                if r < 3 {
                    text.push((rnd() % 4) as u8);
                } else if r < 4 {
                    continue;
                } else if r < 5 {
                    text.push(b);
                    text.push((rnd() % 4) as u8);
                } else {
                    text.push(b);
                }
            }
        }
        let a = decompose_scalar(&text, &cons);
        let b = decompose_par(&text, &cons);
        let ca: u32 = a.iter().map(|c| c.cost).sum();
        let cb: u32 = b.iter().map(|c| c.cost).sum();
        assert!((a.len() as i64 - b.len() as i64).abs() <= 2, "{} vs {}", a.len(), b.len());
        assert!((ca as f64 - cb as f64).abs() / (ca as f64) < 0.01, "{ca} vs {cb}");
        for w in b.windows(2) {
            assert_eq!(w[0].end, w[1].start);
        }
        assert_eq!(b.last().unwrap().end as usize, text.len());
    }
}
