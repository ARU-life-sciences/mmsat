//! Unit-cost alignments: global with traceback (for consensus voting) and
//! bit-parallel semi-global search (Myers 1999, Hyyrö's multi-word form).

/// One alignment column, as produced by [`global_ops`].
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Op {
    /// match or mismatch: consumes one base of each
    M,
    /// base in the query absent from the reference
    I,
    /// base in the reference absent from the query
    D,
}

/// Global unit-cost alignment of `q` to `r`; returns the operations
/// (query → reference). Codes above 3 never match.
///
/// Computed in a band of half-width k around the diagonal, doubled until
/// the distance found is at most k. The result is the full DP's: a cell
/// whose value is at most the distance d has all its optimal paths within
/// d of the diagonal (each step off it costs 1), so every cell on the
/// traceback, and every move that could tie there, has its exact value,
/// while a cell outside the band could only offer d + 2 or more.
pub fn global_ops(q: &[u8], r: &[u8]) -> Vec<Op> {
    let (n, m) = (q.len(), r.len());
    let mut k = (2 * n.abs_diff(m)).max(m / 8).max(8);
    while 2 * k < m.max(n) {
        if let Some(ops) = banded_ops(q, r, k) {
            return ops;
        }
        k *= 2;
    }
    full_ops(q, r)
}

/// [`global_ops`] in the band |i − j| <= k; None when the distance
/// exceeds k (k >= |n − m|).
fn banded_ops(q: &[u8], r: &[u8], k: usize) -> Option<Vec<Op>> {
    const INF: u32 = u32::MAX / 2;
    let (n, m) = (q.len(), r.len());
    debug_assert!(k >= n.abs_diff(m));
    let w = m + 1;
    let mut tb = vec![0u8; (n + 1) * w];
    let mut prev = vec![INF; w];
    let mut cur = vec![INF; w];
    for (j, v) in prev.iter_mut().enumerate().take(k.min(m) + 1) {
        *v = j as u32;
    }
    for t in tb.iter_mut().take(k.min(m) + 1).skip(1) {
        *t = 2;
    }
    for i in 1..=n {
        let lo = i.saturating_sub(k);
        let hi = (i + k).min(m);
        let row = &mut tb[i * w..(i + 1) * w];
        let j0 = if lo == 0 {
            cur[0] = i as u32;
            row[0] = 1;
            1
        } else {
            cur[lo - 1] = INF;
            lo
        };
        let qc = q[i - 1];
        for j in j0..=hi {
            let diag = prev[j - 1] + (qc != r[j - 1] || qc > 3) as u32;
            let up = prev[j] + 1;
            let left = cur[j - 1] + 1;
            let (mut b, mut t) = (diag, 0u8);
            if up < b {
                b = up;
                t = 1;
            }
            if left < b {
                b = left;
                t = 2;
            }
            cur[j] = b;
            row[j] = t;
        }
        // the next row reads one cell past this band
        if hi < m {
            cur[hi + 1] = INF;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    if prev[m] as usize > k {
        return None;
    }
    Some(traceback(&tb, n, m))
}

/// [`global_ops`] over the whole matrix.
fn full_ops(q: &[u8], r: &[u8]) -> Vec<Op> {
    let (n, m) = (q.len(), r.len());
    let w = m + 1;
    let mut tb = vec![0u8; (n + 1) * w];
    let mut prev: Vec<u32> = (0..=m as u32).collect();
    let mut cur = vec![0u32; w];
    for t in tb.iter_mut().take(w).skip(1) {
        *t = 2;
    }
    for i in 1..=n {
        cur[0] = i as u32;
        tb[i * w] = 1;
        let qc = q[i - 1];
        let row = &mut tb[i * w..(i + 1) * w];
        for j in 1..=m {
            let diag = prev[j - 1] + (qc != r[j - 1] || qc > 3) as u32;
            let up = prev[j] + 1;
            let left = cur[j - 1] + 1;
            let (mut b, mut t) = (diag, 0u8);
            if up < b {
                b = up;
                t = 1;
            }
            if left < b {
                b = left;
                t = 2;
            }
            cur[j] = b;
            row[j] = t;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    traceback(&tb, n, m)
}

/// Operations from the pointer matrix of [`banded_ops`] or [`full_ops`].
fn traceback(tb: &[u8], n: usize, m: usize) -> Vec<Op> {
    let w = m + 1;
    let (mut i, mut j) = (n, m);
    let mut ops = Vec::with_capacity(n + m);
    while i > 0 || j > 0 {
        let t = if i == 0 {
            2
        } else if j == 0 {
            1
        } else {
            tb[i * w + j]
        };
        match t {
            0 => {
                ops.push(Op::M);
                i -= 1;
                j -= 1;
            }
            1 => {
                ops.push(Op::I);
                i -= 1;
            }
            _ => {
                ops.push(Op::D);
                j -= 1;
            }
        }
    }
    ops.reverse();
    ops
}

/// Unit-cost edit distance (two rows).
pub fn edit_distance(q: &[u8], r: &[u8]) -> u32 {
    let m = r.len();
    let mut prev: Vec<u32> = (0..=m as u32).collect();
    let mut cur = vec![0u32; m + 1];
    for (i, &qc) in q.iter().enumerate() {
        cur[0] = i as u32 + 1;
        for j in 1..=m {
            let diag = prev[j - 1] + (qc != r[j - 1] || qc > 3) as u32;
            cur[j] = diag.min(prev[j] + 1).min(cur[j - 1] + 1);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[m]
}

/// Best unit-cost alignment of all of `pat` to any substring of `text`:
/// (edit distance, end position in `text`, exclusive). Bit-parallel,
/// O(|text| · ⌈|pat|/64⌉). An empty pattern scores 0 at 0.
pub fn search(pat: &[u8], text: &[u8]) -> (u32, usize) {
    let m = pat.len();
    if m == 0 {
        return (0, 0);
    }
    let w = m.div_ceil(64);
    let mut peq = vec![0u64; 4 * w];
    for (i, &c) in pat.iter().enumerate() {
        if c < 4 {
            peq[c as usize * w + i / 64] |= 1u64 << (i % 64);
        }
    }
    let mut pv = vec![!0u64; w];
    let mut mv = vec![0u64; w];
    let high = 1u64 << ((m - 1) % 64);
    let mut score = m as i64;
    let mut best = (m as u32, 0usize);
    for (j, &c) in text.iter().enumerate() {
        let mut hin: i32 = 0;
        for b in 0..w {
            let eq = if c < 4 { peq[c as usize * w + b] } else { 0 };
            let (p, mm) = (pv[b], mv[b]);
            let xv = eq | mm;
            let eqh = if hin < 0 { eq | 1 } else { eq };
            let xh = ((eqh & p).wrapping_add(p) ^ p) | eqh;
            let mut ph = mm | !(xh | p);
            let mut mh = p & xh;
            let top = if b == w - 1 { high } else { 1u64 << 63 };
            let hout = if ph & top != 0 {
                1
            } else if mh & top != 0 {
                -1
            } else {
                0
            };
            ph <<= 1;
            mh <<= 1;
            if hin > 0 {
                ph |= 1;
            } else if hin < 0 {
                mh |= 1;
            }
            pv[b] = mh | !(xv | ph);
            mv[b] = ph & xv;
            hin = hout;
        }
        score += hin as i64;
        if (score as u32) < best.0 {
            best = (score as u32, j + 1);
        }
    }
    best
}

/// [`search`] when only costs up to `k` matter: the same (cost, end) when
/// the best cost is at most k, otherwise some cost above k. Ukkonen's
/// cut-off on the blocks of 64 pattern rows: a cell above k only leads to
/// cells above k, and the last row within k moves down at most one a
/// column, so each column computes the blocks down to the one holding that
/// row. Rows below it stand in as rising by one a row (an overestimate:
/// cells within k come out exact, the rest above k).
pub fn search_within(pat: &[u8], text: &[u8], k: u32) -> (u32, usize) {
    let m = pat.len();
    let w = m.div_ceil(64);
    // the cut-off pays when the rows within k are under half the blocks
    // (EPYC 7713: 0.7x at 1 block; at 4 blocks 1.0-1.2x for k near 64,
    // 1.2-2.5x for k under 25; 1.2-8x from 7 blocks)
    if (w <= 2 * (k as usize / 64 + 1) && !cfg!(test)) || m == 0 {
        return search(pat, text);
    }
    let mut peq = vec![0u64; 4 * w];
    for (i, &c) in pat.iter().enumerate() {
        if c < 4 {
            peq[c as usize * w + i / 64] |= 1u64 << (i % 64);
        }
    }
    let rows = |b: usize| if b + 1 == w { m - 64 * b } else { 64 };
    let high = 1u64 << ((m - 1) % 64);
    let k = k as i64;
    let mut pv = vec![!0u64; w];
    let mut mv = vec![0u64; w];
    // the cost at each block's last row (column 0: the row's index)
    let mut score: Vec<i64> = (0..w).map(|b| (64 * b + rows(b)) as i64).collect();
    // the last block computed: the one holding row min(k, m)
    let mut y = ((k.min(m as i64).max(1) - 1) / 64) as usize;
    let mut best = (m as u32, 0usize);
    for (j, &c) in text.iter().enumerate() {
        // the last row within k may move into the next block
        if y + 1 < w && score[y] <= k {
            y += 1;
            pv[y] = !0;
            mv[y] = 0;
            score[y] = score[y - 1] + rows(y) as i64;
        }
        let mut hin: i32 = 0;
        for b in 0..=y {
            let eq = if c < 4 { peq[c as usize * w + b] } else { 0 };
            let (p, mm) = (pv[b], mv[b]);
            let xv = eq | mm;
            let eqh = if hin < 0 { eq | 1 } else { eq };
            let xh = ((eqh & p).wrapping_add(p) ^ p) | eqh;
            let mut ph = mm | !(xh | p);
            let mut mh = p & xh;
            let top = if b == w - 1 { high } else { 1u64 << 63 };
            let hout = if ph & top != 0 {
                1
            } else if mh & top != 0 {
                -1
            } else {
                0
            };
            ph <<= 1;
            mh <<= 1;
            if hin > 0 {
                ph |= 1;
            } else if hin < 0 {
                mh |= 1;
            }
            pv[b] = mh | !(xv | ph);
            mv[b] = ph & xv;
            score[b] += hout as i64;
            hin = hout;
        }
        // drop the last block while all its rows are above k
        while y > 0 && score[y] - (rows(y) as i64 - 1) > k {
            y -= 1;
        }
        if y == w - 1 && score[y] < best.0 as i64 {
            best = (score[y] as u32, j + 1);
        }
    }
    best
}

/// The highest cost whose identity, 1 − cost / max(la, lb), is at least
/// `min_identity` (as that expression computes it), or None.
pub fn max_cost(la: usize, lb: usize, min_identity: f64) -> Option<u32> {
    let (l, top) = (la.max(lb) as f64, la.max(lb) as i64);
    let ok = |c: i64| 1.0 - c as f64 / l >= min_identity;
    // costs run from 0 to max(la, lb): start near the answer, inside that
    // range (NaN starts at 0), then step to it
    let mut k = (((1.0 - min_identity) * l).floor() as i64).clamp(-1, top);
    while k >= 0 && !ok(k) {
        k -= 1;
    }
    while k < top && ok(k + 1) {
        k += 1;
    }
    (k >= 0).then_some(k as u32)
}

/// [`circular`] when only costs up to `k` matter (as [`search_within`]):
/// the same result when the cost is at most k, otherwise a cost above k.
pub fn circular_within(a: &[u8], b: &[u8], k: u32) -> (u32, usize) {
    if b.is_empty() {
        return (a.len() as u32, 0);
    }
    let mut bb = Vec::with_capacity(2 * b.len() + a.len());
    while bb.len() < b.len() + a.len() + a.len() / 4 + 1 {
        bb.extend_from_slice(b);
    }
    let (cost, end) = search_within(a, &bb, k);
    let start = end.saturating_sub(a.len()) % b.len();
    (cost, start)
}

/// Edit distance of `a` to the best rotation of the circular sequence `b`,
/// and roughly where in `b` the alignment of `a[0]` starts.
pub fn circular(a: &[u8], b: &[u8]) -> (u32, usize) {
    if b.is_empty() {
        return (a.len() as u32, 0);
    }
    let mut bb = Vec::with_capacity(2 * b.len() + a.len());
    while bb.len() < b.len() + a.len() + a.len() / 4 + 1 {
        bb.extend_from_slice(b);
    }
    let (cost, end) = search(a, &bb);
    let start = end.saturating_sub(a.len()) % b.len();
    (cost, start)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::encode;

    fn xs(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    #[test]
    fn search_within_matches_search() {
        let mut x = 0x5eed_0a11u64;
        let (mut within, mut above) = (0, 0);
        for trial in 0..4000 {
            let m = 1 + (xs(&mut x) % 300) as usize;
            let unit: Vec<u8> = (0..m).map(|_| (xs(&mut x) % 4) as u8).collect();
            // a text holding a mutated copy of the pattern, or not
            let mut t: Vec<u8> = (0..xs(&mut x) % 200).map(|_| (xs(&mut x) % 5) as u8).collect();
            if trial % 3 != 0 {
                let rate = 1 + xs(&mut x) % 40;
                for &c in &unit {
                    match xs(&mut x) % (100 / rate).max(3) {
                        0 => {}
                        1 => t.extend([c, (xs(&mut x) % 4) as u8]),
                        2 => t.push((xs(&mut x) % 5) as u8),
                        _ => t.push(c),
                    }
                }
            }
            t.extend((0..xs(&mut x) % 200).map(|_| (xs(&mut x) % 5) as u8));
            let want = search(&unit, &t);
            for k in [0u32, 1, 5, 17, 40, 63, 64, 65, 100, 200, 400] {
                let got = search_within(&unit, &t, k);
                if want.0 <= k {
                    assert_eq!(got, want, "trial {trial}: m {m}, k {k}");
                    within += 1;
                } else {
                    assert!(got.0 > k, "trial {trial}: m {m}, k {k}: {got:?} vs {want:?}");
                    above += 1;
                }
            }
        }
        assert!(within > 5000 && above > 5000, "{within} within, {above} above");
        // texts shorter than the pattern: the best cost is in an early column
        for trial in 0..500 {
            let m = 60 + (xs(&mut x) % 300) as usize;
            let p: Vec<u8> = (0..m).map(|_| (xs(&mut x) % 4) as u8).collect();
            let t: Vec<u8> = (0..xs(&mut x) % 12).map(|_| (xs(&mut x) % 4) as u8).collect();
            let want = search(&p, &t);
            for k in [m as u32 - 20, m as u32, 2 * m as u32] {
                let got = search_within(&p, &t, k);
                assert!(if want.0 <= k { got == want } else { got.0 > k }, "short {trial}: m {m}, k {k}: {got:?} vs {want:?}");
            }
        }
    }

    #[test]
    fn max_cost_is_the_identity_threshold() {
        for la in [1usize, 7, 64, 171, 1000] {
            for lb in [1usize, 50, 171, 2000] {
                for mi in [f64::NEG_INFINITY, -1e300, -0.5, 0.0, 0.5, 0.7, 0.8, 0.85, 0.9, 1.0, 1.1, f64::INFINITY, f64::NAN] {
                    let l = la.max(lb) as f64;
                    // above max(la, lb) no alignment costs more
                    let want = (0..=la.max(lb) as u32).filter(|&c| 1.0 - c as f64 / l >= mi).max();
                    assert_eq!(max_cost(la, lb, mi), want, "la {la}, lb {lb}, mi {mi}");
                }
            }
        }
    }

    /// search against the cut-off by pattern length and k, for related
    /// (5% changed) and unrelated pairs (run with --ignored --nocapture).
    #[test]
    #[ignore]
    fn bench_search_within() {
        let mut x = 0x5eed_0b0bu64;
        for len in [64usize, 100, 128, 150, 192, 200, 256, 320, 400, 800, 1600] {
            for kf in [0.3f64, 0.1, 0.03] {
                for related in [true, false] {
                    let a: Vec<u8> = (0..len).map(|_| (xs(&mut x) % 4) as u8).collect();
                    let mut b: Vec<u8> = if related {
                        a.iter().map(|&c| if xs(&mut x) % 100 < 5 { (xs(&mut x) % 4) as u8 } else { c }).collect()
                    } else {
                        (0..len).map(|_| (xs(&mut x) % 4) as u8).collect()
                    };
                    b.rotate_left(len / 3);
                    let k = (kf * len as f64) as u32;
                    let reps = (20_000_000 / (len * len.div_ceil(64))).max(3);
                    let mut t = [0f64; 2];
                    for round in 0..2 {
                        let t0 = std::time::Instant::now();
                        for _ in 0..reps {
                            std::hint::black_box(circular(&a, &b));
                        }
                        let t1 = std::time::Instant::now();
                        for _ in 0..reps {
                            std::hint::black_box(circular_within(&a, &b, k));
                        }
                        if round == 1 {
                            t = [(t1 - t0).as_secs_f64() / reps as f64 * 1e6, t1.elapsed().as_secs_f64() / reps as f64 * 1e6];
                        }
                    }
                    let c = circular(&a, &b).0;
                    eprintln!("len\t{len}\tw\t{}\tk\t{k}\t{}\tcost\t{c}\tfull\t{:.2}\twithin\t{:.2}\tx\t{:.2}", len.div_ceil(64), if related { "related" } else { "unrelated" }, t[0], t[1], t[0] / t[1]);
                }
            }
        }
    }

    fn brute_search(p: &[u8], t: &[u8]) -> u32 {
        // semi-global DP: free start/end in t
        let m = p.len();
        let mut prev = vec![0u32; t.len() + 1];
        for i in 1..=m {
            let mut cur = vec![i as u32; t.len() + 1];
            for j in 1..=t.len() {
                let d = prev[j - 1] + (p[i - 1] != t[j - 1] || p[i - 1] > 3) as u32;
                cur[j] = d.min(prev[j] + 1).min(cur[j - 1] + 1);
            }
            prev = cur;
        }
        *prev.iter().min().unwrap()
    }

    #[test]
    fn search_matches_dp() {
        let mut s = 99u64;
        for &m in &[1usize, 5, 63, 64, 65, 130, 200] {
            for _ in 0..10 {
                let p: Vec<u8> = (0..m).map(|_| (xs(&mut s) % 4) as u8).collect();
                let tl = (xs(&mut s) % 300) as usize + 1;
                let mut t: Vec<u8> = (0..tl).map(|_| (xs(&mut s) % 4) as u8).collect();
                if xs(&mut s) % 2 == 0 && t.len() > m {
                    let at = (xs(&mut s) % (t.len() - m) as u64) as usize;
                    t[at..at + m].copy_from_slice(&p);
                    t[at + m / 2] = (t[at + m / 2] + 1) % 4;
                }
                assert_eq!(search(&p, &t).0, brute_search(&p, &t), "m={m}");
            }
        }
    }

    /// The banded alignment returns exactly the full DP's operations, at
    /// every divergence and length difference.
    #[test]
    fn banded_global_ops_match_full() {
        let mut seed = 0x9e37_79b9u64;
        for case in 0..3000 {
            let m = 1 + (xs(&mut seed) % 400) as usize;
            let r: Vec<u8> = (0..m).map(|_| (xs(&mut seed) % 4) as u8).collect();
            let rate = (case % 10) as u64 * 6; // 0 to 54% edits
            let mut q = Vec::new();
            for &b in &r {
                let x = xs(&mut seed) % 100;
                if x < rate / 2 {
                    q.push((xs(&mut seed) % 5) as u8); // N now and then
                } else if x < rate * 3 / 4 {
                } else if x < rate {
                    q.extend([b, (xs(&mut seed) % 4) as u8]);
                } else {
                    q.push(b);
                }
            }
            if case % 7 == 0 {
                q.extend((0..(xs(&mut seed) % 50)).map(|_| (xs(&mut seed) % 4) as u8));
            }
            if case % 3 == 1 && q.len() >= 10 {
                // a block deleted mid-way and made up at the end: the path
                // leaves the diagonal by the block's length while n ≈ m
                let l = 1 + (xs(&mut seed) as usize) % (q.len() / 3);
                let at = q.len() / 3;
                q.drain(at..at + l);
                q.extend((0..l).map(|_| (xs(&mut seed) % 4) as u8));
            }
            assert_eq!(global_ops(&q, &r), full_ops(&q, &r), "case {case}: n={} m={m}", q.len());
        }
    }

    #[test]
    fn global_ops_cost_matches_edit_distance() {
        let a = encode(b"ACGTACGTTTGACCA");
        let b = encode(b"ACGTCGTTTTGACA");
        let ops = global_ops(&a, &b);
        let (mut i, mut j, mut cost) = (0, 0, 0);
        for op in ops {
            match op {
                Op::M => {
                    cost += (a[i] != b[j]) as u32;
                    i += 1;
                    j += 1;
                }
                Op::I => {
                    cost += 1;
                    i += 1;
                }
                Op::D => {
                    cost += 1;
                    j += 1;
                }
            }
        }
        assert_eq!((i, j), (a.len(), b.len()));
        assert_eq!(cost, edit_distance(&a, &b));
    }

    #[test]
    fn circular_finds_rotation() {
        let b = encode(b"AACCGGTTACGTTGCAAGTC");
        let a = crate::seq::rotate(&b, 7);
        let (c, off) = circular(&a, &b);
        assert_eq!(c, 0);
        assert_eq!(off, 7);
    }
}
