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
pub fn global_ops(q: &[u8], r: &[u8]) -> Vec<Op> {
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
