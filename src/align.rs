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

/// The match masks of a pattern for the bit-parallel searches: for codes 0-3,
/// `w` words each whose bit i of word b is set where row 64·b + i + 1 of the
/// pattern holds that base; then `w` zero words, for codes above 3 (N
/// matches nothing).
fn peq_table(pat: &[u8], w: usize) -> Vec<u64> {
    let mut peq = vec![0u64; 5 * w];
    for (i, &c) in pat.iter().enumerate() {
        if c < 4 {
            peq[c as usize * w + i / 64] |= 1u64 << (i % 64);
        }
    }
    peq
}

/// One Myers/Hyyrö step of a block of 64 pattern rows to the next column,
/// without branches: `pv` and `mv` hold the block's vertical deltas (+1, −1),
/// `eq` its match mask for the column's text base, and the horizontal delta
/// into its top row comes as two bits (`hp` for +1, `hm` for −1, at most one
/// set). Returns the delta out of the row of bit `top` the same way.
#[inline(always)]
fn block_step(pv: &mut u64, mv: &mut u64, eq: u64, hp: u64, hm: u64, top: u32) -> (u64, u64) {
    let (p, m) = (*pv, *mv);
    let xv = eq | m;
    let eqh = eq | hm;
    let xh = ((eqh & p).wrapping_add(p) ^ p) | eqh;
    let ph = m | !(xh | p);
    let mh = p & xh;
    let out = ((ph >> top) & 1, (mh >> top) & 1);
    let ph = (ph << 1) | hp;
    let mh = (mh << 1) | hm;
    *pv = mh | !(xv | ph);
    *mv = ph & xv;
    out
}

/// A block's vertical deltas, +1 and −1, as [`block_step`] keeps them.
type Vd = (u64, u64);

/// The sum of the vertical deltas over the first `rows` rows of a block:
/// the cost at its last row less the cost above it.
#[inline]
fn vd_sum(s: Vd, rows: usize) -> i64 {
    let mask = if rows >= 64 { !0 } else { (1u64 << rows) - 1 };
    (s.0 & mask).count_ones() as i64 - (s.1 & mask).count_ones() as i64
}

/// Two text columns at once, the second a block behind the first, so that
/// neither waits on the other's chain of deltas down the blocks (y >= 1):
/// column A (match masks `ea`) on blocks 0..=y from the states in `st`, and
/// column B (`eb`) on blocks 0..y from A's. B's states go to `st[..y]`, and
/// A's to `sa[..=y]` when KEEP. Returns A's delta out of block y (out of the
/// row of bit `top_y`), B's out of block y − 1, and A's state of block y.
#[inline(always)]
fn two_columns<const KEEP: bool>(st: &mut [Vd], sa: &mut [Vd], ea: &[u64], eb: &[u64], y: usize, top_y: u32) -> ((u64, u64), (u64, u64), Vd) {
    let (st, ea, eb) = (&mut st[..=y], &ea[..=y], &eb[..y]);
    let sa = if KEEP { &mut sa[..=y] } else { &mut sa[..0] };
    let mut a = st[0];
    let mut ha = block_step(&mut a.0, &mut a.1, ea[0], 0, 0, 63);
    if KEEP {
        sa[0] = a;
    }
    let mut hb = (0u64, 0u64);
    for b in 1..y {
        let mut a2 = st[b];
        ha = block_step(&mut a2.0, &mut a2.1, ea[b], ha.0, ha.1, 63);
        if KEEP {
            sa[b] = a2;
        }
        hb = block_step(&mut a.0, &mut a.1, eb[b - 1], hb.0, hb.1, 63);
        st[b - 1] = a;
        a = a2;
    }
    let mut a2 = st[y];
    ha = block_step(&mut a2.0, &mut a2.1, ea[y], ha.0, ha.1, top_y);
    if KEEP {
        sa[y] = a2;
    }
    hb = block_step(&mut a.0, &mut a.1, eb[y - 1], hb.0, hb.1, 63);
    st[y - 1] = a;
    (ha, hb, a2)
}

/// Best unit-cost alignment of all of `pat` to any substring of `text`:
/// (edit distance, end position in `text`, exclusive). Bit-parallel,
/// O(|text| · ⌈|pat|/64⌉), two columns at a time (`two_columns`). An empty
/// pattern scores 0 at 0.
pub fn search(pat: &[u8], text: &[u8]) -> (u32, usize) {
    let m = pat.len();
    if m == 0 {
        return (0, 0);
    }
    let w = m.div_ceil(64);
    let peq = peq_table(pat, w);
    let last = ((m - 1) % 64) as u32;
    let mut score = m as i64;
    let mut best = (m as u32, 0usize);
    if w == 1 {
        let (mut pv, mut mv) = (!0u64, 0u64);
        for (j, &c) in text.iter().enumerate() {
            let (hp, hm) = block_step(&mut pv, &mut mv, peq[c.min(4) as usize], 0, 0, last);
            score += hp as i64 - hm as i64;
            if (score as u32) < best.0 {
                best = (score as u32, j + 1);
            }
        }
        return best;
    }
    let row = |c: u8| &peq[c.min(4) as usize * w..][..w];
    let mut st: Vec<Vd> = vec![(!0, 0); w];
    let mut j = 0;
    while j < text.len() {
        let ea = row(text[j]);
        let mut hs = [(0u64, 0u64); 2];
        let cols = if j + 1 < text.len() {
            let eb = row(text[j + 1]);
            let (ha, hb, mut a) = two_columns::<false>(&mut st, &mut [], ea, eb, w - 1, last);
            hs[0] = ha;
            hs[1] = block_step(&mut a.0, &mut a.1, eb[w - 1], hb.0, hb.1, last);
            st[w - 1] = a;
            2
        } else {
            let mut h = (0u64, 0u64);
            for (s, &e) in st[..w - 1].iter_mut().zip(&ea[..w - 1]) {
                h = block_step(&mut s.0, &mut s.1, e, h.0, h.1, 63);
            }
            let s = &mut st[w - 1];
            hs[0] = block_step(&mut s.0, &mut s.1, ea[w - 1], h.0, h.1, last);
            1
        };
        for (i, h) in hs[..cols].iter().enumerate() {
            score += h.0 as i64 - h.1 as i64;
            if (score as u32) < best.0 {
                best = (score as u32, j + i + 1);
            }
        }
        j += cols;
    }
    best
}

/// [`search`] when only costs up to `k` matter: the same (cost, end) when
/// the best cost is at most k, otherwise some cost above k. Ukkonen's
/// cut-off on the blocks of 64 pattern rows: a cell above k only leads to
/// cells above k, and the last row within k moves down at most one a
/// column, so each column computes the blocks down to the one holding that
/// row. Rows below it stand in as rising by one a row (an overestimate:
/// cells within k come out exact, the rest above k). The search stops once
/// the last row is out of reach within k for the rest of the text. Columns
/// go two at a time (`two_columns`); the second gets the blocks the first
/// leaves it once the first's last block is known, so each column computes
/// what it would alone.
pub fn search_within(pat: &[u8], text: &[u8], k: u32) -> (u32, usize) {
    let m = pat.len();
    let w = m.div_ceil(64);
    // the cut-off pays when the rows within k are under half the blocks
    // (EPYC 7713: 0.7x at 1 block; at 4 blocks 1.0-1.2x for k near 64,
    // 1.2-2.5x for k under 25; 1.2-8x from 7 blocks)
    if (w <= 2 * (k as usize / 64 + 1) && !cfg!(test)) || m == 0 {
        return search(pat, text);
    }
    let peq = peq_table(pat, w);
    let row = |c: u8| &peq[c.min(4) as usize * w..][..w];
    let rows = |b: usize| if b + 1 == w { m - 64 * b } else { 64 };
    let top = |b: usize| if b + 1 == w { ((m - 1) % 64) as u32 } else { 63 };
    let (k, n) = (k as i64, text.len());
    // the blocks' states at the last column computed, and the first of two
    // columns' (for its drops)
    let mut st: Vec<Vd> = vec![(!0, 0); w];
    let mut sa: Vec<Vd> = vec![(0, 0); w];
    // the last block computed, the one holding row min(k, m) at first, and
    // the cost at its last row (column 0: the row's index); the blocks above
    // it are not kept, as one is worked out again when the last block drops
    let mut y = ((k.min(m as i64).max(1) - 1) / 64) as usize;
    let mut sy = (64 * y + rows(y)) as i64;
    let mut best = (m as u32, 0usize);
    let mut j = 0;
    while j < n {
        // the last row within k may move into the next block
        if y + 1 < w && sy <= k {
            y += 1;
            st[y] = (!0, 0);
            sy += rows(y) as i64;
        }
        let ea = row(text[j]);
        if j + 1 == n || y == 0 {
            // one column: full blocks first; the pattern's last block ends
            // at its last row
            let full = if y + 1 == w { y } else { y + 1 };
            let mut h = (0u64, 0u64);
            for (s, &e) in st[..full].iter_mut().zip(&ea[..full]) {
                h = block_step(&mut s.0, &mut s.1, e, h.0, h.1, 63);
            }
            if full == y {
                let s = &mut st[y];
                h = block_step(&mut s.0, &mut s.1, ea[y], h.0, h.1, top(y));
            }
            sy += h.0 as i64 - h.1 as i64;
            // drop the last block while all its rows are above k; the cost
            // at the last row of the block above is this one's less its
            // rows' deltas
            while y > 0 && sy - (rows(y) as i64 - 1) > k {
                sy -= vd_sum(st[y], rows(y));
                y -= 1;
            }
            if y == w - 1 && sy < best.0 as i64 {
                best = (sy as u32, j + 1);
            }
            // stop once the last row cannot come within k: rows within k
            // end by the last of block y, and move down at most one a
            // column (costs never fall along a diagonal), so the columns
            // left cannot take them to the last row; their costs there are
            // above k
            if y + 1 < w && 64 * (y + 1) + (n - 1 - j) < m {
                break;
            }
            j += 1;
            continue;
        }
        // columns j (A) and j + 1 (B): B gets blocks 0..y0 from A's states
        let (eb, y0) = (row(text[j + 1]), y);
        let (ha, mut hb, mut a) = two_columns::<true>(&mut st, &mut sa, ea, eb, y0, top(y0));
        sy += ha.0 as i64 - ha.1 as i64;
        while y > 0 && sy - (rows(y) as i64 - 1) > k {
            sy -= vd_sum(sa[y], rows(y));
            y -= 1;
        }
        if y == w - 1 && sy < best.0 as i64 {
            best = (sy as u32, j + 1);
        }
        if y + 1 < w && 64 * (y + 1) + (n - 1 - j) < m {
            break;
        }
        // column j + 1: its advance, then the blocks B is still missing
        let adv = y + 1 < w && sy <= k;
        if adv {
            y += 1;
            sy += rows(y) as i64;
        }
        if y > y0 {
            // block y0 from A's state, then the next afresh
            hb = block_step(&mut a.0, &mut a.1, eb[y0], hb.0, hb.1, top(y0));
            st[y0] = a;
            let mut f = (!0u64, 0u64);
            hb = block_step(&mut f.0, &mut f.1, eb[y], hb.0, hb.1, top(y));
            st[y] = f;
            sy += hb.0 as i64 - hb.1 as i64;
        } else if y == y0 {
            // block y0, from A's state, or afresh after one drop
            let mut s = if adv { (!0u64, 0u64) } else { a };
            hb = block_step(&mut s.0, &mut s.1, eb[y0], hb.0, hb.1, top(y0));
            st[y0] = s;
            sy += hb.0 as i64 - hb.1 as i64;
        } else if y + 1 == y0 && !adv {
            // B's last block is the last block
            sy += hb.0 as i64 - hb.1 as i64;
        } else {
            // two drops or more: the cost at the last row above block y in
            // column j + 1 from B's states (blocks above y0 are full ones)
            let above: i64 = st[..y].iter().map(|&s| vd_sum(s, 64)).sum();
            if adv {
                // block y afresh, the delta into it that cost less column
                // j's (the cost before the advance)
                let h = above - (sy - rows(y) as i64);
                let mut f = (!0u64, 0u64);
                let hh = block_step(&mut f.0, &mut f.1, eb[y], (h > 0) as u64, (h < 0) as u64, top(y));
                st[y] = f;
                sy += hh.0 as i64 - hh.1 as i64;
            } else {
                sy = above + vd_sum(st[y], 64);
            }
        }
        while y > 0 && sy - (rows(y) as i64 - 1) > k {
            sy -= vd_sum(st[y], rows(y));
            y -= 1;
        }
        if y == w - 1 && sy < best.0 as i64 {
            best = (sy as u32, j + 2);
        }
        if y + 1 < w && 64 * (y + 1) + (n - 2 - j) < m {
            break;
        }
        j += 2;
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
    // [`circular`]'s text, cut where no first best end within k can lie:
    // an alignment of cost c <= k spans at most |a| + c of the text, and
    // one starting past the first copy of `b` repeats one a copy earlier
    // (ending earlier), so the first best end is by |b| + |a| + k. Each
    // column depends only on the text before it, so the columns kept come
    // out as before.
    bb.truncate(b.len() + a.len() + k as usize);
    let (cost, end) = search_within(a, &bb, k);
    let start = end.saturating_sub(a.len()) % b.len();
    (cost, start)
}

/// [`circular_within`] of `a` and of its reverse complement `arc` (as long)
/// on the circular `b` at once, as two lanes of one search
/// ([`search_within2`]); None where that does not run (patterns of a few
/// blocks against a high k, which [`search_within`] leaves to [`search`];
/// other targets than x86-64; an empty `b`).
pub fn circular_within2(a: &[u8], arc: &[u8], b: &[u8], k: u32) -> Option<[(u32, usize); 2]> {
    if b.is_empty() {
        return None;
    }
    let mut bb = Vec::with_capacity(2 * b.len() + a.len());
    while bb.len() < b.len() + a.len() + k as usize {
        bb.extend_from_slice(b);
    }
    // [`circular_within`]'s text
    bb.truncate(b.len() + a.len() + k as usize);
    let ends = search_within2(a, arc, &bb, k)?;
    Some(ends.map(|(cost, end)| (cost, end.saturating_sub(a.len()) % b.len())))
}

/// [`search_within`] of two patterns of one length against one text at
/// once (each its own result, by the same contract), as two 64-bit lanes
/// of SSE2 registers (in every x86-64 target): one load gives both
/// patterns' match masks for a text base. Both lanes compute the blocks
/// either needs: a block is added below when the last row of either is
/// within k, and dropped while all its rows are above k in both (extra
/// blocks change costs above k only: see [`search_within`]). Columns go
/// two at a time, the second a block behind the first, as in [`search`].
/// None where [`search_within`] would take [`search`] (and outside
/// x86-64).
pub fn search_within2(pa: &[u8], pb: &[u8], text: &[u8], k: u32) -> Option<[(u32, usize); 2]> {
    let (m, w) = (pa.len(), pa.len().div_ceil(64));
    if pb.len() != m || m == 0 || (w <= 2 * (k as usize / 64 + 1) && !cfg!(test)) {
        return None;
    }
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: SSE2 is in every x86-64 target
        Some(unsafe { lanes::search_within2(pa, pb, text, k) })
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = text;
        None
    }
}

/// The SSE2 kernel of [`search_within2`].
#[cfg(target_arch = "x86_64")]
mod lanes {
    use super::peq_table;
    use std::arch::x86_64::*;

    /// A block's vertical deltas (+1, −1) in both lanes.
    type Vd2 = (__m128i, __m128i);

    /// [`super::block_step`] in both lanes: the deltas out of the row of
    /// bit 63, or of bit `top` (`cnt`, as `_mm_srl_epi64` takes it) when
    /// not TOP63.
    #[target_feature(enable = "sse2")]
    #[inline]
    fn step<const TOP63: bool>(s: &mut Vd2, eq: __m128i, hp: __m128i, hm: __m128i, cnt: __m128i) -> (__m128i, __m128i) {
        let (p, m) = *s;
        let ones = _mm_set1_epi64x(-1);
        let xv = _mm_or_si128(eq, m);
        let eqh = _mm_or_si128(eq, hm);
        let xh = _mm_or_si128(_mm_xor_si128(_mm_add_epi64(_mm_and_si128(eqh, p), p), p), eqh);
        let ph = _mm_or_si128(m, _mm_andnot_si128(_mm_or_si128(xh, p), ones));
        let mh = _mm_and_si128(p, xh);
        let out = if TOP63 {
            (_mm_srli_epi64(ph, 63), _mm_srli_epi64(mh, 63))
        } else {
            let one = _mm_set1_epi64x(1);
            (_mm_and_si128(_mm_srl_epi64(ph, cnt), one), _mm_and_si128(_mm_srl_epi64(mh, cnt), one))
        };
        let ph = _mm_or_si128(_mm_slli_epi64(ph, 1), hp);
        let mh = _mm_or_si128(_mm_slli_epi64(mh, 1), hm);
        *s = (_mm_or_si128(mh, _mm_andnot_si128(_mm_or_si128(xv, ph), ones)), _mm_and_si128(ph, xv));
        out
    }

    /// The two lanes of a vector.
    #[target_feature(enable = "sse2")]
    #[inline]
    fn split(v: __m128i) -> [u64; 2] {
        [_mm_cvtsi128_si64(v) as u64, _mm_cvtsi128_si64(_mm_unpackhi_epi64(v, v)) as u64]
    }

    /// The cost changes a delta out of a block (as [`step`] gives it) makes
    /// in each lane.
    #[target_feature(enable = "sse2")]
    #[inline]
    fn delta(h: (__m128i, __m128i)) -> [i64; 2] {
        let (p, m) = (split(h.0), split(h.1));
        [p[0] as i64 - m[0] as i64, p[1] as i64 - m[1] as i64]
    }

    /// Each lane's sum of the vertical deltas over the first `rows` rows of
    /// a block ([`super::vd_sum`]).
    #[target_feature(enable = "sse2")]
    #[inline]
    fn vd_sum(s: Vd2, rows: usize) -> [i64; 2] {
        let mask = if rows >= 64 { !0u64 } else { (1u64 << rows) - 1 };
        let (p, q) = (split(s.0), split(s.1));
        [0, 1].map(|l| (p[l] & mask).count_ones() as i64 - (q[l] & mask).count_ones() as i64)
    }

    /// [`step`] on block b of `w`: out of the pattern's last row in its
    /// last block.
    #[target_feature(enable = "sse2")]
    #[inline]
    fn step_at(b: usize, w: usize, s: &mut Vd2, eq: __m128i, h: (__m128i, __m128i), cnt: __m128i) -> (__m128i, __m128i) {
        if b + 1 == w { step::<false>(s, eq, h.0, h.1, cnt) } else { step::<true>(s, eq, h.0, h.1, cnt) }
    }

    #[target_feature(enable = "sse2")]
    pub(super) fn search_within2(pa: &[u8], pb: &[u8], text: &[u8], k: u32) -> [(u32, usize); 2] {
        let m = pa.len();
        let w = m.div_ceil(64);
        let (qa, qb) = (peq_table(pa, w), peq_table(pb, w));
        let mut peq: Vec<__m128i> = Vec::with_capacity(qa.len());
        for (&x, &y) in qa.iter().zip(&qb) {
            peq.push(_mm_set_epi64x(y as i64, x as i64));
        }
        let row = |c: u8| &peq[c.min(4) as usize * w..][..w];
        let rows = |b: usize| if b + 1 == w { m - 64 * b } else { 64 };
        let cnt = _mm_cvtsi32_si128(((m - 1) % 64) as i32);
        let zero = _mm_setzero_si128();
        let fresh: Vd2 = (_mm_set1_epi64x(-1), zero);
        let (k, n) = (k as i64, text.len());
        // the blocks' states at the last column computed; the last block,
        // the one holding row min(k, m) at first, and each lane's cost at
        // its last row (column 0: the row's index)
        let mut st: Vec<Vd2> = vec![fresh; w];
        let mut y = ((k.min(m as i64).max(1) - 1) / 64) as usize;
        let mut sy = [(64 * y + rows(y)) as i64; 2];
        let mut best = [(m as u32, 0usize); 2];
        // each lane's best so far, the first end at its lowest cost
        let take = |best: &mut [(u32, usize); 2], sy: &[i64; 2], end: usize| {
            for (b, &s) in best.iter_mut().zip(sy) {
                if s < b.0 as i64 {
                    *b = (s as u32, end);
                }
            }
        };
        let mut j = 0;
        while j < n {
            // the last row within k in either lane may move into the next
            // block
            if y + 1 < w && (sy[0] <= k || sy[1] <= k) {
                y += 1;
                st[y] = fresh;
                sy = sy.map(|s| s + rows(y) as i64);
            }
            // column j (A) on blocks 0..=y, and column j + 1 (B), if any, a
            // block behind from A's states
            let ea = row(text[j]);
            let mut a = st[0];
            let mut ha = step_at(0, w, &mut a, ea[0], (zero, zero), cnt);
            let cols = if j + 1 < n {
                let eb = row(text[j + 1]);
                let mut hb = (zero, zero);
                // blocks 1..y are never the pattern's last (y < w); block y
                // may be
                for b in 1..y {
                    let mut a2 = st[b];
                    ha = step::<true>(&mut a2, ea[b], ha.0, ha.1, cnt);
                    hb = step::<true>(&mut a, eb[b - 1], hb.0, hb.1, cnt);
                    st[b - 1] = a;
                    a = a2;
                }
                if y > 0 {
                    let mut a2 = st[y];
                    ha = step_at(y, w, &mut a2, ea[y], ha, cnt);
                    hb = step::<true>(&mut a, eb[y - 1], hb.0, hb.1, cnt);
                    st[y - 1] = a;
                    a = a2;
                }
                let d = delta(ha);
                sy = [sy[0] + d[0], sy[1] + d[1]];
                if y == w - 1 {
                    take(&mut best, &sy, j + 1);
                }
                // B's block y from A's state; then, when the last row of
                // either lane is within k there, the next afresh
                hb = step_at(y, w, &mut a, eb[y], hb, cnt);
                st[y] = a;
                if y + 1 < w && (sy[0] <= k || sy[1] <= k) {
                    y += 1;
                    sy = sy.map(|s| s + rows(y) as i64);
                    let mut f = fresh;
                    hb = step_at(y, w, &mut f, eb[y], hb, cnt);
                    st[y] = f;
                }
                let d = delta(hb);
                sy = [sy[0] + d[0], sy[1] + d[1]];
                if y == w - 1 {
                    take(&mut best, &sy, j + 2);
                }
                2
            } else {
                st[0] = a;
                for b in 1..y + 1 {
                    ha = step_at(b, w, &mut st[b], ea[b], ha, cnt);
                }
                let d = delta(ha);
                sy = [sy[0] + d[0], sy[1] + d[1]];
                if y == w - 1 {
                    take(&mut best, &sy, j + 1);
                }
                1
            };
            j += cols;
            // drop the last block while all its rows are above k in both
            // lanes
            while y > 0 && sy.iter().all(|&s| s - (rows(y) as i64 - 1) > k) {
                let d = vd_sum(st[y], rows(y));
                sy = [sy[0] - d[0], sy[1] - d[1]];
                y -= 1;
            }
            // stop once the last row cannot come within k in either lane
            // (as in [`super::search_within`])
            if y + 1 < w && 64 * (y + 1) + (n - j) < m {
                break;
            }
        }
        best
    }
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

/// Which ends of the reference are free in [`Profile::cost`]: the query is
/// always aligned whole.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ends {
    /// all of the reference
    Global,
    /// a suffix of the reference (its start is free)
    FreeStart,
    /// a prefix of the reference (its end is free)
    FreeEnd,
    /// any substring of the reference
    Infix,
}

/// A reference prepared for bit-parallel unit-cost alignment of queries to
/// it (Myers 1999, Hyyrö's multi-word form): O(|query| · ⌈|reference|/64⌉)
/// a query. Codes above 3 never match.
#[derive(Clone, Debug)]
pub struct Profile {
    r: Vec<u8>,
    w: usize,
    peq: Vec<u64>,
    high: u64,
}

/// One Myers/Hyyrö column step over `pv.len()` words with the top-row
/// horizontal delta `hin`; returns the delta out of the last row.
#[inline(always)]
fn col_step(pv: &mut [u64], mv: &mut [u64], eq: &[u64], hin: i32, high: u64) -> i32 {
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

/// Sum of the vertical deltas over rows 1..=i of a column.
#[inline]
fn col_prefix(pv: &[u64], mv: &[u64], i: usize) -> i64 {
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
fn col_dv(pv: &[u64], mv: &[u64], i: usize) -> i64 {
    let (b, bit) = ((i - 1) / 64, (i - 1) % 64);
    ((pv[b] >> bit) & 1) as i64 - ((mv[b] >> bit) & 1) as i64
}

impl Profile {
    /// The reference `r` (codes).
    pub fn new(r: &[u8]) -> Self {
        let m = r.len();
        let w = m.div_ceil(64).max(1);
        let mut peq = vec![0u64; 5 * w]; // row 4 (N) stays empty
        for (i, &c) in r.iter().enumerate() {
            if c < 4 {
                peq[c as usize * w + i / 64] |= 1u64 << (i % 64);
            }
        }
        let high = if m == 0 { 1 } else { 1u64 << ((m - 1) % 64) };
        Self { r: r.to_vec(), w, peq, high }
    }

    /// Length of the reference.
    pub fn len(&self) -> usize {
        self.r.len()
    }

    /// True for an empty reference.
    pub fn is_empty(&self) -> bool {
        self.r.is_empty()
    }

    fn eq(&self, c: u8) -> &[u64] {
        let c = c.min(4) as usize;
        &self.peq[c * self.w..(c + 1) * self.w]
    }

    /// Unit-cost edit distance of all of `q` to the reference, with the
    /// reference's `ends` free.
    pub fn cost(&self, q: &[u8], ends: Ends) -> u32 {
        let m = self.r.len();
        let n = q.len();
        if m == 0 {
            return n as u32;
        }
        let free_start = matches!(ends, Ends::FreeStart | Ends::Infix);
        let free_end = matches!(ends, Ends::FreeEnd | Ends::Infix);
        let w = self.w;
        // columns of up to 512 rows on the stack (copies are aligned one
        // by one, millions of them)
        let mut stack = [0u64; 16];
        let mut heap = Vec::new();
        let (pv, mv) = if w <= 8 {
            stack[..2 * w].split_at_mut(w)
        } else {
            heap.resize(2 * w, 0u64);
            heap.split_at_mut(w)
        };
        pv.fill(if free_start { 0 } else { !0u64 });
        // D[m][0]: m, or 0 when the reference's start is free
        let mut score: i64 = if free_start { 0 } else { m as i64 };
        for &c in q {
            score += col_step(pv, mv, self.eq(c), 1, self.high) as i64;
        }
        if !free_end {
            return score as u32;
        }
        // min over rows of the last column: D[0][n] = n, then the deltas
        let mut acc = n as i64;
        let mut best = acc;
        for i in 1..=m {
            acc += col_dv(pv, mv, i);
            best = best.min(acc);
        }
        best as u32
    }

    /// Unit-cost alignment of all of `q` to the reference, with the
    /// reference's `ends` free, and its traceback: `f(i, Some(j))` for
    /// reference base i aligned to query base j (match or mismatch),
    /// `f(i, None)` for reference base i deleted, in decreasing i;
    /// reference bases left out at a free end are not reported, nor are
    /// query bases inserted. Returns the cost ([`Profile::cost`]). Ties go
    /// to a match, then a deletion; at a free end, to the longer alignment.
    /// `cols` is scratch space (two words per 64 reference bases per query
    /// base).
    pub fn align(&self, q: &[u8], ends: Ends, cols: &mut Vec<u64>, mut f: impl FnMut(usize, Option<usize>)) -> u32 {
        let (m, n, w) = (self.r.len(), q.len(), self.w);
        if m == 0 {
            return n as u32;
        }
        let free_start = matches!(ends, Ends::FreeStart | Ends::Infix);
        let free_end = matches!(ends, Ends::FreeEnd | Ends::Infix);
        cols.clear();
        cols.resize(2 * w * (n + 1), 0);
        if !free_start {
            cols[..w].fill(!0u64); // column 0: D[i][0] = i
        }
        for j in 1..=n {
            let (prev, cur) = cols.split_at_mut(2 * w * j);
            let (pp, pm) = prev[2 * w * (j - 1)..].split_at(w);
            let (cp, cm) = cur[..2 * w].split_at_mut(w);
            cp.copy_from_slice(pp);
            cm.copy_from_slice(pm);
            col_step(cp, cm, self.eq(q[j - 1]), 1, self.high);
        }
        let col = |j: usize| -> (&[u64], &[u64]) { cols[2 * w * j..2 * w * (j + 1)].split_at(w) };
        // D[i][j] = j + (deltas of column j over rows 1..=i)
        let d = |i: usize, j: usize| -> i64 {
            let (p, mm) = col(j);
            j as i64 + col_prefix(p, mm, i)
        };
        let (mut i, mut v) = (m, d(m, n));
        if free_end {
            let (p, mm) = col(n);
            let mut acc = n as i64;
            let mut best = (acc, 0usize);
            for r in 1..=m {
                acc += col_dv(p, mm, r);
                if acc <= best.0 {
                    best = (acc, r);
                }
            }
            (v, i) = best;
        }
        let cost = v as u32;
        let mut j = n;
        while i > 0 {
            if j == 0 {
                if free_start {
                    break;
                }
                i -= 1;
                f(i, None);
                continue;
            }
            let diag = d(i - 1, j - 1);
            let c = q[j - 1];
            if diag + (c != self.r[i - 1] || c > 3) as i64 == v {
                i -= 1;
                j -= 1;
                f(i, Some(j));
                v = diag;
                continue;
            }
            let (cp, cm) = col(j);
            let up = v - col_dv(cp, cm, i);
            if up + 1 == v {
                i -= 1;
                f(i, None);
                v = up;
            } else {
                // a query base inserted
                j -= 1;
                v -= 1;
            }
        }
        cost
    }

    /// Search: for every end j (1-based) in `text`, the least cost of
    /// aligning the whole reference to a substring of `text` ending there,
    /// pushed to `out` in order. With `anchored` the substring must start
    /// at text position 0 (so `out[j - 1]` is the edit distance to
    /// `text[..j]`).
    pub fn scores(&self, text: &[u8], anchored: bool, out: &mut Vec<u32>) {
        let m = self.r.len();
        out.clear();
        if m == 0 {
            out.extend((1..=text.len()).map(|j| if anchored { j as u32 } else { 0 }));
            return;
        }
        let mut pv = vec![!0u64; self.w];
        let mut mv = vec![0u64; self.w];
        let mut score = m as i64;
        let hin = i32::from(anchored);
        for &c in text {
            score += col_step(&mut pv, &mut mv, self.eq(c), hin, self.high) as i64;
            out.push(score as u32);
        }
    }
}

/// The least-cost alignment of all of `a` to `b` read circularly (a
/// substring of b repeated): its cost, and the position in `b` where it
/// starts (where `a[0]` falls, or the base after a leading insertion).
/// The cost is [`circular`]'s; the start is exact, where `circular` gives
/// the end minus `a.len()`. Ties go to the earliest end, then to the span
/// closest to `a.len()`.
pub fn circular_start(a: &[u8], b: &[u8]) -> (u32, usize) {
    if b.is_empty() || a.is_empty() {
        return (a.len() as u32, 0);
    }
    let mut bb = Vec::with_capacity(2 * b.len() + a.len());
    while bb.len() < b.len() + a.len() + a.len() / 4 + 1 {
        bb.extend_from_slice(b);
    }
    let mut sc = Vec::new();
    Profile::new(a).scores(&bb, false, &mut sc);
    let (mut cost, mut end) = (u32::MAX, 0);
    for (j, &s) in sc.iter().enumerate() {
        if s < cost {
            (cost, end) = (s, j + 1);
        }
    }
    // the start: the reversed `a` anchored at the end, over spans up to
    // a.len() + cost (a longer span costs more than `cost`)
    let ra: Vec<u8> = a.iter().rev().copied().collect();
    let span = (a.len() + cost as usize).min(end);
    let rt: Vec<u8> = bb[end - span..end].iter().rev().copied().collect();
    Profile::new(&ra).scores(&rt, true, &mut sc);
    let mut best = (u32::MAX, usize::MAX, 0usize);
    for (j, &s) in sc.iter().enumerate() {
        let len = j + 1;
        let key = (s, len.abs_diff(a.len()));
        if key < (best.0, best.1) {
            best = (s, key.1, len);
        }
    }
    debug_assert_eq!(best.0, cost);
    (cost, (end - best.2) % b.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::{encode, rotate};

    /// Unit-cost DP of all of `q` against `r` with the reference's ends
    /// free as `ends` says.
    fn dp_cost(q: &[u8], r: &[u8], ends: Ends) -> u32 {
        let (n, m) = (q.len(), r.len());
        let free_start = matches!(ends, Ends::FreeStart | Ends::Infix);
        let free_end = matches!(ends, Ends::FreeEnd | Ends::Infix);
        // rows: reference, columns: query
        let mut d = vec![vec![0u32; n + 1]; m + 1];
        for (j, x) in d[0].iter_mut().enumerate() {
            *x = j as u32;
        }
        for i in 1..=m {
            d[i][0] = if free_start { 0 } else { i as u32 };
            for j in 1..=n {
                let mis = (q[j - 1] != r[i - 1] || q[j - 1] > 3) as u32;
                d[i][j] = (d[i - 1][j - 1] + mis).min(d[i - 1][j] + 1).min(d[i][j - 1] + 1);
            }
        }
        if free_end { (0..=m).map(|i| d[i][n]).min().unwrap() } else { d[m][n] }
    }

    #[test]
    fn profile_costs_match_dp() {
        let mut x = 0xa11_9e5u64;
        for case in 0..3000 {
            let m = (xs(&mut x) % 200) as usize;
            let r: Vec<u8> = (0..m).map(|_| (xs(&mut x) % 4) as u8).collect();
            let mut q: Vec<u8> = Vec::new();
            let rate = case % 40;
            for &b in &r {
                match xs(&mut x) % 100 {
                    v if v < rate / 2 => q.push((xs(&mut x) % 5) as u8),
                    v if v < rate * 3 / 4 => {}
                    v if v < rate => q.extend([b, (xs(&mut x) % 4) as u8]),
                    _ => q.push(b),
                }
            }
            match case % 4 {
                1 => q.drain(..q.len() / 3).for_each(drop),
                2 => q.truncate(q.len() * 2 / 3),
                _ => {}
            }
            let p = Profile::new(&r);
            let mut cols = Vec::new();
            for ends in [Ends::Global, Ends::FreeStart, Ends::FreeEnd, Ends::Infix] {
                let want = dp_cost(&q, &r, ends);
                assert_eq!(p.cost(&q, ends), want, "case {case}, {ends:?}, m {m}, n {}", q.len());
                // the traceback has the same cost, every query base once in
                // order, and reference rows in one block that reaches the
                // ends that are not free
                let (mut cost, mut aligned) = (0u32, 0usize);
                let mut rows: Vec<usize> = Vec::new();
                let mut last_j: Option<usize> = None;
                let got = p.align(&q, ends, &mut cols, |i, j| {
                    rows.push(i);
                    match j {
                        Some(j) => {
                            assert!(last_j.is_none_or(|l| j < l), "case {case}");
                            last_j = Some(j);
                            aligned += 1;
                            cost += (q[j] != r[i] || q[j] > 3) as u32;
                        }
                        None => cost += 1,
                    }
                });
                assert_eq!(got, want, "case {case}, {ends:?}");
                assert_eq!(got, cost + (q.len() - aligned) as u32, "case {case}, {ends:?}");
                assert!(rows.windows(2).all(|w| w[1] + 1 == w[0]), "case {case}, {ends:?}");
                if let (Some(&hi), Some(&lo)) = (rows.first(), rows.last()) {
                    if !matches!(ends, Ends::FreeEnd | Ends::Infix) {
                        assert_eq!(hi + 1, m, "case {case}, {ends:?}");
                    }
                    if !matches!(ends, Ends::FreeStart | Ends::Infix) {
                        assert_eq!(lo, 0, "case {case}, {ends:?}");
                    }
                } else {
                    assert!(m == 0 || ends != Ends::Global);
                }
            }
            // column scores: free start is search, anchored is prefix distance
            let mut sc = Vec::new();
            p.scores(&q, true, &mut sc);
            for (j, &s) in sc.iter().enumerate() {
                assert_eq!(s, edit_distance(&q[..=j], &r), "case {case}");
            }
            p.scores(&q, false, &mut sc);
            for (j, &s) in sc.iter().enumerate().step_by(7).filter(|_| case % 16 == 0) {
                let best = (0..=j + 1).map(|i| edit_distance(&q[i..=j], &r)).min().unwrap();
                assert_eq!(s, best, "case {case}");
            }
        }
    }

    /// The traceback of a full DP matrix with [`Profile::align`]'s rules:
    /// the end row (last, or the last of the least at a free end), then a
    /// match first, a deletion next, an insertion last.
    fn dp_path(q: &[u8], r: &[u8], ends: Ends) -> Vec<(usize, Option<usize>)> {
        let (n, m) = (q.len(), r.len());
        let free_start = matches!(ends, Ends::FreeStart | Ends::Infix);
        let free_end = matches!(ends, Ends::FreeEnd | Ends::Infix);
        let mut d = vec![vec![0i64; n + 1]; m + 1];
        for (j, x) in d[0].iter_mut().enumerate() {
            *x = j as i64;
        }
        for i in 1..=m {
            d[i][0] = if free_start { 0 } else { i as i64 };
            for j in 1..=n {
                let mis = (q[j - 1] != r[i - 1] || q[j - 1] > 3) as i64;
                d[i][j] = (d[i - 1][j - 1] + mis).min(d[i - 1][j] + 1).min(d[i][j - 1] + 1);
            }
        }
        let mut i = m;
        if free_end {
            for r in 0..=m {
                if d[r][n] <= d[i][n] {
                    i = r;
                }
            }
        }
        let (mut j, mut path) = (n, Vec::new());
        while i > 0 {
            if j == 0 {
                if free_start {
                    break;
                }
                i -= 1;
                path.push((i, None));
            } else if d[i - 1][j - 1] + (q[j - 1] != r[i - 1] || q[j - 1] > 3) as i64 == d[i][j] {
                i -= 1;
                j -= 1;
                path.push((i, Some(j)));
            } else if d[i - 1][j] + 1 == d[i][j] {
                i -= 1;
                path.push((i, None));
            } else {
                j -= 1;
            }
        }
        path
    }

    #[test]
    fn traceback_follows_the_dp_path() {
        let mut x = 0x7ace_bac4u64;
        let mut cols = Vec::new();
        for case in 0..2000 {
            let m = (xs(&mut x) % 150) as usize;
            let r: Vec<u8> = (0..m).map(|_| (xs(&mut x) % 4) as u8).collect();
            let mut q: Vec<u8> = Vec::new();
            let rate = case % 30;
            for &b in &r {
                match xs(&mut x) % 100 {
                    v if v < rate / 2 => q.push((xs(&mut x) % 5) as u8),
                    v if v < rate * 3 / 4 => {}
                    v if v < rate => q.extend([b, (xs(&mut x) % 4) as u8]),
                    _ => q.push(b),
                }
            }
            if case % 3 == 1 {
                q.drain(..q.len() / 4);
            }
            let p = Profile::new(&r);
            for ends in [Ends::Global, Ends::FreeStart, Ends::FreeEnd, Ends::Infix] {
                let mut got = Vec::new();
                p.align(&q, ends, &mut cols, |i, j| got.push((i, j)));
                assert_eq!(got, dp_path(&q, &r, ends), "case {case}, {ends:?}");
            }
        }
    }

    #[test]
    fn circular_start_is_exact() {
        let mut x = 0x5eed_c1c5u64;
        for case in 0..400 {
            let m = 5 + (xs(&mut x) % 120) as usize;
            let b: Vec<u8> = (0..m).map(|_| (xs(&mut x) % 4) as u8).collect();
            let rot = (xs(&mut x) % m as u64) as usize;
            let mut a = rotate(&b, rot);
            for _ in 0..case % 6 {
                let p = (xs(&mut x) as usize) % a.len();
                a[p] = (xs(&mut x) % 4) as u8;
            }
            let (cost, start) = circular_start(&a, &b);
            assert_eq!(cost, circular(&a, &b).0, "case {case}");
            // the alignment from `start` over the doubled text costs `cost`
            let bb: Vec<u8> = b.iter().chain(&b).chain(&b).copied().collect();
            let best = (start..bb.len()).map(|e| edit_distance(&a, &bb[start..e.max(start)])).min().unwrap();
            assert_eq!(best, cost, "case {case}: start {start}, rot {rot}");
            if case % 6 == 0 {
                assert_eq!((cost, start), (0, rot), "case {case}");
            }
        }
    }

    fn xs(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    /// [`search`] as first written (a branch an entry), for [`kernels_match_first_written`].
    fn search_old(pat: &[u8], text: &[u8]) -> (u32, usize) {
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

    /// [`search_within`] as first written (every block's cost kept), always
    /// with the cut-off.
    fn search_within_old(pat: &[u8], text: &[u8], k: u32) -> (u32, usize) {
        let m = pat.len();
        let w = m.div_ceil(64);
        // the cut-off pays when the rows within k are under half the blocks
        // (EPYC 7713: 0.7x at 1 block; at 4 blocks 1.0-1.2x for k near 64,
        // 1.2-2.5x for k under 25; 1.2-8x from 7 blocks)
        if (w <= 2 * (k as usize / 64 + 1) && !cfg!(test)) || m == 0 {
            return search_old(pat, text);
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
            // stop once the last row cannot come within k: rows within k end
            // by the last of block y, and move down at most one a column
            // (costs never fall along a diagonal), so the columns left cannot
            // take them to the last row; their costs there are above k
            if y + 1 < w && 64 * (y + 1) + (text.len() - 1 - j) < m {
                break;
            }
        }
        best
    }

    /// The branchless kernels ([`search`], [`search_within`]) give what they
    /// gave as first written, cost and end, within k and above it: patterns
    /// of 1 bp to 2 kb (one to 32 blocks) against texts holding a copy 0-40%
    /// changed or none, with Ns, at k from 0 past the cost.
    #[test]
    fn kernels_match_first_written() {
        let mut x = 0x5eed_0b1du64;
        for trial in 0..1500 {
            let m = 1 + (xs(&mut x) % if trial % 10 == 0 { 2000 } else { 300 }) as usize;
            let p: Vec<u8> = (0..m).map(|_| (xs(&mut x) % if trial % 7 == 0 { 5 } else { 4 }) as u8).collect();
            let mut t: Vec<u8> = (0..xs(&mut x) as usize % (2 * m + 1)).map(|_| (xs(&mut x) % 5) as u8).collect();
            if trial % 4 != 0 {
                let rate = xs(&mut x) % 41;
                for &c in &p {
                    match if xs(&mut x) % 100 < rate { xs(&mut x) % 3 } else { 3 } {
                        0 => t.push((xs(&mut x) % 4) as u8),
                        1 => t.extend([c, (xs(&mut x) % 4) as u8]),
                        2 => {}
                        _ => t.push(c),
                    }
                }
            }
            t.extend((0..xs(&mut x) as usize % (2 * m + 1)).map(|_| (xs(&mut x) % 5) as u8));
            let want = search_old(&p, &t);
            assert_eq!(search(&p, &t), want, "trial {trial}: m {m}");
            let mf = m as f64;
            for k in [0, 1, (0.05 * mf) as u32, (0.1 * mf) as u32, (0.3 * mf) as u32, 63, 64, 65, want.0.saturating_sub(1), want.0, want.0 + 1, 2 * m as u32] {
                assert_eq!(search_within(&p, &t, k), search_within_old(&p, &t, k), "trial {trial}: m {m}, k {k}");
            }
        }
    }

    /// Both strands of a fit one after the other ([`circular_within`], the
    /// second up to the first one's cost) against both at once
    /// ([`circular_within2`]), on the fits' lengths, the unit related to the
    /// forward strand (15% changed) or to neither (run with --ignored
    /// --nocapture; release): µs a fit, best of five rounds.
    #[test]
    #[ignore]
    fn bench_two_lanes() {
        let mut x = 0x5eed_0b4bu64;
        println!("len\tk\tkind\tone_by_one\ttwo_lanes\tx");
        for len in [100usize, 400, 1000, 2000, 6500] {
            for kf in [0.3f64, 0.1] {
                for related in [true, false] {
                    let a: Vec<u8> = (0..len).map(|_| (xs(&mut x) % 4) as u8).collect();
                    let arc: Vec<u8> = a.iter().rev().map(|&c| 3 - c).collect();
                    let mut b: Vec<u8> = if related {
                        a.iter().map(|&c| if xs(&mut x) % 100 < 15 { (xs(&mut x) % 4) as u8 } else { c }).collect()
                    } else {
                        (0..len).map(|_| (xs(&mut x) % 4) as u8).collect()
                    };
                    b.rotate_left(len / 3);
                    let k = (kf * len as f64) as u32;
                    let reps = (10_000_000 / (len * len.div_ceil(64))).max(3);
                    let one = |a: &[u8], arc: &[u8], b: &[u8]| {
                        let f = circular_within(a, b, k);
                        (f, circular_within(arc, b, k.min(f.0)))
                    };
                    let mut best = [f64::INFINITY; 2];
                    for _ in 0..5 {
                        let t0 = std::time::Instant::now();
                        for _ in 0..reps {
                            std::hint::black_box(one(std::hint::black_box(&a), &arc, &b));
                        }
                        best[0] = best[0].min(t0.elapsed().as_secs_f64() * 1e6 / reps as f64);
                        let t0 = std::time::Instant::now();
                        for _ in 0..reps {
                            std::hint::black_box(circular_within2(std::hint::black_box(&a), &arc, &b, k));
                        }
                        best[1] = best[1].min(t0.elapsed().as_secs_f64() * 1e6 / reps as f64);
                    }
                    let kind = if related { "related" } else { "unrelated" };
                    println!("{len}\t{k}\t{kind}\t{:.1}\t{:.1}\t{:.2}", best[0], best[1], best[0] / best[1]);
                }
            }
        }
    }

    /// The kernels against those first written on long patterns, related (5%
    /// changed) and not, as the families' fits run them (run with --ignored
    /// --nocapture; release).
    #[test]
    #[ignore]
    fn bench_kernels() {
        let mut x = 0x5eed_0b2bu64;
        for len in [32usize, 100, 200, 400, 1000, 2000, 6500] {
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
                    let mut t: Vec<u8> = Vec::new();
                    while t.len() < 2 * len + k as usize {
                        t.extend_from_slice(&b);
                    }
                    t.truncate(2 * len + k as usize);
                    let reps = (40_000_000 / (len * len.div_ceil(64))).max(3);
                    let mut best = [f64::INFINITY; 4];
                    for _ in 0..3 {
                        let ts = [
                            std::time::Instant::now(),
                            {
                                for _ in 0..reps {
                                    std::hint::black_box(search_old(&a, &t));
                                }
                                std::time::Instant::now()
                            },
                            {
                                for _ in 0..reps {
                                    std::hint::black_box(search(&a, &t));
                                }
                                std::time::Instant::now()
                            },
                            {
                                for _ in 0..reps {
                                    std::hint::black_box(search_within_old(&a, &t, k));
                                }
                                std::time::Instant::now()
                            },
                            {
                                for _ in 0..reps {
                                    std::hint::black_box(search_within(&a, &t, k));
                                }
                                std::time::Instant::now()
                            },
                        ];
                        for i in 0..4 {
                            best[i] = best[i].min((ts[i + 1] - ts[i]).as_secs_f64() / reps as f64 * 1e6);
                        }
                    }
                    eprintln!(
                        "len\t{len}\tk\t{k}\t{}\tcost\t{}\tsearch_us\t{:.2}\t{:.2}\twithin_us\t{:.2}\t{:.2}\tx\t{:.2}\t{:.2}",
                        if related { "related" } else { "unrelated" },
                        search(&a, &t).0,
                        best[0],
                        best[1],
                        best[2],
                        best[3],
                        best[0] / best[1],
                        best[2] / best[3]
                    );
                }
            }
        }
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

    /// [`search_within`] where it stops early (long patterns, long text
    /// after the best end): what [`search`] gives whenever that cost is at
    /// most k, otherwise a cost above k. Patterns of 64 bp to 2 kb, a copy
    /// 0-40% changed (or none) amid up to three pattern lengths of random
    /// text either side, k from 0 past the cost.
    #[test]
    fn search_within_stops_exactly() {
        let mut x = 0x5eed_0e0du64;
        let (mut within, mut above) = (0, 0);
        for trial in 0..300 {
            let m = 64 + (xs(&mut x) % 1937) as usize;
            let p: Vec<u8> = (0..m).map(|_| (xs(&mut x) % 4) as u8).collect();
            let mut t: Vec<u8> = (0..xs(&mut x) as usize % (3 * m)).map(|_| (xs(&mut x) % 4) as u8).collect();
            if trial % 4 != 0 {
                let rate = xs(&mut x) % 41;
                for &c in &p {
                    match if xs(&mut x) % 100 < rate { xs(&mut x) % 3 } else { 3 } {
                        0 => t.push((xs(&mut x) % 4) as u8),
                        1 => t.extend([c, (xs(&mut x) % 4) as u8]),
                        2 => {}
                        _ => t.push(c),
                    }
                }
            }
            t.extend((0..xs(&mut x) as usize % (3 * m)).map(|_| (xs(&mut x) % 5) as u8));
            let want = search(&p, &t);
            let mf = m as f64;
            for k in [0, (0.02 * mf) as u32, (0.05 * mf) as u32, (0.1 * mf) as u32, (0.2 * mf) as u32, (0.3 * mf) as u32, want.0.saturating_sub(1), want.0, want.0 + 1] {
                let got = search_within(&p, &t, k);
                if want.0 <= k {
                    assert_eq!(got, want, "trial {trial}: m {m}, n {}, k {k}", t.len());
                    within += 1;
                } else {
                    assert!(got.0 > k, "trial {trial}: m {m}, n {}, k {k}: {got:?} vs {want:?}", t.len());
                    above += 1;
                }
            }
        }
        assert!(within > 400 && above > 400, "{within} within, {above} above");
    }

    /// [`search_within2`] gives each of its two patterns what [`search`]
    /// gives it whenever that cost is at most k, otherwise a cost above k,
    /// and [`circular_within2`] each what [`circular`] gives (cost and
    /// start): patterns of 1 bp to 2 kb with their reverse complements or
    /// other patterns of the same length, texts holding a copy of either
    /// 0-40% changed (or none) amid random text with Ns, circular units
    /// related to one or neither, and k from 0 past the costs. x86-64 only:
    /// elsewhere the two-lane search returns None and callers align one
    /// pattern at a time.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn two_lanes_match_one() {
        let rc = |p: &[u8]| -> Vec<u8> { p.iter().rev().map(|&c| if c < 4 { 3 - c } else { c }).collect() };
        let mutate = |x: &mut u64, p: &[u8], rate: u64| -> Vec<u8> {
            let mut t = Vec::new();
            for &c in p {
                match if xs(x) % 100 < rate { xs(x) % 3 } else { 3 } {
                    0 => t.push((xs(x) % 4) as u8),
                    1 => t.extend([c, (xs(x) % 4) as u8]),
                    2 => {}
                    _ => t.push(c),
                }
            }
            t
        };
        let mut x = 0x5eed_2a2eu64;
        let (mut within, mut above) = ([0usize; 2], [0usize; 2]);
        for trial in 0..1200 {
            let m = 1 + (xs(&mut x) % if trial % 8 == 0 { 2000 } else { 400 }) as usize;
            let pa: Vec<u8> = (0..m).map(|_| (xs(&mut x) % if trial % 9 == 0 { 5 } else { 4 }) as u8).collect();
            let pb = if trial % 3 == 0 { (0..m).map(|_| (xs(&mut x) % 4) as u8).collect() } else { rc(&pa) };
            // a text with a mutated copy of either pattern, or none
            let mut t: Vec<u8> = (0..xs(&mut x) as usize % (2 * m + 1)).map(|_| (xs(&mut x) % 5) as u8).collect();
            let rate = xs(&mut x) % 41;
            match trial % 4 {
                0 => {}
                1 => t.extend(mutate(&mut x, &pb, rate)),
                _ => t.extend(mutate(&mut x, &pa, rate)),
            }
            t.extend((0..xs(&mut x) as usize % (2 * m + 1)).map(|_| (xs(&mut x) % 5) as u8));
            let want = [search(&pa, &t), search(&pb, &t)];
            let mf = m as f64;
            let lo = want[0].0.min(want[1].0);
            for k in [0, 1, (0.05 * mf) as u32, (0.1 * mf) as u32, (0.3 * mf) as u32, 63, 64, 65, lo.saturating_sub(1), lo, lo + 1, want[0].0.max(want[1].0), 2 * m as u32] {
                let got = search_within2(&pa, &pb, &t, k).expect("x86-64, test build");
                for l in 0..2 {
                    if want[l].0 <= k {
                        assert_eq!(got[l], want[l], "trial {trial}: m {m}, n {}, k {k}, lane {l}", t.len());
                        within[l] += 1;
                    } else {
                        assert!(got[l].0 > k, "trial {trial}: m {m}, n {}, k {k}, lane {l}: {got:?} vs {want:?}", t.len());
                        above[l] += 1;
                    }
                }
            }
            // circular: a unit related to the first pattern, the second, or neither
            let mut u = match trial % 3 {
                0 => (0..1 + xs(&mut x) as usize % (m + m / 2 + 1)).map(|_| (xs(&mut x) % 4) as u8).collect(),
                1 => mutate(&mut x, &pb, rate),
                _ => mutate(&mut x, &pa, rate),
            };
            if u.is_empty() {
                u.push(2);
            }
            let rot = (xs(&mut x) % u.len() as u64) as usize;
            u.rotate_left(rot);
            let want = [circular(&pa, &u), circular(&pb, &u)];
            let lmax = m.max(u.len()) as u32;
            for k in [0, lmax / 10, lmax / 4, lmax / 3, want[0].0, want[1].0, lmax] {
                let got = circular_within2(&pa, &pb, &u, k).expect("x86-64, test build");
                for l in 0..2 {
                    if want[l].0 <= k {
                        assert_eq!(got[l], want[l], "circular {trial}: m {m}, |u| {}, k {k}, lane {l}", u.len());
                    } else {
                        assert!(got[l].0 > k, "circular {trial}: m {m}, |u| {}, k {k}, lane {l}: {got:?} vs {want:?}", u.len());
                    }
                }
            }
        }
        assert!(within.iter().chain(&above).all(|&n| n > 2000), "{within:?} within, {above:?} above");
    }

    /// [`circular_within`] (text cut after |b| + |a| + k) gives what
    /// [`circular`] gives (cost and start) whenever that cost is at most k,
    /// otherwise a cost above k: patterns of 1 bp to 1.5 kb against
    /// rotated, mutated copies (0-40%) on either side of the length ratio,
    /// unrelated sequences, units much shorter than the pattern, Ns, and k
    /// from 0 past the length.
    #[test]
    fn circular_within_matches_circular() {
        let mut x = 0x5eed_0c1cu64;
        let (mut within, mut above) = (0, 0);
        for trial in 0..2000 {
            let m = 1 + (xs(&mut x) % if trial % 20 == 0 { 1500 } else { 300 }) as usize;
            let a: Vec<u8> = (0..m).map(|_| (xs(&mut x) % if trial % 7 == 0 { 5 } else { 4 }) as u8).collect();
            let mut b: Vec<u8> = match trial % 4 {
                // unrelated, of about the same length
                0 => (0..1 + xs(&mut x) as usize % (m + m / 2 + 1)).map(|_| (xs(&mut x) % 4) as u8).collect(),
                // a short unit
                1 => (0..1 + xs(&mut x) as usize % 6).map(|_| (xs(&mut x) % 4) as u8).collect(),
                // a mutated copy (substitutions, insertions, deletions)
                _ => {
                    let rate = xs(&mut x) % 41;
                    let mut b = Vec::new();
                    for &c in &a {
                        match if xs(&mut x) % 100 < rate { xs(&mut x) % 3 } else { 3 } {
                            0 => b.push((xs(&mut x) % 4) as u8),
                            1 => b.extend([c, (xs(&mut x) % 4) as u8]),
                            2 => {}
                            _ => b.push(c),
                        }
                    }
                    b
                }
            };
            if b.is_empty() {
                b.push(2);
            }
            let rot = xs(&mut x) as usize % b.len();
            b.rotate_left(rot);
            let want = circular(&a, &b);
            for k in [0u32, 3, 30, 100, 300, 3000, want.0.saturating_sub(1), want.0, want.0 + 1] {
                let got = circular_within(&a, &b, k);
                if want.0 <= k {
                    assert_eq!(got, want, "trial {trial}: m {m}, |b| {}, k {k}", b.len());
                    within += 1;
                } else {
                    assert!(got.0 > k, "trial {trial}: m {m}, |b| {}, k {k}: {got:?} vs {want:?}", b.len());
                    above += 1;
                }
            }
        }
        assert!(within > 5_000 && above > 5_000, "{within} within, {above} above");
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
