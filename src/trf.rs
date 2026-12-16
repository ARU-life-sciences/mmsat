//! TRF's statistics for every array ([`TandemStats`]), and TRF's `.dat` layout ([`write_dat`];
//! `mmsat find --trf` writes `PREFIX.dat`).
//!
//! The statistics are those of Tandem Repeats Finder's `.dat` file (Benson 1999, and TRF's
//! documented output), worked out here from TRF's own output on *A. thaliana* Kew-1, run as a
//! black box (no TRF code is used or ported):
//!
//! - **Alignment.** The array is aligned to its consensus, wrapping around (each copy follows
//!   the last), from end to end of the array, with TRF's scores: match +2, mismatch −7, indel
//!   −7. The alignment may start at any position of the consensus: that position is the phase,
//!   and TRF prints the consensus from there. [`TandemStats::score`] is the alignment's score.
//!   Arrays over [`WHOLE_CELLS`] (length × consensus length) are aligned copy by copy instead,
//!   each copy at unit cost (bit-parallel, [`crate::align::Profile`]), and the same counts are
//!   taken from those alignments ([`TandemStats::whole`] is then false).
//! - **Copies** are the consensus positions the alignment covers (matches, mismatches and
//!   deletions) over the consensus length, in single precision.
//! - **Percent matches and indels** compare *adjacent copies*, not copies with the consensus.
//!   The alignment is cut into copies where it reaches the consensus's position 0 (the phase).
//!   Copy k and copy k + 1 are compared column by column through their alignments to the
//!   consensus: at each consensus position both cover, two bases are a match or a mismatch, a
//!   base and a deletion an indel, two deletions nothing; bases inserted after a consensus
//!   position that both cover are compared in order, and the surplus are indels. The
//!   percentages are truncated, as TRF's.
//! - **Composition** is the percentage of A, C, G and T among the array's A, C, G and T,
//!   truncated; **entropy** is the Shannon entropy of those four fractions, in bits (0 to 2).
//!
//! On 300 Kew-1 arrays, TRF's numbers recomputed from its consensus and sequence by these
//! rules agree for score 300/300, copies 299/300, percent matches and indels 293/300,
//! composition 300/300 and entropy 299/300.

use crate::align::{Ends, Profile};
use crate::seq::{DEC, NB};
use crate::{Array, Report};
use rayon::prelude::*;
use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// Score of a match in TRF's alignment.
pub const MATCH: i64 = 2;
/// Penalty of a mismatch.
pub const MISMATCH: i64 = 7;
/// Penalty of an inserted or deleted base.
pub const INDEL: i64 = 7;

/// Most cells (array length × consensus length) for one wraparound alignment of a whole array:
/// 16.8 million, which holds 16.8 MB of traceback. Longer arrays are aligned copy by copy.
pub const WHOLE_CELLS: usize = 1 << 24;

/// TRF's statistics of one array ([`crate::Report::tandem_stats`]); see the module docs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TandemStats {
    /// The consensus position (of [`Array::consensus`]) the array's first aligned base faces.
    pub phase: u32,
    /// Alignment of the array to its consensus: matched bases.
    pub matches: u64,
    /// Mismatched bases (N always mismatches).
    pub mismatches: u64,
    /// Array bases the consensus lacks.
    pub insertions: u64,
    /// Consensus bases the array lacks.
    pub deletions: u64,
    /// Adjacent copies compared through the alignment: matching bases.
    pub adj_matches: u64,
    /// Adjacent copies: mismatching bases.
    pub adj_mismatches: u64,
    /// Adjacent copies: a base against a gap.
    pub adj_indels: u64,
    /// The array's A, C, G, T and other bases.
    pub bases: [u64; 5],
    /// True when the whole array was aligned at once with TRF's scores; false when copy by
    /// copy at unit cost (arrays over [`WHOLE_CELLS`]).
    pub whole: bool,
}

impl TandemStats {
    /// Consensus positions covered (matches, mismatches, deletions) over `cons_len`, in single
    /// precision as TRF's copy number.
    pub fn copies(&self, cons_len: usize) -> f32 {
        ((self.matches + self.mismatches + self.deletions) as f64 / cons_len.max(1) as f64) as f32
    }

    /// TRF's alignment score: +2 a match, −7 a mismatch or indel. It can be negative for an
    /// array aligned copy by copy.
    pub fn score(&self) -> i64 {
        MATCH * self.matches as i64 - MISMATCH * self.mismatches as i64 - INDEL * (self.insertions + self.deletions) as i64
    }

    fn adj_cols(&self) -> u64 {
        self.adj_matches + self.adj_mismatches + self.adj_indels
    }

    /// TRF's percent matches: between adjacent copies, truncated (0 with fewer than two copies).
    pub fn pct_match(&self) -> u64 {
        (100 * self.adj_matches).checked_div(self.adj_cols()).unwrap_or(0)
    }

    /// TRF's percent indels: between adjacent copies, truncated.
    pub fn pct_indel(&self) -> u64 {
        (100 * self.adj_indels).checked_div(self.adj_cols()).unwrap_or(0)
    }

    /// Percent A, C, G and T among the array's A, C, G and T, truncated.
    pub fn composition(&self) -> [u64; 4] {
        let tot: u64 = self.bases[..4].iter().sum();
        std::array::from_fn(|i| (100 * self.bases[i]).checked_div(tot).unwrap_or(0))
    }

    /// Shannon entropy of the A, C, G and T fractions, in bits (0 to 2).
    pub fn entropy(&self) -> f64 {
        let tot: u64 = self.bases[..4].iter().sum();
        if tot == 0 {
            return 0.0;
        }
        // from +0: one base alone gives 0.00, not -0.00 (MS-08)
        self.bases[..4].iter().filter(|&&c| c > 0).fold(0.0, |e, &c| {
            let p = c as f64 / tot as f64;
            e - p * p.log2()
        })
    }

    /// Mismatches over aligned bases (matches and mismatches), in percent: RepeatMasker's
    /// percent divergence.
    pub fn pct_div(&self) -> f64 {
        pct(self.mismatches, self.matches + self.mismatches)
    }

    /// Deletions over the array bases in the alignment (matches, mismatches, insertions), in
    /// percent: RepeatMasker's percent deletions.
    pub fn pct_del(&self) -> f64 {
        pct(self.deletions, self.matches + self.mismatches + self.insertions)
    }

    /// Insertions over the array bases in the alignment, in percent: RepeatMasker's percent
    /// insertions.
    pub fn pct_ins(&self) -> f64 {
        pct(self.insertions, self.matches + self.mismatches + self.insertions)
    }
}

fn pct(a: u64, b: u64) -> f64 {
    if b == 0 { 0.0 } else { 100.0 * a as f64 / b as f64 }
}

/// An alignment column, in sequence order: a base against consensus position `j` (match or
/// mismatch), a base inserted, or consensus position `j` deleted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Col {
    Base(u32, u8),
    Ins(u8),
    Del(u32),
}

const EMPTY: u8 = 255;
const GAP: u8 = 254;

/// One copy as its alignment to the consensus puts it: the base (or [`GAP`]) at each consensus
/// position it covers, and the bases inserted after each.
struct CopyCols {
    sym: Vec<u8>,
    ins: Vec<Vec<u8>>,
    last: Option<usize>,
    touched: Vec<usize>,
}

impl CopyCols {
    fn new(m: usize) -> Self {
        Self { sym: vec![EMPTY; m], ins: vec![Vec::new(); m], last: None, touched: Vec::new() }
    }

    fn clear(&mut self) {
        for &j in &self.touched {
            self.sym[j] = EMPTY;
            self.ins[j].clear();
        }
        self.touched.clear();
        self.last = None;
    }
}

/// Counts from a stream of columns: the alignment against the consensus, and adjacent copies
/// against each other.
struct Acc<'a> {
    cons: &'a [u8],
    st: TandemStats,
    phase: Option<usize>,
    cur: CopyCols,
    prev: CopyCols,
    have_prev: bool,
}

impl<'a> Acc<'a> {
    fn new(cons: &'a [u8]) -> Self {
        let m = cons.len();
        Self { cons, st: TandemStats::default(), phase: None, cur: CopyCols::new(m), prev: CopyCols::new(m), have_prev: false }
    }

    /// Position `j` of the consensus counted from the phase (set by the first column that
    /// meets the consensus); a new copy starts where that is 0.
    fn rel(&mut self, j: usize) -> usize {
        let m = self.cons.len();
        let p = *self.phase.get_or_insert(j);
        let r = (j + m - p) % m;
        // (a position met twice in one copy, where copy-by-copy alignments leave a jump, also
        // starts a new copy)
        if (r == 0 && self.cur.last.is_some()) || self.cur.sym[r] != EMPTY {
            self.next_copy();
        }
        r
    }

    fn push(&mut self, c: Col) {
        match c {
            Col::Base(j, b) => {
                let j = j as usize;
                if b < NB && b == self.cons[j] {
                    self.st.matches += 1;
                } else {
                    self.st.mismatches += 1;
                }
                let r = self.rel(j);
                self.cur.sym[r] = b;
                self.cur.touched.push(r);
                self.cur.last = Some(r);
            }
            Col::Del(j) => {
                self.st.deletions += 1;
                let r = self.rel(j as usize);
                self.cur.sym[r] = GAP;
                self.cur.touched.push(r);
                self.cur.last = Some(r);
            }
            Col::Ins(b) => {
                self.st.insertions += 1;
                // bases before a copy's first column are never compared
                if let Some(l) = self.cur.last {
                    self.cur.ins[l].push(b);
                }
            }
        }
    }

    /// Compares the copy just finished with the one before it.
    fn next_copy(&mut self) {
        if self.have_prev {
            let (a, b) = (&self.prev, &self.cur);
            let (mut mm, mut mx, mut g) = (0u64, 0u64, 0u64);
            for &j in &b.touched {
                let (x, y) = (a.sym[j], b.sym[j]);
                if x == EMPTY {
                    continue;
                }
                match (x == GAP, y == GAP) {
                    (true, true) => {}
                    (true, false) | (false, true) => g += 1,
                    _ if x == y && x < NB => mm += 1,
                    _ => mx += 1,
                }
                let (p, q) = (&a.ins[j], &b.ins[j]);
                for (u, v) in p.iter().zip(q) {
                    if u == v && *u < NB {
                        mm += 1;
                    } else {
                        mx += 1;
                    }
                }
                g += p.len().abs_diff(q.len()) as u64;
            }
            self.st.adj_matches += mm;
            self.st.adj_mismatches += mx;
            self.st.adj_indels += g;
        }
        std::mem::swap(&mut self.prev, &mut self.cur);
        self.cur.clear();
        self.have_prev = true;
    }

    fn finish(mut self) -> TandemStats {
        if self.cur.last.is_some() {
            self.next_copy();
        }
        self.st.phase = self.phase.unwrap_or(0) as u32;
        self.st
    }
}

/// TRF's wraparound alignment of all of `t` to `c` (start at any position of `c`), its
/// columns to `f` in sequence order; `c` not empty.
fn wrap_whole(t: &[u8], c: &[u8], f: &mut impl FnMut(Col)) {
    const NEG: i32 = i32::MIN / 2;
    let (n, m) = (t.len(), c.len());
    let (ma, mi, id) = (MATCH as i32, MISMATCH as i32, INDEL as i32);
    // pointers of rows 1..=n: 1 diagonal, 2 insertion, 3 deletion
    let mut ptr = vec![0u8; n * m];
    let mut prev = vec![0i32; m];
    let mut cur = vec![NEG; m];
    let sc = |a: u8, cj: u8| if a < NB && a == cj { ma } else { -mi };
    for (i, &a) in t.iter().enumerate() {
        let p = &mut ptr[i * m..(i + 1) * m];
        // each state from the state before it (diagonal) or itself (insertion); the diagonal
        // wins ties
        let (d, u) = (prev[m - 1] + sc(a, c[m - 1]), prev[0] - id);
        (cur[0], p[0]) = if u > d { (u, 2) } else { (d, 1) };
        for (((x, q), w), &cj) in cur[1..].iter_mut().zip(&mut p[1..]).zip(prev.windows(2)).zip(&c[..m - 1]) {
            let (d, u) = (w[0] + sc(a, cj), w[1] - id);
            (*x, *q) = if u > d { (u, 2) } else { (d, 1) };
        }
        // deletions run forward around the ring: once from state 0, then over the wrap from
        // state m-1 to 0 as far as they still improve, at most once more round (as two
        // passes over the ring would)
        let mut run = cur[0];
        for (x, q) in cur[1..].iter_mut().zip(&mut p[1..]) {
            let v = run - id;
            if v > *x {
                (*x, *q) = (v, 3);
            }
            run = *x;
        }
        if run - id > cur[0] {
            (cur[0], p[0]) = (run - id, 3);
            let mut run = cur[0];
            let mut round = true;
            for (x, q) in cur[1..].iter_mut().zip(&mut p[1..]) {
                let v = run - id;
                if v <= *x {
                    round = false;
                    break;
                }
                (*x, *q, run) = (v, 3, v);
            }
            if round && run - id > cur[0] {
                (cur[0], p[0]) = (run - id, 3);
            }
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let mut j = (0..m).max_by_key(|&j| (prev[j], std::cmp::Reverse(j))).unwrap_or(0);
    let mut cols = Vec::with_capacity(n + n / 8);
    let mut i = n;
    while i > 0 {
        let back = if j == 0 { m - 1 } else { j - 1 };
        match ptr[(i - 1) * m + j] {
            1 => {
                cols.push(Col::Base(back as u32, t[i - 1]));
                i -= 1;
                j = back;
            }
            2 => {
                cols.push(Col::Ins(t[i - 1]));
                i -= 1;
            }
            _ => {
                cols.push(Col::Del(back as u32));
                j = back;
            }
        }
    }
    for c in cols.into_iter().rev() {
        f(c);
    }
}

/// The array's copies each aligned to the consensus at unit cost, columns to `f` in sequence
/// order (bases between or outside copies as insertions).
fn per_copy(a: &Array, s: &[u8], f: &mut impl FnMut(Col)) {
    let prof = Profile::new(&a.consensus);
    let mut scratch = Vec::new();
    let mut tb: Vec<(usize, Option<usize>)> = Vec::new();
    let n = a.copies.len();
    let mut pos = 0usize;
    for (ci, c) in a.copies.iter().enumerate() {
        let cs = (c.start as usize).clamp(a.start, a.end) - a.start;
        let ce = (c.end as usize).clamp(a.start, a.end) - a.start;
        let cs = cs.max(pos);
        if ce <= cs {
            continue;
        }
        for &b in &s[pos..cs] {
            f(Col::Ins(b));
        }
        let q = &s[cs..ce];
        let ends = match (ci == 0, ci + 1 == n) {
            (true, true) => Ends::Infix,
            (true, false) => Ends::FreeStart,
            (false, true) => Ends::FreeEnd,
            (false, false) => Ends::Global,
        };
        tb.clear();
        prof.align(q, ends, &mut scratch, |i, j| tb.push((i, j)));
        let mut qp = 0;
        for &(i, j) in tb.iter().rev() {
            match j {
                Some(j) => {
                    for &b in &q[qp..j] {
                        f(Col::Ins(b));
                    }
                    f(Col::Base(i as u32, q[j]));
                    qp = j + 1;
                }
                None => f(Col::Del(i as u32)),
            }
        }
        for &b in &q[qp..] {
            f(Col::Ins(b));
        }
        pos = ce;
    }
    for &b in &s[pos..] {
        f(Col::Ins(b));
    }
}

/// TRF's statistics of array `a`, whose bases (codes, the sequence's + strand) are `s`.
pub fn tandem_stats(a: &Array, s: &[u8]) -> TandemStats {
    let mut bases = [0u64; 5];
    for &b in s {
        bases[b.min(NB) as usize] += 1;
    }
    let m = a.consensus.len();
    if m == 0 || s.is_empty() {
        return TandemStats { bases, insertions: s.len() as u64, whole: true, ..TandemStats::default() };
    }
    let mut acc = Acc::new(&a.consensus);
    let t0 = std::time::Instant::now();
    let whole = s.len().saturating_mul(m) <= WHOLE_CELLS || a.copies.is_empty();
    if whole {
        wrap_whole(s, &a.consensus, &mut |c| acc.push(c));
    } else {
        per_copy(a, s, &mut |c| acc.push(c));
    }
    let (t, n, cells) = if whole { (&T_WHOLE, &N_WHOLE, &CELLS_WHOLE) } else { (&T_COPY, &N_COPY, &CELLS_COPY) };
    t.fetch_add(t0.elapsed().as_nanos() as u64, Relaxed);
    n.fetch_add(1, Relaxed);
    cells.fetch_add((s.len() * m) as u64, Relaxed);
    TandemStats { bases, whole, ..acc.finish() }
}

static T_WHOLE: AtomicU64 = AtomicU64::new(0);
static N_WHOLE: AtomicU64 = AtomicU64::new(0);
static CELLS_WHOLE: AtomicU64 = AtomicU64::new(0);
static T_COPY: AtomicU64 = AtomicU64::new(0);
static N_COPY: AtomicU64 = AtomicU64::new(0);
static CELLS_COPY: AtomicU64 = AtomicU64::new(0);

/// Totals of [`tandem_stats`] since the process started (a timing line, `-vv`): arrays, cells
/// (length × consensus length) and thread-seconds, aligned whole and copy by copy.
pub(crate) fn timing_summary() -> String {
    let f = |a: &AtomicU64| a.load(Relaxed);
    format!(
        "tandem stats (thread-seconds): whole {} arrays, {:.0}M cells, {:.2}s; copy by copy {} arrays, {:.0}M cells, {:.2}s",
        f(&N_WHOLE),
        f(&CELLS_WHOLE) as f64 / 1e6,
        f(&T_WHOLE) as f64 / 1e9,
        f(&N_COPY),
        f(&CELLS_COPY) as f64 / 1e6,
        f(&T_COPY) as f64 / 1e9
    )
}

/// The first lines of a `.dat` file, in TRF's shape (six lines, then two blank ones), naming
/// mmsat.
fn dat_banner(version: &str) -> String {
    format!(
        "Tandem repeats found by mmsat, in the .dat layout of Tandem Repeats Finder\n\nmmsat\n\
https://github.com/ARU-life-sciences/mmsat\nStatistics as TRF defines them: match 2, mismatch 7, indel 7\nVersion {version}\n\n\n"
    )
}

/// `w` gets one `.dat` line for array `a` (index `i` of `r`): start and end (1-based,
/// inclusive), period, copies, consensus size, percent matches, percent indels, score, percent
/// A, C, G, T, entropy, consensus (from the phase) and the array's sequence.
fn dat_line(w: &mut Vec<u8>, a: &Array, st: &TandemStats, seq: &[u8]) -> io::Result<()> {
    let m = a.consensus.len();
    let [pa, pc, pg, pt] = st.composition();
    write!(
        w,
        "{} {} {} {:.1} {m} {} {} {} {pa} {pc} {pg} {pt} {:.2} ",
        a.start + 1,
        a.end,
        a.period(),
        st.copies(m),
        st.pct_match(),
        st.pct_indel(),
        st.score(),
        st.entropy()
    )?;
    let p = st.phase as usize % m.max(1);
    w.extend(a.consensus[p..].iter().chain(&a.consensus[..p]).map(|&c| DEC[c.min(NB) as usize]));
    w.push(b' ');
    w.extend(seq.iter().map(|&c| DEC[c.min(NB) as usize]));
    w.push(b'\n');
    Ok(())
}

/// Writes TRF's `.dat` layout: a banner, then for every sequence (those without arrays too) a
/// `Sequence:` and a `Parameters:` line and one line per array (start, end, period, copies,
/// consensus size, % matches, % indels, score, % A C G T, entropy, consensus, sequence).
/// `params` is the text after `Parameters: `. Needs [`crate::Report::tandem_stats`] and
/// [`crate::Report::bases`] ([`crate::Params::tandem_stats`]); fails without them.
pub fn write_dat<W: Write>(w: &mut W, r: &Report, params: &str) -> io::Result<()> {
    let (Some(stats), Some(bases)) = (&r.tandem_stats, &r.bases) else {
        return Err(io::Error::other("write_dat needs Params::tandem_stats"));
    };
    w.write_all(dat_banner(env!("CARGO_PKG_VERSION")).as_bytes())?;
    let mut next = 0usize;
    for (si, s) in r.seqs.iter().enumerate() {
        if si > 0 {
            w.write_all(b"\n\n")?;
        }
        write!(w, "Sequence: {}\n\n\n\nParameters: {params}\n\n\n", s.name)?;
        let end = next + r.arrays[next..].partition_point(|a| a.seq == si);
        // lines on all threads, a window at a time
        for win in (next..end).collect::<Vec<_>>().chunks(4096) {
            let bufs: Vec<io::Result<Vec<u8>>> = win
                .par_iter()
                .map(|&i| {
                    let mut b = Vec::new();
                    let mut codes = Vec::new();
                    bases[i].unpack_into(&mut codes);
                    dat_line(&mut b, &r.arrays[i], &stats[i], &codes)?;
                    Ok(b)
                })
                .collect();
            for b in bufs {
                w.write_all(&b?)?;
            }
        }
        next = end;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::encode;
    use crate::Detector;
    use crate::packed::Packed;

    fn stats_of(seq: &str, cons: &str) -> TandemStats {
        let s = encode(seq.as_bytes());
        let a = Array::for_test(0, 0, s.len(), encode(cons.as_bytes()), Detector::Short);
        tandem_stats(&a, &s)
    }

    #[test]
    fn exact_copies_score_two_a_base_and_match_fully() {
        let st = stats_of(&"ACGTT".repeat(8), "ACGTT");
        assert_eq!((st.matches, st.mismatches, st.insertions, st.deletions), (40, 0, 0, 0));
        assert_eq!(st.score(), 80);
        assert_eq!(st.copies(5), 8.0);
        assert_eq!((st.pct_match(), st.pct_indel()), (100, 0));
        assert_eq!(st.composition(), [20, 20, 20, 40]);
        assert_eq!(format!("{:.2}", st.entropy()), "1.92");
        assert!(st.whole && st.phase == 0);
    }

    /// MS-08: an array of one base had entropy -0.00 in PREFIX.dat (the sum negated), where
    /// TRF prints 0.00: 149 of the 4,975 Kew-1 arrays both call at the same place differed only so.
    #[test]
    fn ms08_entropy_of_one_base_is_plus_zero() {
        let st = stats_of(&"A".repeat(30), "A");
        assert_eq!(format!("{:.2}", st.entropy()), "0.00");
        assert_eq!((st.copies(1), st.score(), st.composition()), (30.0, 60, [100, 0, 0, 0]));
    }

    #[test]
    fn the_phase_is_where_the_array_starts_in_the_consensus() {
        // starts at the consensus's third base
        let st = stats_of(&"GTTAC".repeat(6), "ACGTT");
        assert_eq!(st.phase, 2);
        assert_eq!((st.matches, st.score()), (30, 60));
    }

    #[test]
    fn adjacent_copies_are_compared_not_copies_with_the_consensus() {
        // a mismatch in copy 3 (of 5) shows in two comparisons (2-3, 3-4): 4 pairs of 10
        // columns, 18 matching
        let st = stats_of("ACGTACGTAC ACGTACGTAC ACGTTCGTAC ACGTACGTAC ACGTACGTAC".replace(' ', "").as_str(), "ACGTACGTAC");
        assert_eq!((st.matches, st.mismatches), (49, 1));
        assert_eq!((st.adj_matches, st.adj_mismatches, st.adj_indels), (38, 2, 0));
        assert_eq!((st.pct_match(), st.pct_indel()), (95, 0));
        assert_eq!(st.score(), 2 * 49 - 7);
        // a base inserted in copy 2: one indel against copy 1 and one against copy 3
        let st = stats_of("ACGTACGTAC ACGTAACGTAC ACGTACGTAC".replace(' ', "").as_str(), "ACGTACGTAC");
        assert_eq!((st.insertions, st.deletions), (1, 0));
        assert_eq!((st.adj_matches, st.adj_indels), (20, 2));
        assert_eq!((st.pct_match(), st.pct_indel()), (90, 9));
        // copies: consensus positions covered
        assert_eq!(st.copies(10), 3.0);
    }

    #[test]
    fn copy_by_copy_alignment_gives_the_same_counts_on_clean_arrays() {
        let seq = "ACGTACGTAC ACGTACGTAC ACGTTCGTAC ACGTACGTAC ACGTACGTAC".replace(' ', "");
        let s = encode(seq.as_bytes());
        let a = Array::for_test(0, 0, s.len(), encode(b"ACGTACGTAC"), Detector::Satellite);
        let mut acc = Acc::new(&a.consensus);
        per_copy(&a, &s, &mut |c| acc.push(c));
        let st = TandemStats { whole: false, ..acc.finish() };
        let whole = tandem_stats(&a, &s);
        assert_eq!((st.matches, st.mismatches, st.adj_matches, st.adj_mismatches), (whole.matches, whole.mismatches, 38, 2));
    }

    #[test]
    fn dat_layout_has_trf_shape() {
        let s = encode("GTTACGTTACGTTACGTTAC".as_bytes());
        let a = Array::for_test(0, 100, 120, encode(b"ACGTT"), Detector::Short);
        let st = tandem_stats(&a, &s);
        let mut r = Report::for_test(&["c1", "empty"], vec![a]);
        r.tandem_stats = Some(vec![st]);
        r.bases = Some(vec![Packed::new(&s)]);
        let mut out = Vec::new();
        write_dat(&mut out, &r, "2 7 7 80 10 50 10000").unwrap();
        let text = String::from_utf8(out).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        // banner 8, a block 7 (+ 1 array), 2 between blocks
        assert_eq!(lines.len(), 8 + 8 + 2 + 7);
        assert_eq!(lines[8], "Sequence: c1");
        assert_eq!(lines[12], "Parameters: 2 7 7 80 10 50 10000");
        // period: the median copy length; consensus from the phase (2)
        assert_eq!(lines[15], "101 120 5 4.0 5 100 0 40 20 20 20 40 1.92 GTTAC GTTACGTTACGTTACGTTAC");
        assert_eq!(lines[18], "Sequence: empty");
        assert!(text.ends_with("Parameters: 2 7 7 80 10 50 10000\n\n\n"));
        // a parser keyed on numeric lines of 15 fields
        let data: Vec<&str> = lines.iter().copied().filter(|l| l.split(' ').count() == 15 && l.as_bytes()[0].is_ascii_digit()).collect();
        assert_eq!(data.len(), 1);
    }

    /// TRF's own output lines (`.dat` or `-ngs`; path in MMSAT_TRF_LINES), each statistic
    /// recomputed from TRF's consensus and sequence by [`tandem_stats`]: agreement per column.
    /// Run with `--ignored --nocapture`.
    #[test]
    #[ignore]
    fn trf_lines_recomputed() {
        let Some(path) = std::env::var_os("MMSAT_TRF_LINES") else { return };
        let text = std::fs::read_to_string(path).unwrap();
        let rows: Vec<Vec<&str>> = text
            .lines()
            .map(|l| l.split(' ').collect::<Vec<_>>())
            .filter(|f| f.len() >= 15 && f[0].bytes().all(|b| b.is_ascii_digit()))
            .collect();
        let tally: Vec<[u64; 9]> = rows
            .par_iter()
            .map(|f| {
                let (cons, seq) = (encode(f[13].as_bytes()), encode(f[14].as_bytes()));
                let a = Array::for_test(0, 0, seq.len(), cons.clone(), Detector::Short);
                let st = tandem_stats(&a, &seq);
                let comp = st.composition();
                let want_comp: Vec<u64> = f[8..12].iter().map(|x| x.parse().unwrap()).collect();
                [
                    1,
                    st.whole as u64,
                    (st.score().to_string() == f[7]) as u64,
                    (format!("{:.1}", st.copies(cons.len())) == f[3]) as u64,
                    (st.pct_match().to_string() == f[5]) as u64,
                    (st.pct_indel().to_string() == f[6]) as u64,
                    (comp.to_vec() == want_comp) as u64,
                    (format!("{:.2}", st.entropy()) == f[12]) as u64,
                    (st.phase == 0) as u64,
                ]
            })
            .collect();
        let sum = tally.iter().fold([0u64; 9], |mut acc, t| {
            for (x, y) in acc.iter_mut().zip(t) {
                *x += y;
            }
            acc
        });
        let names = ["lines", "whole", "score", "copies", "pct_match", "pct_indel", "composition", "entropy", "phase 0"];
        for (n, v) in names.iter().zip(sum) {
            println!("{n}\t{v}/{}", sum[0]);
        }
    }

    /// Time per cell of the whole-array alignment (`cargo test --release -- --ignored --nocapture wrap_speed`).
    #[test]
    #[ignore]
    fn wrap_speed() {
        let mut x: u64 = 0x9e3779b97f4a7c15;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for &(m, n) in &[(2usize, 100_000usize), (20, 100_000), (171, 98_000), (1000, 16_000), (5000, 3_300)] {
            let unit: Vec<u8> = (0..m).map(|_| (rnd() % 4) as u8).collect();
            let s: Vec<u8> = (0..n).map(|i| if rnd() % 100 < 5 { (rnd() % 4) as u8 } else { unit[i % m] }).collect();
            let a = Array::for_test(0, 0, n, unit.clone(), Detector::Satellite);
            let t = std::time::Instant::now();
            let reps = 3;
            let mut sc = 0;
            for _ in 0..reps {
                sc += tandem_stats(&a, &s).score();
            }
            let e = t.elapsed().as_secs_f64() / reps as f64;
            println!("m {m} n {n}: {:.1} ms, {:.2} ns/cell (score {})", e * 1e3, e * 1e9 / (n * m) as f64, sc / reps);
        }
    }
}
