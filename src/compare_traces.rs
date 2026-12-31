//! Traces of the families a group has no arrays of (`mmsat compare
//! --traces`).
//!
//! The library hypothesis (Fry & Salser 1977, Cell 12:1069) holds that
//! related genomes share a library of satellites in very different
//! abundances, so a family [`crate::compare`] finds in some groups and not
//! in others may survive in the others below `find`'s thresholds
//! (`--min-len`, `--min-copies`): as single copies, or arrays of two or
//! three. A [`Tracer`] reads each group's sequences again and looks for
//! copies of the consensus of every family that group has no arrays of, and
//! of a shuffle of it (the null), in the same way:
//!
//! - **Seeds**: exact k-mers shared with the consensus read circularly, on
//!   either strand: 12-mers for consensuses under 64 bp, 14-mers for longer
//!   ones. A k-mer that repeats with a period of 6 bp or less (a
//!   microsatellite) is not a seed. Before a seed is extended, its diagonal
//!   must match at 40% or more of up to 32 bases on each side (random
//!   sequence matches at about 25%).
//! - **Extension**: gapped X-drop alignment from the seed, both ways, along
//!   the consensus repeated, so a trace can start at any rotation and run
//!   over several copies. A match scores 1 − t and an edit (mismatch,
//!   insertion or deletion) −t, t being the trace identity (0.7), so a
//!   stretch scores above 0 when more than t of its columns match; an
//!   extension stops once it falls ten edits' worth below its best.
//! - **A trace** is the best-scoring stretch through a seed when it covers
//!   at least [`TraceParams::min_span`] (0.85) of a consensus length at an
//!   identity, 1 − edits / longer length, of t or more. Its copies are its
//!   length in consensus lengths, rounded down after adding 1 − `min_span`.
//!   Of overlapping traces of one family the higher-scoring is kept.
//! - **The null**: each consensus shuffled keeping its circular
//!   dinucleotide counts (a random Euler circuit, as Altschul & Erickson
//!   1985 and Kandel et al. 1996 shuffle), drawn again (up to 20 times)
//!   while it still matches the consensus at t; seeded. It is searched in
//!   the same sequences the same way, so its traces are those chance and
//!   composition give a sequence of that length and make-up.
//!
//! Each trace is placed against the arrays `find` reported in its group
//! (any family, [`ArraySpan`]): a trace inside another family's array says
//! a related family is there in arrays of its own.

use crate::align::max_cost;
use crate::compare::Comparison;
use crate::seq::{Sequence, revcomp};
use crate::templates::circular_distance;
use rayon::prelude::*;
use std::io::{self, Write};
use std::sync::Arc;
use std::time::Instant;

/// Where an array lies on its input, as `find` reported it: its sequence
/// (index into the input's sequences), start and end (0-based, half-open)
/// and family in that input's own run. [`crate::compare::Comparer`] keeps
/// them when asked to ([`crate::compare::Comparer::keep_array_spans`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ArraySpan {
    /// Sequence index in the input.
    pub seq: u32,
    /// Start.
    pub start: u32,
    /// End (exclusive).
    pub end: u32,
    /// The array's family: in its input's own run (its `F` number − 1) as
    /// kept, then, in [`crate::compare::Comparison::array_spans`], the
    /// input's family in the comparison ([`crate::compare::Member::family`];
    /// `u32::MAX` for none).
    pub family: u32,
}

/// Settings of a [`Tracer`].
#[derive(Clone, Debug)]
pub struct TraceParams {
    /// Families with shorter consensuses are not looked for (default 20
    /// bp; at least 13).
    pub min_unit: usize,
    /// Families with longer consensuses are not looked for (default
    /// 5,000 bp, `mmsat compare`'s `--max-unit`).
    pub max_unit: usize,
    /// Families with fewer bases in arrays, over all groups, are not
    /// looked for (default 10,000).
    pub min_bp: usize,
    /// Lowest identity of a trace to the consensus repeated, 1 − edits /
    /// longer length; also where the alignment's score breaks even
    /// (default 0.7).
    pub min_identity: f64,
    /// Shortest trace, as a fraction of the consensus length (default 0.85,
    /// 1 − `mmsat compare`'s `--match-len-diff`).
    pub min_span: f64,
    /// A trace whose middle lies within this fraction of its sequence's
    /// length of either end is terminal (default 0.05).
    pub terminal: f64,
    /// Seed of the shuffles (default 1); with the family's consensus it
    /// fixes each family's null, whatever the family's number.
    pub seed: u64,
}

impl Default for TraceParams {
    fn default() -> Self {
        Self { min_unit: 20, max_unit: 5_000, min_bp: 10_000, min_identity: 0.7, min_span: 0.85, terminal: 0.05, seed: 1 }
    }
}

/// The traces of one family in one group that has no arrays of it.
#[derive(Clone, Debug, PartialEq)]
pub struct TraceRow {
    /// Index into [`Comparison::families`].
    pub family: usize,
    /// Index into [`Comparison::groups`].
    pub group: usize,
    /// Traces found.
    pub traces: usize,
    /// Copies in them, in consensus lengths.
    pub copies: usize,
    /// Bases they cover.
    pub bp: usize,
    /// Sequences with traces.
    pub sequences: usize,
    /// Highest identity of a trace (NaN with none).
    pub best_identity: f64,
    /// Median identity (the upper middle; NaN with none).
    pub median_identity: f64,
    /// Copies in the longest trace.
    pub longest: usize,
    /// Traces whose middle lies within [`TraceParams::terminal`] of their
    /// sequence's length of either end.
    pub terminal: usize,
    /// Traces whose middle lies inside an array `find` reported in the
    /// group.
    pub in_arrays: usize,
    /// The family across inputs of the arrays holding most of those traces
    /// (index into [`Comparison::families`]; ties to the lower index).
    pub array_family: Option<usize>,
    /// Traces of the null (the shuffled consensus).
    pub null_traces: usize,
    /// Copies in them.
    pub null_copies: usize,
    /// Highest identity of a null trace (NaN with none).
    pub null_best_identity: f64,
    /// Copies in the longest null trace.
    pub null_longest: usize,
    /// Traces of higher identity than every null trace (all of them when
    /// the null has none).
    pub above_null: usize,
}

/// What a [`Tracer`] found.
#[derive(Clone, Debug, Default)]
pub struct Traces {
    /// One row per family looked for and group without arrays of it, by
    /// family, then group.
    pub rows: Vec<TraceRow>,
    /// Families looked for.
    pub families: usize,
    /// Bases of the sequences searched.
    pub bp: usize,
    /// Seconds spent searching: in [`Tracer::add_sequences`], and in
    /// [`Tracer::add_file`] from the first batch's search starting to the
    /// last one's ending (reading the next batch goes on meanwhile).
    pub search_s: f64,
    /// Seeds extended.
    pub extensions: u64,
    /// Alignment cells computed in extensions.
    pub cells: u64,
    /// Seconds of the longest piece searched on one thread (a sequence is
    /// searched in pieces of about 1 Mb, each ending outside arrays).
    pub longest_piece_s: f64,
}

// ---------------------------------------------------------------------
// Settings of the search

/// Consensuses shorter than this get the short seeds.
const SHORT_LEN: usize = 64;
/// Seed lengths.
const K_SHORT: usize = 12;
const K_LONG: usize = 14;
// a seed start's k-mer and index share a word in `Search::scan`
const _: () = assert!(K_SHORT < K_LONG && K_LONG <= 15);
/// Bases of a k-mer that pick its bucket in an index.
const PREFIX: usize = 10;
/// k-mers repeating with this period or less are no seeds.
const MASK_PERIOD: usize = 6;
/// Bases looked at on each side of a seed before it is extended, and the
/// share of them that must match (2/5).
const DIAG_SIDE: usize = 32;
/// An extension stops this many edits' worth below its best score.
const XDROP_EDITS: i32 = 10;
/// Sequences are searched in pieces of this length on all threads.
const CHUNK: usize = 1 << 20;
/// An extension keeps within this many consensus lengths of its seed, or
/// [`WINDOW`] bases if more, on each side ...
const WINDOW_COPIES: usize = 4;
const WINDOW: usize = 300;
/// ... and after this many failed extensions in one array, or a trace,
/// the rest of the array is passed over (for that pattern).
const ARRAY_TRIES: u32 = 4;
/// Outside arrays, a seed of a consensus of at least this length is
/// extended only when an earlier seed of it on about the same diagonal
/// lies far enough back ([`gate`]) ...
const GATE_LEN: usize = 850;
/// ... at least 0.85 consensus lengths less twice this many bases, or a
/// fifth of the length if more, back (what a trace's ends may hold
/// without a seed) ...
const GATE_SLACK: usize = 250;
/// ... remembering this many earlier seeds a pattern.
const GATE_SEEDS: usize = 8;
/// Shuffles drawn for a null that does not match its consensus.
const NULL_TRIES: usize = 20;
/// Score of a cell out of reach.
const NEG: i32 = i32::MIN / 4;

/// Seed length for a consensus of `l` bp.
fn seed_k(l: usize) -> usize {
    if l < SHORT_LEN { K_SHORT } else { K_LONG }
}

/// The alignment's scores: a match `m`, an edit `-e`, the X-drop `x`.
#[derive(Clone, Copy, Debug)]
struct Scores {
    m: i32,
    e: i32,
    x: i32,
}

impl Scores {
    fn new(t: f64) -> Self {
        let m = ((1.0 - t) * 100.0).round().max(1.0) as i32;
        let e = (t * 100.0).round().max(1.0) as i32;
        Self { m, e, x: XDROP_EDITS * e }
    }
}

// ---------------------------------------------------------------------
// The null: a dinucleotide shuffle

/// splitmix64, seeded per family.
struct Rng(u64);

impl Rng {
    /// The stream of the family of key `key` (its consensus's hash) under `seed`.
    fn new(seed: u64, key: u64) -> Self {
        Rng(seed ^ key.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// A shuffle of the circular sequence `s` with the same circular
/// dinucleotide counts: a random Euler circuit of its dinucleotide graph
/// from `s[0]`, each base's last exit drawn to form a tree towards `s[0]`
/// (Wilson's random walks) and its other exits shuffled. A sequence with
/// codes above 3, or under 3 bp, is shuffled base by base.
fn shuffle_dinucleotides(s: &[u8], rng: &mut Rng) -> Vec<u8> {
    let l = s.len();
    if l < 3 || s.iter().any(|&c| c > 3) {
        let mut v = s.to_vec();
        for i in (1..l).rev() {
            v.swap(i, rng.below(i + 1));
        }
        return v;
    }
    let mut out: [Vec<u8>; 4] = Default::default();
    for i in 0..l {
        out[s[i] as usize].push(s[(i + 1) % l]);
    }
    let root = s[0] as usize;
    let mut in_tree = [false; 4];
    in_tree[root] = true;
    let mut next = [0usize; 4];
    for u in 0..4 {
        if out[u].is_empty() {
            continue;
        }
        let mut v = u;
        while !in_tree[v] {
            next[v] = rng.below(out[v].len());
            v = out[v][next[v]] as usize;
        }
        let mut v = u;
        while !in_tree[v] {
            in_tree[v] = true;
            v = out[v][next[v]] as usize;
        }
    }
    for (u, e) in out.iter_mut().enumerate() {
        if e.is_empty() {
            continue;
        }
        let last = (u != root).then(|| e.swap_remove(next[u]));
        for i in (1..e.len()).rev() {
            e.swap(i, rng.below(i + 1));
        }
        e.extend(last);
    }
    let mut used = [0usize; 4];
    let mut v = Vec::with_capacity(l);
    let mut cur = root;
    for _ in 0..l {
        v.push(cur as u8);
        let nx = out[cur][used[cur]];
        used[cur] += 1;
        cur = nx as usize;
    }
    v
}

/// The null of consensus `p`: a dinucleotide shuffle that does not match
/// `p` (any rotation, either strand) at identity `t`, drawn up to
/// [`NULL_TRIES`] times (the last one otherwise).
fn null_of(p: &[u8], t: f64, rng: &mut Rng) -> Vec<u8> {
    let l = p.len();
    let k = max_cost(l, l, t);
    let prc = revcomp(p);
    let mut s = Vec::new();
    for _ in 0..NULL_TRIES {
        s = shuffle_dinucleotides(p, rng);
        let alike = k.is_some_and(|k| circular_distance(&s, p, k).is_some() || circular_distance(&s, &prc, k).is_some());
        if !alike {
            break;
        }
    }
    s
}

// ---------------------------------------------------------------------
// Seed indices

/// A family looked for: its consensus, reverse complement, null and the
/// null's reverse complement (`pats`, which 0 to 3), each reversed and
/// [`tailed`] (`rev`, for extending leftwards) and each read circularly from
/// [`DIAG_SIDE`] bases before its start to [`DIAG_SIDE`] + [`K_LONG`] after
/// its end (`ext`, for [`diagonal_ok`], and from `DIAG_SIDE` on, tailed, for
/// extending rightwards).
struct Fam {
    pats: [Vec<u8>; 4],
    rev: [Vec<u8>; 4],
    ext: [Vec<u8>; 4],
}

/// Bases of a pattern repeated after it for [`xdrop`], which reads them
/// four at a time.
const PAT_TAIL: usize = 8;

/// Pattern `p` followed by its first [`PAT_TAIL`] bases (read circularly).
fn tailed(p: &[u8]) -> Vec<u8> {
    (0..p.len() + PAT_TAIL).map(|i| p[i % p.len()]).collect()
}

/// Pattern `p` read circularly from [`DIAG_SIDE`] bases before its start to
/// [`DIAG_SIDE`] + [`K_LONG`] bases after its end: `ext[DIAG_SIDE + i]` is
/// `p[i mod l]`.
fn extended(p: &[u8]) -> Vec<u8> {
    let l = p.len();
    (0..l + 2 * DIAG_SIDE + K_LONG).map(|i| p[(i + l * DIAG_SIDE - DIAG_SIDE) % l]).collect()
}

impl Fam {
    /// The family of consensus `p` and null `null`.
    fn new(p: Vec<u8>, null: Vec<u8>) -> Self {
        let (prc, nrc) = (revcomp(&p), revcomp(&null));
        let pats = [p, prc, null, nrc];
        let rev = pats.clone().map(|mut v| {
            v.reverse();
            tailed(&v)
        });
        let ext = [0, 1, 2, 3].map(|w| extended(&pats[w]));
        Fam { pats, rev, ext }
    }
}

/// A pattern of a group's index: the row it counts for, its family (index
/// into [`Tracer::fams`]) and which of the family's four patterns.
#[derive(Clone, Copy)]
struct PatRef {
    row: u32,
    fam: u32,
    which: u8,
}

/// The k-mers of some patterns, in buckets by their first [`PREFIX`]
/// bases; each entry packs the rest of the k-mer (top 8 bits), the pattern
/// (24 bits) and the offset in it (32 bits), sorted. `present` has a bit
/// for each k-mer's first [`PRESENT_BITS`] / 2 bases (all of a 12-mer, the
/// first 13 of a 14-mer), set when some entry starts so: a k-mer whose bit
/// is clear has no entries, and is passed over without reading its bucket.
struct KIndex {
    k: usize,
    starts: Vec<u32>,
    entries: Vec<u64>,
    present: Vec<u64>,
}

/// Bits of a k-mer that pick its bit in [`KIndex::present`] (2^26 bits, 8
/// MB, at most).
const PRESENT_BITS: usize = 26;

impl KIndex {
    fn build(k: usize, mut items: Vec<(u32, u32, u32)>) -> Self {
        if items.is_empty() {
            return KIndex { k, starts: Vec::new(), entries: Vec::new(), present: Vec::new() };
        }
        items.sort_unstable();
        let sb = 2 * (k - PREFIX);
        let mut starts = vec![0u32; (1 << (2 * PREFIX)) + 1];
        for &(km, _, _) in &items {
            starts[(km >> sb) as usize + 1] += 1;
        }
        for i in 1..starts.len() {
            starts[i] += starts[i - 1];
        }
        let low = (1u64 << sb) - 1;
        let entries = items.iter().map(|&(km, p, o)| ((km as u64 & low) << 56) | ((p as u64) << 32) | o as u64).collect();
        let mut x = KIndex { k, starts, entries, present: vec![0u64; (1usize << (2 * k).min(PRESENT_BITS)).div_ceil(64)] };
        for &(km, _, _) in &items {
            let b = x.present_bit(km);
            x.present[b >> 6] |= 1 << (b & 63);
        }
        x
    }

    fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The bit of k-mer `km` in `present`.
    #[inline]
    fn present_bit(&self, km: u32) -> usize {
        (km >> ((2 * self.k).saturating_sub(PRESENT_BITS))) as usize
    }

    /// Asks for the word of [`KIndex::present`] holding k-mer `km`'s bit
    /// to be brought into the cache (on x86-64; nothing elsewhere).
    #[inline]
    fn want(&self, km: u32) {
        #[cfg(target_arch = "x86_64")]
        if let Some(w) = self.present.get(self.present_bit(km) >> 6) {
            // SAFETY: a prefetch reads nothing and cannot fault
            #[allow(unused_unsafe)]
            unsafe {
                std::arch::x86_64::_mm_prefetch::<{ std::arch::x86_64::_MM_HINT_T0 }>(w as *const u64 as *const i8);
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = km;
    }

    /// False when no entry has k-mer `km` (true may still have none).
    #[inline]
    fn may_have(&self, km: u32) -> bool {
        let b = self.present_bit(km);
        (self.present[b >> 6] >> (b & 63)) & 1 != 0
    }

    /// The entries of k-mer `km`'s bucket (`entries[lo..hi]`).
    #[inline]
    fn bucket(&self, km: u32) -> (u32, u32) {
        let b = (km >> (2 * (self.k - PREFIX))) as usize;
        (self.starts[b], self.starts[b + 1])
    }

    /// The part of `km` an entry keeps.
    #[inline]
    fn suffix(&self, km: u32) -> u64 {
        km as u64 & ((1u64 << (2 * (self.k - PREFIX))) - 1)
    }

    /// The k-mer part of an entry.
    #[inline]
    fn suffix_of(&self, e: u64) -> u64 {
        e >> 56
    }

    /// `f(pattern, offset)` for each entry of k-mer `km` in its bucket,
    /// `entries[lo..hi]`.
    #[inline]
    fn each(&self, lo: u32, hi: u32, km: u32, mut f: impl FnMut(u32, u32)) {
        let suf = self.suffix(km);
        for &e in &self.entries[lo as usize..hi as usize] {
            let s = self.suffix_of(e);
            if s == suf {
                f(((e >> 32) & 0xFF_FFFF) as u32, e as u32);
            } else if s > suf {
                break;
            }
        }
    }
}

/// True when the k-mer repeats with a period of [`MASK_PERIOD`] or less.
fn periodic(km: u32, k: usize) -> bool {
    (1..=MASK_PERIOD).any(|p| ((km ^ (km >> (2 * p))) as u64) & ((1u64 << (2 * (k - p))) - 1) == 0)
}

/// The seeds of pattern `p` (read circularly) as (k-mer, pattern, offset).
fn pattern_kmers(p: &[u8], k: usize, pat: u32, items: &mut Vec<(u32, u32, u32)>) {
    let l = p.len();
    'o: for o in 0..l {
        let mut km = 0u32;
        for t in 0..k {
            let c = p[(o + t) % l];
            if c > 3 {
                continue 'o;
            }
            km = (km << 2) | c as u32;
        }
        if !periodic(km, k) {
            items.push((km, pat, o as u32));
        }
    }
}

/// A group's patterns and their seeds.
struct GroupIndex {
    pats: Vec<PatRef>,
    short: KIndex,
    long: KIndex,
}

impl GroupIndex {
    /// The index of the four patterns of each family `fams[fam]` of
    /// `rows`, (row, fam) pairs.
    fn build(fams: &[Fam], rows: impl Iterator<Item = (usize, usize)>) -> Self {
        let mut pats = Vec::new();
        let (mut short, mut long) = (Vec::new(), Vec::new());
        for (ri, fam) in rows {
            for which in 0..4u8 {
                let p = &fams[fam].pats[which as usize];
                let k = seed_k(p.len());
                pattern_kmers(p, k, pats.len() as u32, if k == K_SHORT { &mut short } else { &mut long });
                pats.push(PatRef { row: ri as u32, fam: fam as u32, which });
            }
        }
        assert!(pats.len() < 1 << 24, "too many patterns for one group");
        GroupIndex { pats, short: KIndex::build(K_SHORT, short), long: KIndex::build(K_LONG, long) }
    }
}

// ---------------------------------------------------------------------
// Search

/// A trace found by one seed: its pattern (in the group's index), place,
/// consensus bases covered, edits and score.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Hit {
    pat: u32,
    start: u32,
    end: u32,
    span: u32,
    edits: u32,
    score: i32,
}

/// Where an extension's best score is: text and pattern bases taken, edits
/// on the way, the score.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct End {
    text: usize,
    cons: usize,
    edits: u32,
    score: i32,
}

/// Per-thread scratch, and the work done: extensions and alignment cells.
#[derive(Default)]
struct Scratch {
    skip: Vec<u32>,
    /// per pattern: the array (its index + 1) of the last extensions, and
    /// how many failed there
    tries: Vec<(u32, u32)>,
    prev: Vec<i64>,
    cur: Vec<i64>,
    looks: Vec<Look>,
    /// the seed starts of a batch kept for looking up, packed ([`Search::scan`])
    cands: Vec<u64>,
    extensions: u64,
    cells: u64,
    /// per pattern, [`GATE_SEEDS`] earlier seeds (place, diagonal) for
    /// [`gate`]; place `u32::MAX` when free
    anchors: Vec<(u32, u32)>,
}

/// A seed start to look up: its place, index (0 short, 1 long), k-mer, its
/// bucket's entries and the first of them.
#[derive(Clone, Copy, Default)]
struct Look {
    g: u32,
    n: u8,
    km: u32,
    lo: u32,
    hi: u32,
    first: u64,
}

/// Seed starts looked up at once.
const LOOK_BATCH: usize = 2048;

/// How many bases ahead of the seed starts being looked up the bits of
/// [`KIndex::present`] are asked for (their reads miss the cache, and the
/// next start's place in the batch waits on each).
const PRESENT_AHEAD: usize = 32;

/// The better of two cells: higher score, then fewer edits.
#[cfg(test)]
fn better(a: (i32, u32), b: (i32, u32)) -> (i32, u32) {
    if b.0 > a.0 || (b.0 == a.0 && b.1 < a.1) { b } else { a }
}

/// [`xdrop`] as first written, cell by cell: the reference it is tested
/// against.
#[cfg(test)]
fn xdrop_ref<const FWD: bool>(seq: &[u8], base: usize, pat: &[u8], start: usize, s: Scores) -> (End, u64) {
    let l = pat.len();
    let n = if FWD { seq.len() - base } else { base };
    let (mut prev, mut cur) = (Vec::new(), Vec::new());
    let mut cells = 0u64;
    let mut j = 0i32;
    while j * s.e <= s.x {
        prev.push((-j * s.e, j as u32));
        j += 1;
    }
    let mut plo = 0usize;
    let mut best = End::default();
    for i in 1..=n {
        let tb = if FWD { seq[base + i - 1] } else { seq[base - i] };
        let phi = plo + prev.len() - 1;
        cur.clear();
        let mut jj = plo;
        // the pattern base of column jj - 1
        let mut q = (start + jj + l - 1) % l;
        loop {
            let mut v = (NEG, 0u32);
            if jj > plo && jj - 1 <= phi {
                let (ps, pe) = prev[jj - 1 - plo];
                v = if tb < 4 && tb == pat[q] { (ps + s.m, pe) } else { (ps - s.e, pe + 1) };
            }
            if jj <= phi {
                let (ps, pe) = prev[jj - plo];
                v = better(v, (ps - s.e, pe + 1));
            }
            if let Some(&(cs, ce)) = cur.last() {
                v = better(v, (cs - s.e, ce + 1));
            }
            if v.0 < best.score - s.x {
                v = (NEG, 0);
            } else if v.0 > best.score {
                best = End { text: i, cons: jj, edits: v.1, score: v.0 };
            }
            cur.push(v);
            cells += 1;
            if jj > phi && v.0 == NEG {
                break;
            }
            jj += 1;
            q = if q + 1 == l { 0 } else { q + 1 };
        }
        let lead = cur.iter().take_while(|c| c.0 == NEG).count();
        if lead == cur.len() {
            break;
        }
        while cur.last().is_some_and(|c| c.0 == NEG) {
            cur.pop();
        }
        cur.drain(..lead);
        plo += lead;
        std::mem::swap(&mut prev, &mut cur);
    }
    (best, cells)
}

/// A cell (score, edits) packed so that the better of two cells, higher
/// score then fewer edits, is the larger number.
#[inline(always)]
fn pack(score: i32, edits: u32) -> i64 {
    ((score as i64) << 32) + (EDITS_TOP - edits as i64)
}

/// Edits below this fit a packed cell.
const EDITS_TOP: i64 = 1 << 31;

/// A cell out of reach.
const NEG_CELL: i64 = ((NEG as i64) << 32) + EDITS_TOP;

/// Gapped X-drop extension of the text from `base` (forwards with `FWD`,
/// else backwards from `base - 1`) against a pattern repeated from `start`
/// (`pat` is the pattern [`tailed`]): rows are text bases, columns pattern
/// bases, cells (score, edits) on the best path (higher score, then fewer
/// edits; packed, [`pack`]); a cell more than `s.x` under the best so far
/// is out of reach. Returns where the best score is (the start when nothing
/// beats 0). With AVX2 four cells of a row at a time ([`xdrop_avx2`]),
/// otherwise one by one ([`xdrop_scalar`]); the same cells and answer.
#[inline]
fn xdrop<const FWD: bool>(seq: &[u8], base: usize, pat: &[u8], start: usize, s: Scores, sc: &mut Scratch) -> End {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU has AVX2
        return unsafe { xdrop_avx2::<FWD>(seq, base, pat, start, s, sc) };
    }
    xdrop_scalar::<FWD>(seq, base, &pat[..pat.len() - PAT_TAIL], start, s, sc)
}

/// [`xdrop`] cell by cell along each row (`pat` the pattern itself).
fn xdrop_scalar<const FWD: bool>(seq: &[u8], base: usize, pat: &[u8], start: usize, s: Scores, sc: &mut Scratch) -> End {
    let l = pat.len();
    let n = if FWD { seq.len() - base } else { base };
    let (mp, ep) = ((s.m as i64) << 32, ((s.e as i64) << 32) + 1);
    let (prev, cur) = (&mut sc.prev, &mut sc.cur);
    let mut cells = 0u64;
    prev.clear();
    let mut j = 0i32;
    while j * s.e <= s.x {
        prev.push(pack(-j * s.e, j as u32));
        j += 1;
    }
    // the cells of the row above are prev[lo..hi], from column plo
    let (mut lo, mut hi, mut plo) = (0usize, prev.len(), 0usize);
    let mut best = End::default();
    // a cell under this (packed) is out of reach, NEG_CELL
    let mut thr = ((best.score - s.x) as i64) << 32;
    for i in 1..=n {
        let tb = if FWD { seq[base + i - 1] } else { seq[base - i] };
        // without a branch (matches off the path come at random)
        let tb = if tb < 4 { tb } else { u8::MAX };
        let step = |q: usize| -ep + (-((tb == pat[q]) as i64) & (mp + ep));
        let p = &prev[lo..hi];
        cur.clear();
        // the first and last cells in reach
        let (mut first, mut last) = (usize::MAX, 0usize);
        // settles a cell and keeps it; one above the best moves it. What a
        // cell passes to its right is its value before settling: one out of
        // reach passes less than the threshold less a gap, which is out of
        // reach whatever comes from above, so the cells are the same.
        macro_rules! put {
            ($v:expr, $jj:expr) => {{
                let v: i64 = $v;
                if v < thr {
                    cur.push(NEG_CELL);
                } else {
                    let sv = (v >> 32) as i32;
                    if sv > best.score {
                        best = End { text: i, cons: $jj, edits: (EDITS_TOP - (v & 0xFFFF_FFFF)) as u32, score: sv };
                        thr = ((sv - s.x) as i64) << 32;
                    }
                    if first == usize::MAX {
                        first = cur.len();
                    }
                    last = cur.len();
                    cur.push(v);
                }
            }};
        }
        // column plo: from above only
        let mut left = p[0] - ep;
        put!(left, plo);
        // the pattern base of column plo, then on: diagonal, above, left
        let mut q = (start + plo) % l;
        for (t, w) in p.windows(2).enumerate() {
            left = (w[0] + step(q)).max(w[1] - ep).max(left - ep);
            put!(left, plo + t + 1);
            q = if q + 1 == l { 0 } else { q + 1 };
        }
        // one column past the row above: diagonal and left; then left only
        let mut jj = plo + p.len();
        left = (p[p.len() - 1] + step(q)).max(left - ep);
        put!(left, jj);
        while left >= thr {
            jj += 1;
            left -= ep;
            put!(left, jj);
        }
        cells += cur.len() as u64;
        if first == usize::MAX {
            break;
        }
        (lo, hi) = (first, last + 1);
        plo += first;
        std::mem::swap(prev, cur);
    }
    sc.cells += cells;
    best
}

/// Cells held out of reach before each row of [`xdrop_avx2`] (the cell
/// left of a row's first reads one), and written out of reach after it (a
/// row reads up to three cells past the last in reach of the row above).
#[cfg(target_arch = "x86_64")]
const ROW_PAD: usize = 4;

/// [`xdrop`] four cells of a row at a time. The diagonal and vertical moves
/// of four columns are taken at once; the moves along the row, each cell's
/// left neighbour less a gap, are a running maximum (cell x gets the maximum
/// over y <= x of d_y − gap·(x − y)); and a cell is out of reach when it is
/// more than `s.x` under the running maximum of the cells up to it and the
/// best before the row, which is the threshold the cell-by-cell order settles
/// it with. The row's best is its first cell of the highest score, if above
/// the best before. Cells past one beyond the row above come one by one as in
/// [`xdrop_scalar`]. A row's cells are held from [`ROW_PAD`] in `sc.prev` and
/// `sc.cur`, with cells out of reach before and after.
///
/// # Safety
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn xdrop_avx2<const FWD: bool>(seq: &[u8], base: usize, pat: &[u8], start: usize, s: Scores, sc: &mut Scratch) -> End {
    use std::arch::x86_64::*;
    let l = pat.len() - PAT_TAIL;
    let n = if FWD { seq.len() - base } else { base };
    let (mp, ep) = ((s.m as i64) << 32, ((s.e as i64) << 32) + 1);
    let nx = (s.x / s.e) as usize;
    let (prev, cur) = (&mut sc.prev, &mut sc.cur);
    let mut cells = 0u64;
    // row 0: deletions along the pattern, while in reach
    let need0 = ROW_PAD + nx + 1 + ROW_PAD;
    if prev.len() < need0 {
        prev.resize(need0, NEG_CELL);
    }
    if cur.len() < ROW_PAD {
        cur.resize(ROW_PAD, NEG_CELL);
    }
    prev[..ROW_PAD].fill(NEG_CELL);
    cur[..ROW_PAD].fill(NEG_CELL);
    for j in 0..=nx {
        prev[ROW_PAD + j] = pack(-(j as i32) * s.e, j as u32);
    }
    prev[ROW_PAD + nx + 1..need0].fill(NEG_CELL);
    // the cells of the row above are prev[ROW_PAD + lo..ROW_PAD + hi], from
    // column plo
    let (mut lo, mut hi, mut plo) = (0usize, nx + 1, 0usize);
    let mut best = End::default();
    let mut thr = ((best.score - s.x) as i64) << 32;
    // the pattern base before column plo (taken by the diagonal move into
    // column plo, which has none)
    let mut qb = (start + l - 1) % l;
    // SAFETY: the loads read prev from ROW_PAD + lo − 1 to ROW_PAD + hi + 3,
    // inside the row above and the out-of-reach cells around it, and 4 bytes
    // of pat from q < l (pat holds l + PAT_TAIL); the stores write cur from
    // ROW_PAD to ROW_PAD + max(4·nc, t + 4), inside `need`
    unsafe {
        let epv = _mm256_set1_epi64x(ep);
        let ep2 = _mm256_set1_epi64x(2 * ep);
        let epk = _mm256_setr_epi64x(ep, 2 * ep, 3 * ep, 4 * ep);
        let mpep = _mm256_set1_epi64x(mp + ep);
        let negv = _mm256_set1_epi64x(NEG_CELL);
        let high = _mm256_set1_epi64x(!0xFFFF_FFFFi64);
        let xv = _mm256_set1_epi64x((s.x as i64) << 32);
        for i in 1..=n {
            let tb = if FWD { seq[base + i - 1] } else { seq[base - i] };
            let tbv = _mm256_set1_epi64x(if tb < 4 { tb as i64 } else { 0xFF });
            let w = hi - lo;
            // chunks of columns plo ..= plo + w (under the row above, and one
            // past); then at most nx + 1 cells more
            let nc = (w + 4) / 4;
            let need = ROW_PAD + (4 * nc).max(w + nx + 3) + ROW_PAD;
            if cur.len() < need {
                cur.resize(need, NEG_CELL);
            }
            let pp = prev.as_ptr().add(ROW_PAD + lo - 1);
            let cp = cur.as_mut_ptr().add(ROW_PAD);
            // the cell left of the chunk, and the best so far, in every lane
            let mut carry = negv;
            let mut run = _mm256_set1_epi64x((best.score as i64) << 32);
            let (mut first, mut last) = (usize::MAX, 0usize);
            // the cells kept, 4 bits a chunk, of up to 16 chunks from column
            // kb (without a branch per chunk)
            let (mut km, mut kb) = (0u64, 0usize);
            let mut q = qb;
            for c in 0..nc {
                let u0 = 4 * c;
                let up_left = _mm256_loadu_si256(pp.add(u0) as *const __m256i);
                let up = _mm256_loadu_si256(pp.add(u0 + 1) as *const __m256i);
                let bases = _mm256_cvtepu8_epi64(_mm_cvtsi32_si128((pat.as_ptr().add(q) as *const i32).read_unaligned()));
                let step = _mm256_sub_epi64(_mm256_and_si256(_mm256_cmpeq_epi64(bases, tbv), mpep), epv);
                let d = max64(_mm256_add_epi64(up_left, step), _mm256_sub_epi64(up, epv));
                let a = max64(d, _mm256_sub_epi64(shift1(d, negv), epv));
                let b = max64(a, _mm256_sub_epi64(shift2(a, negv), ep2));
                let v = max64(b, _mm256_sub_epi64(carry, epk));
                carry = top_lane(v);
                let r1 = max64(v, shift1(v, negv));
                let r = max64(max64(r1, shift2(r1, negv)), run);
                run = top_lane(r);
                let out = _mm256_cmpgt_epi64(_mm256_sub_epi64(_mm256_and_si256(r, high), xv), v);
                _mm256_storeu_si256(cp.add(u0) as *mut __m256i, _mm256_blendv_epi8(v, negv, out));
                km |= ((!_mm256_movemask_pd(_mm256_castsi256_pd(out)) & 0xF) as u64) << (4 * (c & 15));
                if c & 15 == 15 && c + 1 < nc {
                    if km != 0 {
                        if first == usize::MAX {
                            first = kb + km.trailing_zeros() as usize;
                        }
                        last = kb + 63 - km.leading_zeros() as usize;
                    }
                    (km, kb) = (0, kb + 64);
                }
                q += 4;
                if q >= l {
                    q -= l;
                }
            }
            // lanes past column w (in the last chunk) are left to the cells
            // one by one below
            km &= u64::MAX >> (63 - (w - kb));
            if km != 0 {
                if first == usize::MAX {
                    first = kb + km.trailing_zeros() as usize;
                }
                last = kb + 63 - km.leading_zeros() as usize;
            }
            // the row's best: its first cell of the highest score, if above
            // the best before (that cell is in reach, so kept as it is)
            let ts = (_mm256_extract_epi64::<0>(run) >> 32) as i32;
            if ts > best.score {
                let tv1 = _mm256_set1_epi64x(((ts as i64) << 32) - 1);
                let mut u = 0;
                loop {
                    let m = _mm256_movemask_pd(_mm256_castsi256_pd(_mm256_cmpgt_epi64(_mm256_loadu_si256(cp.add(u) as *const __m256i), tv1)));
                    if m != 0 {
                        u += m.trailing_zeros() as usize;
                        break;
                    }
                    u += 4;
                }
                debug_assert!(u <= w);
                let v = *cp.add(u);
                best = End { text: i, cons: plo + u, edits: (EDITS_TOP - (v & 0xFFFF_FFFF)) as u32, score: ts };
                thr = ((ts - s.x) as i64) << 32;
            }
            // past one beyond the row above: left moves only, while in reach
            // (the cell one beyond is kept as it is when in reach)
            let mut t = w + 1;
            let mut v = *cp.add(w);
            while v >= thr {
                v -= ep;
                let keep = v >= thr;
                *cp.add(t) = if keep { v } else { NEG_CELL };
                if keep {
                    if first == usize::MAX {
                        first = t;
                    }
                    last = t;
                }
                t += 1;
            }
            _mm256_storeu_si256(cp.add(t) as *mut __m256i, negv);
            cells += t as u64;
            if first == usize::MAX {
                break;
            }
            (lo, hi) = (first, last + 1);
            plo += first;
            qb += first;
            if qb >= l {
                qb %= l;
            }
            std::mem::swap(prev, cur);
        }
    }
    sc.cells += cells;
    best
}

/// The larger of each pair of lanes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn max64(a: std::arch::x86_64::__m256i, b: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    _mm256_blendv_epi8(b, a, _mm256_cmpgt_epi64(a, b))
}

/// The lanes moved up one, `fill`'s first lane shifted in: [f, x0, x1, x2].
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn shift1(x: std::arch::x86_64::__m256i, fill: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    _mm256_alignr_epi8::<8>(x, _mm256_permute2x128_si256::<0x02>(x, fill))
}

/// The lanes moved up two, `fill`'s first two shifted in: [f0, f1, x0, x1].
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn shift2(x: std::arch::x86_64::__m256i, fill: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    _mm256_permute2x128_si256::<0x02>(x, fill)
}

/// The last lane in every lane (no vpermq on the dependency chains: see
/// `diverged.rs`).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn top_lane(x: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    _mm256_shuffle_epi32::<0xEE>(_mm256_permute2x128_si256::<0x11>(x, x))
}

/// True when the seed's diagonal matches at 2/5 or more of up to
/// [`DIAG_SIDE`] bases on each side (at most the consensus length less
/// the seed); `ext` is the pattern [`extended`].
#[inline]
fn diagonal_ok(seq: &[u8], g: usize, k: usize, ext: &[u8], off: usize) -> bool {
    let l = ext.len() - 2 * DIAG_SIDE - K_LONG;
    let w = DIAG_SIDE.min(l - k);
    // bases after the seed, then before it, each against the pattern's
    let r = &seq[g + k..(g + k + w).min(seq.len())];
    let pr = &ext[DIAG_SIDE + off + k..DIAG_SIDE + off + k + r.len()];
    let lw = w.min(g);
    let pl = &ext[DIAG_SIDE + off - lw..DIAG_SIDE + off];
    let seen = r.len() + lw;
    let hit = same_bases(r, pr) + same_bases(&seq[g - lw..g], pl);
    seen == 0 || 5 * hit >= 2 * seen
}

/// Places where `a` and `b` (of one length) hold the same code.
#[inline]
fn same_bases(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).map(|(x, y)| (x == y) as u32).sum::<u32>() as usize
}

/// [`diagonal_ok`] as first written, base by base round the pattern: the
/// reference it is tested against.
#[cfg(test)]
fn diagonal_ok_ref(seq: &[u8], g: usize, k: usize, p: &[u8], off: usize) -> bool {
    let l = p.len();
    let w = DIAG_SIDE.min(l - k);
    let (mut seen, mut hit) = (0usize, 0usize);
    let mut q = (off + k) % l;
    for &b in seq.iter().skip(g + k).take(w) {
        seen += 1;
        hit += (b == p[q]) as usize;
        q = if q + 1 == l { 0 } else { q + 1 };
    }
    let mut q = (off + l - 1) % l;
    for t in 0..w.min(g) {
        seen += 1;
        hit += (seq[g - 1 - t] == p[q]) as usize;
        q = if q == 0 { l - 1 } else { q - 1 };
    }
    seen == 0 || 5 * hit >= 2 * seen
}

/// The gate on a seed at `g` of a pattern of length `l` (at `off`) outside
/// arrays, with the pattern's earlier seeds in `slots`: true when one of
/// them on about the same diagonal (within [`DIAG_SIDE`] bases, or an
/// eighth of their distance if more) lies far enough back that the two
/// could be in one trace ([`GATE_SLACK`]); otherwise false, and the seed
/// is remembered unless one on its diagonal is (the oldest is forgotten
/// when all are taken). Seeds come in order of place. So an interspersed
/// repeat that shares a few hundred bases with a long consensus, which
/// cannot make a trace, is not aligned at each of its copies.
fn gate(g: usize, off: usize, l: usize, slots: &mut [(u32, u32)]) -> bool {
    let need = (l * 17 / 20).saturating_sub(2 * GATE_SLACK.max(l / 5));
    let d = (g % l + l - off) % l;
    let reach = l + l / 4;
    let (mut free, mut oldest) = (None, 0);
    for (i, &(ga, da)) in slots.iter().enumerate() {
        let back = g.saturating_sub(ga as usize);
        if ga == u32::MAX || back > reach {
            free.get_or_insert(i);
            continue;
        }
        let dd = d.abs_diff(da as usize);
        if dd.min(l - dd) <= DIAG_SIDE.max(back / 8) {
            return back >= need;
        }
        if ga < slots[oldest].0 {
            oldest = i;
        }
    }
    slots[free.unwrap_or(oldest)] = (g as u32, d as u32);
    false
}

/// What [`gate`] would answer from an earlier seed on about the seed's
/// diagonal (the first it would look at), without remembering anything;
/// `None` when there is none, so that `gate` would remember the seed and
/// answer false.
fn gate_peek(g: usize, off: usize, l: usize, slots: &[(u32, u32)]) -> Option<bool> {
    let need = (l * 17 / 20).saturating_sub(2 * GATE_SLACK.max(l / 5));
    let d = (g % l + l - off) % l;
    let reach = l + l / 4;
    for &(ga, da) in slots {
        let back = g.saturating_sub(ga as usize);
        if ga == u32::MAX || back > reach {
            continue;
        }
        let dd = d.abs_diff(da as usize);
        if dd.min(l - dd) <= DIAG_SIDE.max(back / 8) {
            return Some(back >= need);
        }
    }
    None
}

/// What `Search::scan` needs besides the text.
#[derive(Clone, Copy)]
struct Search<'a> {
    gi: &'a GroupIndex,
    fams: &'a [Fam],
    s: Scores,
    tp: &'a TraceParams,
    /// the sequence's arrays (from `find`), overlapping ones merged, by start
    arrays: &'a [(u32, u32)],
}

impl Search<'_> {
    /// Extends the seed of `pat` at `off` found at `g` (k bases), unless an
    /// extension of the pattern already passed `g`; pushes the trace if it
    /// is one. The extension keeps to a window around the seed; inside an
    /// array, the rest of the array is passed over once a trace is found
    /// in it or [`ARRAY_TRIES`] extensions failed there, and outside, a
    /// long consensus is extended only past its [`gate`]. So a family
    /// related to an array's is not aligned along all of it (on the apes'
    /// arrays of hundreds of megabases that kept one genome's search going
    /// for more than half an hour), nor at every copy of an interspersed
    /// repeat that shares part of it.
    /// `a` is the number of the sequence's arrays that start at or before
    /// `g`. The gate is looked at before the diagonal: a seed it turns away
    /// on an earlier seed's diagonal is turned away either way, and changes
    /// nothing, so the diagonal need not be checked.
    #[allow(clippy::too_many_arguments)]
    fn seed(&self, seq: &[u8], g: usize, k: usize, a: usize, pat: u32, off: u32, sc: &mut Scratch, out: &mut Vec<Hit>) {
        let pi = pat as usize;
        if (g as u32) < sc.skip[pi] {
            return;
        }
        debug_assert_eq!(a, self.arrays.partition_point(|x| x.0 <= g as u32));
        let inside = (a > 0 && self.arrays[a - 1].1 > g as u32).then(|| self.arrays[a - 1]);
        if inside.is_some() {
            let t = &mut sc.tries[pi];
            if t.0 != a as u32 {
                *t = (a as u32, 0);
            }
            if t.1 >= ARRAY_TRIES {
                sc.skip[pi] = self.arrays[a - 1].1;
                return;
            }
        }
        let pr = self.gi.pats[pi];
        let f = &self.fams[pr.fam as usize];
        let r = &f.rev[pr.which as usize];
        let (l, off) = (f.pats[pr.which as usize].len(), off as usize);
        let ext = &f.ext[pr.which as usize];
        if inside.is_none() && l >= GATE_LEN {
            let slots = &mut sc.anchors[pi * GATE_SEEDS..(pi + 1) * GATE_SEEDS];
            match gate_peek(g, off, l, slots) {
                Some(false) => return,
                Some(true) => {
                    if !diagonal_ok(seq, g, k, ext, off) {
                        return;
                    }
                }
                None => {
                    // remembered (the gate turns it away) if its diagonal holds
                    if diagonal_ok(seq, g, k, ext, off) {
                        gate(g, off, l, slots);
                    }
                    return;
                }
            }
        } else if !diagonal_ok(seq, g, k, ext, off) {
            return;
        }
        sc.extensions += 1;
        // within a window round the seed (so at most that far into arrays)
        let w = (WINDOW_COPIES * l).max(WINDOW);
        let (lo, hi) = (g.saturating_sub(w), (g + k + w).min(seq.len()));
        let pt = &f.ext[pr.which as usize][DIAG_SIDE..DIAG_SIDE + l + PAT_TAIL];
        let le = xdrop::<false>(&seq[lo..], g - lo, r, (l - off) % l, self.s, sc);
        let re = xdrop::<true>(&seq[..hi], g + k, pt, (off + k) % l, self.s, sc);
        let (start, end) = (g - le.text, g + k + re.text);
        sc.skip[pi] = end as u32;
        let span = le.cons + k + re.cons;
        let edits = le.edits + re.edits;
        let identity = 1.0 - edits as f64 / (end - start).max(span) as f64;
        let hit = span as f64 + 1e-9 >= self.tp.min_span * l as f64 && identity >= self.tp.min_identity;
        if hit {
            out.push(Hit { pat, start: start as u32, end: end as u32, span: span as u32, edits, score: le.score + re.score + k as i32 * self.s.m });
            // a trace in an array (by its seed or its middle, as a seed just
            // before the array's edge gives) is that array's one trace
            let mid = ((start + end) / 2) as u32;
            let b = self.arrays.partition_point(|x| x.0 <= mid);
            let mid_in = (b > 0 && self.arrays[b - 1].1 > mid).then(|| self.arrays[b - 1].1);
            for ae in [inside.map(|x| x.1), mid_in].into_iter().flatten() {
                sc.skip[pi] = sc.skip[pi].max(ae);
            }
        } else if inside.is_some() {
            sc.tries[pi].1 += 1;
        }
    }

    /// The traces from seeds starting in `cs..ce` of `seq` (extensions run
    /// on past either end of the piece, so pieces end outside arrays).
    fn scan(&self, seq: &[u8], cs: usize, ce: usize, sc: &mut Scratch) -> Vec<Hit> {
        let mut out = Vec::new();
        sc.skip.clear();
        sc.skip.resize(self.gi.pats.len(), 0);
        sc.tries.clear();
        sc.tries.resize(self.gi.pats.len(), (0, 0));
        sc.anchors.clear();
        sc.anchors.resize(self.gi.pats.len() * GATE_SEEDS, (u32::MAX, 0));
        let idx = [&self.gi.short, &self.gi.long];
        let stop = (ce + K_LONG - 1).min(seq.len());
        let (mut h, mut valid) = (0u32, 0usize);
        // the bases PRESENT_AHEAD on (the first few k-mers asked for are
        // short of bases, which does not matter)
        let mut ha = 0u32;
        let mut looks = std::mem::take(&mut sc.looks);
        let mut cands = std::mem::take(&mut sc.cands);
        // each position holds at most one seed start of each index
        if looks.len() < 2 * LOOK_BATCH {
            looks.resize(2 * LOOK_BATCH, Look::default());
            cands.resize(2 * LOOK_BATCH, 0);
        }
        // per index, the arrays starting at or before its seeds so far
        let a0 = self.arrays.partition_point(|x| (x.0 as usize) < cs);
        let mut acur = [a0; 2];
        // in batches, so that the index is read for many seeds at once
        // (independent reads overlap) rather than one seed at a time; a
        // k-mer without its bit in `present` has no entries and is dropped
        // (kept without a branch: the next start writes over it), the
        // others kept as place, index and k-mer in one word (k <= 15)
        let mut from = cs;
        while from < stop {
            let to = (from + LOOK_BATCH).min(stop);
            let mut nl = 0;
            for (i, &b) in seq.iter().enumerate().take(to).skip(from) {
                // the k-mers ending PRESENT_AHEAD bases on (any other base
                // read as A: these only bring bits into the cache)
                if let Some(&c) = seq.get(i + PRESENT_AHEAD) {
                    ha = (ha << 2) | (c & 3) as u32;
                    for x in idx {
                        if !x.is_empty() {
                            x.want(ha & ((1u32 << (2 * x.k)) - 1));
                        }
                    }
                }
                if b > 3 {
                    valid = 0;
                    continue;
                }
                h = (h << 2) | b as u32;
                valid += 1;
                for (n, x) in idx.iter().enumerate() {
                    if x.is_empty() || valid < x.k || i + 1 - x.k >= ce {
                        continue;
                    }
                    let km = h & ((1u32 << (2 * x.k)) - 1);
                    cands[nl] = ((i + 1 - x.k) as u64) << 32 | (n as u64) << 31 | km as u64;
                    nl += x.may_have(km) as usize;
                }
            }
            let looks = &mut looks[..nl];
            for (lk, &c) in looks.iter_mut().zip(&cands[..nl]) {
                let (n, km) = ((c >> 31) as u8 & 1, c as u32 & 0x7FFF_FFFF);
                let (lo, hi) = idx[n as usize].bucket(km);
                *lk = Look { g: (c >> 32) as u32, n, km, lo, hi, first: 0 };
            }
            for lk in looks.iter_mut() {
                lk.first = idx[lk.n as usize].entries.get(lk.lo as usize).copied().unwrap_or(0);
            }
            // the seeds in order: by start, the short index first
            for lk in looks.iter() {
                let x = idx[lk.n as usize];
                if lk.lo == lk.hi || x.suffix_of(lk.first) > x.suffix(lk.km) {
                    continue;
                }
                let ac = &mut acur[lk.n as usize];
                while *ac < self.arrays.len() && self.arrays[*ac].0 <= lk.g {
                    *ac += 1;
                }
                let a = *ac;
                x.each(lk.lo, lk.hi, lk.km, |pat, off| self.seed(seq, lk.g as usize, x.k, a, pat, off, sc, &mut out));
            }
            from = to;
        }
        sc.looks = looks;
        sc.cands = cands;
        out
    }
}

/// The better of two overlapping traces: higher score, then longer.
fn hit_better(a: &Hit, b: &Hit) -> bool {
    a.score > b.score || (a.score == b.score && a.end - a.start > b.end - b.start)
}

/// A piece of a batch of sequences: the sequence (in the batch), its
/// group, and the piece's start and end.
type Piece = (usize, usize, usize, usize);

/// What the search of a piece gives: its traces, extensions, alignment
/// cells and seconds.
type PieceOut = (Vec<Hit>, u64, u64, f64);

/// Searches piece `p` of `seqs` (whose arrays are `regions`).
#[allow(clippy::too_many_arguments)]
fn search_piece(fams: &[Fam], groups: &[GroupIndex], s: Scores, tp: &TraceParams, seqs: &[Sequence], regions: &[Vec<(u32, u32)>], p: Piece, sc: &mut Scratch) -> PieceOut {
    let (k, g, cs, ce) = p;
    let (t, e0, c0) = (Instant::now(), sc.extensions, sc.cells);
    let h = Search { gi: &groups[g], fams, s, tp, arrays: &regions[k] }.scan(&seqs[k].codes, cs, ce, sc);
    (h, sc.extensions - e0, sc.cells - c0, t.elapsed().as_secs_f64())
}

// ---------------------------------------------------------------------
// The tracer

/// What a [`Tracer`] keeps of an input.
struct InputSeqs {
    names: Vec<String>,
    groups: Vec<Option<usize>>,
    /// sequences read so far
    next: usize,
    /// its arrays by sequence and start; per sequence, where its arrays
    /// start in `spans` (one more entry than sequences)
    spans: Vec<ArraySpan>,
    seq_lo: Vec<u32>,
    /// the furthest end of the arrays so far, within each sequence
    maxend: Vec<u32>,
    /// family across inputs of each family of its own run
    fam_of: Vec<u32>,
}

impl InputSeqs {
    /// The arrays of sequence `seq`, overlapping ones merged, by start.
    fn regions(&self, seq: usize) -> Vec<(u32, u32)> {
        let (Some(&lo), Some(&hi)) = (self.seq_lo.get(seq), self.seq_lo.get(seq + 1)) else { return Vec::new() };
        let mut out: Vec<(u32, u32)> = Vec::new();
        for a in &self.spans[lo as usize..hi as usize] {
            match out.last_mut() {
                Some(r) if a.start <= r.1 => r.1 = r.1.max(a.end),
                _ => out.push((a.start, a.end)),
            }
        }
        out
    }

    /// The first position from `x` on that no array of sequence `seq`
    /// covers: pieces of a sequence searched apart end there, so that an
    /// extension through a long array runs once, not once per piece.
    fn past_arrays(&self, seq: usize, mut x: u32) -> u32 {
        let (Some(&lo), Some(&hi)) = (self.seq_lo.get(seq), self.seq_lo.get(seq + 1)) else { return x };
        let (lo, hi) = (lo as usize, hi as usize);
        loop {
            let i = lo + self.spans[lo..hi].partition_point(|a| a.start <= x);
            if i > lo && self.maxend[i - 1] > x {
                x = self.maxend[i - 1];
            } else {
                return x;
            }
        }
    }

    /// The family across inputs of an array holding position `x` of
    /// sequence `seq` (the last to start, of several), if any.
    fn array_at(&self, seq: usize, x: u32) -> Option<u32> {
        let (lo, hi) = (*self.seq_lo.get(seq)? as usize, self.seq_lo[seq + 1] as usize);
        let mut i = lo + self.spans[lo..hi].partition_point(|a| a.start <= x);
        while i > lo && self.maxend[i - 1] > x {
            i -= 1;
            if self.spans[i].end > x {
                return self.fam_of.get(self.spans[i].family as usize).copied().filter(|&f| f != u32::MAX);
            }
        }
        None
    }
}

/// A row being filled.
struct RowAcc {
    family: usize,
    group: usize,
    /// index into [`Tracer::fams`]
    fam: usize,
    traces: usize,
    copies: usize,
    bp: usize,
    sequences: usize,
    last_seq: Option<(usize, usize)>,
    identities: Vec<f64>,
    longest: usize,
    terminal: usize,
    in_arrays: usize,
    array_families: Vec<(u32, usize)>,
    null_traces: usize,
    null_copies: usize,
    null_best: f64,
    null_longest: usize,
}

/// Looks for traces of the families each group has no arrays of
/// ([module notes](self)): make it from a [`Comparison`] and the inputs'
/// array spans, give it every input's sequences again, in the order
/// [`crate::compare::Comparer`] had them, then [`Tracer::finish`].
///
/// ```
/// use mmsat::compare::{CompareParams, Comparer};
/// use mmsat::compare_traces::{TraceParams, Tracer};
/// use mmsat::{Params, Sequence};
///
/// # let mut x = 5u64;
/// # let mut base = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b"ACGT"[(x % 4) as usize] };
/// # let mono: Vec<u8> = (0..171).map(|_| base()).collect();
/// # let mut s1: Vec<u8> = (0..3000).map(|_| base()).collect();
/// # for _ in 0..30 { s1.extend(&mono); }
/// # s1.extend((0..3000).map(|_| base()));
/// # // one copy in the other genome, too few for an array
/// # let mut s2: Vec<u8> = (0..5000).map(|_| base()).collect();
/// # s2.extend(&mono);
/// # s2.extend((0..5000).map(|_| base()));
/// let (a, b) = (vec![Sequence::from_ascii("chr1", &s1)], vec![Sequence::from_ascii("chr1", &s2)]);
/// let mut c = Comparer::new(Params::default(), CompareParams::default());
/// c.keep_array_spans();
/// c.add_sequences("a", &a, |_| Some("a".to_string()));
/// c.add_sequences("b", &b, |_| Some("b".to_string()));
/// let mut r = c.finish();
/// let spans = std::mem::take(&mut r.array_spans);
/// let mut t = Tracer::new(&r, spans, TraceParams { min_bp: 1_000, ..TraceParams::default() });
/// t.add_sequences(0, &a)?;
/// t.add_sequences(1, &b)?;
/// let traces = t.finish();
/// let row = &traces.rows[0];
/// assert_eq!((r.groups[row.group].as_str(), row.traces, row.copies), ("b", 1, 1));
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct Tracer {
    tp: TraceParams,
    s: Scores,
    // shared with the searches of a file's batches under way
    fams: Arc<Vec<Fam>>,
    groups: Arc<Vec<GroupIndex>>,
    rows: Vec<RowAcc>,
    inputs: Vec<InputSeqs>,
    bp: usize,
    search_s: f64,
    extensions: u64,
    cells: u64,
    longest_piece_s: f64,
}

impl Tracer {
    /// A tracer for the families of `c` that some group has arrays of and
    /// another has none of, within `tp`'s lengths and sizes; `spans` holds
    /// each input's arrays ([`crate::compare::Comparison::array_spans`];
    /// an input left out has none).
    pub fn new(c: &Comparison, spans: Vec<Vec<ArraySpan>>, tp: TraceParams) -> Self {
        let ng = c.groups.len();
        let min_unit = tp.min_unit.max(K_SHORT + 1);
        let mut chosen = Vec::new();
        let mut rows = Vec::new();
        for (fi, f) in c.families.iter().enumerate() {
            let l = f.consensus.len();
            if l < min_unit || l > tp.max_unit || f.total().bp < tp.min_bp || f.n_groups() == 0 {
                continue;
            }
            let absent: Vec<usize> = (0..ng).filter(|&g| f.groups.get(g).is_none_or(|x| x.arrays == 0)).collect();
            if absent.is_empty() {
                continue;
            }
            for g in absent {
                rows.push(RowAcc {
                    family: fi,
                    group: g,
                    fam: chosen.len(),
                    traces: 0,
                    copies: 0,
                    bp: 0,
                    sequences: 0,
                    last_seq: None,
                    identities: Vec::new(),
                    longest: 0,
                    terminal: 0,
                    in_arrays: 0,
                    array_families: Vec::new(),
                    null_traces: 0,
                    null_copies: 0,
                    null_best: f64::NAN,
                    null_longest: 0,
                });
            }
            chosen.push(fi);
        }
        let fams: Vec<Fam> = chosen
            .par_iter()
            .with_max_len(1)
            .map(|&fi| {
                let p = c.families[fi].consensus.clone();
                let null = null_of(&p, tp.min_identity, &mut Rng::new(tp.seed, crate::compare::family_key(&p)));
                Fam::new(p, null)
            })
            .collect();
        let groups: Vec<GroupIndex> = (0..ng)
            .into_par_iter()
            .map(|g| GroupIndex::build(&fams, rows.iter().enumerate().filter(|x| x.1.group == g).map(|(ri, r)| (ri, r.fam))))
            .collect();
        let mut spans = spans;
        spans.resize(c.inputs.len(), Vec::new());
        let mut fam_of: Vec<Vec<u32>> = vec![Vec::new(); c.inputs.len()];
        for (fi, f) in c.families.iter().enumerate() {
            for m in &f.members {
                if let Some(v) = fam_of.get_mut(m.input) {
                    if v.len() <= m.family {
                        v.resize(m.family + 1, u32::MAX);
                    }
                    v[m.family] = fi as u32;
                }
            }
        }
        let inputs = c
            .inputs
            .iter()
            .zip(spans)
            .zip(fam_of)
            .map(|((x, mut sp), fam_of)| {
                sp.sort_unstable_by_key(|a| (a.seq, a.start, a.end, a.family));
                let n = x.seq_names.len();
                let mut seq_lo = vec![0u32; n + 1];
                for a in &sp {
                    if (a.seq as usize) < n {
                        seq_lo[a.seq as usize + 1] += 1;
                    }
                }
                for i in 1..=n {
                    seq_lo[i] += seq_lo[i - 1];
                }
                sp.truncate(seq_lo[n] as usize);
                let mut maxend = vec![0u32; sp.len()];
                for s in 0..n {
                    let mut m = 0;
                    for i in seq_lo[s] as usize..seq_lo[s + 1] as usize {
                        m = m.max(sp[i].end);
                        maxend[i] = m;
                    }
                }
                InputSeqs { names: x.seq_names.clone(), groups: x.seq_groups.clone(), next: 0, spans: sp, seq_lo, maxend, fam_of }
            })
            .collect();
        Self { s: Scores::new(tp.min_identity), tp, fams: Arc::new(fams), groups: Arc::new(groups), rows, inputs, bp: 0, search_s: 0.0, extensions: 0, cells: 0, longest_piece_s: 0.0 }
    }

    /// True when some sequence of input `input` is in a group with families
    /// to look for (otherwise it need not be read again).
    pub fn needs(&self, input: usize) -> bool {
        self.inputs.get(input).is_some_and(|x| x.groups.iter().flatten().any(|&g| !self.groups[g].pats.is_empty()))
    }

    /// Families looked for.
    pub fn families(&self) -> usize {
        self.fams.len()
    }

    /// Searches the next sequences of input `input` (index into
    /// [`Comparison::inputs`]), on all threads.
    ///
    /// # Errors
    /// When a sequence is not the one the input had at that place when it
    /// was compared (another name), or the input had fewer; and for a
    /// sequence to search of more than `u32::MAX` bases (places are kept
    /// in 32 bits).
    pub fn add_sequences(&mut self, input: usize, seqs: &[Sequence]) -> io::Result<()> {
        let t0 = Instant::now();
        let (seq_of, regions, pieces) = self.plan(input, seqs)?;
        let (fams, groups, s, tp) = (&*self.fams, &*self.groups, self.s, &self.tp);
        let results: Vec<PieceOut> =
            pieces.par_iter().with_max_len(1).map_init(Scratch::default, |sc, &p| search_piece(fams, groups, s, tp, seqs, &regions, p, sc)).collect();
        self.settle(input, seqs, &seq_of, &pieces, results);
        self.search_s += t0.elapsed().as_secs_f64();
        Ok(())
    }

    /// Checks the next sequences of input `input` and splits them into
    /// pieces: for each sequence its place in the input and its arrays, and
    /// the pieces of all of them in order.
    #[allow(clippy::type_complexity)]
    fn plan(&mut self, input: usize, seqs: &[Sequence]) -> io::Result<(Vec<usize>, Vec<Vec<(u32, u32)>>, Vec<Piece>)> {
        let mut seq_of = Vec::with_capacity(seqs.len());
        let mut tasks = Vec::new();
        let mut regions: Vec<Vec<(u32, u32)>> = vec![Vec::new(); seqs.len()];
        let Some(inp) = self.inputs.get_mut(input) else {
            return Err(invalid(format!("no input {input}")));
        };
        for (k, s) in seqs.iter().enumerate() {
            let idx = inp.next;
            inp.next += 1;
            match inp.names.get(idx) {
                Some(n) if *n == s.name => {}
                Some(n) => return Err(invalid(format!("sequence {} is {}, not {n} as when it was compared", idx + 1, s.name))),
                None => return Err(invalid(format!("more than the {} sequences it had when it was compared", inp.names.len()))),
            }
            seq_of.push(idx);
            let Some(g) = inp.groups[idx] else { continue };
            if self.groups[g].pats.is_empty() {
                continue;
            }
            if u32::try_from(s.len()).is_err() {
                return Err(invalid(format!("{} is {} bp: traces are looked for in sequences of up to {} bp", s.name, s.len(), u32::MAX)));
            }
            self.bp += s.len();
            regions[k] = inp.regions(idx);
            let mut cs = 0;
            while cs < s.len() {
                let ce = (inp.past_arrays(idx, (cs + CHUNK).min(s.len()) as u32) as usize).min(s.len());
                tasks.push((k, g, cs, ce));
                cs = ce;
            }
        }
        Ok((seq_of, regions, tasks))
    }

    /// Adds what the pieces of `seqs` gave (in their order) to the rows and
    /// counts.
    fn settle(&mut self, input: usize, seqs: &[Sequence], seq_of: &[usize], pieces: &[Piece], results: impl IntoIterator<Item = PieceOut>) {
        let mut hits = Vec::new();
        let mut it = pieces.iter().zip(results).peekable();
        while let Some((&(k, g, _, _), (r, e, c, s))) = it.next() {
            self.extensions += e;
            self.cells += c;
            self.longest_piece_s = self.longest_piece_s.max(s);
            hits.extend(r);
            if it.peek().is_none_or(|x| x.0.0 != k) {
                self.take(input, seq_of[k], g, seqs[k].len(), std::mem::take(&mut hits));
            }
        }
    }

    /// Adds the traces of one sequence (from all its pieces) to the rows,
    /// overlapping traces of one family merged.
    fn take(&mut self, input: usize, seq: usize, g: usize, len: usize, hits: Vec<Hit>) {
        let gi = &self.groups[g];
        let mut keyed: Vec<(u32, bool, Hit)> = hits
            .into_iter()
            .map(|h| {
                let pr = gi.pats[h.pat as usize];
                (pr.row, pr.which >= 2, h)
            })
            .collect();
        keyed.sort_unstable_by_key(|x| (x.0, x.1, x.2.start, x.2.end, -x.2.score, x.2.pat, x.2.span, x.2.edits));
        let mut kept: Vec<(u32, bool, Hit)> = Vec::with_capacity(keyed.len());
        for x in keyed {
            let same = |a: &(u32, bool, Hit), b: &(u32, bool, Hit)| a.0 == b.0 && a.1 == b.1 && b.2.start < a.2.end;
            match kept.last_mut() {
                Some(last) if same(last, &x) => {
                    if hit_better(&x.2, &last.2) {
                        *last = x;
                    }
                }
                _ => kept.push(x),
            }
            // a kept trace may now overlap the one before it
            while kept.len() >= 2 && same(&kept[kept.len() - 2], &kept[kept.len() - 1]) {
                let n = kept.len();
                if hit_better(&kept[n - 1].2, &kept[n - 2].2) {
                    kept.swap_remove(n - 2);
                } else {
                    kept.pop();
                }
            }
        }
        let inp = &self.inputs[input];
        for (row, null, h) in kept {
            let r = &mut self.rows[row as usize];
            let l = self.fams[r.fam].pats[0].len();
            let copies = ((h.span as f64 / l as f64 + (1.0 - self.tp.min_span) + 1e-9).floor() as usize).max(1);
            let identity = 1.0 - h.edits as f64 / (h.end - h.start).max(h.span) as f64;
            if null {
                r.null_traces += 1;
                r.null_copies += copies;
                r.null_longest = r.null_longest.max(copies);
                if r.null_best.is_nan() || identity > r.null_best {
                    r.null_best = identity;
                }
                continue;
            }
            r.traces += 1;
            r.copies += copies;
            r.bp += (h.end - h.start) as usize;
            r.identities.push(identity);
            r.longest = r.longest.max(copies);
            if r.last_seq != Some((input, seq)) {
                r.sequences += 1;
                r.last_seq = Some((input, seq));
            }
            let mid = h.start / 2 + h.end / 2 + (h.start % 2 + h.end % 2) / 2;
            let edge = self.tp.terminal * len as f64;
            if (mid as f64) < edge || (mid as f64) >= len as f64 - edge {
                r.terminal += 1;
            }
            if let Some(f) = inp.array_at(seq, mid) {
                r.in_arrays += 1;
                match r.array_families.iter_mut().find(|x| x.0 == f) {
                    Some(x) => x.1 += 1,
                    None => r.array_families.push((f, 1)),
                }
            }
        }
    }

    /// The rows, by family then group.
    pub fn finish(self) -> Traces {
        let families = self.fams.len();
        let rows = self
            .rows
            .into_iter()
            .map(|mut r| {
                r.identities.sort_by(f64::total_cmp);
                let best = r.identities.last().copied().unwrap_or(f64::NAN);
                let median = r.identities.get(r.identities.len() / 2).copied().unwrap_or(f64::NAN);
                let above = if r.null_traces == 0 { r.traces } else { r.identities.iter().filter(|&&x| x > r.null_best).count() };
                let array_family = r.array_families.iter().max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0))).map(|x| x.0 as usize);
                TraceRow {
                    family: r.family,
                    group: r.group,
                    traces: r.traces,
                    copies: r.copies,
                    bp: r.bp,
                    sequences: r.sequences,
                    best_identity: best,
                    median_identity: median,
                    longest: r.longest,
                    terminal: r.terminal,
                    in_arrays: r.in_arrays,
                    array_family,
                    null_traces: r.null_traces,
                    null_copies: r.null_copies,
                    null_best_identity: r.null_best,
                    null_longest: r.null_longest,
                    above_null: above,
                }
            })
            .collect();
        Traces { rows, families, bp: self.bp, search_s: self.search_s, extensions: self.extensions, cells: self.cells, longest_piece_s: self.longest_piece_s }
    }
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// What the searches of a file's pieces share: the tracer's families,
/// group indexes, scores and settings.
#[cfg(feature = "fasta")]
#[derive(Clone, Copy)]
struct Shared<'s> {
    fams: &'s [Fam],
    groups: &'s [GroupIndex],
    s: Scores,
    tp: &'s TraceParams,
}

/// A batch of sequences being searched: the sequences, their places in
/// the input, their arrays, their pieces, what each piece gave once
/// searched, and how many are still being searched.
#[cfg(feature = "fasta")]
struct Batch {
    seqs: Vec<Sequence>,
    seq_of: Vec<usize>,
    regions: Vec<Vec<(u32, u32)>>,
    pieces: Vec<Piece>,
    out: std::sync::Mutex<Vec<Option<PieceOut>>>,
    left: std::sync::Mutex<usize>,
    done: std::sync::Condvar,
}

#[cfg(feature = "fasta")]
impl Batch {
    /// Waits until every piece has been searched; on a thread of the pool
    /// (as when called inside `ThreadPool::install`), searching pieces
    /// meanwhile, so that one thread does not wait for itself.
    fn wait(&self) {
        let mut left = self.left.lock().unwrap_or_else(|e| e.into_inner());
        while *left > 0 {
            if rayon::current_thread_index().is_some() {
                drop(left);
                if rayon::yield_now() != Some(rayon::Yield::Executed) {
                    std::thread::yield_now();
                }
                left = self.left.lock().unwrap_or_else(|e| e.into_inner());
            } else {
                left = self.done.wait(left).unwrap_or_else(|e| e.into_inner());
            }
        }
    }
}

/// Counts a piece of a batch as searched when dropped, so also when its
/// search panics (the scope raises the panic again when it ends).
#[cfg(feature = "fasta")]
struct PieceDone<'a>(&'a Batch);

#[cfg(feature = "fasta")]
impl Drop for PieceDone<'_> {
    fn drop(&mut self) {
        let mut left = self.0.left.lock().unwrap_or_else(|e| e.into_inner());
        *left -= 1;
        if *left == 0 {
            self.0.done.notify_all();
        }
    }
}

/// Sequences gathered into batches of about `limit` bp for a [`Tracer`],
/// each searched on the pool's threads while the next is read: a batch is
/// added to the rows once the next one's pieces are queued, so that
/// threads done with one batch's pieces go on to the next one's rather
/// than wait for its longest piece. The rows and counts get the batches in
/// order, as [`Tracer::add_sequences`] would add them one by one.
#[cfg(feature = "fasta")]
struct Feed<'a, 'scope> {
    t: &'a mut Tracer,
    scope: &'a rayon::ScopeFifo<'scope>,
    sh: Shared<'scope>,
    input: usize,
    batch: Vec<Sequence>,
    bp: usize,
    limit: usize,
    /// the batch being searched, not yet added
    busy: Option<Arc<Batch>>,
    /// when the first batch's search started
    since: Option<Instant>,
}

#[cfg(feature = "fasta")]
impl Feed<'_, '_> {
    fn add(&mut self, s: Sequence) -> io::Result<()> {
        self.bp += s.len();
        self.batch.push(s);
        if self.bp >= self.limit { self.flush() } else { Ok(()) }
    }

    /// Queues the batch's pieces (the longest first), then adds the batch
    /// before it once that one is searched.
    fn flush(&mut self) -> io::Result<()> {
        self.bp = 0;
        let seqs = std::mem::take(&mut self.batch);
        if seqs.is_empty() {
            return Ok(());
        }
        let (seq_of, regions, pieces) = match self.t.plan(self.input, &seqs) {
            Ok(x) => x,
            Err(e) => {
                self.finish();
                return Err(e);
            }
        };
        let n = pieces.len();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&i| std::cmp::Reverse(pieces[i].3 - pieces[i].2));
        let b = Arc::new(Batch {
            seqs,
            seq_of,
            regions,
            pieces,
            out: std::sync::Mutex::new((0..n).map(|_| None).collect()),
            left: std::sync::Mutex::new(n),
            done: std::sync::Condvar::new(),
        });
        self.since.get_or_insert_with(Instant::now);
        let sh = self.sh;
        for i in order {
            let b = Arc::clone(&b);
            self.scope.spawn_fifo(move |_| {
                let _done = PieceDone(&b);
                let r = search_piece(sh.fams, sh.groups, sh.s, sh.tp, &b.seqs, &b.regions, b.pieces[i], &mut Scratch::default());
                b.out.lock().unwrap_or_else(|e| e.into_inner())[i] = Some(r);
            });
        }
        if let Some(prev) = self.busy.replace(b) {
            self.settle(&prev);
        }
        Ok(())
    }

    /// Waits for the batch being searched and adds it.
    fn finish(&mut self) {
        if let Some(b) = self.busy.take() {
            self.settle(&b);
        }
        if let Some(t) = self.since.take() {
            self.t.search_s += t.elapsed().as_secs_f64();
        }
    }

    fn settle(&mut self, b: &Batch) {
        b.wait();
        let out = std::mem::take(&mut *b.out.lock().unwrap_or_else(|e| e.into_inner()));
        // (a piece whose search panicked has nothing, and the scope's end
        // raises the panic)
        if out.iter().all(Option::is_some) {
            self.t.settle(self.input, &b.seqs, &b.seq_of, &b.pieces, out.into_iter().flatten());
        }
    }
}

#[cfg(feature = "fasta")]
impl Tracer {
    /// Reads input `input` again from `path` (as [`crate::input::read_into`]
    /// reads it, in batches of about [`crate::ReadOptions::batch_bp`]) and
    /// searches its sequences, a batch at a time while the next is read (so
    /// two batches are held at once); the result is that of
    /// [`Tracer::add_sequences`] on each batch in turn.
    ///
    /// # Errors
    /// When the file cannot be read, or its sequences are not those the
    /// input had when it was compared.
    pub fn add_file(&mut self, input: usize, path: impl AsRef<std::path::Path>, o: &crate::ReadOptions) -> io::Result<()> {
        let path = path.as_ref();
        let nt = if o.threads == 0 { rayon::current_num_threads().clamp(1, 8) } else { o.threads };
        let mut rd = mmft::open_with_threads(path, nt).map_err(|e| {
            let msg = format!("{e:#}");
            io::Error::other(if msg.contains(&*path.to_string_lossy()) { msg } else { format!("opening {}: {msg}", path.display()) })
        })?;
        let format = rd.peek_format().map_err(|e| io::Error::other(format!("reading {}: {e:#}", path.display())))?;
        let (fams, groups, tp) = (Arc::clone(&self.fams), Arc::clone(&self.groups), self.tp.clone());
        let sh = Shared { fams: &fams, groups: &groups, s: self.s, tp: &tp };
        let limit = o.batch_bp.max(1);
        let read = rayon::in_place_scope_fifo(|scope| {
            let mut feed = Feed { t: self, scope, sh, input, batch: Vec::new(), bp: 0, limit, busy: None, since: None };
            let read = if format == Some(mmft::Format::Fastq) {
                (|| -> anyhow::Result<()> {
                    while let Some(rec) = rd.next()? {
                        feed.add(Sequence::from_lines(String::from_utf8_lossy(rec.id()), rec.raw, rec.seq_len()))?;
                    }
                    Ok(())
                })()
            } else {
                type Pieces = Vec<(Option<String>, Vec<u8>, bool)>;
                let mut cur: Option<Sequence> = None;
                mmft::fasta_pieces(
                    &mut rd,
                    nt,
                    || (),
                    Pieces::new,
                    |_, out: &mut Pieces, pc| {
                        let name = pc.id().map(|id| String::from_utf8_lossy(id).into_owned());
                        out.push((name, Sequence::from_lines("", pc.raw, pc.seq_len()).codes, pc.last));
                    },
                    |out| {
                        for (name, codes, last) in out {
                            match (name, cur.as_mut()) {
                                (Some(name), _) => cur = Some(Sequence { name, codes }),
                                (None, Some(s)) => s.codes.extend_from_slice(&codes),
                                (None, None) => anyhow::bail!("a FASTA piece without its record's header"),
                            }
                            if last {
                                let mut s = cur.take().expect("record in progress");
                                s.codes.shrink_to_fit();
                                feed.add(s)?;
                            }
                        }
                        Ok(true)
                    },
                )
            };
            drop(rd);
            let read = read.and_then(|()| feed.flush().map_err(anyhow::Error::from));
            feed.finish();
            read
        });
        if let Err(e) = read {
            return Err(match e.downcast::<io::Error>() {
                Ok(e) if e.kind() == io::ErrorKind::InvalidData => invalid(format!("{}: {e}", path.display())),
                Ok(e) => io::Error::other(format!("reading {}: {e}", path.display())),
                Err(e) => io::Error::other(format!("reading {}: {e:#}", path.display())),
            });
        }
        let inp = &self.inputs[input];
        if inp.next != inp.names.len() {
            return Err(invalid(format!("{}: {} sequences, {} when it was compared", path.display(), inp.next, inp.names.len())));
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------
// Table

/// Header of [`write_traces`].
pub const TRACES_HEADER: &str = "#family\tcons_len\tgroup\ttraces\tcopies\tbp\tsequences\tbest_identity\tmedian_identity\tlongest\tterminal\tin_arrays\tarray_family\tnull_traces\tnull_copies\tnull_best_identity\tnull_longest\tabove_null";

fn num(x: f64) -> String {
    if x.is_finite() { format!("{x:.4}") } else { "NA".to_string() }
}

/// One row per family looked for and group without arrays of it
/// ([`TraceRow`]).
///
/// # Errors
/// As the writer's.
pub fn write_traces<W: Write>(w: &mut W, c: &Comparison, t: &Traces) -> io::Result<()> {
    writeln!(w, "{TRACES_HEADER}")?;
    for r in &t.rows {
        writeln!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.family + 1,
            c.families[r.family].consensus.len(),
            c.groups[r.group],
            r.traces,
            r.copies,
            r.bp,
            r.sequences,
            num(r.best_identity),
            num(r.median_identity),
            r.longest,
            r.terminal,
            r.in_arrays,
            r.array_family.map_or_else(|| "-".to_string(), |f| format!("X{}", f + 1)),
            r.null_traces,
            r.null_copies,
            num(r.null_best_identity),
            r.null_longest,
            r.above_null
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::encode;

    fn rnd(x: &mut u64) -> u64 {
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        *x
    }

    fn random_codes(x: &mut u64, n: usize) -> Vec<u8> {
        (0..n).map(|_| (rnd(x) % 4) as u8).collect()
    }

    /// Extension speed against the cell-by-cell version (variant 1) on three
    /// loads: fragments of 300 bp of a 750 bp consensus at 90%, runs of a
    /// 22 bp one at 85% over 600 bp, and random sequence.
    /// `cargo test --release --lib -- --ignored extension_speed --nocapture`
    #[test]
    #[ignore]
    fn extension_speed() {
        let mut x = 0x5eed_u64;
        let mut loads = Vec::new();
        for (l, len, pm) in [(750usize, 300usize, 10u64), (22, 600, 15), (200, 0, 0)] {
            let mut cases = Vec::new();
            for _ in 0..3000 {
                let p = random_codes(&mut x, l);
                let mut seq = random_codes(&mut x, 300);
                let rot = (rnd(&mut x) % l as u64) as usize;
                for i in 0..len {
                    let c = p[(rot + i) % l];
                    match (rnd(&mut x) % 100 < pm, rnd(&mut x) % 6) {
                        (false, _) => seq.push(c),
                        (true, 0) => {}
                        (true, 1) => seq.extend([c, (rnd(&mut x) % 4) as u8]),
                        _ => seq.push((c + 1 + (rnd(&mut x) % 3) as u8) % 4),
                    }
                }
                seq.extend(random_codes(&mut x, 300));
                cases.push((p, seq, rot));
            }
            loads.push(cases);
        }
        let s = Scores::new(0.7);
        for (k, cases) in loads.iter().enumerate() {
            let pats: Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> = cases
                .iter()
                .map(|(p, _, _)| {
                    let r: Vec<u8> = p.iter().rev().copied().collect();
                    (tailed(p), tailed(&r), r)
                })
                .collect();
            // MMSAT_XVARIANT picks one variant (for perf stat)
            let only: Option<usize> = std::env::var("MMSAT_XVARIANT").ok().and_then(|x| x.parse().ok());
            for v in (0..3).filter(|v| only.is_none_or(|o| o == *v)) {
                let mut sc = Scratch::default();
                let t = std::time::Instant::now();
                let mut tot = 0usize;
                for _ in 0..5 {
                    for ((p, seq, rot), (pt, rt, r)) in cases.iter().zip(&pats) {
                        let (base, start) = (300 + 40, (rot + 40) % p.len());
                        let (a, b) = match v {
                            0 => (xdrop::<true>(seq, base, pt, start, s, &mut sc), xdrop::<false>(seq, base, rt, (p.len() - start) % p.len(), s, &mut sc)),
                            1 => {
                                let (a, c1) = xdrop_ref::<true>(seq, base, p, start, s);
                                let (b, c2) = xdrop_ref::<false>(seq, base, r, (p.len() - start) % p.len(), s);
                                sc.cells += c1 + c2;
                                (a, b)
                            }
                            _ => (xdrop_scalar::<true>(seq, base, p, start, s, &mut sc), xdrop_scalar::<false>(seq, base, r, (p.len() - start) % p.len(), s, &mut sc)),
                        };
                        tot += a.text + b.text;
                    }
                }
                let ns = t.elapsed().as_nanos() as f64;
                eprintln!("load {k} variant {v}: {:.2} ns/cell, {} cells, {:.1} cells/extension, text {tot}", ns / sc.cells as f64, sc.cells, sc.cells as f64 / (10.0 * cases.len() as f64));
            }
        }
    }

    fn dinucleotides(s: &[u8]) -> [usize; 16] {
        let mut c = [0; 16];
        for i in 0..s.len() {
            c[(s[i] * 4 + s[(i + 1) % s.len()]) as usize] += 1;
        }
        c
    }

    #[test]
    fn shuffles_keep_circular_dinucleotides() {
        let mut x = 99u64;
        let mut rng = Rng::new(3, 0);
        for &l in &[3usize, 4, 7, 20, 32, 171, 1000] {
            for _ in 0..20 {
                let s = random_codes(&mut x, l);
                let t = shuffle_dinucleotides(&s, &mut rng);
                assert_eq!(dinucleotides(&s), dinucleotides(&t), "{s:?} {t:?}");
            }
        }
        // low complexity: the only shuffles are the sequence's rotations
        let s = encode(b"ATATATATAT");
        assert_eq!(dinucleotides(&shuffle_dinucleotides(&s, &mut rng)), dinucleotides(&s));
        // shuffles differ
        let s = random_codes(&mut x, 171);
        assert_ne!(shuffle_dinucleotides(&s, &mut rng), shuffle_dinucleotides(&s, &mut rng));
    }

    #[test]
    fn nulls_do_not_match_their_consensus() {
        let mut x = 7u64;
        for l in [20usize, 32, 50, 171] {
            for fam in 0..10 {
                let p = random_codes(&mut x, l);
                let n = null_of(&p, 0.7, &mut Rng::new(1, fam as u64));
                let k = max_cost(l, l, 0.7).unwrap();
                assert!(circular_distance(&n, &p, k).is_none() && circular_distance(&n, &revcomp(&p), k).is_none(), "{l} {fam}");
            }
        }
    }

    #[test]
    fn periodic_kmers_are_masked() {
        let km = |s: &[u8]| encode(s).iter().fold(0u32, |a, &c| (a << 2) | c as u32);
        for s in [&b"AAAAAAAAAAAAAA"[..], b"ATATATATATATAT", b"CAGCAGCAGCAGCA", b"TTAGGGTTAGGGTT", b"GGAATGGAATGGAA"] {
            assert!(periodic(km(s), s.len()), "{}", String::from_utf8_lossy(s));
        }
        for s in [&b"ACGTTGCAAGTCCA"[..], b"AAAAAAAAAAAAAC", b"TTAGGGTTAGGGTA"] {
            assert!(!periodic(km(s), s.len()), "{}", String::from_utf8_lossy(s));
        }
        assert!(periodic(km(b"ACGTACGTACGT"), 12));
    }

    /// For a 1,000 bp consensus a seed passes once one on its diagonal
    /// (allowing drift) is at least 350 bp back (0.85 lengths less twice
    /// 250) and at most 1,250; seeds on other diagonals wait their turn.
    #[test]
    fn the_gate_wants_an_earlier_seed_on_the_diagonal_far_enough_back() {
        let mut s = [(u32::MAX, 0u32); GATE_SEEDS];
        // diagonal (g - off) mod 1000 = 900
        assert!(!gate(1_000, 100, 1_000, &mut s));
        assert!(!gate(1_200, 300, 1_000, &mut s));
        assert!(gate(1_360, 460, 1_000, &mut s));
        // drift: 40 bp off the diagonal 400 bp on is within an eighth
        assert!(gate(1_400, 460, 1_000, &mut s));
        // another diagonal starts its own wait
        assert!(!gate(1_400, 0, 1_000, &mut s));
        assert!(!gate(1_600, 200, 1_000, &mut s));
        assert!(gate(1_800, 400, 1_000, &mut s));
        // the first seed is too far back by now; this one takes its place
        assert!(!gate(2_300, 400, 1_000, &mut s));
        assert!(gate(2_700, 800, 1_000, &mut s));
        // the oldest seed is forgotten when all are taken
        let mut s = [(u32::MAX, 0u32); GATE_SEEDS];
        for i in 0..=GATE_SEEDS {
            assert!(!gate(10_000 + i, i * 100, 1_000, &mut s));
        }
        // the first (diagonal 0) went; this one takes the second's place
        assert!(!gate(10_400, 400, 1_000, &mut s));
        // the third (diagonal 802) is still there
        assert!(gate(10_400, 598, 1_000, &mut s));
    }

    /// Two and a half copies from a rotation, with a substitution and a
    /// deletion, between random flanks: the extensions from a seed inside
    /// reach both ends and count the two edits.
    #[test]
    fn extension_runs_over_copies_and_stops_in_random_flanks() {
        let mut x = 11u64;
        let p = random_codes(&mut x, 171);
        let s = Scores::new(0.7);
        let mut sc = Scratch::default();
        // flank, two and a half copies from rotation 40, one substitution
        // and one deletion, flank
        let mut cp: Vec<u8> = (0..427).map(|i| p[(40 + i) % 171]).collect();
        cp[100] = (cp[100] + 1) % 4;
        cp.remove(300);
        let mut seq = random_codes(&mut x, 500);
        seq.extend(&cp);
        seq.extend(random_codes(&mut x, 500));
        // a seed at copy offset 200: pattern offset (40 + 200) % 171
        let (g, k) = (700, 14);
        let off = (40 + 200) % 171;
        let r: Vec<u8> = p.iter().rev().copied().collect();
        let le = xdrop::<false>(&seq, g, &tailed(&r), (171 - off) % 171, s, &mut sc);
        let re = xdrop::<true>(&seq, g + k, &tailed(&p), (off + k) % 171, s, &mut sc);
        assert_eq!(g - le.text, 500);
        assert_eq!(g + k + re.text, 500 + 426);
        assert_eq!(le.cons + k + re.cons, 427);
        assert_eq!(le.edits + re.edits, 2);
        assert!(diagonal_ok(&seq, g, k, &extended(&p), off));
    }

    /// The packed extension, with AVX2 or without, gives the cell-by-cell
    /// one's ends, edits, scores and cells: copies of patterns of 13 to 300
    /// bp, 0 to 35% mutated (substitutions, insertions, deletions, Ns), in
    /// random flanks, from random places, both ways, at identities 0.55 to
    /// 0.9.
    #[test]
    fn packed_extension_matches_cell_by_cell() {
        let mut x = 0x7ace5u64;
        let mut sc = Scratch::default();
        for case in 0..3000 {
            let l = 13 + (rnd(&mut x) % 288) as usize;
            let p = random_codes(&mut x, l);
            let pm = rnd(&mut x) % 36;
            let n = (rnd(&mut x) % 200) as usize;
            let mut seq = random_codes(&mut x, n);
            let copies = 1 + rnd(&mut x) % 5;
            let rot = (rnd(&mut x) % l as u64) as usize;
            for i in 0..copies as usize * l {
                let c = p[(rot + i) % l];
                match (rnd(&mut x) % 100 < pm, rnd(&mut x) % 5) {
                    (false, _) => seq.push(c),
                    (true, 0) => {}
                    (true, 1) => seq.extend([c, (rnd(&mut x) % 4) as u8]),
                    (true, 2) => seq.push(4),
                    _ => seq.push((c + 1 + (rnd(&mut x) % 3) as u8) % 4),
                }
            }
            let n = (rnd(&mut x) % 200) as usize;
            seq.extend(random_codes(&mut x, n));
            let s = Scores::new([0.55, 0.7, 0.8, 0.9][case % 4]);
            let base = (rnd(&mut x) as usize) % (seq.len() + 1);
            let start = (rnd(&mut x) as usize) % l;
            extensions_agree(&seq, base, &p, start, s, &mut sc, case);
        }
    }

    /// [`xdrop`] (AVX2 where the CPU has it) and [`xdrop_scalar`] against
    /// [`xdrop_ref`], both ways.
    fn extensions_agree(seq: &[u8], base: usize, p: &[u8], start: usize, s: Scores, sc: &mut Scratch, case: usize) {
        let r: Vec<u8> = p.iter().rev().copied().collect();
        let (pt, rt) = (tailed(p), tailed(&r));
        let want = xdrop_ref::<true>(seq, base, p, start, s);
        let c0 = sc.cells;
        let a = xdrop::<true>(seq, base, &pt, start, s, sc);
        assert_eq!((a, sc.cells - c0), want, "case {case} forwards");
        let c0 = sc.cells;
        let a = xdrop_scalar::<true>(seq, base, p, start, s, sc);
        assert_eq!((a, sc.cells - c0), want, "case {case} forwards, scalar");
        let want = xdrop_ref::<false>(seq, base, &r, start, s);
        let c0 = sc.cells;
        let b = xdrop::<false>(seq, base, &rt, start, s, sc);
        assert_eq!((b, sc.cells - c0), want, "case {case} backwards");
        let c0 = sc.cells;
        let b = xdrop_scalar::<false>(seq, base, &r, start, s, sc);
        assert_eq!((b, sc.cells - c0), want, "case {case} backwards, scalar");
    }

    /// The same on extensions whose rows run wide or narrow: low-complexity
    /// patterns and texts (units of 1 to 6 bp, so many columns stay in reach),
    /// patterns of 13 to 20 bp (rows wrapping round them), runs of Ns, an
    /// N in the pattern, unrelated text, and extensions from either end.
    #[test]
    fn packed_extension_matches_cell_by_cell_on_wide_rows() {
        let mut x = 0x51de_u64;
        let mut sc = Scratch::default();
        for case in 0..6000 {
            let kind = case % 6;
            let l = if kind == 1 { 13 + (rnd(&mut x) % 8) as usize } else { 13 + (rnd(&mut x) % 200) as usize };
            let ul = 1 + (rnd(&mut x) % 6) as usize;
            let unit = random_codes(&mut x, ul);
            let mut p: Vec<u8> = if kind == 0 || kind == 3 { (0..l).map(|i| unit[i % unit.len()]).collect() } else { random_codes(&mut x, l) };
            if kind == 4 {
                p[(rnd(&mut x) as usize) % l] = 4;
            }
            let pm = rnd(&mut x) % 40;
            let n0 = (rnd(&mut x) % 100) as usize;
            let mut seq = random_codes(&mut x, n0);
            let len = (rnd(&mut x) % 600) as usize;
            let rot = (rnd(&mut x) % l as u64) as usize;
            for i in 0..len {
                let c = match kind {
                    0 | 3 => unit[i % unit.len()],
                    5 => (rnd(&mut x) % 4) as u8,
                    _ => p[(rot + i) % l],
                };
                match (rnd(&mut x) % 100 < pm, rnd(&mut x) % 6) {
                    (false, _) => seq.push(c.min(3)),
                    (true, 0) => {}
                    (true, 1) => seq.extend([c.min(3), (rnd(&mut x) % 4) as u8]),
                    (true, 2) => seq.extend(std::iter::repeat_n(4u8, 1 + (rnd(&mut x) % 12) as usize)),
                    _ => seq.push((rnd(&mut x) % 4) as u8),
                }
            }
            let n1 = (rnd(&mut x) % 100) as usize;
            seq.extend(random_codes(&mut x, n1));
            let s = Scores::new([0.55, 0.6, 0.7, 0.8, 0.9][case % 5]);
            let base = match case % 7 {
                0 => 0,
                1 => seq.len(),
                _ => (rnd(&mut x) as usize) % (seq.len() + 1),
            };
            let start = (rnd(&mut x) as usize) % l;
            extensions_agree(&seq, base, &p, start, s, &mut sc, case);
        }
    }

    /// The diagonal check on the extended pattern gives the base-by-base
    /// one's answer: patterns of 13 to 300 bp (with an N now and then),
    /// seeds anywhere in the text, at its ends too, on copies 0 to 70%
    /// mutated and on random text.
    #[test]
    fn diagonal_check_matches_base_by_base() {
        let mut x = 0xd1a6u64;
        let (mut yes, mut no) = (0, 0);
        for case in 0..20_000 {
            let l = 13 + (rnd(&mut x) % 288) as usize;
            let mut p = random_codes(&mut x, l);
            if case % 7 == 0 {
                p[(rnd(&mut x) as usize) % l] = 4;
            }
            let k = seed_k(l);
            let pm = rnd(&mut x) % 71;
            let rot = (rnd(&mut x) % l as u64) as usize;
            let n0 = (rnd(&mut x) % 40) as usize;
            let mut seq = random_codes(&mut x, n0);
            for i in 0..(rnd(&mut x) % 3 * l as u64) as usize + k {
                seq.push(if rnd(&mut x) % 100 < pm { (rnd(&mut x) % 5) as u8 } else { p[(rot + i) % l] });
            }
            let n1 = (rnd(&mut x) % 40) as usize;
            seq.extend(random_codes(&mut x, n1));
            let g = (rnd(&mut x) as usize) % (seq.len() - k + 1);
            // the seed's own place in the copies half the time
            let off = if case % 2 == 0 && g >= n0 { (rot + g - n0) % l } else { (rnd(&mut x) as usize) % l };
            let e = extended(&p);
            let want = diagonal_ok_ref(&seq, g, k, &p, off);
            assert_eq!(diagonal_ok(&seq, g, k, &e, off), want, "case {case}");
            if want { yes += 1 } else { no += 1 }
        }
        assert!(yes > 2_000 && no > 2_000, "{yes} {no}");
    }

    /// What the gate would answer, looked at without remembering anything,
    /// is what it answers; and when it has no earlier seed on the diagonal
    /// it answers false and remembers the seed.
    #[test]
    fn the_gate_peeked_at_answers_as_the_gate() {
        let mut x = 0x6a7eu64;
        let (mut some, mut none) = (0, 0);
        for _ in 0..20_000 {
            let l = GATE_LEN + (rnd(&mut x) % 4000) as usize;
            let g = 10_000 + (rnd(&mut x) % 20_000) as usize;
            let mut slots = [(u32::MAX, 0u32); GATE_SEEDS];
            for s in slots.iter_mut() {
                if !rnd(&mut x).is_multiple_of(4) {
                    *s = ((g - (rnd(&mut x) % (2 * l as u64)) as usize) as u32, (rnd(&mut x) % l as u64) as u32);
                }
            }
            // an earlier seed on about this diagonal now and then
            let off = (rnd(&mut x) % l as u64) as usize;
            if rnd(&mut x).is_multiple_of(2) {
                let i = (rnd(&mut x) as usize) % GATE_SEEDS;
                let d = (g % l + l - off) % l;
                slots[i] = ((g - (rnd(&mut x) % (l as u64 + l as u64 / 4)) as usize) as u32, ((d + (rnd(&mut x) % 40) as usize) % l) as u32);
            }
            let peek = gate_peek(g, off, l, &slots);
            let mut after = slots;
            let got = gate(g, off, l, &mut after);
            match peek {
                Some(b) => {
                    some += 1;
                    assert_eq!((got, after), (b, slots));
                }
                None => {
                    none += 1;
                    assert!(!got && after != slots && after.contains(&(g as u32, ((g % l + l - off) % l) as u32)));
                }
            }
        }
        assert!(some > 2_000 && none > 2_000, "{some} {none}");
    }

    /// `Search::seed` and `Search::scan` as first written: every k-mer's
    /// bucket read, the arrays searched for each seed, the diagonal checked
    /// before the gate base by base, and the extension cell by cell along
    /// each row. The reference the search is tested against.
    fn scan_ref(s: &Search, seq: &[u8], cs: usize, ce: usize, sc: &mut Scratch) -> Vec<Hit> {
        #[allow(clippy::too_many_arguments)]
        fn seed(s: &Search, seq: &[u8], g: usize, k: usize, pat: u32, off: u32, sc: &mut Scratch, out: &mut Vec<Hit>) {
            let pi = pat as usize;
            if (g as u32) < sc.skip[pi] {
                return;
            }
            let a = s.arrays.partition_point(|x| x.0 <= g as u32);
            let inside = (a > 0 && s.arrays[a - 1].1 > g as u32).then(|| s.arrays[a - 1]);
            if inside.is_some() {
                let t = &mut sc.tries[pi];
                if t.0 != a as u32 {
                    *t = (a as u32, 0);
                }
                if t.1 >= ARRAY_TRIES {
                    sc.skip[pi] = s.arrays[a - 1].1;
                    return;
                }
            }
            let pr = s.gi.pats[pi];
            let f = &s.fams[pr.fam as usize];
            let p = &f.pats[pr.which as usize];
            let r: Vec<u8> = p.iter().rev().copied().collect();
            let (l, off) = (p.len(), off as usize);
            if !diagonal_ok_ref(seq, g, k, p, off) {
                return;
            }
            if inside.is_none() && l >= GATE_LEN && !gate(g, off, l, &mut sc.anchors[pi * GATE_SEEDS..(pi + 1) * GATE_SEEDS]) {
                return;
            }
            sc.extensions += 1;
            let w = (WINDOW_COPIES * l).max(WINDOW);
            let (lo, hi) = (g.saturating_sub(w), (g + k + w).min(seq.len()));
            let le = xdrop_scalar::<false>(&seq[lo..], g - lo, &r, (l - off) % l, s.s, sc);
            let re = xdrop_scalar::<true>(&seq[..hi], g + k, p, (off + k) % l, s.s, sc);
            let (start, end) = (g - le.text, g + k + re.text);
            sc.skip[pi] = end as u32;
            let span = le.cons + k + re.cons;
            let edits = le.edits + re.edits;
            let identity = 1.0 - edits as f64 / (end - start).max(span) as f64;
            let hit = span as f64 + 1e-9 >= s.tp.min_span * l as f64 && identity >= s.tp.min_identity;
            if hit {
                out.push(Hit { pat, start: start as u32, end: end as u32, span: span as u32, edits, score: le.score + re.score + k as i32 * s.s.m });
                let mid = ((start + end) / 2) as u32;
                let b = s.arrays.partition_point(|x| x.0 <= mid);
                let mid_in = (b > 0 && s.arrays[b - 1].1 > mid).then(|| s.arrays[b - 1].1);
                for ae in [inside.map(|x| x.1), mid_in].into_iter().flatten() {
                    sc.skip[pi] = sc.skip[pi].max(ae);
                }
            } else if inside.is_some() {
                sc.tries[pi].1 += 1;
            }
        }
        let mut out = Vec::new();
        sc.skip.clear();
        sc.skip.resize(s.gi.pats.len(), 0);
        sc.tries.clear();
        sc.tries.resize(s.gi.pats.len(), (0, 0));
        sc.anchors.clear();
        sc.anchors.resize(s.gi.pats.len() * GATE_SEEDS, (u32::MAX, 0));
        let idx = [&s.gi.short, &s.gi.long];
        let stop = (ce + K_LONG - 1).min(seq.len());
        let (mut h, mut valid) = (0u32, 0usize);
        for (i, &b) in seq.iter().enumerate().take(stop).skip(cs) {
            if b > 3 {
                valid = 0;
                continue;
            }
            h = (h << 2) | b as u32;
            valid += 1;
            for x in idx {
                if x.is_empty() || valid < x.k || i + 1 - x.k >= ce {
                    continue;
                }
                let km = h & ((1u32 << (2 * x.k)) - 1);
                let (lo, hi) = x.bucket(km);
                x.each(lo, hi, km, |pat, off| seed(s, seq, i + 1 - x.k, x.k, pat, off, sc, &mut out));
            }
        }
        out
    }

    /// A copy of `p` from rotation `rot`, `len` bases long, `pm` % mutated.
    fn mutated_copy(x: &mut u64, p: &[u8], rot: usize, len: usize, pm: u64) -> Vec<u8> {
        let mut v = Vec::with_capacity(len + len / 8);
        for i in 0..len {
            let c = p[(rot + i) % p.len()];
            match (rnd(x) % 100 < pm, rnd(x) % 4) {
                (false, _) => v.push(c),
                (true, 0) => {}
                (true, 1) => v.extend([c, (rnd(x) % 4) as u8]),
                _ => v.push((c + 1 + (rnd(x) % 3) as u8) % 4),
            }
        }
        v
    }

    /// The search finds the traces the first-written one finds, with the
    /// same extensions, on texts holding copies of short and long consensuses
    /// and of their reverse complements, single and in arrays (declared or
    /// not), stretches of a long consensus repeated as an interspersed repeat
    /// would leave them (the gate's case), Ns and random sequence; searched
    /// whole and in pieces.
    #[test]
    fn search_finds_what_the_first_written_search_finds() {
        let mut x = 0x5ea4c4u64;
        let tp = TraceParams::default();
        let (mut all_hits, mut all_failed) = (0u64, 0u64);
        for round in 0..6 {
            let lens = [13 + (rnd(&mut x) % 50) as usize, 64 + (rnd(&mut x) % 300) as usize, 171, GATE_LEN + (rnd(&mut x) % 400) as usize, 1500 + (rnd(&mut x) % 2000) as usize];
            let fams: Vec<Fam> = lens
                .iter()
                .enumerate()
                .map(|(i, &l)| {
                    let p = random_codes(&mut x, l);
                    let null = null_of(&p, tp.min_identity, &mut Rng::new(round, i as u64));
                    Fam::new(p, null)
                })
                .collect();
            let gi = GroupIndex::build(&fams, (0..fams.len()).map(|f| (f, f)));
            let mut seq = random_codes(&mut x, 2_000);
            let mut arrays = Vec::new();
            for _ in 0..150 {
                let f = (rnd(&mut x) as usize) % fams.len();
                let which = (rnd(&mut x) % 4) as usize;
                let p = &fams[f].pats[if rnd(&mut x).is_multiple_of(5) { which } else { which % 2 }];
                let l = p.len();
                let rot = (rnd(&mut x) as usize) % l;
                let pm = rnd(&mut x) % 45;
                match rnd(&mut x) % 6 {
                    // a single copy, or two or three, or part of one
                    0 | 1 => {
                        let n = 1 + (rnd(&mut x) % 3) as usize;
                        let len = if rnd(&mut x).is_multiple_of(2) { n * l } else { l / 3 + (rnd(&mut x) as usize) % (l / 2) };
                        seq.extend(mutated_copy(&mut x, p, rot, len, pm));
                    }
                    // an array, declared
                    2 => {
                        let s0 = seq.len();
                        let n = (8 + rnd(&mut x) % 20) as usize * l.min(400);
                        seq.extend(mutated_copy(&mut x, p, rot, n, pm));
                        arrays.push((s0 as u32, seq.len() as u32));
                    }
                    // stretches of a long one, interspersed
                    3 => {
                        let len = 150 + (rnd(&mut x) % 300) as usize;
                        for _ in 0..1 + rnd(&mut x) % 6 {
                            seq.extend(mutated_copy(&mut x, p, rot, len.min(l), pm));
                            let n = (rnd(&mut x) % 400) as usize;
                            seq.extend(random_codes(&mut x, n));
                        }
                    }
                    4 => seq.extend(std::iter::repeat_n(4u8, 1 + (rnd(&mut x) % 50) as usize)),
                    _ => {}
                }
                let n = (rnd(&mut x) % 3_000) as usize;
                seq.extend(random_codes(&mut x, n));
            }
            let s = Search { gi: &gi, fams: &fams, s: Scores::new(tp.min_identity), tp: &tp, arrays: &arrays };
            let (mut sa, mut sb) = (Scratch::default(), Scratch::default());
            // whole, then in pieces ending outside the arrays
            let mut cuts = vec![0, seq.len()];
            for _ in 0..3 {
                let c = (rnd(&mut x) as usize) % seq.len();
                if !arrays.iter().any(|a| (a.0 as usize) < c && c < a.1 as usize) {
                    cuts.push(c);
                }
            }
            cuts.sort_unstable();
            cuts.dedup();
            let mut hits = 0u64;
            for piece in std::iter::once((0, seq.len())).chain(cuts.windows(2).map(|w| (w[0], w[1]))) {
                let got = s.scan(&seq, piece.0, piece.1, &mut sa);
                let want = scan_ref(&s, &seq, piece.0, piece.1, &mut sb);
                assert_eq!(got, want, "round {round} piece {piece:?}");
                assert_eq!(sa.extensions, sb.extensions, "round {round} piece {piece:?}");
                hits += got.len() as u64;
            }
            let failed = sa.extensions - hits;
            (all_hits, all_failed) = (all_hits + hits, all_failed + failed);
        }
        assert!(all_hits > 300 && all_failed > 100, "{all_hits} traces, {all_failed} failed extensions");
    }
}
