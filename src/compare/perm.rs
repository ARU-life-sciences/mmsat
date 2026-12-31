//! Permutation tests and site classes for each pair of groups of an
//! analysed family ([`PairTests`]; the table `PREFIX.compare_tests.tsv`,
//! columns in
//! [docs/output.md](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md#prefixcompare_teststsv)).
//!
//! **Permutation tests.** A call's bootstrap support says how stable the
//! call is, not whether the two groups differ more than chance would make
//! them. The independent units are the sequences (the copies of an array,
//! and the arrays of one sequence, are near-clones), so the pair's
//! sequences are dealt out again between its two groups, as many to each as
//! it has, every sequence keeping all its monomers, and two statistics are
//! worked out again for each such relabelling:
//! - F_ST ([`super::PairStats::fst`]), from each sequence's symbol counts
//!   summed per group, exactly as for the data;
//! - the mean of the two groups' private shares
//!   ([`super::PairStats::private`]), each sampled monomer's nearest
//!   relatives found again: at home on the nearest other sequence of its new
//!   group, away on the nearest sequence of the other; and each group's share
//!   alone, for which group keeps a type of its own.
//!
//! Both are one-sided: groups apart give large values. p is the share of
//! the relabellings, the data's own among them, whose statistic is at least
//! the data's; relabellings where it cannot be worked out (no pairs of
//! sequences, or no sampled monomer with relatives at home and away, in a
//! group) are left out of both counts. When the pair's sequences can be
//! dealt out in no more ways, C(n₁ + n₂, n₁), than
//! [`CompareParams::permutations`], every way is worked out: an exact test,
//! whose smallest p is 1/C, or 2/C for groups of equal size, where a
//! relabelling and its swap give the same F_ST and mean. Otherwise that many
//! are drawn at random (seeded by [`CompareParams::seed`] and the family's
//! consensus, so the same on any thread count and whatever the family's
//! number) and p = (1 + those at least the
//! data's) / (1 + those drawn) (Phipson & Smyth 2010, Stat Appl Genet Mol
//! Biol 9:39).
//!
//! The private shares are measured on the monomers that
//! [`FamWork::nearest`] samples (up to [`CompareParams::sample`] per group,
//! evenly spaced), and their nearest relatives come from
//! [`FamWork::per_sequence`]'s list of each one's fewest differences to every
//! sequence (exact for the nearest, only a bound for the others until a
//! relabelling needs them). After relabelling, a group's sampled monomers
//! come from both of the pair's groups, which were sampled at different
//! rates, so each counts its group's eligible monomers over those sampled;
//! for the data's own labels that weighting changes nothing. The private
//! test is left out (`NA`) for pairs called `few`.
//!
//! **Within sets of homologues** ([`HomTests`], with
//! [`super::Comparer::homologues`]). Where both groups hold the same
//! chromosomes (two accessions, two haplotypes), most free relabellings put
//! both homologues of a chromosome in one group, which the data never does;
//! under chromosome-specific structure that makes the free test
//! conservative, and it cannot say whether the groups differ the same way on
//! every chromosome. Declared sets of homologues restrict the relabellings:
//! the pair's sequences are dealt out again only within each set, as many to
//! each group as it has in the set, and a sequence in no set, or in a set
//! with sequences of one of the two groups only, keeps its group. With one
//! homologue of each of k chromosomes in each group there are 2^k
//! relabellings. The null hypothesis is that within each set the sequences
//! are exchangeable (which homologue is in which group is chance), so a
//! small p says that the groups differ in the same direction across the
//! sets. The statistics and p are worked out as above. Every relabelling is
//! worked out when there are no more than [`CompareParams::permutations`]
//! (an exact test, whose smallest p is 1/R, or 2/R for F_ST and the mean
//! when every set has as many sequences in each group and none keeps its
//! group, the data's labelling and its swap then both being relabellings);
//! else that many are drawn, each set dealt out on its own (seeded apart
//! from the free relabellings).
//!
//! **Site classes** (after the transition stages of Strachan, Webb & Dover
//! 1985, EMBO J 4:1701). At each position of the shared consensus with a
//! symbol (a base or a deletion) in both groups, each group's frequency of
//! each symbol is the mean over its sequences with a symbol there of the
//! share of their monomers with it: sequences, not monomers, are weighed
//! alike, so one large array does not decide a group's frequencies. A symbol
//! is *present* in a group at frequency [`CompareParams::site_freq`] (0.1)
//! or more; with present sets S₁ and S₂, the position is:
//! - `fixed` when they share no symbol (a diagnostic difference);
//! - `shared` when they share two or more (a polymorphism in both);
//! - `monomorphic` when both are the same single symbol;
//! - `partly_fixed` in a group when the other has a single symbol, which this
//!   group also has but at under half its frequency (a variant has spread
//!   to most of the group);
//! - `private_poly` in a group when the other has a single symbol, which
//!   this group has at half or more (a variant in part of the group only);
//! - `private_poly_both` when they share one symbol and each has another.

use super::{Call, CompareParams, Counts, Draws, FamWork, call_of, dxy, is_private, num, pairs, spaced};
use crate::hor_pairs::{DELETED, MonomerSet};
use rayon::prelude::*;
use std::io::{self, Write};

/// A relabelled statistic counts as at least the data's when within this
/// of it (the same split of counts gives the same value to the last bit;
/// this covers equal values reached by sums in another order).
const EPS: f64 = 1e-9;

/// Salt of the relabellings' draws, apart from the replicates'.
const SALT: u64 = 0x7065_726d_7574_6573;

/// Salt of the relabellings within sets of homologues.
const HOM_SALT: u64 = 0x686f_6d6f_6c6f_6773;

/// Site classes of a pair of groups (notes at the top of
/// `src/compare/perm.rs`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SiteClasses {
    /// Positions with a symbol in both groups.
    pub positions: usize,
    /// The same single symbol in both.
    pub monomorphic: usize,
    /// Two or more symbols present in both.
    pub shared: usize,
    /// The other group has one symbol, present in this group at half its
    /// frequency or more, beside a variant.
    pub private_poly: [usize; 2],
    /// The other group has one symbol, present in this group at under half
    /// its frequency.
    pub partly_fixed: [usize; 2],
    /// One symbol shared, and another present in each group.
    pub private_poly_both: usize,
    /// No symbol present in both.
    pub fixed: usize,
}

/// Permutation tests and site classes of a pair of groups in an analysed
/// family (notes at the top of `src/compare/perm.rs`); NaN where there was
/// nothing to test.
#[derive(Clone, Debug)]
pub struct PairTests {
    /// Index into [`super::Comparison::families`].
    pub family: usize,
    /// The two groups, as in [`super::PairStats::groups`].
    pub groups: [usize; 2],
    /// Sequences with monomers of the family in each group: the units
    /// dealt out.
    pub sequences: [usize; 2],
    /// Ways to deal the pair's sequences out between the groups,
    /// C(n₁ + n₂, n₁) (exact up to 2⁵³).
    pub relabellings: f64,
    /// Relabellings worked out besides the data's own: all of them
    /// ([`PairTests::exhaustive`]), or as many as
    /// [`CompareParams::permutations`] drawn at random; 0 when off.
    pub permutations: usize,
    /// Whether every relabelling was worked out.
    pub exhaustive: bool,
    /// The data's F_ST ([`super::PairStats::fst`]).
    pub fst: f64,
    /// The mean of the data's two private shares.
    pub private_mean: f64,
    /// p of F_ST.
    pub p_fst: f64,
    /// p of the mean private share.
    pub p_private_mean: f64,
    /// p of each group's private share.
    pub p_private: [f64; 2],
    /// Site classes.
    pub classes: SiteClasses,
    /// The fixed positions (0-based on the shared consensus), with the
    /// symbols present in each group as bit sets (bit 0–3 a base, 4 a
    /// deletion).
    pub diagnostic: Vec<(u32, u8, u8)>,
    /// The tests with relabellings only within sets of homologues, when
    /// homologues were declared ([`super::Comparer::homologues`]).
    pub homologues: Option<HomTests>,
}

/// The permutation tests of a pair of groups with relabellings only within
/// sets of homologues (notes at the top of `src/compare/perm.rs`); NaN where
/// there was nothing to test. The data's statistics are those of
/// [`PairTests`].
#[derive(Clone, Debug)]
pub struct HomTests {
    /// Sets of homologues with sequences in both groups: those dealt out
    /// again.
    pub sets: usize,
    /// Sequences of each group that keep it: in no set, or in a set with
    /// sequences of one of the two groups only.
    pub fixed: [usize; 2],
    /// Ways to deal the sets' sequences out, the product over sets of
    /// C(m, m₁) for a set of m sequences, m₁ of the first group (1 with no
    /// set; exact up to 2⁵³).
    pub relabellings: f64,
    /// Relabellings worked out besides the data's own: all of them
    /// ([`HomTests::exhaustive`]), or as many as
    /// [`CompareParams::permutations`] drawn at random; 0 when no test was
    /// made.
    pub permutations: usize,
    /// Whether every relabelling was worked out.
    pub exhaustive: bool,
    /// Whether every set has as many sequences in each group and no
    /// sequence keeps its group, so that swapping the groups is a
    /// relabelling.
    pub balanced: bool,
    /// p of F_ST.
    pub p_fst: f64,
    /// p of the mean private share.
    pub p_private_mean: f64,
    /// p of each group's private share.
    pub p_private: [f64; 2],
}

impl HomTests {
    /// The smallest p of F_ST or the mean private share that the
    /// relabellings can give; NaN when no test was made.
    pub fn min_p(&self) -> f64 {
        if self.permutations == 0 {
            f64::NAN
        } else if self.exhaustive {
            (if self.balanced { 2.0 } else { 1.0 }) / self.relabellings
        } else {
            1.0 / (self.permutations + 1) as f64
        }
    }
}

impl PairTests {
    /// The smallest p of F_ST or the mean private share that the
    /// relabellings can give; NaN when off.
    pub fn min_p(&self) -> f64 {
        if self.permutations == 0 {
            f64::NAN
        } else if self.exhaustive {
            (if self.sequences[0] == self.sequences[1] { 2.0 } else { 1.0 }) / self.relabellings
        } else {
            1.0 / (self.permutations + 1) as f64
        }
    }
}

/// The relabellings of a pair: for each, a bit set over the pair's
/// sequences (group 1's first), set for those dealt to group 1. The first is
/// the data's own.
struct Labels {
    words: usize,
    bits: Vec<u64>,
    exhaustive: bool,
}

impl Labels {
    fn len(&self) -> usize {
        self.bits.len() / self.words
    }

    /// Whether relabelling r deals sequence i to group 1.
    fn get(&self, r: usize, i: usize) -> bool {
        self.bits[r * self.words + i / 64] >> (i % 64) & 1 != 0
    }
}

/// C(n, k) exactly, when it fits in 64 bits.
fn choose_exact(n: usize, k: usize) -> Option<u64> {
    let mut c: u128 = 1;
    for i in 0..k.min(n - k) {
        // C(n, i + 1) = C(n, i) (n − i) / (i + 1), exact at every step
        c = c.checked_mul((n - i) as u128)? / (i + 1) as u128;
    }
    u64::try_from(c).ok()
}

/// C(n, k), in floating point.
fn choose(n: usize, k: usize) -> f64 {
    match choose_exact(n, k) {
        Some(c) => c as f64,
        None => (0..k.min(n - k)).fold(1f64, |c, i| c * (n - i) as f64 / (i + 1) as f64),
    }
}

/// The relabellings of `n` sequences, `n1` to group 1: every one when there
/// are no more than `perms`, the data's first and then in lexicographic order;
/// else the data's and `perms` drawn uniformly from `g`.
fn labels(n1: usize, n: usize, perms: usize, mut g: Draws) -> Labels {
    let words = n.div_ceil(64).max(1);
    let mut bits = Vec::new();
    let mut push = |idx: &[usize]| {
        let at = bits.len();
        bits.resize(at + words, 0);
        for &i in idx {
            bits[at + i / 64] |= 1 << (i % 64);
        }
    };
    let mut c: Vec<usize> = (0..n1).collect();
    push(&c);
    let exhaustive = choose_exact(n, n1).is_some_and(|x| x <= perms as u64);
    if exhaustive {
        // the next combination: the last index that can move up does, and
        // those after it follow on
        while let Some(i) = (0..n1).rev().find(|&i| c[i] < n - n1 + i) {
            c[i] += 1;
            for j in i + 1..n1 {
                c[j] = c[j - 1] + 1;
            }
            push(&c);
        }
    } else {
        // the first n1 of a partial Fisher–Yates shuffle
        let mut idx: Vec<usize> = (0..n).collect();
        for _ in 0..perms {
            for i in 0..n1 {
                let j = i + g.below(n - i);
                idx.swap(i, j);
            }
            push(&idx[..n1]);
        }
    }
    Labels { words, bits, exhaustive }
}

/// The next combination of `c.len()` of `0..m` in lexicographic order: the
/// last index that can move up does, and those after it follow on; false
/// after the last.
fn next_combination(c: &mut [usize], m: usize) -> bool {
    let k = c.len();
    let Some(i) = (0..k).rev().find(|&i| c[i] < m - k + i) else {
        return false;
    };
    c[i] += 1;
    for j in i + 1..k {
        c[j] = c[j - 1] + 1;
    }
    true
}

/// The relabellings of `n` sequences (the first `n1` the data's group 1)
/// within sets: each of `sets` lists local sequence numbers, ascending, and
/// keeps as many in group 1 as it has below `n1`; a sequence in no set keeps
/// its group. Every one when there are no more than `perms` (the data's
/// first, then the last set's ways fastest, each set's in lexicographic
/// order), else the data's and `perms` drawn from `g`, each set dealt out
/// on its own.
fn set_labels(n1: usize, n: usize, sets: &[Vec<usize>], perms: usize, mut g: Draws) -> Labels {
    let words = n.div_ceil(64).max(1);
    let k1: Vec<usize> = sets.iter().map(|s| s.iter().filter(|&&i| i < n1).count()).collect();
    // the sequences that keep group 1
    let mut fixed = vec![0u64; words];
    let mut moves = vec![false; n];
    for &i in sets.iter().flatten() {
        moves[i] = true;
    }
    for i in (0..n1).filter(|&i| !moves[i]) {
        fixed[i / 64] |= 1 << (i % 64);
    }
    let mut bits = Vec::new();
    // each set's picks: positions in its list dealt to group 1
    let mut push = |picks: &[Vec<usize>]| {
        bits.extend_from_slice(&fixed);
        let at = bits.len() - words;
        for (s, c) in sets.iter().zip(picks) {
            for &j in c {
                bits[at + s[j] / 64] |= 1 << (s[j] % 64);
            }
        }
    };
    let first: Vec<Vec<usize>> = k1.iter().map(|&k| (0..k).collect()).collect();
    let mut c = first.clone();
    push(&c);
    let total = sets.iter().zip(&k1).try_fold(1u64, |r, (s, &k)| r.checked_mul(choose_exact(s.len(), k)?));
    let exhaustive = total.is_some_and(|x| x <= perms as u64);
    if exhaustive {
        // an odometer: the last set moves on, and a set that has been
        // through every way starts again as the one before it moves on
        'all: loop {
            let mut s = sets.len();
            loop {
                if s == 0 {
                    break 'all;
                }
                s -= 1;
                if next_combination(&mut c[s], sets[s].len()) {
                    break;
                }
                c[s].clone_from(&first[s]);
            }
            push(&c);
        }
    } else {
        // per set, the first k of a partial Fisher–Yates shuffle
        let mut idx: Vec<Vec<usize>> = sets.iter().map(|s| (0..s.len()).collect()).collect();
        for _ in 0..perms {
            for (s, &k) in k1.iter().enumerate() {
                let m = idx[s].len();
                for i in 0..k {
                    let j = i + g.below(m - i);
                    idx[s].swap(i, j);
                }
                c[s].clear();
                c[s].extend_from_slice(&idx[s][..k]);
            }
            push(&c);
        }
    }
    Labels { words, bits, exhaustive }
}

/// The sets of homologues of the pair of present groups `(a, b)` with
/// sequences in both groups, each as local sequence numbers (group 1's
/// first, as in [`Labels`]), ascending, from `set`, each family sequence's
/// set (numbering of `off`); and the sequences of each group that keep it.
fn pair_sets(set: &[Option<u32>], off: &[usize], a: usize, b: usize) -> (Vec<Vec<usize>>, [usize; 2]) {
    let (n1, n2) = (off[a + 1] - off[a], off[b + 1] - off[b]);
    let seq = |i: usize| if i < n1 { off[a] + i } else { off[b] + i - n1 };
    let mut v: Vec<(u32, usize)> = (0..n1 + n2).filter_map(|i| set[seq(i)].map(|s| (s, i))).collect();
    v.sort_unstable();
    let sets: Vec<Vec<usize>> =
        v.chunk_by(|x, y| x.0 == y.0).filter(|s| s[0].1 < n1 && s[s.len() - 1].1 >= n1).map(|s| s.iter().map(|x| x.1).collect()).collect();
    let moving1: usize = sets.iter().map(|s| s.iter().filter(|&&i| i < n1).count()).sum();
    let moving: usize = sets.iter().map(Vec::len).sum();
    (sets, [n1 - moving1, n2 - (moving - moving1)])
}

/// p of F_ST, of the mean private share and of each group's share, from
/// every relabelling's statistics (NaN for those not worked out).
fn p_values(st: &Stats) -> (f64, f64, [f64; 2]) {
    let p_fst = if st.fst.is_empty() { f64::NAN } else { p_value(&st.fst) };
    if st.private.is_empty() {
        return (p_fst, f64::NAN, [f64::NAN; 2]);
    }
    let mean: Vec<f64> = st.private.iter().map(|x| (x[0] + x[1]) / 2.0).collect();
    (p_fst, p_value(&mean), [0, 1].map(|x| p_value(&st.private.iter().map(|y| y[x]).collect::<Vec<f64>>())))
}

/// p: the share of `v` (the data's value first) at least the data's, among
/// those defined; NaN when the data's is not.
fn p_value(v: &[f64]) -> f64 {
    let s0 = v[0];
    if !s0.is_finite() {
        return f64::NAN;
    }
    let (mut ge, mut n) = (0usize, 0usize);
    for &s in v.iter().filter(|s| s.is_finite()) {
        n += 1;
        ge += usize::from(s >= s0 - EPS);
    }
    ge as f64 / n as f64
}

/// Symbol counts at each position over the monomers `r` of one sequence.
fn seq_counts(set: &MonomerSet, r: (usize, usize), l: usize) -> Vec<Counts> {
    let mut c = vec![[0u32; 5]; l];
    for i in r.0..r.1 {
        for (p, x) in c.iter_mut().enumerate() {
            match set.symbol(i, p) {
                s @ 0..=3 => x[s as usize] += 1,
                DELETED => x[4] += 1,
                _ => {}
            }
        }
    }
    c
}

/// A group's (or a relabelled group's) counts at each position, and its
/// pairs of monomers of one sequence, all and agreeing.
#[derive(Clone)]
struct Split {
    c: Vec<Counts>,
    wp: Vec<u64>,
    wa: Vec<u64>,
}

impl Split {
    fn new(l: usize) -> Self {
        Split { c: vec![[0; 5]; l], wp: vec![0; l], wa: vec![0; l] }
    }

    fn clear(&mut self) {
        self.c.iter_mut().for_each(|x| *x = [0; 5]);
        self.wp.iter_mut().for_each(|x| *x = 0);
        self.wa.iter_mut().for_each(|x| *x = 0);
    }

    /// One sequence's counts at the positions `at` of `c`, with its pairs.
    fn of_seq(c: &[Counts], at: &[usize]) -> Self {
        let mut s = Split::new(at.len());
        for (j, &p) in at.iter().enumerate() {
            s.c[j] = c[p];
            (s.wp[j], s.wa[j]) = pairs(&c[p]);
        }
        s
    }

    /// Adds `o` (of as many positions).
    fn add(&mut self, o: &Split) {
        for (x, y) in self.c.iter_mut().zip(&o.c) {
            for k in 0..5 {
                x[k] += y[k];
            }
        }
        for (x, y) in self.wp.iter_mut().zip(&o.wp) {
            *x += y;
        }
        for (x, y) in self.wa.iter_mut().zip(&o.wa) {
            *x += y;
        }
    }

    /// `all` less `self`, into `out`.
    fn rest(&self, all: &Split, out: &mut Split) {
        for p in 0..self.c.len() {
            for k in 0..5 {
                out.c[p][k] = all.c[p][k] - self.c[p][k];
            }
            out.wp[p] = all.wp[p] - self.wp[p];
            out.wa[p] = all.wa[p] - self.wa[p];
        }
    }

    /// Mean differences at position p between two monomers on different
    /// sequences (as [`super::Sites::between`]).
    fn between(&self, p: usize) -> Option<f64> {
        let (n, a) = pairs(&self.c[p]);
        let (n, a) = (n - self.wp[p], a - self.wa[p]);
        (n > 0).then(|| 1.0 - a as f64 / n as f64)
    }
}

/// F_ST of two groups' counts, worked out as [`FamWork::site_stats`] does.
fn fst_of(g1: &Split, g2: &Split) -> f64 {
    let (mut pa, mut pb, mut d) = (0f64, 0f64, 0f64);
    for p in 0..g1.c.len() {
        let (Some(x), Some(y), Some(z)) = (g1.between(p), g2.between(p), dxy(&g1.c[p], &g2.c[p])) else {
            continue;
        };
        pa += x;
        pb += y;
        d += z;
    }
    if d > 0.0 { 1.0 - (pa + pb) / 2.0 / d } else { f64::NAN }
}

/// A group's frequency of each symbol at each position, each of its
/// sequences with a symbol there weighed alike, and how many there are.
fn group_freqs(counts: &[Vec<Counts>], l: usize) -> Vec<([f64; 5], u32)> {
    let mut f = vec![([0f64; 5], 0u32); l];
    for c in counts {
        for (y, x) in f.iter_mut().zip(c) {
            let n: u32 = x.iter().sum();
            if n > 0 {
                for k in 0..5 {
                    y.0[k] += x[k] as f64 / n as f64;
                }
                y.1 += 1;
            }
        }
    }
    for y in f.iter_mut().filter(|y| y.1 > 0) {
        for k in 0..5 {
            y.0[k] /= y.1 as f64;
        }
    }
    f
}

/// The symbols present at frequency `t` or more, as a bit set.
fn present(f: &[f64; 5], t: f64) -> u8 {
    (0..5).filter(|&k| f[k] >= t - EPS).fold(0, |m, k| m | 1 << k)
}

/// The site classes of two groups' frequencies, and the fixed positions.
fn site_classes(f1: &[([f64; 5], u32)], f2: &[([f64; 5], u32)], t: f64) -> (SiteClasses, Vec<(u32, u8, u8)>) {
    let mut c = SiteClasses::default();
    let mut diag = Vec::new();
    for (p, (x, y)) in f1.iter().zip(f2).enumerate() {
        if x.1 == 0 || y.1 == 0 {
            continue;
        }
        c.positions += 1;
        let (s1, s2) = (present(&x.0, t), present(&y.0, t));
        let both = s1 & s2;
        match (both.count_ones(), s1.count_ones(), s2.count_ones()) {
            (0, _, _) => {
                c.fixed += 1;
                diag.push((p as u32, s1, s2));
            }
            (2.., _, _) => c.shared += 1,
            (1, 1, 1) => c.monomorphic += 1,
            (1, _, 1) | (1, 1, _) => {
                // the group with a variant, and its frequency of the other's
                // one symbol
                let (g, f) = if s2.count_ones() == 1 { (0, x.0) } else { (1, y.0) };
                if f[both.trailing_zeros() as usize] < 0.5 {
                    c.partly_fixed[g] += 1;
                } else {
                    c.private_poly[g] += 1;
                }
            }
            _ => c.private_poly_both += 1,
        }
    }
    (c, diag)
}

/// A monomer's list of fewest differences to the family's sequences
/// ([`FamWork::per_sequence`]).
type Near = (Vec<(u32, u32, bool)>, Vec<usize>);

/// The fewest differences of monomer `q` to the sequences of its new group
/// (those where `label` is `mine`) and to the others, from `m`, the pair's
/// part of its [`Near`] list (local sequence numbers, sorted): the first of
/// each, counted in full first if only known to be further than the
/// nearest (which moves it no nearer: the list is sorted again behind it,
/// and the walk goes on). `group` gives a local sequence's group and number
/// in the family.
#[allow(clippy::too_many_arguments)]
fn walk(
    w: &FamWork,
    q: usize,
    m: &mut [(u32, u32, bool)],
    elig: &[(usize, usize)],
    group: &impl Fn(u32) -> (usize, usize),
    label: impl Fn(u32) -> bool,
    mine: bool,
) -> (Option<u32>, Option<u32>) {
    let (mut own, mut oth) = (None, None);
    let mut i = 0;
    while i < m.len() && (own.is_none() || oth.is_none()) {
        let (d, t, exact) = m[i];
        let home = label(t) == mine;
        if (home && own.is_some()) || (!home && oth.is_some()) {
            i += 1;
            continue;
        }
        if !exact {
            let (h, s) = group(t);
            let (lo, hi) = elig[s];
            m[i] = (w.set.nearest(q, &w.eligible[h][lo..hi], 0..0), t, true);
            m[i..].sort_unstable();
            continue;
        }
        if home {
            own = Some(d);
        } else {
            oth = Some(d);
        }
        i += 1;
    }
    (own, oth)
}

/// Per relabelling: F_ST, and each relabelled group's private share
/// (NaN where not worked out).
struct Stats {
    fst: Vec<f64>,
    private: Vec<[f64; 2]>,
}

/// The family's sequences: their counts and numbering (group h's are
/// `off[h]..off[h + 1]`, as in [`FamWork::nearest`]), and each one's
/// eligible monomers as a range of its group's.
struct Family {
    counts: Vec<Vec<Counts>>,
    off: Vec<usize>,
    elig: Vec<(usize, usize)>,
}

impl Family {
    fn new(w: &FamWork) -> Self {
        let mut off = vec![0usize];
        let mut elig: Vec<(usize, usize)> = Vec::new();
        for (h, ss) in w.seqs.iter().enumerate() {
            let e = &w.eligible[h];
            for &(a, b) in ss {
                elig.push((e.partition_point(|&i| (i as usize) < a), e.partition_point(|&i| (i as usize) < b)));
            }
            off.push(elig.len());
        }
        let ranges: Vec<(usize, usize)> = w.seqs.iter().flatten().copied().collect();
        let counts = ranges.par_iter().map(|&r| seq_counts(&w.set, r, w.unit())).collect();
        Family { counts, off, elig }
    }
}

/// F_ST under every relabelling of the pair of present groups `(a, b)`.
///
/// A position where the pair's monomers have one symbol adds exactly 0 to
/// every sum of [`fst_of`] (no pair differs there), whatever the split, so
/// only the others are summed: the same values, to the last bit.
fn relabelled_fst(fam: &Family, a: usize, b: usize, lab: &Labels, l: usize) -> Vec<f64> {
    let (off, counts) = (&fam.off, &fam.counts);
    let (n1, n2) = (off[a + 1] - off[a], off[b + 1] - off[b]);
    let seq = |i: usize| if i < n1 { off[a] + i } else { off[b] + i - n1 };
    let mut seen = vec![0u8; l];
    for i in 0..n1 + n2 {
        for (s, x) in seen.iter_mut().zip(&counts[seq(i)]) {
            for k in 0..5 {
                *s |= u8::from(x[k] > 0) << k;
            }
        }
    }
    let at: Vec<usize> = (0..l).filter(|&p| seen[p].count_ones() >= 2).collect();
    let seqs: Vec<Split> = (0..n1 + n2).map(|i| Split::of_seq(&counts[seq(i)], &at)).collect();
    let m = at.len();
    let mut all = Split::new(m);
    for s in &seqs {
        all.add(s);
    }
    (0..lab.len())
        .into_par_iter()
        .map_init(
            || (Split::new(m), Split::new(m)),
            |(x, y), r| {
                // sum the smaller side, the other is the rest
                x.clear();
                let ones = n1 <= n2;
                for i in (0..n1 + n2).filter(|&i| lab.get(r, i) == ones) {
                    x.add(&seqs[i]);
                }
                x.rest(&all, y);
                if ones { fst_of(x, y) } else { fst_of(y, x) }
            },
        )
        .collect()
}

/// The private shares of the relabelled groups under every relabelling of
/// the pair `(a, b)`: `samples` are the family's sampled monomers (group,
/// monomer, sequence number) and `near` their lists.
#[allow(clippy::too_many_arguments)]
fn relabelled_private(
    w: &FamWork,
    cp: &CompareParams,
    fam: &Family,
    a: usize,
    b: usize,
    lab: &Labels,
    samples: &[(usize, usize, usize)],
    near: &[Near],
) -> Vec<[f64; 2]> {
    let off = &fam.off;
    let n1 = off[a + 1] - off[a];
    let group = |t: u32| {
        let t = t as usize;
        if t < n1 { (a, off[a] + t) } else { (b, off[b] + t - n1) }
    };
    let nr = lab.len();
    let mine: Vec<usize> = (0..samples.len()).filter(|&i| samples[i].0 == a || samples[i].0 == b).collect();
    // for relabelling r, new group x (0: dealt to group 1) and old group o:
    // at r * 8 + x * 4 + o * 2, the sampled monomers with relatives at home
    // and away, and of them those private
    let tally = mine
        .par_iter()
        .with_min_len(4)
        .fold(
            || vec![0u32; nr * 8],
            |mut tally, &si| {
                let (k, q, me) = samples[si];
                let (list, bounds) = &near[si];
                let mut m: Vec<(u32, u32, bool)> = list[bounds[a]..bounds[a + 1]]
                    .iter()
                    .map(|&(d, t, e)| (d, t - off[a] as u32, e))
                    .chain(list[bounds[b]..bounds[b + 1]].iter().map(|&(d, t, e)| (d, t - off[b] as u32 + n1 as u32, e)))
                    .collect();
                m.sort_unstable();
                let (lm, o) = if k == a { (me - off[a], 0) } else { (n1 + me - off[b], 1) };
                for r in 0..nr {
                    let to1 = lab.get(r, lm);
                    let (Some(own), Some(oth)) = walk(w, q, &mut m, &fam.elig, &group, |t| lab.get(r, t as usize), to1) else {
                        continue;
                    };
                    let at = r * 8 + usize::from(!to1) * 4 + o * 2;
                    tally[at] += 1;
                    tally[at + 1] += u32::from(is_private(own, oth, cp.private_ratio, cp.private_add));
                }
                tally
            },
        )
        .reduce(
            || vec![0u32; nr * 8],
            |mut x, y| {
                for (u, v) in x.iter_mut().zip(&y) {
                    *u += v;
                }
                x
            },
        );
    // a monomer stands for its old group's eligible monomers over those sampled
    let wt = [a, b].map(|h| {
        let s = spaced(&w.eligible[h], cp.sample).len();
        if s > 0 { w.eligible[h].len() as f64 / s as f64 } else { 0.0 }
    });
    (0..nr)
        .map(|r| {
            [0, 1].map(|x| {
                let t = &tally[r * 8 + x * 4..r * 8 + x * 4 + 4];
                let n = wt[0] * t[0] as f64 + wt[1] * t[2] as f64;
                if n > 0.0 { (wt[0] * t[1] as f64 + wt[1] * t[3] as f64) / n } else { f64::NAN }
            })
        })
        .collect()
}

/// Every relabelling's statistics for the pair `(a, b)`: F_ST only when
/// `fst`, the private shares only when `private` (else empty).
#[allow(clippy::too_many_arguments)]
fn relabelled(
    w: &FamWork,
    cp: &CompareParams,
    fam: &Family,
    (a, b): (usize, usize),
    lab: &Labels,
    samples: &[(usize, usize, usize)],
    near: &[Near],
    (fst, private): (bool, bool),
) -> Stats {
    Stats {
        fst: if fst { relabelled_fst(fam, a, b, lab, w.unit()) } else { Vec::new() },
        private: if private { relabelled_private(w, cp, fam, a, b, lab, samples, near) } else { Vec::new() },
    }
}

/// The relabellings of the pair `(a, b)` of family `w`.
fn pair_labels(w: &FamWork, cp: &CompareParams, fam: &Family, a: usize, b: usize) -> Labels {
    let off = &fam.off;
    let (n1, n2) = (off[a + 1] - off[a], off[b + 1] - off[b]);
    labels(n1, n1 + n2, cp.permutations, Draws::new(cp.seed ^ SALT, w.key(), w.pair_index(a, b)))
}

/// The permutation tests and site classes of every pair of groups in an
/// analysed family, in the order of its pairs ([`FamWork::nearest`] has
/// run); with `hom`, each input's sequences' sets of homologues
/// ([`super::Comparer::homologues`]), the tests within them too.
pub(super) fn family_tests(w: &FamWork, cp: &CompareParams, hom: Option<&[Vec<Option<u32>>]>) -> Vec<PairTests> {
    let l = w.unit();
    let np = w.present.len();
    let fam = Family::new(w);
    let off = &fam.off;
    let freqs: Vec<Vec<([f64; 5], u32)>> = (0..np).map(|h| group_freqs(&fam.counts[off[h]..off[h + 1]], l)).collect();
    let called = |a: usize, b: usize| {
        let p = &w.pairs[w.pair_index(a, b)];
        call_of(p.monomers, p.private) != Call::Few
    };
    // the sampled monomers of groups in a pair to test, as FamWork::nearest
    // samples them, and their lists
    let need: Vec<bool> = (0..np).map(|k| cp.permutations > 0 && (0..np).any(|h| h != k && called(k.min(h), k.max(h)))).collect();
    let samples: Vec<(usize, usize, usize)> = w
        .eligible
        .iter()
        .enumerate()
        .filter(|&(k, _)| need[k])
        .flat_map(|(k, v)| spaced(v, cp.sample).into_iter().map(move |q| (k, q as usize)))
        .map(|(k, q)| (k, q, off[k] + w.seqs[k].partition_point(|r| r.1 <= q)))
        .collect();
    let near: Vec<Near> = samples
        .par_iter()
        .map(|&(_, q, me)| {
            let (mut list, mut bounds) = (Vec::new(), Vec::new());
            w.per_sequence(q, me, off, &fam.elig, &mut list, &mut bounds);
            (list, bounds)
        })
        .collect();
    // each of the family's sequences' set of homologues (numbering of off)
    let sets: Option<Vec<Option<u32>>> = hom.filter(|_| w.seq_ids.len() == np).map(|h| w.seq_ids.iter().flatten().map(|&(i, s)| h[i][s]).collect());
    let mut out = Vec::new();
    for a in 0..np {
        for b in a + 1..np {
            let p = &w.pairs[w.pair_index(a, b)];
            let sequences = [off[a + 1] - off[a], off[b + 1] - off[b]];
            let (classes, diagnostic) = site_classes(&freqs[a], &freqs[b], cp.site_freq);
            let mut t = PairTests {
                family: w.family,
                groups: p.groups,
                sequences,
                relabellings: choose(sequences[0] + sequences[1], sequences[0]),
                permutations: 0,
                exhaustive: false,
                fst: p.fst,
                private_mean: (p.private[0] + p.private[1]) / 2.0,
                p_fst: f64::NAN,
                p_private_mean: f64::NAN,
                p_private: [f64::NAN; 2],
                classes,
                diagnostic,
                homologues: None,
            };
            // nothing to test where the data's statistic is not defined: F_ST
            // without two sequences in each group, private shares of `few`
            let test = (p.fst.is_finite(), called(a, b) && p.private.iter().all(|x| x.is_finite()));
            if cp.permutations > 0 && (test.0 || test.1) {
                let lab = pair_labels(w, cp, &fam, a, b);
                let st = relabelled(w, cp, &fam, (a, b), &lab, &samples, &near, test);
                t.permutations = lab.len() - 1;
                t.exhaustive = lab.exhaustive;
                if !st.fst.is_empty() {
                    debug_assert_eq!(st.fst[0].to_bits(), p.fst.to_bits(), "{} {}", st.fst[0], p.fst);
                }
                (t.p_fst, t.p_private_mean, t.p_private) = p_values(&st);
            }
            if let Some(set) = &sets {
                let (s, fixed) = pair_sets(set, off, a, b);
                let n1 = sequences[0];
                let mut h = HomTests {
                    sets: s.len(),
                    fixed,
                    relabellings: s.iter().map(|x| choose(x.len(), x.iter().filter(|&&i| i < n1).count())).product(),
                    permutations: 0,
                    exhaustive: false,
                    balanced: fixed == [0, 0] && s.iter().all(|x| 2 * x.iter().filter(|&&i| i < n1).count() == x.len()),
                    p_fst: f64::NAN,
                    p_private_mean: f64::NAN,
                    p_private: [f64::NAN; 2],
                };
                if cp.permutations > 0 && (test.0 || test.1) && !s.is_empty() {
                    let g = Draws::new(cp.seed ^ HOM_SALT, w.key(), w.pair_index(a, b));
                    let lab = set_labels(n1, n1 + sequences[1], &s, cp.permutations, g);
                    let st = relabelled(w, cp, &fam, (a, b), &lab, &samples, &near, test);
                    if !st.fst.is_empty() {
                        debug_assert_eq!(st.fst[0].to_bits(), p.fst.to_bits(), "{} {}", st.fst[0], p.fst);
                    }
                    h.permutations = lab.len() - 1;
                    h.exhaustive = lab.exhaustive;
                    (h.p_fst, h.p_private_mean, h.p_private) = p_values(&st);
                }
                t.homologues = Some(h);
            }
            out.push(t);
        }
    }
    out
}

/// p as written: six decimals (`--permutations` is at most 999,999), `NA`
/// when not worked out.
fn pnum(x: f64) -> String {
    if x.is_finite() { format!("{x:.6}") } else { "NA".to_string() }
}

/// A bit set of symbols as letters (`-` a deletion).
fn symbols(s: u8) -> String {
    (0..5).filter(|&k| s >> k & 1 != 0).map(|k| b"ACGT-"[k] as char).collect()
}

/// Header of [`write_tests`].
pub const TESTS_HEADER: &str = "#family\tgroup1\tgroup2\tsequences1\tsequences2\trelabellings\tpermutations\tmin_p\tfst\tp_fst\tprivate_mean\tp_private_mean\tp_private1\tp_private2\tpositions\tmonomorphic\tshared\tprivate_poly1\tprivate_poly2\tpartly_fixed1\tpartly_fixed2\tprivate_poly_both\tfixed\tdiagnostic";

/// The columns [`write_tests`] adds after [`TESTS_HEADER`]'s when homologues
/// were declared ([`HomTests`]).
pub const HOM_TESTS_HEADER: &str = "\thom_sets\thom_fixed1\thom_fixed2\thom_relabellings\thom_permutations\thom_min_p\thom_p_fst\thom_p_private_mean\thom_p_private1\thom_p_private2";

/// A count of relabellings as written: in full below 10¹⁵.
fn count(x: f64) -> String {
    if x < 1e15 { format!("{}", x as u64) } else { format!("{x:.3e}") }
}

/// One row per analysed family and pair of groups that both have it (the
/// keys and order of [`super::write_pairs`]): permutation tests and site
/// classes; with homologues declared, the tests within sets of homologues
/// after them ([`HOM_TESTS_HEADER`]).
pub fn write_tests<W: Write>(w: &mut W, c: &super::Comparison) -> io::Result<()> {
    writeln!(w, "{TESTS_HEADER}{}", if c.homologues { HOM_TESTS_HEADER } else { "" })?;
    for t in &c.tests {
        let [a, b] = t.groups;
        let k = &t.classes;
        let relabellings = count(t.relabellings);
        let diagnostic = if t.diagnostic.is_empty() {
            "-".to_string()
        } else {
            t.diagnostic.iter().map(|&(p, x, y)| format!("{}:{}/{}", p + 1, symbols(x), symbols(y))).collect::<Vec<_>>().join(",")
        };
        write!(
            w,
            "X{}\t{}\t{}\t{}\t{}\t{relabellings}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{diagnostic}",
            t.family + 1,
            c.groups[a],
            c.groups[b],
            t.sequences[0],
            t.sequences[1],
            t.permutations,
            pnum(t.min_p()),
            num(t.fst),
            pnum(t.p_fst),
            num(t.private_mean),
            pnum(t.p_private_mean),
            pnum(t.p_private[0]),
            pnum(t.p_private[1]),
            k.positions,
            k.monomorphic,
            k.shared,
            k.private_poly[0],
            k.private_poly[1],
            k.partly_fixed[0],
            k.partly_fixed[1],
            k.private_poly_both,
            k.fixed,
        )?;
        if c.homologues {
            match &t.homologues {
                Some(h) => write!(
                    w,
                    "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    h.sets,
                    h.fixed[0],
                    h.fixed[1],
                    count(h.relabellings),
                    h.permutations,
                    pnum(h.min_p()),
                    pnum(h.p_fst),
                    pnum(h.p_private_mean),
                    pnum(h.p_private[0]),
                    pnum(h.p_private[1]),
                )?,
                None => write!(w, "{}", "\tNA".repeat(10))?,
            }
        }
        writeln!(w)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compare::tests::work_of;
    use crate::hor_pairs::UNKNOWN;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
        /// `b`, changed at `pct`% to another symbol (a base or a deletion)
        fn sym(&mut self, b: u8, pct: u64) -> u8 {
            if self.below(100) < pct {
                [0, 1, 2, 3, DELETED][self.below(5) as usize]
            } else {
                b
            }
        }
    }

    /// Groups of sequences of monomers: `sizes` sequences per group, each of
    /// one of two types (about 15% apart, picked at random) with 4 to 15
    /// monomers (3% apart), a few too partial to be eligible.
    fn random_groups(g: &mut Rng, l: usize, sizes: &[usize]) -> Vec<Vec<Vec<Vec<u8>>>> {
        let t0: Vec<u8> = (0..l).map(|_| g.below(4) as u8).collect();
        let t1: Vec<u8> = t0.iter().map(|&b| g.sym(b, 15)).collect();
        sizes
            .iter()
            .map(|&n| {
                (0..n)
                    .map(|_| {
                        let t = if g.below(2) == 0 { &t0 } else { &t1 };
                        let founder: Vec<u8> = t.iter().map(|&b| g.sym(b, 5)).collect();
                        let k = 4 + g.below(12) as usize;
                        (0..k).map(|i| founder.iter().map(|&b| if i == 2 && g.below(3) == 0 { UNKNOWN } else { g.sym(b, 3) }).collect()).collect()
                    })
                    .collect()
            })
            .collect()
    }

    #[test]
    fn relabellings_are_every_split_or_a_seeded_draw() {
        // 2 of 5: all 10, the data's first
        let lab = labels(2, 5, 999, Draws::new(1, 0, 0));
        assert!(lab.exhaustive);
        assert_eq!(lab.len(), 10);
        let sets: Vec<Vec<usize>> = (0..lab.len()).map(|r| (0..5).filter(|&i| lab.get(r, i)).collect()).collect();
        assert_eq!(sets[0], [0, 1]);
        let mut uniq = sets.clone();
        uniq.sort();
        uniq.dedup();
        assert_eq!(uniq.len(), 10);
        // 8 of 16 (12,870 splits): the data's and 999 drawn, 8 each, the same
        // from the same seed
        let lab = labels(8, 16, 999, Draws::new(1, 3, 2));
        assert!(!lab.exhaustive);
        assert_eq!(lab.len(), 1000);
        assert!((0..lab.len()).all(|r| (0..16).filter(|&i| lab.get(r, i)).count() == 8));
        assert!((0..8).all(|i| lab.get(0, i)));
        assert_eq!(lab.bits, labels(8, 16, 999, Draws::new(1, 3, 2)).bits);
        assert_ne!(lab.bits, labels(8, 16, 999, Draws::new(1, 3, 1)).bits);
        // over 64 sequences
        let lab = labels(40, 90, 50, Draws::new(1, 0, 0));
        assert!((0..lab.len()).all(|r| (0..90).filter(|&i| lab.get(r, i)).count() == 40));
        assert_eq!((choose_exact(5, 2), choose_exact(16, 8), choose_exact(200, 100)), (Some(10), Some(12_870), None));
        assert!((choose(200, 100) / 9.054851465610328e58 - 1.0).abs() < 1e-9);
        // p counts the data's own and leaves out what is not defined
        assert_eq!(p_value(&[0.5, 0.2, 0.5, f64::NAN, 0.7]), 0.75);
        assert!(p_value(&[f64::NAN, 0.2]).is_nan());
    }

    /// Every relabelling's F_ST and private shares, against the groups made
    /// again from the relabelled sequences (F_ST through
    /// [`FamWork::site_stats`]) and nearest relatives counted pair by pair.
    #[test]
    fn relabelled_statistics_are_those_of_the_groups_dealt_again() {
        let mut g = Rng(0x7e57);
        let l = 70;
        // three groups; the last has more sequences than are counted in
        // full for each monomer (EXACT), so that relabellings need others
        for (sizes, perms) in [(&[3usize, 4, 2][..], 999), (&[5, 3, 11][..], 40)] {
            let groups = random_groups(&mut g, l, sizes);
            let cp = CompareParams { sample: 7, permutations: perms, replicates: 0, ..CompareParams::default() };
            let mut w = work_of(2, l, &groups, &cp);
            w.nearest(&cp);
            let fam = Family::new(&w);
            let samples: Vec<(usize, usize, usize)> = (0..sizes.len())
                .flat_map(|k| spaced(&w.eligible[k], cp.sample).into_iter().map(move |q| (k, q as usize)))
                .map(|(k, q)| (k, q, fam.off[k] + w.seqs[k].partition_point(|r| r.1 <= q)))
                .collect();
            let near: Vec<Near> = samples
                .iter()
                .map(|&(_, q, me)| {
                    let (mut list, mut bounds) = (Vec::new(), Vec::new());
                    w.per_sequence(q, me, &fam.off, &fam.elig, &mut list, &mut bounds);
                    (list, bounds)
                })
                .collect();
            let mut further = 0;
            for a in 0..sizes.len() {
                for b in a + 1..sizes.len() {
                    let lab = pair_labels(&w, &cp, &fam, a, b);
                    let st = relabelled(&w, &cp, &fam, (a, b), &lab, &samples, &near, (true, true));
                    assert_eq!(st.fst[0].to_bits(), w.pairs[w.pair_index(a, b)].fst.to_bits());
                    let (n1, n2) = (sizes[a], sizes[b]);
                    assert_eq!(lab.exhaustive, choose(n1 + n2, n1) <= perms as f64);
                    // local sequence i: its group, number in the family
                    let at = |i: usize| if i < n1 { (a, fam.off[a] + i) } else { (b, fam.off[b] + i - n1) };
                    let wt = [a, b].map(|h| w.eligible[h].len() as f64 / spaced(&w.eligible[h], cp.sample).len() as f64);
                    for r in 0..lab.len() {
                        // F_ST of the groups dealt again
                        let dealt: Vec<Vec<Vec<Vec<u8>>>> = [true, false]
                            .iter()
                            .map(|&one| (0..n1 + n2).filter(|&i| lab.get(r, i) == one).map(|i| groups[at(i).0][at(i).1 - fam.off[at(i).0]].clone()).collect())
                            .collect();
                        let fst = work_of(2, l, &dealt, &cp).pairs[0].fst;
                        assert!(fst.to_bits() == st.fst[r].to_bits(), "relabelling {r}: {fst} {}", st.fst[r]);
                        // private shares, nearest relatives pair by pair
                        let mut t = [[0u32; 4]; 2];
                        for &(k, q, me) in samples.iter().filter(|s| s.0 == a || s.0 == b) {
                            let lm = (0..n1 + n2).find(|&i| at(i).1 == me).unwrap();
                            let mine = lab.get(r, lm);
                            let nearest = |home: bool| {
                                (0..n1 + n2)
                                    .filter(|&i| i != lm && (lab.get(r, i) == mine) == home)
                                    .flat_map(|i| {
                                        let (h, s) = at(i);
                                        w.eligible[h][fam.elig[s].0..fam.elig[s].1].iter().map(|&j| w.set.mismatches_known(q, j as usize))
                                    })
                                    .min()
                            };
                            if let (Some(own), Some(oth)) = (nearest(true), nearest(false)) {
                                let (x, o) = (usize::from(!mine), usize::from(k == b));
                                t[x][o * 2] += 1;
                                t[x][o * 2 + 1] += u32::from(is_private(own, oth, cp.private_ratio, cp.private_add));
                            }
                        }
                        let want = [0, 1].map(|x| {
                            let n = wt[0] * t[x][0] as f64 + wt[1] * t[x][2] as f64;
                            if n > 0.0 { (wt[0] * t[x][1] as f64 + wt[1] * t[x][3] as f64) / n } else { f64::NAN }
                        });
                        assert_eq!(format!("{want:?}"), format!("{:?}", st.private[r]), "pair {a} {b}, relabelling {r}");
                        if r == 0 {
                            // the data's own: the pair's private shares
                            let p = &w.pairs[w.pair_index(a, b)];
                            assert!(want.iter().zip(&p.private).all(|(x, y)| (x - y).abs() < 1e-12 || (x.is_nan() && y.is_nan())), "{want:?} {p:#?}");
                        }
                    }
                }
            }
            further += near.iter().map(|x| x.0.iter().filter(|y| !y.2).count()).sum::<usize>();
            if sizes[2] > EXACT_FOR_TEST {
                assert!(further > 0);
            }
        }
    }

    /// [`super::super::EXACT`], as the test reads it.
    const EXACT_FOR_TEST: usize = super::super::EXACT;

    #[test]
    fn site_classes_by_frequency_of_sequences() {
        // per sequence, per position: counts of A, C, G, T, deleted
        let c = |v: &[[u32; 5]]| v.to_vec();
        let (a, cc, gg, t, d) = ([1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]);
        let mix = |x: [u32; 5], n: u32, y: [u32; 5], m: u32| -> [u32; 5] { std::array::from_fn(|k| x[k] * n + y[k] * m) };
        let none = [0u32; 5];
        // positions: monomorphic (with a variant at 5% in one array, under
        // the threshold), fixed, shared, private to group 1, partly fixed in
        // group 1, private in both, fixed against a deletion, no data in
        // group 2
        let g1 = [
            c(&[mix(a, 95, cc, 5), gg, mix(a, 1, gg, 1), a, t, mix(a, 70, cc, 30), d, a]),
            c(&[a, gg, mix(a, 1, gg, 1), mix(a, 7, t, 3), mix(a, 8, t, 2), a, d, a]),
        ];
        let g2 = [
            c(&[a, a, mix(a, 1, gg, 1), a, a, mix(a, 55, gg, 45), a, none]),
            c(&[a, a, gg, a, a, a, a, none]),
            c(&[a, a, a, a, a, a, a, none]),
        ];
        let (f1, f2) = (group_freqs(&g1, 8), group_freqs(&g2, 8));
        let (k, diag) = site_classes(&f1, &f2, 0.1);
        let want = SiteClasses { positions: 7, monomorphic: 1, shared: 1, private_poly: [1, 0], partly_fixed: [1, 0], private_poly_both: 1, fixed: 2 };
        assert_eq!(k, want);
        assert_eq!(diag, [(1, 0b100, 0b1), (6, 0b10000, 0b1)]);
        // the groups the other way round
        let (k, _) = site_classes(&f2, &f1, 0.1);
        assert_eq!((k.private_poly, k.partly_fixed), ([0, 1], [0, 1]));
        // a higher threshold drops the variants at 15%
        let (k, _) = site_classes(&f1, &f2, 0.2);
        assert_eq!((k.monomorphic, k.private_poly, k.private_poly_both), (3, [0, 0], 0));
        assert_eq!(symbols(0b10101), "AG-");
    }

    /// Two groups of `k` sequences, sequence j of each the homologue of the
    /// other's: chromosome j's type is `chr_pct`% from one founder, each
    /// sequence 3% from its chromosome's type, with 4 to 12 monomers 2% from
    /// it. With `effect`, a tenth of the positions differ between the groups
    /// on every chromosome, each group with its own base there.
    fn homologue_groups(g: &mut Rng, l: usize, k: usize, chr_pct: u64, effect: bool) -> Vec<Vec<Vec<Vec<u8>>>> {
        let t0: Vec<u8> = (0..l).map(|_| g.below(4) as u8).collect();
        let chr: Vec<Vec<u8>> = (0..k).map(|_| t0.iter().map(|&b| g.sym(b, chr_pct)).collect()).collect();
        let at: Vec<bool> = (0..l).map(|p| effect && p % 10 == 3).collect();
        let alt0: Vec<u8> = (0..l).map(|_| g.below(4) as u8).collect();
        let alt = [alt0.clone(), alt0.iter().map(|&b| (b + 1 + g.below(3) as u8) % 4).collect()];
        (0..2)
            .map(|h| {
                (0..k)
                    .map(|j| {
                        let founder: Vec<u8> = (0..l).map(|p| if at[p] { alt[h][p] } else { g.sym(chr[j][p], 3) }).collect();
                        let n = 4 + g.below(9) as usize;
                        (0..n).map(|_| founder.iter().map(|&b| g.sym(b, 2)).collect()).collect()
                    })
                    .collect()
            })
            .collect()
    }

    /// Sequence j of each of two groups of `k` in set j.
    fn pairs_of(k: usize) -> Vec<Vec<Option<u32>>> {
        (0..2).map(|_| (0..k).map(|j| Some(j as u32)).collect()).collect()
    }

    #[test]
    fn relabellings_within_sets_are_every_way_or_a_seeded_draw() {
        let as_sets = |lab: &Labels, n: usize| -> Vec<Vec<usize>> { (0..lab.len()).map(|r| (0..n).filter(|&i| lab.get(r, i)).collect()).collect() };
        // three pairs of homologues (0 with 3, 1 with 4, 2 with 5): 2³ ways,
        // the data's first and the two groups swapped last, each pair split
        let sets = vec![vec![0, 3], vec![1, 4], vec![2, 5]];
        let lab = set_labels(3, 6, &sets, 999, Draws::new(1, 0, 0));
        let s = as_sets(&lab, 6);
        assert!(lab.exhaustive);
        assert_eq!((s.len(), &s[0], &s[7]), (8, &vec![0, 1, 2], &vec![3, 4, 5]));
        let mut u = s.clone();
        u.sort();
        u.dedup();
        assert_eq!(u.len(), 8);
        assert!(s.iter().all(|x| sets.iter().all(|p| p.iter().filter(|i| x.contains(i)).count() == 1)), "{s:?}");
        // one set short of the 8 ways: drawn instead
        assert!(!set_labels(3, 6, &sets, 7, Draws::new(1, 0, 0)).exhaustive);
        // 3 keeps group 1 and 6 and 7 group 2 (in no set); a set of two of
        // group 1 and one of group 2: 2 × 3 ways
        let sets = vec![vec![0, 4], vec![1, 2, 5]];
        let s = as_sets(&set_labels(4, 8, &sets, 999, Draws::new(1, 0, 0)), 8);
        assert_eq!(s.len(), 6);
        assert!(s.iter().all(|x| x.len() == 4 && x.contains(&3) && !x.contains(&6) && !x.contains(&7)), "{s:?}");
        assert!(s.iter().all(|x| [1, 2, 5].iter().filter(|i| x.contains(i)).count() == 2), "{s:?}");
        // one set of every sequence: the free relabellings, worked out or
        // drawn, in the same order
        for (n1, n, perms) in [(2, 5, 999), (8, 16, 999), (40, 90, 50)] {
            let all = vec![(0..n).collect::<Vec<usize>>()];
            assert_eq!(set_labels(n1, n, &all, perms, Draws::new(1, 3, 2)).bits, labels(n1, n, perms, Draws::new(1, 3, 2)).bits);
        }
        // seven pairs, 50 drawn: each pair split, the same from the same seed
        let sets: Vec<Vec<usize>> = (0..7).map(|j| vec![j, 7 + j]).collect();
        let lab = set_labels(7, 14, &sets, 50, Draws::new(5, 1, 0));
        assert!(!lab.exhaustive && lab.len() == 51);
        assert!(as_sets(&lab, 14).iter().all(|x| sets.iter().all(|p| p.iter().filter(|i| x.contains(i)).count() == 1)));
        assert_eq!(lab.bits, set_labels(7, 14, &sets, 50, Draws::new(5, 1, 0)).bits);
        assert_eq!(set_labels(7, 14, &sets, 128, Draws::new(5, 1, 0)).len(), 128);
        // the sets of a pair of groups: those with sequences of both; family
        // sequences 0..3 of group 0, 3..5 of group 1, 5..8 of group 2
        let set = [Some(0), Some(1), None, Some(0), Some(2), Some(1), Some(1), Some(0)];
        let off = [0, 3, 5, 8];
        assert_eq!(pair_sets(&set, &off, 0, 1), (vec![vec![0, 3]], [2, 1]));
        assert_eq!(pair_sets(&set, &off, 0, 2), (vec![vec![0, 5], vec![1, 3, 4]], [1, 0]));
        assert_eq!(pair_sets(&set, &off, 1, 2), (vec![vec![0, 4]], [1, 2]));
    }

    /// Four pairs of homologues: the 16 ways to swap them or not, F_ST
    /// worked out again from the groups dealt out each way, give p by hand;
    /// a difference shared by every chromosome of a group gives the smallest
    /// p, 2/16. The free tests are those made without homologues.
    #[test]
    fn tests_within_homologues_by_hand() {
        let mut g = Rng(0x40a1);
        let (l, k) = (60, 4);
        let cp = CompareParams { sample: 40, permutations: 999, replicates: 0, ..CompareParams::default() };
        for effect in [true, false, false] {
            let groups = homologue_groups(&mut g, l, k, 10, effect);
            let mut w = work_of(2, l, &groups, &cp);
            w.nearest(&cp);
            let free = &family_tests(&w, &cp, None)[0];
            let t = &family_tests(&w, &cp, Some(&pairs_of(k)))[0];
            assert!(free.homologues.is_none());
            let p = |t: &PairTests| format!("{:?}", (t.permutations, t.p_fst, t.p_private_mean, t.p_private));
            assert_eq!(p(free), p(t));
            let h = t.homologues.as_ref().unwrap();
            assert_eq!((h.sets, h.fixed, h.relabellings, h.permutations, h.exhaustive, h.balanced), (4, [0, 0], 16.0, 15, true, true), "{h:?}");
            assert_eq!(h.min_p(), 2.0 / 16.0);
            // by hand: sequence j of group h goes to group h, or to the other
            // when bit j of m is set
            let data = w.pairs[0].fst;
            let ge = (0..16usize)
                .filter(|m| {
                    let dealt: Vec<Vec<Vec<Vec<u8>>>> = (0..2).map(|h| (0..k).map(|j| groups[h ^ (m >> j & 1)][j].clone()).collect()).collect();
                    work_of(2, l, &dealt, &cp).pairs[0].fst >= data - EPS
                })
                .count();
            assert_eq!(h.p_fst, ge as f64 / 16.0, "{h:?}");
            if effect {
                assert_eq!(h.p_fst, 2.0 / 16.0, "{h:?}");
            }
            assert!(h.p_private_mean.is_finite() && h.p_private.iter().all(|x| x.is_finite()), "{h:?}");
        }
        // a sequence of group 0 in no set keeps its group: 2³ ways, no swap
        let groups = homologue_groups(&mut g, l, k, 10, true);
        let mut w = work_of(2, l, &groups, &cp);
        w.nearest(&cp);
        let mut hom = pairs_of(k);
        hom[0][3] = None;
        let h = family_tests(&w, &cp, Some(&hom))[0].homologues.clone().unwrap();
        assert_eq!((h.sets, h.fixed, h.relabellings, h.permutations, h.balanced), (3, [1, 1], 8.0, 7, false), "{h:?}");
        assert_eq!(h.min_p(), 1.0 / 8.0);
        // no set with sequences of both groups: nothing to test
        let h = family_tests(&w, &cp, Some(&vec![vec![Some(0); k], vec![Some(1); k]]))[0].homologues.clone().unwrap();
        assert_eq!((h.sets, h.fixed, h.relabellings, h.permutations), (0, [4, 4], 1.0, 0), "{h:?}");
        assert!(h.p_fst.is_nan() && h.min_p().is_nan());
    }

    /// The null calibration of the tests within homologues: each pair of
    /// homologues drawn alike from its chromosome's type (chromosomes 10%
    /// apart) and nothing shared by a group's chromosomes. With six pairs
    /// there are 64 relabellings and p < 0.05 only at 2/64, which an exact
    /// test gives 1 time in 32; groups that differ on every chromosome give it
    /// every time. The free test, conservative here, is printed beside it
    /// (`cargo test --lib homologues_hold -- --nocapture`).
    #[test]
    fn tests_within_homologues_hold_their_level() {
        let mut g = Rng(0x7e58);
        let (l, k, reps) = (60, 6, 120);
        let cp = CompareParams { sample: 30, permutations: 999, replicates: 0, ..CompareParams::default() };
        let hom = pairs_of(k);
        for effect in [false, true] {
            let (mut fst, mut private, mut free, mut tested) = (0, 0, 0, 0);
            for _ in 0..reps {
                let groups = homologue_groups(&mut g, l, k, 10, effect);
                let mut w = work_of(2, l, &groups, &cp);
                w.nearest(&cp);
                let t = &family_tests(&w, &cp, Some(&hom))[0];
                let h = t.homologues.as_ref().unwrap();
                assert_eq!((h.relabellings, h.min_p()), (64.0, 2.0 / 64.0));
                fst += usize::from(h.p_fst < 0.05);
                free += usize::from(t.p_fst < 0.05);
                if h.p_private_mean.is_finite() {
                    tested += 1;
                    private += usize::from(h.p_private_mean < 0.05);
                }
            }
            println!("effect {effect}: p_fst < 0.05 in {fst} of {reps} within homologues, {free} free; p_private_mean < 0.05 in {private} of {tested}");
            if effect {
                assert_eq!(fst, reps);
            } else {
                // Binomial(120, 1/32) has mean 3.75; 12 or more has probability under 0.001
                assert!(fst < 12 && private < 12 && free < 12, "{fst} {private} {free}");
            }
        }
    }
}
