//! Naming families after known repeats ("templates"), so the same
//! satellite gets the same name in every run.
//!
//! A family takes the name of the template its consensus matches best,
//! allowing any rotation and either strand: the least circular edit
//! distance, min over rotations r of edit(F, rotate(T, r)), over
//! max(|F|, |T|), at or under `1 − min_identity`, with |F| within
//! `max_len_diff` of |T|. Arrays inherit their family's name
//! ([`crate::Report::template_of`]). The idea, though not the code, comes
//! from TRASH_2 (MIT licence, © 2024 TRASH), which names arrays by
//! circular Levenshtein distance over length at most 0.4.
//!
//! The distance is exact without aligning every rotation. One bit-parallel
//! pass of the reversed consensus over the reversed, doubled template gives,
//! for every rotation r, a lower bound: the least cost of F against any
//! stretch of the doubled template starting at r (a rotation is one such
//! stretch). Only rotations whose bound is under the best cost found so
//! far are aligned, in order of bound, so usually one or two are. Before
//! that a q-gram count filter (the q-gram lemma, with q as long as keeps
//! it lossless at the cost cap) and the length window skip pairs that
//! cannot match.

use crate::align::{Ends, Profile, max_cost};
use crate::seq::revcomp;

/// A known repeat consensus to name families after.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Template {
    /// Name written for families that match it.
    pub name: String,
    /// The consensus as codes (A=0, C=1, G=2, T=3, N=4), in any rotation
    /// and on either strand.
    pub codes: Vec<u8>,
}

impl Template {
    /// From ASCII bases (IUPAC codes become N, which never matches).
    pub fn from_ascii(name: impl Into<String>, seq: &[u8]) -> Self {
        Self { name: name.into(), codes: crate::seq::encode(seq) }
    }
}

/// Settings for naming families after templates ([`crate::Analyses::templates`]).
#[derive(Clone, Debug)]
pub struct TemplateParams {
    /// The known consensuses, in order of preference for ties.
    pub templates: Vec<Template>,
    /// Lowest identity, 1 − circular edit distance / max(|F|, |T|), for a
    /// family to take a template's name. Default 0.7: the identity at which
    /// arrays join one family ([`crate::Params::family_identity`]), so a
    /// template names the families that would have joined a family founded
    /// by it. Unrelated sequence lies well below: over every rotation and
    /// both strands, random pairs of 150–200 bp with lengths within 15%
    /// (2,000 pairs each) reach at most 0.56 at 50% AT, 0.58 at 64% AT and
    /// 0.61 at 75% AT (medians 0.51, 0.53, 0.56), and human alpha satellite
    /// (Dfam DF000000029.4) against Arabidopsis CEN178 (GenBank X04322.1)
    /// reaches 0.49. TRASH_2's cut-off, distance 0.4 (identity 0.6), lies
    /// within reach of random AT-rich pairs.
    pub min_identity: f64,
    /// Largest difference in length, as a fraction of the template's
    /// (default 0.15): |F| within ±15% of |T|.
    pub max_len_diff: f64,
}

impl Default for TemplateParams {
    fn default() -> Self {
        Self { templates: Vec::new(), min_identity: 0.7, max_len_diff: 0.15 }
    }
}

/// A family's best template ([`crate::Report::templates`]).
#[derive(Clone, Debug, PartialEq)]
pub struct TemplateHit {
    /// Index into [`TemplateParams::templates`].
    pub template: usize,
    /// The template's name.
    pub name: String,
    /// Circular edit distance between the family consensus and the template.
    pub cost: u32,
    /// 1 − cost / max(family consensus length, template length).
    pub identity: f64,
    /// True when the family consensus matches the template as given; false
    /// when it matches its reverse complement.
    pub strand: bool,
    /// The rotation: the family consensus aligns best to the template (or
    /// its reverse complement, by `strand`) rotated left by this many bases,
    /// so the consensus's first base sits at this position of it.
    pub offset: usize,
    /// Template length (bp).
    pub template_len: usize,
}

/// Least circular edit distance of `a` to `b`: min over rotations r of
/// edit(a, rotate(b, r)), with the least such r, when it is at most `k`;
/// None when every rotation costs more. Unit costs; code 4 (N) never
/// matches. Exact; see the module notes for how rotations are skipped.
pub fn circular_distance(a: &[u8], b: &[u8], k: u32) -> Option<(u32, usize)> {
    let pa = Profile::new(a);
    let ra: Vec<u8> = a.iter().rev().copied().collect();
    let mut sc = Vec::new();
    circular_distance_with(&pa, &Profile::new(&ra), b, k, &mut sc, &mut Vec::new())
}

/// [`circular_distance`] with `a` and its reverse prepared, and scratch.
pub(crate) fn circular_distance_with(
    pa: &Profile,
    pra: &Profile,
    b: &[u8],
    k: u32,
    sc: &mut Vec<u32>,
    cand: &mut Vec<(u32, usize)>,
) -> Option<(u32, usize)> {
    let (la, l) = (pa.len(), b.len());
    if l == 0 {
        return (la as u32 <= k).then_some((la as u32, 0));
    }
    // bb = b + b[..l-1]: every rotation is bb[r..r + l]
    let mut bb = Vec::with_capacity(2 * l);
    bb.extend_from_slice(b);
    bb.extend_from_slice(&b[..l - 1]);
    // reversed a over reversed bb, free start: the score at reversed end
    // n - r is the least cost of a against bb[r..e] for any e
    let rb: Vec<u8> = bb.iter().rev().copied().collect();
    pra.scores(&rb, false, sc);
    let n = bb.len();
    let floor = la.abs_diff(l) as u32;
    cand.clear();
    for r in 0..l {
        let lb = sc[n - r - 1].max(floor);
        if lb <= k {
            cand.push((lb, r));
        }
    }
    cand.sort_unstable();
    let mut best: Option<(u32, usize)> = None;
    for &(lb, r) in cand.iter() {
        if let Some((c, br)) = best {
            if lb > c {
                break;
            }
            if lb == c && r > br {
                continue;
            }
        }
        let c = pa.cost(&bb[r..r + l], Ends::Global);
        if c <= k && best.is_none_or(|(bc, br)| (c, r) < (bc, br)) {
            best = Some((c, r));
        }
    }
    best
}

/// Sorted circular q-grams of `s` (none holding code 4).
fn qgrams(s: &[u8], q: usize) -> Vec<u32> {
    let n = s.len();
    let mut v = Vec::with_capacity(n);
    if n == 0 {
        return v;
    }
    'pos: for i in 0..n {
        let mut x = 0u32;
        for t in 0..q {
            let c = s[(i + t) % n];
            if c > 3 {
                continue 'pos;
            }
            x = x << 2 | c as u32;
        }
        v.push(x);
    }
    v.sort_unstable();
    v
}

/// Size of the multiset intersection of two sorted lists.
fn shared(a: &[u32], b: &[u32]) -> usize {
    let (mut i, mut j, mut n) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                n += 1;
                i += 1;
                j += 1;
            }
        }
    }
    n
}

/// Longest q-gram size the filter uses.
const MAX_Q: usize = 8;

/// The q-gram lemma's floor for a consensus of length `la` and cost cap
/// `k`: an alignment with at most k edits leaves at least la − q + 1 − q·k
/// of its q-grams intact, all of them q-grams of the template read
/// circularly. The longest q (up to [`MAX_Q`]) with a floor above zero, or
/// None when even q = 1 has none (the filter cannot reject).
fn q_floor(la: usize, k: u32) -> Option<(usize, usize)> {
    (1..=MAX_Q).rev().find_map(|q| {
        let keep = (la + 1).checked_sub(q)?.checked_sub(q * k as usize)?;
        (keep > 0).then_some((q, keep))
    })
}

/// Templates prepared for [`Namer::name`]: both strands and their q-grams.
pub struct Namer<'a> {
    p: &'a TemplateParams,
    /// per template: (forward, reverse complement)
    strands: Vec<[Vec<u8>; 2]>,
    /// per template, per strand, per q (index q - 1): sorted q-grams
    grams: Vec<[Vec<Vec<u32>>; 2]>,
}

impl<'a> Namer<'a> {
    /// Prepares the templates of `p`.
    pub fn new(p: &'a TemplateParams) -> Self {
        let strands: Vec<[Vec<u8>; 2]> = p.templates.iter().map(|t| [t.codes.clone(), revcomp(&t.codes)]).collect();
        let grams = strands
            .iter()
            .map(|s| [0, 1].map(|st| (1..=MAX_Q).map(|q| qgrams(&s[st], q)).collect::<Vec<_>>()))
            .collect();
        Self { p, strands, grams }
    }

    /// The best template for consensus `f`: highest identity, ties to the
    /// earlier template, then the forward strand, then the least offset.
    pub fn name(&self, f: &[u8]) -> Option<TemplateHit> {
        let la = f.len();
        if la == 0 {
            return None;
        }
        let pa = Profile::new(f);
        let ra: Vec<u8> = f.iter().rev().copied().collect();
        let pra = Profile::new(&ra);
        let (mut sc, mut cand) = (Vec::new(), Vec::new());
        let mut fgrams: Vec<Option<Vec<u32>>> = vec![None; MAX_Q];
        let mut best: Option<TemplateHit> = None;
        for (ti, t) in self.p.templates.iter().enumerate() {
            let lt = t.codes.len();
            if lt == 0 || la.abs_diff(lt) as f64 > self.p.max_len_diff * lt as f64 + 1e-9 {
                continue;
            }
            let Some(k) = max_cost(la, lt, self.p.min_identity) else { continue };
            let filter = q_floor(la, k);
            for st in 0..2 {
                if let Some((q, keep)) = filter {
                    let fg = fgrams[q - 1].get_or_insert_with(|| qgrams(f, q));
                    if shared(fg, &self.grams[ti][st][q - 1]) < keep {
                        continue;
                    }
                }
                let Some((cost, off)) = circular_distance_with(&pa, &pra, &self.strands[ti][st], k, &mut sc, &mut cand)
                else {
                    continue;
                };
                let identity = 1.0 - cost as f64 / la.max(lt) as f64;
                if best.as_ref().is_none_or(|b| identity > b.identity) {
                    best = Some(TemplateHit {
                        template: ti,
                        name: t.name.clone(),
                        cost,
                        identity,
                        strand: st == 0,
                        offset: off,
                        template_len: lt,
                    });
                }
            }
        }
        best
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::edit_distance;
    use crate::seq::rotate;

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
        fn mutate(&mut self, s: &[u8], pct: u64) -> Vec<u8> {
            let mut o = Vec::new();
            for &b in s {
                match self.next() % 100 {
                    x if x < pct / 2 => o.push((self.next() % 5) as u8),
                    x if x < pct * 3 / 4 => {}
                    x if x < pct => o.extend([b, (self.next() % 4) as u8]),
                    _ => o.push(b),
                }
            }
            o
        }
    }

    /// Every rotation aligned: (cost, least rotation) at most k.
    fn brute(a: &[u8], b: &[u8], k: u32) -> Option<(u32, usize)> {
        if b.is_empty() {
            return (a.len() as u32 <= k).then_some((a.len() as u32, 0));
        }
        (0..b.len()).map(|r| (edit_distance(a, &rotate(b, r)), r)).filter(|x| x.0 <= k).min()
    }

    #[test]
    fn circular_distance_matches_every_rotation() {
        let mut g = Rng(0x7e_3a1);
        for case in 0..1500 {
            let n = 1 + (g.next() % 90) as usize;
            let b = g.seq(n);
            let a = match case % 4 {
                0 => {
                    let n2 = 1 + (g.next() % 90) as usize;
                    g.seq(n2)
                }
                1 => rotate(&g.mutate(&b, case % 40), (g.next() % n as u64) as usize),
                // repeats within the unit: many rotations tie
                2 => {
                    let nu = 1 + (g.next() % 6) as usize;
                    let u = g.seq(nu);
                    let mut s: Vec<u8> = u.iter().cycle().take(n).copied().collect();
                    s = g.mutate(&s, 10);
                    s
                }
                _ => revcomp(&g.mutate(&b, 20)),
            };
            for k in [0, 3, 10, 40, 200] {
                assert_eq!(circular_distance(&a, &b, k), brute(&a, &b, k), "case {case}, k {k}");
            }
        }
    }

    /// Every template, strand and rotation, without the filters.
    fn brute_name(f: &[u8], p: &TemplateParams) -> Option<TemplateHit> {
        let mut best: Option<TemplateHit> = None;
        for (ti, t) in p.templates.iter().enumerate() {
            let lt = t.codes.len();
            if lt == 0 || f.is_empty() || f.len().abs_diff(lt) as f64 > p.max_len_diff * lt as f64 + 1e-9 {
                continue;
            }
            for (st, s) in [t.codes.clone(), revcomp(&t.codes)].into_iter().enumerate() {
                let (cost, off) = (0..lt).map(|r| (edit_distance(f, &rotate(&s, r)), r)).min().unwrap();
                let identity = 1.0 - cost as f64 / f.len().max(lt) as f64;
                if identity >= p.min_identity && best.as_ref().is_none_or(|b| identity > b.identity) {
                    best = Some(TemplateHit {
                        template: ti,
                        name: t.name.clone(),
                        cost,
                        identity,
                        strand: st == 0,
                        offset: off,
                        template_len: lt,
                    });
                }
            }
        }
        best
    }

    #[test]
    fn naming_matches_brute_force() {
        let mut g = Rng(0xa1fa_178);
        for case in 0..300 {
            let lens = [40usize, 60, 75, 120];
            let templates: Vec<Template> = (0..4)
                .map(|i| {
                    let n = lens[(i + case) % 4] + (g.next() % 9) as usize;
                    Template { name: format!("T{i}"), codes: g.seq(n) }
                })
                .collect();
            let min_identity = [0.6, 0.7, 0.85][case % 3];
            let p = TemplateParams { templates, min_identity, max_len_diff: 0.15 };
            let namer = Namer::new(&p);
            for j in 0..6 {
                let t = &p.templates[(case + j) % 4].codes;
                let f = match j % 3 {
                    0 => g.seq(t.len()),
                    1 => rotate(&g.mutate(t, (case % 35) as u64), (g.next() % t.len() as u64) as usize),
                    _ => revcomp(&rotate(&g.mutate(t, 25), 3)),
                };
                assert_eq!(namer.name(&f), brute_name(&f, &p), "case {case}, j {j}");
            }
        }
    }

    #[test]
    fn q_floor_is_the_lemma() {
        assert_eq!(q_floor(178, 0), Some((8, 171)));
        // 178 − 3 + 1 − 3·53 = 17
        assert_eq!(q_floor(178, 53), Some((3, 17)));
        assert_eq!(q_floor(10, 9), Some((1, 1)));
        assert_eq!(q_floor(10, 10), None);
        assert_eq!(q_floor(0, 0), None);
    }

    /// Arabidopsis CEN178: GenBank X04322.1, "repetitive DNA AL1a (180 bp
    /// unit)" (Martinez-Zapater, Estelle & Somerville 1986, Mol Gen Genet
    /// 204:417-423).
    pub(crate) const CEN178: &[u8] = b"AACCTTCTTCTTGCTTCTCAAAGCTTTCATGGTGTAGCCAAAGTCCATATGAGTCTTTGGCTTTGTGTCTTCTAACAAGGAAACACTACTTAGGCTTTTAAGATCGGGTTGCGGTTTAAGTTCTTATACTCAATCATACACATGACAACAAGTCATATTTGACTCCAAAACACTAACC";
    /// Human alpha satellite: Dfam DF000000029.4, ALR (CC0).
    pub(crate) const ALR: &[u8] = b"CATTCTCAGAAACTTCTTTGTGATGTGTGCATTCAACTCACAGAGTTGAACCTTCCTTTTGATAGAGCAGTTTTGAAACACTCTTTTTGTAGAATCTGCAAGTGGATATTTGGAGCGCTTTGAGGCCTNCGGTGGAAAAGGAAATATCTTCACATAAAAACTAGACAGAAG";

    /// Best identity over every rotation and both strands.
    fn best_identity(f: &[u8], t: &[u8]) -> f64 {
        let k = f.len().max(t.len()) as u32;
        let fwd = circular_distance(f, t, k).unwrap().0;
        let rev = circular_distance(f, &revcomp(t), k).unwrap().0;
        1.0 - fwd.min(rev) as f64 / f.len().max(t.len()) as f64
    }

    #[test]
    fn alpha_does_not_name_cen178() {
        let (cen, alr) = (crate::seq::encode(CEN178), crate::seq::encode(ALR));
        let id = best_identity(&cen, &alr);
        assert!(id < 0.6, "CEN178 vs ALR identity {id}");
        let p = TemplateParams { templates: vec![Template::from_ascii("ALR", ALR)], ..TemplateParams::default() };
        assert_eq!(Namer::new(&p).name(&cen), None);
        // and CEN178 names itself in any rotation, on either strand
        let p = TemplateParams { templates: vec![Template::from_ascii("CEN178", CEN178)], ..TemplateParams::default() };
        let hit = Namer::new(&p).name(&revcomp(&rotate(&cen, 77))).unwrap();
        assert_eq!((hit.cost, hit.strand), (0, false));
    }

    #[test]
    #[ignore = "null distribution: cargo test --release -- --ignored template_null --nocapture"]
    fn template_null() {
        let mut g = Rng(0x5eed_0a11);
        let (cen, alr) = (crate::seq::encode(CEN178), crate::seq::encode(ALR));
        eprintln!("CEN178 vs ALR: {:.4}", best_identity(&cen, &alr));
        for at in [0.5f64, 0.64, 0.75] {
            let mut ids: Vec<f64> = (0..2000)
                .map(|_| {
                    let lt = 150 + (g.next() % 51) as usize;
                    let lf = lt * (85 + (g.next() % 31) as usize) / 100;
                    let mut draw = |n: usize| -> Vec<u8> {
                        (0..n)
                            .map(|_| {
                                let x = (g.next() % 1_000_000) as f64 / 1e6;
                                // A and T share `at`, C and G the rest
                                if x < at / 2.0 {
                                    0
                                } else if x < at {
                                    3
                                } else if x < at + (1.0 - at) / 2.0 {
                                    1
                                } else {
                                    2
                                }
                            })
                            .collect()
                    };
                    let t = draw(lt);
                    let f = draw(lf);
                    best_identity(&f, &t)
                })
                .collect();
            ids.sort_by(f64::total_cmp);
            let q = |p: f64| ids[((ids.len() - 1) as f64 * p) as usize];
            eprintln!(
                "AT {at}: random pairs 150-200 bp, lengths within 15%: median {:.4}, 99% {:.4}, 99.9% {:.4}, max {:.4}",
                q(0.5),
                q(0.99),
                q(0.999),
                ids[ids.len() - 1]
            );
        }
    }
}
