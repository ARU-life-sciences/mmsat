//! `mmsat::compare` on planted genomes with known answers: two groups
//! sharing one satellite family whose copies are one pool (homogenised),
//! kept apart (separate), or of one group's type in both with a remnant of
//! the other's (takeover); a family in one group only; a complete
//! takeover told apart by a third group; one input split into groups.

use mmsat::compare::{Call, CompareParams, Comparer, Comparison};
use mmsat::{Params, Sequence};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[(self.next() % 4) as usize]
    }
    fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| self.base()).collect()
    }
    /// substitutions at `per_mille`/1000 (always to another base)
    fn subst(&mut self, s: &[u8], per_mille: u64) -> Vec<u8> {
        s.iter()
            .map(|&b| {
                if self.next() % 1000 < per_mille {
                    let o: Vec<u8> = b"ACGT".iter().copied().filter(|&x| x != b).collect();
                    o[(self.next() % 3) as usize]
                } else {
                    b
                }
            })
            .collect()
    }
    /// substitutions at `per_mille`, and 1-bp indels at a fifth of that
    fn mutate(&mut self, s: &[u8], per_mille: u64) -> Vec<u8> {
        let mut out = Vec::with_capacity(s.len() + 4);
        for &b in s {
            let r = self.next() % 5000;
            if r < per_mille {
                out.push(b);
                out.push(self.base());
            } else if r < 2 * per_mille {
                continue;
            } else {
                out.push(b);
            }
        }
        self.subst(&out, per_mille)
    }
}

const UNIT: usize = 171;
const COPIES: usize = 60;

/// A chromosome: an array of `COPIES` copies of a monomer derived from
/// `variant` (3% apart; each copy 1% from it), between random flanks.
fn chromosome(r: &mut Rng, variant: &[u8]) -> Vec<u8> {
    let founder = r.subst(variant, 30);
    let mut s = r.seq(4000);
    for _ in 0..COPIES {
        let c = r.mutate(&founder, 10);
        s.extend(c);
    }
    s.extend(r.seq(4000));
    s
}

/// The two variants of one family: 12% apart.
fn variants(r: &mut Rng) -> (Vec<u8>, Vec<u8>) {
    let a = r.seq(UNIT);
    let b = r.subst(&a, 120);
    (a, b)
}

fn named(prefix: &str, chrs: Vec<Vec<u8>>) -> Vec<Sequence> {
    chrs.iter().enumerate().map(|(i, s)| Sequence::from_ascii(format!("{prefix}chr{}", i + 1), s)).collect()
}

/// Runs a comparison of groups given as (name, sequences), one input each.
fn compare(groups: &[(&str, Vec<Sequence>)]) -> Comparison {
    let mut c = Comparer::new(Params::default(), CompareParams { exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() });
    for (name, seqs) in groups {
        let g = name.to_string();
        c.add_sequences(name, seqs, |_| Some(g.clone()));
    }
    c.finish()
}

/// The pair of groups `a` and `b` in the largest analysed family.
fn pair<'a>(c: &'a Comparison, a: &str, b: &str) -> &'a mmsat::compare::PairStats {
    let gi = |n: &str| c.groups.iter().position(|g| g == n).unwrap();
    let (ga, gb) = (gi(a), gi(b));
    let fam = c.families.iter().position(|f| f.analysed).expect("an analysed family");
    c.pairs
        .iter()
        .find(|p| p.family == fam && p.groups.contains(&ga) && p.groups.contains(&gb))
        .unwrap_or_else(|| panic!("no pair {a} {b} in X{}", fam + 1))
}

fn tables(c: &Comparison) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let writers: [fn(&mut Vec<u8>, &Comparison) -> std::io::Result<()>; 6] = [
        mmsat::compare::write_families,
        mmsat::compare::write_members,
        mmsat::compare::write_groups,
        mmsat::compare::write_pairs,
        mmsat::compare::write_arrays,
        mmsat::compare::write_exchange,
    ];
    for f in writers {
        let mut v = Vec::new();
        f(&mut v, c).unwrap();
        out.push(v);
    }
    out
}

#[test]
fn homogenised_when_both_groups_draw_from_one_pool() {
    let mut r = Rng(0x40_0001);
    let (a, b) = variants(&mut r);
    // each group: two chromosomes of each variant
    let ga = named("A", vec![chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &a), chromosome(&mut r, &b)]);
    let gb = named("B", vec![chromosome(&mut r, &b), chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &a)]);
    let c = compare(&[("A", ga), ("B", gb)]);
    let p = pair(&c, "A", "B");
    assert_eq!(p.call, Call::Homogenised, "{p:#?}");
    assert!(p.fst < 0.1, "{p:#?}");
    assert!(p.mixing.iter().all(|&m| m > 0.6), "{p:#?}");
    // one family across both inputs, in both groups, with every array
    let f = &c.families[p.family];
    assert_eq!((f.n_groups(), f.groups[0].arrays, f.groups[1].arrays), (2, 4, 4));
    assert_eq!(c.arrays.iter().filter(|x| x.family == p.family).count(), 8);
}

#[test]
fn separate_when_each_group_keeps_its_variant() {
    let mut r = Rng(0x40_0002);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let c = compare(&[("A", ga), ("B", gb)]);
    let p = pair(&c, "A", "B");
    assert_eq!(p.call, Call::Separate, "{p:#?}");
    assert!(p.fst > 0.5, "{p:#?}");
    assert!(p.mixing.iter().all(|&m| m < 0.2), "{p:#?}");
    // the planted 12% between the variants, against ~6% between
    // chromosomes of one group
    assert!(p.net_divergence() > 0.08 && p.net_divergence() < 0.16, "{p:#?}");
    assert!(p.nn_between.iter().zip(&p.nn_within).all(|(b, w)| b > w), "{p:#?}");
    assert!(p.consensus_identity < 0.92 && p.consensus_identity > 0.84, "{p:#?}");
    assert_eq!((p.runs, c.exchange.len()), (0, 0));
}

#[test]
fn takeover_when_one_type_is_in_both_and_a_remnant_in_one() {
    let mut r = Rng(0x40_0003);
    let (a, b) = variants(&mut r);
    let ga_chr: Vec<Vec<u8>> = (0..4).map(|_| chromosome(&mut r, &a)).collect();
    // B: three chromosomes of A's variant (the first a recent copy of A's
    // first array, 0.3% apart) and two of its own
    let copy = r.subst(&ga_chr[0], 3);
    let gb_chr = vec![copy, chromosome(&mut r, &a), chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &b)];
    let c = compare(&[("A", named("A", ga_chr)), ("B", named("B", gb_chr))]);
    let p = pair(&c, "A", "B");
    assert_eq!(p.call, Call::Takeover, "{p:#?}");
    assert_eq!(p.donor.map(|g| c.groups[g].as_str()), Some("A"), "{p:#?}");
    assert!(p.minority_share[0] < 0.05 && (p.minority_share[1] - 0.4).abs() < 0.08, "{p:#?}");
    // the copied array: runs between A's chr1 and B's chr1
    assert!(p.runs > 0 && p.longest >= 50, "{p:#?}");
    let x = &c.exchange[0];
    let (s1, s2) = (&c.arrays[x.arrays[0]], &c.arrays[x.arrays[1]]);
    let name = |a: &mmsat::compare::CrossArray| c.inputs[a.input].seq_names[a.seq].clone();
    assert_eq!((name(s1).as_str(), name(s2).as_str()), ("Achr1", "Bchr1"));
    assert!(c.exchange.iter().all(|x| c.arrays[x.arrays[1]].seq == 0), "{:?}", c.exchange);
    assert!(x.divergence() < 0.01, "{x:?}");
}

#[test]
fn complete_takeover_reads_as_one_pool_and_an_outgroup_tells() {
    let mut r = Rng(0x40_0004);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    // B's progenitor, still of B's own variant
    let go = named("O", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let c = compare(&[("A", ga), ("B", gb), ("O", go)]);
    assert_eq!(pair(&c, "A", "B").call, Call::Homogenised);
    assert_eq!(pair(&c, "B", "O").call, Call::Separate);
    assert_eq!(pair(&c, "A", "O").call, Call::Separate);
}

#[test]
fn a_family_in_one_group_only_is_present_absent_and_not_analysed() {
    let mut r = Rng(0x40_0005);
    let (a, _) = variants(&mut r);
    let only = r.seq(240);
    let mut ga_chr: Vec<Vec<u8>> = (0..3).map(|_| chromosome(&mut r, &a)).collect();
    // A also has a 240 bp satellite, 50 copies on its first chromosome
    for _ in 0..50 {
        let c = r.mutate(&only, 10);
        ga_chr[0].extend(c);
    }
    ga_chr[0].extend(r.seq(3000));
    let gb = named("B", (0..3).map(|_| chromosome(&mut r, &a)).collect());
    let c = compare(&[("A", named("A", ga_chr)), ("B", gb)]);
    let fi = c.families.iter().position(|f| (230..=250).contains(&f.consensus.len())).expect("the 240 bp family");
    let f = &c.families[fi];
    assert_eq!((f.groups[0].arrays, f.groups[1].arrays, f.n_groups(), f.analysed), (1, 0, 1, false));
    assert!(f.groups[0].bp > 10_000 && f.groups[1].bp == 0);
    assert!(c.pairs.iter().all(|p| p.family != fi) && c.arrays.iter().all(|x| x.family != fi));
    // the shared family is analysed
    let p = pair(&c, "A", "B");
    assert_eq!(p.call, Call::Homogenised, "{p:#?}");
}

#[test]
fn one_input_split_into_groups_reads_as_two_inputs() {
    let mut r = Rng(0x40_0002);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let two = compare(&[("A", ga.clone()), ("B", gb.clone())]);
    let mut c = Comparer::new(Params::default(), CompareParams { exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() });
    let all: Vec<Sequence> = ga.into_iter().chain(gb).collect();
    c.add_sequences("genome", &all, |name| Some(name[..1].to_string()));
    let one = c.finish();
    assert_eq!(one.groups, ["A", "B"]);
    let (p1, p2) = (pair(&one, "A", "B"), pair(&two, "A", "B"));
    assert_eq!(p1.call, Call::Separate);
    // the same copies on the same consensus give the same statistics
    assert_eq!((p1.monomers, p1.sites), (p2.monomers, p2.sites));
    assert!((p1.fst - p2.fst).abs() < 0.02 && (p1.dxy - p2.dxy).abs() < 0.005, "{p1:#?} {p2:#?}");
    // sequences outside every group are left out
    let mut c = Comparer::new(Params::default(), CompareParams::default());
    c.add_sequences("genome", &all, |name| (name != "Bchr4").then(|| name[..1].to_string()));
    let some = c.finish();
    let f = some.families.iter().find(|f| f.analysed).unwrap();
    assert_eq!((f.groups[0].arrays, f.groups[1].arrays), (4, 3));
    assert!(some.arrays.iter().all(|x| some.inputs[0].seq_names[x.seq] != "Bchr4"));
}

#[test]
fn results_do_not_depend_on_threads() {
    let mut r = Rng(0x40_0003);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect::<Vec<_>>());
    let gb = named("B", vec![chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &b)]);
    let run = |n: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap();
        pool.install(|| tables(&compare(&[("A", ga.clone()), ("B", gb.clone())])))
    };
    let one = run(1);
    assert_eq!(one, run(4));
    assert!(one.iter().all(|t| !t.is_empty()));
}
