//! `mmsat::compare` on planted genomes with known answers: two groups
//! sharing one satellite family whose copies are one pool (homogenised),
//! kept apart (separate), or of one group's type in both with a remnant of
//! the other's (takeover); a family in one group only; a complete
//! takeover told apart by a third group; one input split into groups; the
//! support of calls; traces of a family where a group has no arrays of it
//! (planted copies found and counted, random sequence at the null's rate).

use mmsat::compare::{Call, CompareParams, Comparer, Comparison, HorParams, Multiple, Orthologue};
use mmsat::compare_traces::{TraceParams, TraceRow, Tracer, Traces};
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
    type Writer = fn(&mut Vec<u8>, &Comparison) -> std::io::Result<()>;
    let writers: [Writer; 6] = [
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

/// MS-11: a first version split each family's monomers into two types by
/// k-modes and read each chromosome's own subfamily as a group type, so one
/// pool was called a takeover. Calls now come from private shares against
/// other sequences.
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

/// MS-13: an exchange's divergence summed all 51 runs between the two
/// arrays, most of them short runs pairing copies with the wrong partners,
/// so an array copied 0.3% apart read 1.8% diverged; the longest run's
/// divergence (0.3%) is now given apart.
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
    // none of A's monomers is private; B's own type (2 of its 5
    // chromosomes) is
    assert!(p.private[0] < 0.05 && (p.private[1] - 0.4).abs() < 0.08, "{p:#?}");
    // the copied array: runs between A's chr1 and B's chr1, the longest
    // as near-identical as the copy
    assert!(p.runs > 0 && p.longest >= 50, "{p:#?}");
    let x = &c.exchange[0];
    let (s1, s2) = (&c.arrays[x.arrays[0]], &c.arrays[x.arrays[1]]);
    let name = |a: &mmsat::compare::CrossArray| c.inputs[a.input].seq_names[a.seq].clone();
    assert_eq!((name(s1).as_str(), name(s2).as_str()), ("Achr1", "Bchr1"));
    assert!(c.exchange.iter().all(|x| c.arrays[x.arrays[1]].seq == 0), "{:?}", c.exchange);
    assert!(x.longest == p.longest && x.longest_divergence() < 0.01, "{x:?}");
}

/// MS-14: the exchange step skipped families outside its own
/// `HorPairParams` range (50 to 5,000 bp), which `--min-unit` and
/// `--max-unit` did not widen: a family analysed outside it always had no
/// runs, which read as no exchange. Here a 40 bp family, analysed from
/// `min_unit` 30, with an array copied between the groups.
#[test]
fn exchange_is_looked_for_in_every_analysed_family() {
    let mut r = Rng(0x40_0011);
    let a = r.seq(40);
    let b = r.subst(&a, 120);
    let ga_chr: Vec<Vec<u8>> = (0..4).map(|_| chromosome(&mut r, &a)).collect();
    let copy = r.subst(&ga_chr[0], 3);
    let gb_chr = vec![copy, chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &b)];
    let cp = CompareParams { min_unit: 30, exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() };
    let mut c = Comparer::new(Params::default(), cp);
    for (name, chrs) in [("A", ga_chr), ("B", gb_chr)] {
        let g = name.to_string();
        c.add_sequences(name, &named(name, chrs), |_| Some(g.clone()));
    }
    let c = c.finish();
    let fi = c.families.iter().position(|f| f.analysed && (38..=42).contains(&f.consensus.len())).expect("the 40 bp family, analysed");
    let p = c.pairs.iter().find(|p| p.family == fi).expect("a pair in the 40 bp family");
    assert!(p.runs > 0 && p.longest >= 20, "{p:#?}");
    assert!(c.exchange.iter().any(|x| x.family == fi), "{:?}", c.exchange);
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

/// The arrays of all inputs are sorted into families together, as if they
/// were one input: two groups as two inputs give the tables of one input
/// split into the same groups with `--groups` (apart from the inputs'
/// names and count), here on arrays of six variants 20% from a common
/// unit, about 0.65 alike, near the family identity (0.7), which `find`
/// sorts into families around whichever arrays come first.
#[test]
fn separate_inputs_sort_their_arrays_as_one_input() {
    let mut r = Rng(0x40_0004);
    let m = r.seq(UNIT);
    let pool: Vec<Vec<u8>> = (0..6).map(|_| r.subst(&m, 200)).collect();
    let mut chrom = |r: &mut Rng| -> Vec<u8> {
        let mut s = r.seq(3000);
        for _ in 0..2 {
            let v = &pool[(r.next() % pool.len() as u64) as usize];
            let n = 20 + (r.next() % 40) as usize;
            let founder = r.subst(v, 30);
            for _ in 0..n {
                let c = r.mutate(&founder, 10);
                s.extend(c);
            }
            s.extend(r.seq(3000));
        }
        s
    };
    let ga = named("A", (0..5).map(|_| chrom(&mut r)).collect());
    let gb = named("B", (0..5).map(|_| chrom(&mut r)).collect());
    let two = compare(&[("A", ga.clone()), ("B", gb.clone())]);
    let mut c = Comparer::new(Params::default(), CompareParams { exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() });
    let all: Vec<Sequence> = ga.into_iter().chain(gb).collect();
    c.add_sequences("genome", &all, |name| Some(name[..1].to_string()));
    let one = c.finish();
    let an: Vec<String> = two.families.iter().filter(|f| f.analysed).map(|f| format!("{} bp {:?}", f.consensus.len(), f.groups.iter().map(|g| g.arrays).collect::<Vec<_>>())).collect();
    assert!(an.len() >= 2, "{an:?}");
    // every table but the members', without the inputs' names and count
    let drop = |t: &[u8], col: usize| -> String {
        String::from_utf8_lossy(t).lines().map(|l| l.split('\t').enumerate().filter(|x| x.0 != col).map(|x| x.1).collect::<Vec<_>>().join("\t") + "\n").collect()
    };
    let (t1, t2) = (tables(&one), tables(&two));
    assert_eq!(drop(&t1[0], 6), drop(&t2[0], 6), "families");
    for (i, name) in [(2, "groups"), (3, "pairs"), (5, "exchange")] {
        assert_eq!(String::from_utf8_lossy(&t1[i]), String::from_utf8_lossy(&t2[i]), "{name}");
    }
    assert_eq!(drop(&t1[4], 3), drop(&t2[4], 3), "arrays");
    assert_eq!(tests_table(&one), tests_table(&two));
    // the members' run families: each part's input family of most bases
    for f in &two.families {
        for m in &f.members {
            assert!(m.run_family < two.inputs[m.input].families, "{m:?}");
        }
    }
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

/// Runs saved (`Found` written and read back) give the tables the sequences
/// give, alone, mixed with an input found here, and split by groups; a
/// saved run keeps its input's name.
#[test]
fn saved_runs_give_the_tables_of_the_sequences() {
    use mmsat::compare::{InputMeta, SavedRun};
    let mut r = Rng(0x40_0005);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", vec![chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &b)]);
    let cp = CompareParams { exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() };
    let fresh = tables(&compare(&[("A", ga.clone()), ("B", gb.clone())]));
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("compare_saved");
    std::fs::create_dir_all(&dir).unwrap();
    let path = |n: &str| dir.join(format!("{n}.mmrun"));
    let c0 = Comparer::new(Params::default(), cp.clone());
    let all: Vec<Sequence> = ga.iter().chain(&gb).cloned().collect();
    for (name, seqs) in [("A", &ga), ("B", &gb), ("AB", &all)] {
        let f = c0.find_sequences(seqs);
        let meta = InputMeta { name: name.into(), path: format!("/x/{name}.fa"), size: 0, command: "test".into() };
        c0.save_found(&f, path(name), &meta).unwrap();
    }
    let load = |c: &mut Comparer, name: &str, group: &dyn Fn(&str) -> Option<String>| {
        let (h, f) = SavedRun::load(path(name)).unwrap();
        c.check_saved(&h, false).unwrap();
        assert_eq!((h.name.as_str(), h.input_path.as_str()), (name, format!("/x/{name}.fa").as_str()));
        c.add_found(name, f, group);
    };
    let mut c = Comparer::new(Params::default(), cp.clone());
    load(&mut c, "A", &|_| Some("A".into()));
    load(&mut c, "B", &|_| Some("B".into()));
    assert_eq!(tables(&c.finish()), fresh);
    let mut c = Comparer::new(Params::default(), cp.clone());
    load(&mut c, "A", &|_| Some("A".into()));
    c.add_sequences("B", &gb, |_| Some("B".to_string()));
    assert_eq!(tables(&c.finish()), fresh);
    // one input in two groups, with a sequence left out
    let split = |c: &mut Comparer| {
        let g = |n: &str| (n != "Bchr2").then(|| n[..1].to_string());
        load(c, "AB", &g);
    };
    let mut c = Comparer::new(Params::default(), cp.clone());
    split(&mut c);
    let mut d = Comparer::new(Params::default(), cp);
    d.add_sequences("AB", &all, |n| (n != "Bchr2").then(|| n[..1].to_string()));
    assert_eq!(tables(&c.finish()), tables(&d.finish()));
}

/// Support (the share of bootstrap replicates over sequences giving the
/// call) is high for a clear call, and is the only thing the replicates
/// change: without them, the tables but those three columns are the same.
#[test]
fn support_comes_from_replicates_and_changes_nothing_else() {
    let mut r = Rng(0x40_0002);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let run = |reps: usize, seed: u64| {
        let cp = CompareParams { replicates: reps, seed, exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() };
        let mut c = Comparer::new(Params::default(), cp);
        c.add_sequences("A", &ga, |_| Some("A".to_string()));
        c.add_sequences("B", &gb, |_| Some("B".to_string()));
        c.finish()
    };
    let c = run(200, 1);
    let p = pair(&c, "A", "B");
    // separate unless a group draws one chromosome only (1 in 64 for each)
    assert_eq!(p.call, Call::Separate);
    assert!(p.support > 0.9 && p.support + p.alt_support <= 1.0, "{p:#?}");
    assert!(p.alt_call.is_none_or(|x| x == Call::Few), "{p:#?}");
    let cut = |t: &[u8], k: usize| -> Vec<String> {
        String::from_utf8_lossy(t).lines().map(|l| l.split('\t').take(k).collect::<Vec<_>>().join("\t")).collect()
    };
    let (with, without, other) = (tables(&c), tables(&run(0, 1)), tables(&run(200, 2)));
    for i in [0, 1, 2, 4, 5] {
        assert_eq!(with[i], without[i], "table {i}");
    }
    assert_eq!(cut(&with[3], 29), cut(&without[3], 29));
    let last = |t: &[u8]| -> Vec<String> { String::from_utf8_lossy(t).lines().map(|l| l.split('\t').skip(29).collect::<Vec<_>>().join("\t")).collect() };
    assert_eq!(last(&with[3])[0], "support\talt_call\talt_support");
    assert!(last(&without[3])[1..].iter().all(|x| x == "NA\t-\tNA"), "{:?}", last(&without[3]));
    // another seed, other draws, the same columns before
    assert_eq!(cut(&with[3], 29), cut(&other[3], 29));
    assert!(last(&other[3])[1..].iter().all(|x| !x.starts_with("NA")));
}

/// A chromosome as [`chromosome`], its founder `drift` per mille from
/// `variant`.
fn chromosome_with(r: &mut Rng, variant: &[u8], drift: u64) -> Vec<u8> {
    let founder = r.subst(variant, drift);
    let mut s = r.seq(2000);
    for _ in 0..COPIES {
        let c = r.mutate(&founder, 10);
        s.extend(c);
    }
    s.extend(r.seq(2000));
    s
}

/// How often the call is right over many seeds, by scenario, chromosomes
/// per group and per-chromosome drift, for several private margins, and the
/// mean support of right and wrong calls; `CALLS=1` also prints a `call`
/// line per call
/// (`REPLICATES=20 cargo test --release --test compare -- --ignored --nocapture`).
#[test]
#[ignore]
fn call_accuracy_over_replicates() {
    let margins: Vec<(f64, u32)> = std::env::var("MARGINS")
        .ok()
        .map(|s| {
            s.split(';')
                .map(|m| {
                    let (r, a) = m.split_once(',').unwrap();
                    (r.parse().unwrap(), a.parse().unwrap())
                })
                .collect()
        })
        .unwrap_or(vec![(1.5, 2), (1.25, 3), (1.25, 2), (1.0, 4), (1.0, 3)]);
    let seeds: u64 = std::env::var("REPLICATES").ok().and_then(|x| x.parse().ok()).unwrap_or(20);
    let lines = std::env::var_os("CALLS").is_some();
    println!("scenario\tn\tdrift\tratio\tadd\tright\tof\tcalls\tright_support\twrong_support");
    for scenario in ["pool", "pool1", "separate", "takeover", "outgroup"] {
        for n in [4usize, 8] {
            for drift in [15u64, 30] {
                // right, of, calls, support summed over right and over wrong calls
                type Tally = (usize, usize, std::collections::BTreeMap<String, usize>, f64, f64);
                let mut tally: Vec<Tally> = vec![(0, 0, Default::default(), 0.0, 0.0); margins.len()];
                for seed in 0..seeds {
                    let mut r = Rng(0x51_0000 + seed * 7919 + n as u64 * 31 + drift);
                    let (a, b) = variants(&mut r);
                    let chrs = |r: &mut Rng, k: usize, pick: &dyn Fn(&mut Rng, usize) -> bool| -> Vec<Vec<u8>> {
                        (0..k).map(|i| if pick(r, i) { chromosome_with(r, &a, drift) } else { chromosome_with(r, &b, drift) }).collect()
                    };
                    let random = |r: &mut Rng, _: usize| r.next().is_multiple_of(2);
                    let groups: Vec<(&str, Vec<Vec<u8>>)> = match scenario {
                        "pool" => vec![("A", chrs(&mut r, n, &random)), ("B", chrs(&mut r, n, &random))],
                        "pool1" => vec![("A", chrs(&mut r, n, &|_, _| true)), ("B", chrs(&mut r, n, &|_, _| true))],
                        "separate" => vec![("A", chrs(&mut r, n, &|_, _| true)), ("B", chrs(&mut r, n, &|_, _| false))],
                        // B: three fifths A's type, two fifths its own
                        "takeover" => {
                            let nb = n + n / 4;
                            let own = (nb * 2).div_ceil(5);
                            vec![("A", chrs(&mut r, n, &|_, _| true)), ("B", chrs(&mut r, nb, &move |_, i| i >= own))]
                        }
                        _ => vec![
                            ("A", chrs(&mut r, n, &|_, _| true)),
                            ("B", chrs(&mut r, n, &|_, _| true)),
                            ("O", chrs(&mut r, n, &|_, _| false)),
                        ],
                    };
                    let seqs: Vec<(&str, Vec<Sequence>)> = groups.into_iter().map(|(g, c)| (g, named(g, c))).collect();
                    for (m, &(ratio, add)) in margins.iter().enumerate() {
                        let mut c = Comparer::new(
                            Params::default(),
                            CompareParams { private_ratio: ratio, private_add: add, exchange: None, ..CompareParams::default() },
                        );
                        for (g, s) in &seqs {
                            let name = g.to_string();
                            c.add_sequences(g, s, |_| Some(name.clone()));
                        }
                        let c = c.finish();
                        let checks: Vec<(&str, &str, Call)> = match scenario {
                            "pool" | "pool1" => vec![("A", "B", Call::Homogenised)],
                            "separate" => vec![("A", "B", Call::Separate)],
                            "takeover" => vec![("A", "B", Call::Takeover)],
                            _ => vec![("A", "B", Call::Homogenised), ("A", "O", Call::Separate), ("B", "O", Call::Separate)],
                        };
                        let t = &mut tally[m];
                        for (x, y, want) in checks {
                            let p = pair(&c, x, y);
                            let ok = p.call == want && (want != Call::Takeover || p.donor == Some(0));
                            t.0 += usize::from(ok);
                            t.1 += 1;
                            *t.2.entry(format!("{x}{y}:{}", p.call.as_str())).or_default() += 1;
                            if ok {
                                t.3 += p.support;
                            } else {
                                t.4 += p.support;
                            }
                            if lines {
                                println!(
                                    "call\t{scenario}\t{n}\t{drift}\t{ratio}\t{add}\t{seed}\t{x}{y}\t{}\t{}\t{}\t{:.4}\t{}\t{:.4}\t{:.4}\t{:.4}",
                                    want.as_str(),
                                    p.call.as_str(),
                                    if ok { "right" } else { "wrong" },
                                    p.support,
                                    p.alt_call.map_or("-", Call::as_str),
                                    p.alt_support,
                                    p.private[0],
                                    p.private[1]
                                );
                            }
                        }
                    }
                }
                for (m, t) in tally.iter().enumerate() {
                    let calls: Vec<String> = t.2.iter().map(|(k, v)| format!("{k}={v}")).collect();
                    let mean = |s: f64, k: usize| if k > 0 { format!("{:.3}", s / k as f64) } else { "NA".to_string() };
                    println!(
                        "{scenario}\t{n}\t{drift}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        margins[m].0,
                        margins[m].1,
                        t.0,
                        t.1,
                        calls.join(","),
                        mean(t.3, t.0),
                        mean(t.4, t.1 - t.0)
                    );
                }
            }
        }
    }
}

/// An array of `copies` copies of a higher-order repeat unit made of
/// `types` (each copy 1% from them), between random flanks.
fn hor_chromosome(r: &mut Rng, types: &[Vec<u8>], copies: usize) -> Vec<u8> {
    let mut s = r.seq(3000);
    for _ in 0..copies {
        for t in types {
            let c = r.subst(t, 10);
            s.extend(c);
        }
    }
    s.extend(r.seq(3000));
    s
}

/// Monomer types of a higher-order repeat: each 20% from `m`, so that
/// `find` calls the array at the unit's length, not the monomer's.
fn hor_types(r: &mut Rng, m: &[u8], k: usize) -> Vec<Vec<u8>> {
    (0..k).map(|_| r.subst(m, 200)).collect()
}

/// An array of `copies` copies of `unit` (1% apart), between random flanks.
fn plain_chromosome(r: &mut Rng, unit: &[u8], copies: usize) -> Vec<u8> {
    let mut s = r.seq(3000);
    for _ in 0..copies {
        let c = r.mutate(unit, 10);
        s.extend(c);
    }
    s.extend(r.seq(3000));
    s
}

/// Each group's monomers in family `fi` against its arrays' lengths: an
/// array of n consensus lengths gives n monomers, or n + 1 when the shared
/// consensus starts inside a copy, whatever its own copies' length (a copy
/// of k monomers gives k, k copies of 1/k give one). One copy of k
/// monomers a monomer would be k − 1 short.
fn monomers_fit_lengths(c: &Comparison, fi: usize) {
    let l = c.families[fi].consensus.len() as f64;
    for s in c.group_stats.iter().filter(|s| s.family == fi) {
        let arrays: Vec<&mmsat::compare::CrossArray> = c.arrays.iter().filter(|a| a.family == fi && a.group == s.group).collect();
        let want: f64 = arrays.iter().map(|a| (a.end - a.start) as f64 / l).sum();
        let detail: Vec<String> = arrays.iter().map(|a| format!("{}-{} {:?} x{}", a.start, a.end, a.multiple, a.copies)).collect();
        assert!(
            (s.monomers as f64 - want).abs() <= 1.5 * arrays.len() as f64,
            "group {}: {} monomers for {want:.1} consensus lengths: {detail:?}",
            c.groups[s.group],
            s.monomers
        );
    }
}

/// The input names, consensus lengths in monomers and multiples of a
/// family's members, sorted.
fn member_multiples(c: &Comparison, fi: usize) -> Vec<(String, usize, Multiple)> {
    let mut v: Vec<(String, usize, Multiple)> = c.families[fi]
        .members
        .iter()
        .map(|m| (c.inputs[m.input].name.clone(), (m.cons_len as f64 / UNIT as f64).round() as usize, m.multiple))
        .collect();
    v.sort();
    v
}

/// Arrays that `find` calls at a higher-order repeat unit of 2, 7, 8 or 12
/// monomers join the monomer's family, each input family at its own
/// multiple, and their copies are analysed as monomers of the shared
/// consensus. The 7- and 8-monomer arrays (A's and B's) are within 1.3
/// times of each other's length, so the arrays of both inputs sorted
/// together share one family, founded by the larger 8-monomer arrays, and
/// A's part of it is at 8; its arrays are still projected as 7 monomers a
/// copy, not 8. Unrelated satellites of twice and half the monomer's length
/// stay apart.
#[test]
fn hor_arrays_join_their_monomer_family_at_their_multiple() {
    let mut r = Rng(0x40_0021);
    let m = r.seq(UNIT);
    let (t2, t12, t8) = (hor_types(&mut r, &m, 2), hor_types(&mut r, &m, 12), hor_types(&mut r, &m, 8));
    let t7 = t8[..7].to_vec();
    let (other2, other_half) = (r.seq(2 * UNIT), r.seq(UNIT / 2));
    let ga = vec![
        chromosome(&mut r, &m),
        chromosome(&mut r, &m),
        chromosome(&mut r, &m),
        hor_chromosome(&mut r, &t2, 30),
        hor_chromosome(&mut r, &t12, 8),
        hor_chromosome(&mut r, &t7, 10),
        plain_chromosome(&mut r, &other2, 30),
        plain_chromosome(&mut r, &other_half, 80),
    ];
    let gb = vec![
        chromosome(&mut r, &m),
        chromosome(&mut r, &m),
        chromosome(&mut r, &m),
        hor_chromosome(&mut r, &t2, 30),
        hor_chromosome(&mut r, &t8, 10),
        plain_chromosome(&mut r, &other2, 30),
        plain_chromosome(&mut r, &other_half, 80),
    ];
    let (ga, gb) = (named("A", ga), named("B", gb));
    let run = |cp: &CompareParams, inputs: &[(&str, &Vec<Sequence>)]| {
        let mut c = Comparer::new(Params::default(), cp.clone());
        for (name, seqs) in inputs {
            let g = name.to_string();
            c.add_sequences(name, seqs, |_| Some(g.clone()));
        }
        c.finish()
    };
    let cp = CompareParams { exchange: None, ..CompareParams::default() };
    let c = run(&cp, &[("A", &ga), ("B", &gb)]);
    let x = &c.families[0];
    assert!((165..=177).contains(&x.consensus.len()) && x.analysed, "the monomer's family first: {}", x.consensus.len());
    let want: Vec<(String, usize, Multiple)> = [("A", 1, 1), ("A", 2, 2), ("A", 8, 8), ("A", 12, 12), ("B", 1, 1), ("B", 2, 2), ("B", 8, 8)]
        .into_iter()
        .map(|(i, l, k)| (i.to_string(), l, Multiple::Times(k)))
        .collect();
    assert_eq!(member_multiples(&c, 0), want, "{:#?}", x.members);
    assert!(x.members.iter().all(|m| m.identity >= 0.7), "{:#?}", x.members);
    // every array, at its multiple, in the analysis
    let ks: Vec<Multiple> = c.arrays.iter().filter(|a| a.family == 0).map(|a| a.multiple).collect();
    for k in [1, 2, 7, 8, 12] {
        assert!(ks.contains(&Multiple::Times(k)), "{ks:?}");
    }
    monomers_fit_lengths(&c, 0);
    // without multiples: the 7- and 8-monomer arrays are one family, the
    // others apart from the monomer's
    let one = run(&CompareParams { multiples: false, ..cp.clone() }, &[("A", &ga), ("B", &gb)]);
    assert_eq!(member_multiples(&one, 0), [("A".to_string(), 1, Multiple::ONE), ("B".to_string(), 1, Multiple::ONE)]);
    let f78 = one.families.iter().position(|f| f.members.iter().any(|m| m.cons_len.abs_diff(8 * UNIT) < 30)).expect("the 8-monomer family");
    assert_eq!(member_multiples(&one, f78).iter().map(|x| (x.0.as_str(), x.1)).collect::<Vec<_>>(), [("A", 8), ("B", 8)]);
    let ks: Vec<Multiple> = one.arrays.iter().filter(|a| a.family == f78).map(|a| a.multiple).collect();
    assert!(ks.iter().all(|&k| k == Multiple::ONE), "{ks:?}");
    // the copies of the joined families count as monomers
    let joined: usize = one.families.iter().filter(|f| f.members.iter().all(|m| m.cons_len > 300 && m.cons_len < 2500)).map(|f| f.total().copies).sum();
    assert!(x.total().copies > one.families[0].total().copies + 2 * joined, "{} {}", x.total().copies, one.families[0].total().copies);
    // the unrelated satellites stay apart, in both groups
    for l in [2 * UNIT, UNIT / 2] {
        let f = c.families.iter().find(|f| f.consensus.len().abs_diff(l) < 10).unwrap_or_else(|| panic!("the unrelated {l} bp family"));
        assert!(f.members.iter().all(|m| m.multiple == Multiple::ONE) && f.n_groups() == 2 && f.analysed, "{:#?}", f.members);
    }
    // the same with the inputs the other way round, and on one thread
    let swapped = run(&cp, &[("B", &gb), ("A", &ga)]);
    assert_eq!(member_multiples(&swapped, 0), want);
    let cp = CompareParams { exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..cp };
    let on = |n: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap();
        pool.install(|| tables(&run(&cp, &[("A", &ga), ("B", &gb)])))
    };
    assert_eq!(on(1), on(4));
}

/// The permutation tests and site classes of the pair of groups `a` and `b`
/// in the largest analysed family.
fn tests_of<'a>(c: &'a Comparison, a: &str, b: &str) -> &'a mmsat::compare::PairTests {
    let p = pair(c, a, b);
    c.tests.iter().find(|t| t.family == p.family && t.groups == p.groups).expect("a tests row for every pair")
}

fn tests_table(c: &Comparison) -> String {
    let mut v = Vec::new();
    mmsat::compare::write_tests(&mut v, c).unwrap();
    String::from_utf8(v).unwrap()
}

/// Groups apart: every one of the 70 ways to deal 4 + 4 chromosomes out
/// gives a lower F_ST and mean private share than the data but the data's
/// own split and its swap, so p is the smallest there is, 2/70; fixed
/// differences mark the two variants. One pool: neither test is
/// significant, and no position is fixed.
#[test]
fn permutation_tests_tell_groups_apart_from_one_pool() {
    let mut r = Rng(0x40_0002);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let c = compare(&[("A", ga), ("B", gb)]);
    let t = tests_of(&c, "A", "B");
    assert_eq!((t.sequences, t.relabellings, t.permutations, t.exhaustive), ([4, 4], 70.0, 69, true), "{t:#?}");
    assert!((t.min_p() - 2.0 / 70.0).abs() < 1e-12);
    assert!((t.p_fst - 2.0 / 70.0).abs() < 1e-12 && (t.p_private_mean - 2.0 / 70.0).abs() < 1e-12, "{t:#?}");
    assert!(t.p_private.iter().all(|&p| p <= 2.0 / 70.0 + 1e-12), "{t:#?}");
    assert_eq!(t.fst, pair(&c, "A", "B").fst);
    // the variants are 12% apart and chromosomes 3% from theirs: about a
    // tenth of the positions fixed, a few with a variant of one chromosome
    let k = &t.classes;
    assert!(k.fixed > 10 && k.fixed < 30 && k.positions >= 170, "{k:?}");
    assert_eq!(k.positions, k.monomorphic + k.shared + k.private_poly[0] + k.private_poly[1] + k.partly_fixed[0] + k.partly_fixed[1] + k.private_poly_both + k.fixed);
    assert_eq!(t.diagnostic.len(), k.fixed);
    // one pool: two chromosomes of each variant in each group
    let mut r = Rng(0x40_0001);
    let (a, b) = variants(&mut r);
    let ga = named("A", vec![chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &a), chromosome(&mut r, &b)]);
    let gb = named("B", vec![chromosome(&mut r, &b), chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &a)]);
    let c = compare(&[("A", ga), ("B", gb)]);
    let t = tests_of(&c, "A", "B");
    assert!(t.p_fst > 0.2 && t.p_private_mean > 0.2, "{t:#?}");
    assert_eq!(t.classes.fixed, 0, "{t:#?}");
    assert!(t.classes.shared > 10, "{t:#?}");
}

/// The tests table is the same on any thread count, and `permutations: 0`
/// leaves its p columns `NA` and every other table as it was.
#[test]
fn permutation_tests_do_not_depend_on_threads_and_change_nothing_else() {
    let mut r = Rng(0x40_0003);
    let (a, b) = variants(&mut r);
    // 5 + 6 chromosomes: 462 ways to deal them, more than 100 drawn
    let ga = named("A", (0..5).map(|i| chromosome(&mut r, if i < 3 { &a } else { &b })).collect());
    let gb = named("B", (0..6).map(|i| chromosome(&mut r, if i < 2 { &a } else { &b })).collect());
    let run = |threads: usize, perms: usize| {
        let cp = CompareParams { permutations: perms, exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() };
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| {
            let mut c = Comparer::new(Params::default(), cp);
            c.add_sequences("A", &ga, |_| Some("A".to_string()));
            c.add_sequences("B", &gb, |_| Some("B".to_string()));
            c.finish()
        })
    };
    let (one, four, off) = (run(1, 100), run(4, 100), run(4, 0));
    assert_eq!(tests_table(&one), tests_table(&four));
    assert_eq!(tables(&one), tables(&off));
    let t = tests_of(&one, "A", "B");
    assert_eq!((t.relabellings, t.permutations, t.exhaustive), (462.0, 100, false), "{t:#?}");
    assert!(t.p_fst >= 1.0 / 101.0 && t.p_fst <= 1.0, "{t:#?}");
    let t0 = tests_of(&off, "A", "B");
    assert!(t0.p_fst.is_nan() && t0.p_private_mean.is_nan() && t0.permutations == 0);
    assert_eq!(t0.classes, t.classes);
    let rows: Vec<String> = tests_table(&off).lines().map(String::from).collect();
    assert_eq!(rows[0], mmsat::compare::TESTS_HEADER);
    assert!(rows[1..].iter().all(|l| l.split('\t').nth(9) == Some("NA")), "{rows:?}");
}

/// Chromosomes of two groups, chromosome j of each from one founder: an
/// array of `COPIES` copies 1% from it between random flanks.
fn homologue_chromosomes(r: &mut Rng, founders: &[Vec<u8>]) -> Vec<Vec<u8>> {
    founders
        .iter()
        .map(|f| {
            let founder = r.subst(f, 10);
            let mut s = r.seq(3000);
            for _ in 0..COPIES {
                s.extend(r.mutate(&founder, 10));
            }
            s.extend(r.seq(3000));
            s
        })
        .collect()
}

/// Homologues declared (chromosome j of each group in set `chrj`): the tests
/// within them are made, 2⁵ relabellings for five pairs, the smallest p
/// 2/32 for groups apart on every chromosome; every table, and the first 24
/// columns of the tests table, are as without; the same on any thread
/// count. A chromosome in no set keeps its group, and so does its
/// homologue, whose set has no sequence of the other group.
#[test]
fn homologue_tests_add_columns_and_change_nothing_else() {
    let mut r = Rng(0x40_0031);
    let (a, b) = variants(&mut r);
    let fa: Vec<Vec<u8>> = (0..5).map(|_| r.subst(&a, 30)).collect();
    let fb: Vec<Vec<u8>> = (0..5).map(|_| r.subst(&b, 30)).collect();
    let ga = named("A", homologue_chromosomes(&mut r, &fa));
    let gb = named("B", homologue_chromosomes(&mut r, &fb));
    let run = |threads: usize, hom: Option<fn(&str, &str) -> Option<String>>| {
        let cp = CompareParams { exchange: Some(mmsat::HorPairParams { min_run: 5, ..Default::default() }), ..CompareParams::default() };
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| {
            let mut c = Comparer::new(Params::default(), cp);
            if let Some(h) = hom {
                c.homologues(h);
            }
            c.add_sequences("A", &ga, |_| Some("A".to_string()));
            c.add_sequences("B", &gb, |_| Some("B".to_string()));
            c.finish()
        })
    };
    let chr: fn(&str, &str) -> Option<String> = |_, s| Some(s[1..].to_string());
    let (without, with, with1) = (run(4, None), run(4, Some(chr)), run(1, Some(chr)));
    assert!(!without.homologues && with.homologues);
    assert_eq!(tables(&without), tables(&with));
    assert_eq!(tests_table(&with), tests_table(&with1));
    let (t0, t1) = (tests_table(&without), tests_table(&with));
    assert_eq!(t0.lines().next().unwrap(), mmsat::compare::TESTS_HEADER);
    assert_eq!(t1.lines().next().unwrap(), format!("{}{}", mmsat::compare::TESTS_HEADER, mmsat::compare::HOM_TESTS_HEADER));
    let cut = |s: &str| s.lines().map(|l| l.split('\t').take(24).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
    assert_eq!(cut(&t0), cut(&t1));
    assert!(t1.lines().all(|l| l.split('\t').count() == 34), "{t1}");
    let t = tests_of(&with, "A", "B");
    let h = t.homologues.as_ref().expect("tests within homologues");
    assert_eq!((h.sets, h.fixed, h.relabellings, h.permutations, h.exhaustive, h.balanced), (5, [0, 0], 32.0, 31, true, true), "{h:?}");
    assert!((h.min_p() - 2.0 / 32.0).abs() < 1e-12 && (h.p_fst - 2.0 / 32.0).abs() < 1e-12, "{h:?}");
    assert!(tests_of(&without, "A", "B").homologues.is_none());
    // chromosome 5 of A in no set
    let some: fn(&str, &str) -> Option<String> = |_, s| (s != "Achr5").then(|| s[1..].to_string());
    let c = run(4, Some(some));
    let h = tests_of(&c, "A", "B").homologues.clone().unwrap();
    assert_eq!((h.sets, h.fixed, h.relabellings, h.permutations, h.balanced), (4, [1, 1], 16.0, 15, false), "{h:?}");
    assert!((h.min_p() - 1.0 / 16.0).abs() < 1e-12 && (h.p_fst - 1.0 / 16.0).abs() < 1e-12, "{h:?}");
}

/// Type I error and power of the permutation tests over many seeds: groups
/// drawn from one pool (each chromosome of either type at random, `pool`, or
/// all of one, `pool1`, or each group's chromosome j 1% from one founder of
/// either type, `homologues`), apart (`separate`), or a takeover leaving two
/// fifths of the receiving group's chromosomes of its own type, at 4 or 8
/// chromosomes per group and 1.5% or 3% between chromosomes within a type.
/// Prints per scenario the replicates with p under 0.05 and 0.01 for F_ST,
/// the mean private share and the receiving group's share, and with p under
/// 0.05 for F_ST and the mean private share within homologues (chromosome j
/// of each group in set j); `LINES=1` also prints a `p` line per replicate
/// (`REPLICATES=200 cargo test --release --test compare -- --ignored permutation_tests_over --nocapture`).
#[test]
#[ignore]
fn permutation_tests_over_replicates() {
    let seeds: u64 = std::env::var("REPLICATES").ok().and_then(|x| x.parse().ok()).unwrap_or(20);
    let lines = std::env::var_os("LINES").is_some();
    println!("scenario\tn\tdrift\treplicates\tmin_p\tfst_05\tfst_01\tfst_tested\tprivate_05\tprivate_01\tprivate_tested\tprivate2_05\thom_min_p\thom_fst_05\thom_private_05\thom_tested\tcalls");
    for scenario in ["pool", "pool1", "homologues", "separate", "takeover"] {
        for n in [4usize, 8] {
            for drift in [15u64, 30] {
                let (mut f05, mut f01, mut ft, mut p05, mut p01, mut pt, mut q05) = (0, 0, 0, 0, 0, 0, 0);
                let (mut hf05, mut hp05, mut ht, mut hom_min_p) = (0, 0, 0, f64::NAN);
                let mut calls: std::collections::BTreeMap<&str, usize> = Default::default();
                let mut min_p = f64::NAN;
                for seed in 0..seeds {
                    let mut r = Rng(0x61_0000 + seed * 7919 + n as u64 * 31 + drift);
                    let (a, b) = variants(&mut r);
                    let chrs = |r: &mut Rng, k: usize, pick: &dyn Fn(&mut Rng, usize) -> bool| -> Vec<Vec<u8>> {
                        (0..k).map(|i| if pick(r, i) { chromosome_with(r, &a, drift) } else { chromosome_with(r, &b, drift) }).collect()
                    };
                    let random = |r: &mut Rng, _: usize| r.next().is_multiple_of(2);
                    let groups: Vec<(&str, Vec<Vec<u8>>)> = match scenario {
                        "pool" => vec![("A", chrs(&mut r, n, &random)), ("B", chrs(&mut r, n, &random))],
                        "pool1" => vec![("A", chrs(&mut r, n, &|_, _| true)), ("B", chrs(&mut r, n, &|_, _| true))],
                        "separate" => vec![("A", chrs(&mut r, n, &|_, _| true)), ("B", chrs(&mut r, n, &|_, _| false))],
                        "homologues" => {
                            let founders: Vec<Vec<u8>> = (0..n)
                                .map(|_| {
                                    let t = if r.next().is_multiple_of(2) { a.clone() } else { b.clone() };
                                    r.subst(&t, drift)
                                })
                                .collect();
                            vec![("A", homologue_chromosomes(&mut r, &founders)), ("B", homologue_chromosomes(&mut r, &founders))]
                        }
                        _ => {
                            let nb = n + n / 4;
                            let own = (nb * 2).div_ceil(5);
                            vec![("A", chrs(&mut r, n, &|_, _| true)), ("B", chrs(&mut r, nb, &move |_, i| i >= own))]
                        }
                    };
                    let mut c = Comparer::new(Params::default(), CompareParams { exchange: None, ..CompareParams::default() });
                    c.homologues(|_, s| Some(s[1..].to_string()));
                    for (g, s) in &groups {
                        let name = g.to_string();
                        c.add_sequences(g, &named(g, s.clone()), |_| Some(name.clone()));
                    }
                    let c = c.finish();
                    let p = pair(&c, "A", "B");
                    let t = tests_of(&c, "A", "B");
                    *calls.entry(p.call.as_str()).or_default() += 1;
                    min_p = t.min_p();
                    let h = t.homologues.as_ref().expect("homologues declared");
                    hom_min_p = h.min_p();
                    if h.p_fst.is_finite() {
                        ht += 1;
                        hf05 += usize::from(h.p_fst < 0.05);
                        hp05 += usize::from(h.p_private_mean < 0.05);
                    }
                    if t.p_fst.is_finite() {
                        ft += 1;
                        f05 += usize::from(t.p_fst < 0.05);
                        f01 += usize::from(t.p_fst < 0.01);
                    }
                    if t.p_private_mean.is_finite() {
                        pt += 1;
                        p05 += usize::from(t.p_private_mean < 0.05);
                        p01 += usize::from(t.p_private_mean < 0.01);
                        q05 += usize::from(t.p_private[1] < 0.05);
                    }
                    if lines {
                        println!(
                            "p\t{scenario}\t{n}\t{drift}\t{seed}\t{}\t{:.4}\t{:.6}\t{:.4}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}",
                            p.call.as_str(),
                            t.fst,
                            t.p_fst,
                            t.private_mean,
                            t.p_private_mean,
                            t.p_private[0],
                            t.p_private[1],
                            t.classes.fixed,
                            t.classes.shared,
                            t.classes.positions
                        );
                    }
                }
                let calls: Vec<String> = calls.iter().map(|(k, v)| format!("{k}={v}")).collect();
                println!("{scenario}\t{n}\t{drift}\t{seeds}\t{min_p:.4}\t{f05}\t{f01}\t{ft}\t{p05}\t{p01}\t{pt}\t{q05}\t{hom_min_p:.4}\t{hf05}\t{hp05}\t{ht}\t{}", calls.join(","));
            }
        }
    }
}

/// The `compare_assign` row of groups `x` and `y` in the largest analysed
/// family: where x's sampled monomers have their nearest relative.
fn assign<'a>(c: &'a Comparison, x: &str, y: &str) -> &'a mmsat::compare::Assign {
    let gi = |n: &str| c.groups.iter().position(|g| g == n).unwrap();
    let fam = c.families.iter().position(|f| f.analysed).expect("an analysed family");
    c.assign.iter().find(|a| a.family == fam && a.groups == [gi(x), gi(y)]).unwrap_or_else(|| panic!("no assign row {x} {y}"))
}

/// One pool: each group's monomers find their nearest relatives at home and
/// away about as often as the monomers' numbers say (over seeds: a
/// chromosome's monomers mostly go to the one chromosome nearest it, so one
/// run swings); groups apart: at home.
#[test]
fn assign_one_pool_reads_as_expected_and_groups_apart_at_home() {
    let (mut obs, mut exp, mut runs) = (0f64, 0f64, 0);
    for seed in 0..3u64 {
        let mut r = Rng(0x40_0021 + seed);
        let (a, _) = variants(&mut r);
        let ga = named("A", (0..6).map(|_| chromosome(&mut r, &a)).collect());
        let gb = named("B", (0..6).map(|_| chromosome(&mut r, &a)).collect());
        let c = compare(&[("A", ga), ("B", gb)]);
        for x in ["A", "B"] {
            let (home, away) = (assign(&c, x, x), assign(&c, x, if x == "A" { "B" } else { "A" }));
            assert!(home.sampled > 100 && home.assigned == home.sampled, "{home:?}");
            assert!((home.share + away.share - 1.0).abs() < 1e-9 && (home.expected + away.expected - 1.0).abs() < 1e-9, "{home:?} {away:?}");
            // 5 other chromosomes at home, 6 away
            assert!((home.expected - 5.0 / 11.0).abs() < 0.03, "{home:?}");
            obs += home.share;
            exp += home.expected;
            runs += 1;
        }
    }
    let (obs, exp) = (obs / runs as f64, exp / runs as f64);
    assert!((obs - exp).abs() < 0.12, "home share {obs:.3} against {exp:.3}");

    let mut r = Rng(0x40_0002);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let c = compare(&[("A", ga), ("B", gb)]);
    for x in ["A", "B"] {
        let home = assign(&c, x, x);
        assert!(home.share > 0.97 && home.ratio() > 2.0, "{home:?}");
    }
}

/// With an outgroup, where a group's monomers find their relatives tells
/// which group changed: after a complete takeover B reads as one pool with
/// A and finds nothing of its own type in O (its progenitor); after a
/// partial one B's monomers go to A (the donor) and to O (the remnant),
/// while A's and O's stay apart.
#[test]
fn assign_with_an_outgroup_names_the_donor() {
    let mut r = Rng(0x40_0004);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let go = named("O", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let c = compare(&[("A", ga), ("B", gb), ("O", go)]);
    let (ba, bo, oo) = (assign(&c, "B", "A"), assign(&c, "B", "O"), assign(&c, "O", "O"));
    assert!(ba.share > 0.3 && bo.share < 0.02 && bo.expected > 0.25, "{ba:?} {bo:?}");
    assert!(oo.share > 0.97, "{oo:?}");
    // every row of a group sums to one, three rows per group
    let fam = ba.family;
    for x in 0..3 {
        let rows: Vec<_> = c.assign.iter().filter(|s| s.family == fam && s.groups[0] == x).collect();
        assert_eq!(rows.len(), 3);
        assert!((rows.iter().map(|s| s.share).sum::<f64>() - 1.0).abs() < 1e-9, "{rows:?}");
    }

    let mut r = Rng(0x40_0003);
    let (a, b) = variants(&mut r);
    let ga = named("A", (0..4).map(|_| chromosome(&mut r, &a)).collect());
    let gb = named("B", vec![chromosome(&mut r, &a), chromosome(&mut r, &a), chromosome(&mut r, &a), chromosome(&mut r, &b), chromosome(&mut r, &b)]);
    let go = named("O", (0..4).map(|_| chromosome(&mut r, &b)).collect());
    let c = compare(&[("A", ga), ("B", gb), ("O", go)]);
    let (ba, bo, ao, oa) = (assign(&c, "B", "A"), assign(&c, "B", "O"), assign(&c, "A", "O"), assign(&c, "O", "A"));
    assert!(ba.share > 0.3 && bo.share > 0.08, "{ba:?} {bo:?}");
    assert!(ao.share < 0.02 && oa.share < 0.02, "{ao:?} {oa:?}");
}

/// Six chromosomes per group, each of its own type (about 12% apart),
/// chromosomes 1 and 2 of one type (as human chromosomes 13 and 21 share
/// their alpha-satellite HOR); B's chromosome i the orthologue of A's (both
/// drift 3% from the type).
fn orthologues(seed: u64) -> (Vec<Sequence>, Vec<Sequence>) {
    let mut r = Rng(seed);
    let m = r.seq(UNIT);
    let mut types: Vec<Vec<u8>> = (0..6).map(|_| r.subst(&m, 60)).collect();
    types[1] = r.subst(&types[0], 10);
    let ga = named("A", types.iter().map(|t| chromosome(&mut r, t)).collect());
    let gb = named("B", types.iter().map(|t| chromosome(&mut r, t)).collect());
    (ga, gb)
}

/// By sequence: a chromosome's nearest at home is the one sharing its type,
/// and its nearest in the other group its orthologue; the same rows with or
/// without replicates; and a tree that pairs orthologues.
#[test]
fn sequences_find_the_shared_chromosome_and_the_orthologue() {
    let (ga, gb) = orthologues(0x40_0031);
    let run = |reps: usize, trees: bool| {
        let cp = CompareParams { replicates: reps, trees, ..CompareParams::default() };
        let mut c = Comparer::new(Params::default(), cp);
        c.add_sequences("A", &ga, |_| Some("A".to_string()));
        c.add_sequences("B", &gb, |_| Some("B".to_string()));
        c.finish()
    };
    let c = run(200, true);
    let name = |input: usize, seq: usize| c.inputs[input].seq_names[seq].clone();
    let fam = c.families.iter().position(|f| f.analysed).unwrap();
    let row = |g: &str, seq: &str, to: &str| {
        let gi = |n: &str| c.groups.iter().position(|x| x == n).unwrap();
        c.sequences
            .iter()
            .find(|s| s.family == fam && s.group == gi(g) && name(s.input, s.seq) == seq && s.nearest_group == gi(to))
            .unwrap_or_else(|| panic!("no row {g} {seq} {to}"))
    };
    for (g, o) in [("A", "B"), ("B", "A")] {
        for i in 1..=6 {
            let me = format!("{g}chr{i}");
            let (home, away) = (row(g, &me, g), row(g, &me, o));
            assert!(home.sampled >= 20 && home.found == home.sampled && away.found == away.sampled, "{home:?}");
            // the orthologue (for chromosomes 1 and 2, the pair, all four about
            // as near)
            let ortho = |k: usize| away.top.get(k).map(|x| name(x.input, x.seq));
            if i <= 2 {
                let pair = [Some(format!("{o}chr1")), Some(format!("{o}chr2"))];
                assert!(pair.contains(&ortho(0)) && pair.contains(&ortho(1)) && away.top[0].share + away.top[1].share > 0.95, "{me}: {away:?}");
            } else {
                assert!(ortho(0) == Some(format!("{o}chr{i}")) && away.top[0].share > 0.9, "{me}: {away:?}");
            }
            if i <= 2 {
                // the chromosome sharing its type, at home
                let pair = format!("{g}chr{}", 3 - i);
                assert!(name(home.top[0].input, home.top[0].seq) == pair && home.top[0].share > 0.9, "{me}: {home:?}");
                assert!(home.nn < 0.15, "{home:?}");
            } else {
                // nothing near at home: its nearest are in the other group
                assert!(away.share > 0.9 && home.nn > away.nn + 0.04, "{me}: {home:?} {away:?}");
            }
            assert!(home.top.len() <= 3 && home.sequences >= home.top.len(), "{home:?}");
        }
    }
    // the same rows without replicates (another way to the same sequences)
    let text = |c: &Comparison| {
        let (mut a, mut s) = (Vec::new(), Vec::new());
        mmsat::compare::write_assign(&mut a, c).unwrap();
        mmsat::compare::write_sequences(&mut s, c).unwrap();
        (String::from_utf8(a).unwrap(), String::from_utf8(s).unwrap())
    };
    let c0 = run(0, false);
    assert_eq!(text(&c), text(&c0));
    assert!(c0.trees.is_empty() && c.trees.len() == 1);
    // the tree: each orthologous pair of chromosomes 3 to 6 is a cherry
    let t = &c.trees[0];
    let n = t.leaves.len();
    assert_eq!(n, 12);
    let leaf = |v: usize| (v < n).then(|| name(t.leaves[v].0, t.leaves[v].1));
    let mut cherries: Vec<(String, String)> = t.joins.iter().filter_map(|j| Some((leaf(j.0)?, leaf(j.1)?))).collect();
    for x in 0..3 {
        for y in x + 1..3 {
            if let (Some(p), Some(q)) = (leaf(t.root[x].0), leaf(t.root[y].0)) {
                cherries.push((p, q));
            }
        }
    }
    for i in 3..=6 {
        let (p, q) = (format!("Achr{i}"), format!("Bchr{i}"));
        assert!(cherries.iter().any(|c| (c.0 == p && c.1 == q) || (c.0 == q && c.1 == p)), "{i}: {cherries:?}");
    }
    let mut nwk = Vec::new();
    mmsat::compare::write_trees(&mut nwk, &c).unwrap();
    let nwk = String::from_utf8(nwk).unwrap();
    assert!(nwk.starts_with('(') && nwk.ends_with(&format!(")X{};\n", fam + 1)) && nwk.contains("'A:Achr3'"), "{nwk}");
    assert_eq!(nwk.matches('\'').count(), 24);
}

/// HOR units (`--hors`): two groups whose HORs are built from the same
/// monomer types in different orders are not apart at the monomer level and
/// apart at the HOR level; two groups drawing their HORs from one pool are
/// one pool at both. The HOR table adds rows and changes nothing else, on
/// any thread count.
#[test]
fn hor_units_tell_the_order_of_shared_monomer_types() {
    let mut r = Rng(0x40_0031);
    let m = r.seq(UNIT);
    // six monomer types 5% from m (about 10% apart), so that `find` calls
    // the arrays at the monomer and reads the HOR from their order
    let types: Vec<Vec<u8>> = (0..6).map(|_| r.subst(&m, 50)).collect();
    let order = |o: &[usize]| -> Vec<Vec<u8>> { o.iter().map(|&i| types[i].clone()).collect() };
    let (oa, ob) = (order(&[0, 1, 2, 3, 4, 5]), order(&[0, 2, 4, 1, 5, 3]));
    // each chromosome's HOR 2% from its order's, its copies 1% from that
    let chrom = |r: &mut Rng, o: &[Vec<u8>]| {
        let own: Vec<Vec<u8>> = o.iter().map(|t| r.subst(t, 20)).collect();
        hor_chromosome(r, &own, 30)
    };
    let hp = CompareParams { hors: Some(HorParams::default()), exchange: None, ..CompareParams::default() };
    let run = |cp: &CompareParams, ga: &[Sequence], gb: &[Sequence]| {
        let mut c = Comparer::new(Params::default(), cp.clone());
        c.add_sequences("A", ga, |_| Some("A".to_string()));
        c.add_sequences("B", gb, |_| Some("B".to_string()));
        c.finish()
    };
    let hor_table = |c: &Comparison| {
        let mut v = Vec::new();
        mmsat::compare::write_hors(&mut v, c).unwrap();
        String::from_utf8(v).unwrap()
    };
    // apart: the same types, each group's own order
    let ga = named("A", (0..4).map(|_| chrom(&mut r, &oa)).collect());
    let gb = named("B", (0..4).map(|_| chrom(&mut r, &ob)).collect());
    let c = run(&hp, &ga, &gb);
    assert!(c.families[0].analysed && (165..=177).contains(&c.families[0].consensus.len()), "{}", c.families[0].consensus.len());
    let hors: Vec<&mmsat::compare::HorStats> = c.hors.iter().filter(|h| h.family == 0).collect();
    assert_eq!(hors.len(), 1, "{}", hor_table(&c));
    let h = hors[0];
    assert_eq!(h.period, [6, 6], "{}", hor_table(&c));
    assert!(h.units.iter().all(|&u| u >= 100), "{}", hor_table(&c));
    assert_eq!(h.call, Call::Separate, "{}", hor_table(&c));
    assert!(h.shared.iter().all(|&s| s < 0.1), "{}", hor_table(&c));
    // monomers cut where the shared consensus starts span two neighbouring
    // types, so they carry some of the order too, but are not apart
    let p = pair(&c, "A", "B");
    assert_ne!(p.call, Call::Separate, "monomers: private {:?}", p.private);
    assert!(p.private.iter().zip(&h.private).all(|(m, u)| m + 0.3 < *u), "monomers {:?}, units {:?}", p.private, h.private);
    // the HOR table changes nothing else, whatever the threads
    let off = run(&CompareParams { hors: None, ..hp.clone() }, &ga, &gb);
    assert!(off.hors.is_empty());
    assert_eq!(tables(&off), tables(&c));
    let on = |n: usize| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| hor_table(&run(&hp, &ga, &gb)));
    assert_eq!(on(1), hor_table(&c));
    assert_eq!(on(3), hor_table(&c));
    // one pool: both orders on the chromosomes of both groups
    let pool = [&oa, &ob];
    let ga = named("A", (0..4).map(|i| chrom(&mut r, pool[i % 2])).collect());
    let gb = named("B", (0..4).map(|i| chrom(&mut r, pool[i % 2])).collect());
    let c = run(&hp, &ga, &gb);
    let h = c.hors.iter().find(|h| h.family == 0).expect("HOR units");
    assert_eq!(h.call, Call::Homogenised, "{}", hor_table(&c));
    // chromosomes 4% apart and copies 1% from them: their units' nearest
    // relatives are about 5% away, at home and in the other group alike
    assert!((0..2).all(|i| h.nn_between[i] < 1.1 * h.nn_within[i] && h.nn_between[i] < 0.06), "{}", hor_table(&c));
    let wide = run(&CompareParams { hors: Some(HorParams { shared_div: 0.08, ..HorParams::default() }), ..hp.clone() }, &ga, &gb);
    let h = wide.hors.iter().find(|h| h.family == 0).expect("HOR units");
    assert!(h.shared.iter().all(|&s| s > 0.9), "{}", hor_table(&wide));
}

/// HOR units by sequence (`--hor-assign`): five chromosomes per group, each
/// with its own HOR, an order of eight monomer types shared by all; B's
/// chromosome i keeps A's chromosome i's order (each 2% from it), so its HOR
/// units' nearest relatives in B are on chromosome i, and B's chromosome 2
/// lacks the last type (a HOR of 7 against A's 8). With the chromosomes
/// labelled by orthology, every chromosome's units are nearest their
/// orthologue against about 1 in 5 by chance; with the labels shifted by one,
/// none are. The assignment adds rows and changes nothing else, with or
/// without replicates, on any thread count.
#[test]
fn hor_units_are_nearest_their_orthologue() {
    let mut r = Rng(0x40_0032);
    let m = r.seq(UNIT);
    let types: Vec<Vec<u8>> = (0..8).map(|_| r.subst(&m, 50)).collect();
    let orders: [[usize; 8]; 5] = [[0, 1, 2, 3, 4, 5, 6, 7], [0, 2, 4, 6, 1, 3, 5, 7], [7, 6, 5, 4, 3, 2, 1, 0], [0, 3, 6, 1, 4, 7, 2, 5], [2, 5, 0, 7, 4, 1, 6, 3]];
    let own: Vec<Vec<Vec<u8>>> = orders.iter().map(|o| o.iter().map(|&i| types[i].clone()).collect()).collect();
    let chrom = |r: &mut Rng, o: &[Vec<u8>]| {
        let o: Vec<Vec<u8>> = o.iter().map(|t| r.subst(t, 20)).collect();
        hor_chromosome(r, &o, 25)
    };
    let ga = named("A", own.iter().map(|o| chrom(&mut r, o)).collect());
    let gb = named("B", own.iter().enumerate().map(|(i, o)| chrom(&mut r, if i == 1 { &o[..7] } else { o })).collect());
    let labels = |shift: usize| -> Vec<Orthologue> {
        (1..=5)
            .flat_map(|i| {
                let j = (i - 1 + shift) % 5 + 1;
                [
                    Orthologue { input: Some("A".into()), seq: format!("Achr{i}"), label: i.to_string() },
                    Orthologue { input: Some("B".into()), seq: format!("Bchr{i}"), label: j.to_string() },
                ]
            })
            .collect()
    };
    let hp = |assign: bool, shift: usize| HorParams { assign, orthologues: if assign { labels(shift) } else { Vec::new() }, ..HorParams::default() };
    let run = |reps: usize, hp: HorParams| {
        let cp = CompareParams { hors: Some(hp), replicates: reps, exchange: None, ..CompareParams::default() };
        let mut c = Comparer::new(Params::default(), cp);
        c.add_sequences("A", &ga, |_| Some("A".to_string()));
        c.add_sequences("B", &gb, |_| Some("B".to_string()));
        c.finish()
    };
    let text = |c: &Comparison| {
        type Writer = fn(&mut Vec<u8>, &Comparison) -> std::io::Result<()>;
        let writers: [Writer; 4] = [mmsat::compare::write_hor_assign, mmsat::compare::write_hor_sequences, mmsat::compare::write_hors, mmsat::compare::write_assign];
        writers.map(|f| {
            let mut v = Vec::new();
            f(&mut v, c).unwrap();
            String::from_utf8(v).unwrap()
        })
    };
    let c = run(200, hp(true, 0));
    let fam = c.families.iter().position(|f| f.analysed).expect("an analysed family");
    let [ha, hs, hors, _] = text(&c);
    let name = |input: usize, seq: usize| c.inputs[input].seq_names[seq].clone();
    let (a, b) = (0usize, 1usize);
    for i in 1..=5 {
        let row = c.hor_sequences.iter().find(|s| s.family == fam && s.group == a && name(s.input, s.seq) == format!("Achr{i}") && s.nearest_group == b);
        let s = row.unwrap_or_else(|| panic!("no row for Achr{i}:\n{hs}"));
        assert!(s.sampled >= 20 && s.found == s.sampled, "{s:?}");
        assert_eq!(name(s.top[0].input, s.top[0].seq), format!("Bchr{i}"), "{hs}");
        assert!(s.top[0].share > 0.9 && s.orth_share > 0.9 && s.orth_top == Some(true), "{s:?}");
        assert_eq!(s.orthologues.iter().map(|&(x, q)| name(x, q)).collect::<Vec<_>>(), [format!("Bchr{i}")]);
        // the orthologue's nearest stretch is the nearest
        assert!((s.orth_nn - s.nn).abs() < 1e-9, "{s:?}");
    }
    // B's chromosome 2, a HOR of 7, has its units nearest A's 2 as well
    let s = c.hor_sequences.iter().find(|s| s.family == fam && s.group == b && name(s.input, s.seq) == "Bchr2" && s.nearest_group == a).expect("Bchr2");
    assert!(name(s.top[0].input, s.top[0].seq) == "Achr2" && s.orth_share > 0.9, "{s:?}");
    let row = |c: &Comparison, x: usize, y: usize| c.hor_assign.iter().find(|h| h.family == fam && h.groups == [x, y]).cloned().unwrap_or_else(|| panic!("no row {x} {y}"));
    for (x, y) in [(a, b), (b, a)] {
        let h = row(&c, x, y);
        assert!(h.orth_units == h.sampled && h.orth_share > 0.95, "{h:?}\n{ha}");
        assert!((0.1..0.35).contains(&h.orth_expected) && (0.1..0.35).contains(&h.orth_expected_units), "{h:?}");
        assert_eq!((h.seqs, h.seqs_orth), (5, 5), "{ha}");
        // five of five, against one expected: 1 deal in 120
        assert!((h.seqs_expected - 1.0).abs() < 1e-9 && h.p < 0.05, "{h:?}");
        // at home no orthologues
        let home = row(&c, x, x);
        assert!(home.orth_units == 0 && home.orth_share.is_nan() && home.seqs == 0, "{home:?}");
        assert!((home.share + h.share - 1.0).abs() < 1e-9, "{home:?} {h:?}");
    }
    // labels shifted by one: no unit is nearest its \"orthologue\"
    let shifted = run(200, hp(true, 1));
    let h = row(&shifted, a, b);
    assert!(h.orth_share < 0.05 && h.seqs == 5 && h.seqs_orth == 0 && h.p > 0.5, "{h:?}");
    // only the assignment's rows change: with labels or not, with replicates or not
    let off = run(200, hp(false, 0));
    assert!(off.hor_assign.is_empty() && off.hor_sequences.is_empty());
    assert_eq!(tables(&off), tables(&c));
    assert_eq!(text(&off)[2..], text(&c)[2..]);
    assert_eq!(text(&shifted)[2..], text(&c)[2..]);
    let bare = run(200, HorParams { assign: true, ..HorParams::default() });
    assert!(bare.hor_assign.iter().all(|h| h.orth_units == 0 && h.seqs == 0) && bare.hor_sequences.iter().all(|s| s.orth_top.is_none()));
    let (off0, on0) = (run(0, hp(false, 0)), run(0, hp(true, 0)));
    assert_eq!(text(&off0)[2..], text(&on0)[2..]);
    assert_eq!(tables(&off0), tables(&on0));
    // the nearest sequences do not depend on the replicates
    assert_eq!(text(&on0)[..2], [ha.clone(), hs.clone()]);
    assert_ne!(text(&off0)[2], hors);
    let on = |n: usize| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| text(&run(200, hp(true, 0))));
    assert_eq!(on(1), text(&c));
    assert_eq!(on(3), text(&c));
}

// ---------------------------------------------------------------------
// Traces of the families a group has no arrays of (--traces)

/// Reverse complement of ASCII bases.
fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// `s` with each (position in `s`, bases) inserted.
fn plant(s: &[u8], ins: &[(usize, Vec<u8>)]) -> Vec<u8> {
    let mut ins: Vec<&(usize, Vec<u8>)> = ins.iter().collect();
    ins.sort_by_key(|x| std::cmp::Reverse(x.0));
    let mut out = s.to_vec();
    for (at, b) in ins {
        out.splice(*at..*at, b.iter().copied());
    }
    out
}

fn rotation(s: &[u8], k: usize) -> Vec<u8> {
    s[k..].iter().chain(&s[..k]).copied().collect()
}

/// Compares the groups (name, sequences), one input each, keeping the
/// arrays' places, then looks for traces reading `again` (each input's
/// sequences, named as in the first read).
fn traced(groups: &[(&str, Vec<Sequence>)], again: &[Vec<Sequence>], tp: TraceParams) -> (Comparison, Traces) {
    let mut c = Comparer::new(Params::default(), CompareParams::default());
    c.keep_array_spans();
    for (name, seqs) in groups {
        let g = name.to_string();
        c.add_sequences(name, seqs, |_| Some(g.clone()));
    }
    let mut r = c.finish();
    let spans = std::mem::take(&mut r.array_spans);
    let mut t = Tracer::new(&r, spans, tp);
    for (i, seqs) in again.iter().enumerate() {
        t.add_sequences(i, seqs).unwrap();
    }
    (r, t.finish())
}

fn trace_row<'a>(c: &Comparison, t: &'a Traces, fam: usize, group: &str) -> &'a TraceRow {
    let g = c.groups.iter().position(|x| x == group).unwrap();
    t.rows.iter().find(|r| r.family == fam && r.group == g).unwrap_or_else(|| panic!("no row X{} {group}", fam + 1))
}

/// Positive control: single copies (any rotation, either strand) and short
/// arrays of a 171 bp and a 32 bp satellite planted in a group with no
/// arrays of them are all found, with their copies counted, and nothing
/// from the shuffled consensuses; copies inside a related family's arrays
/// (a 231 bp unit, more than 1.3 times as long, so in a family of its own)
/// are found there, once per array, and
/// say so.
#[test]
fn traces_count_planted_copies_and_short_arrays() {
    let mut r = Rng(0x40_0101);
    let m = r.seq(UNIT);
    let s = r.seq(32);
    // A: arrays of both satellites
    let mut a1 = r.seq(4000);
    for _ in 0..60 {
        let c = r.mutate(&m, 10);
        a1.extend(c);
    }
    a1.extend(r.seq(4000));
    let mut a2 = r.seq(4000);
    for _ in 0..80 {
        let c = r.subst(&s, 10);
        a2.extend(c);
    }
    a2.extend(r.seq(4000));
    // C: an array of a related unit, the 171 bp one and 60 bases more
    let m2: Vec<u8> = m.iter().copied().chain(r.seq(60)).collect();
    let mut c1 = r.seq(4000);
    for _ in 0..20 {
        let c = r.subst(&m2, 10);
        c1.extend(c);
    }
    c1.extend(r.seq(4000));
    // B: random, with single copies, 3% apart from the consensus, at
    // several rotations and on both strands (one within 5% of an end)
    let (b1, b2) = (r.seq(150_000), r.seq(150_000));
    let mut one = |x: &[u8], k: usize, minus: bool, pm: u64| {
        let c = r.subst(&rotation(x, k), pm);
        if minus { rc(&c) } else { c }
    };
    let singles1 = vec![(2_000, one(&m, 0, false, 30)), (60_000, one(&m, 50, true, 30)), (100_000, one(&s, 7, false, 0)), (120_000, one(&s, 19, true, 0))];
    let singles2 = vec![(30_000, one(&m, 120, false, 30)), (50_000, one(&s, 0, false, 0)), (80_000, one(&s, 25, false, 0)), (110_000, one(&s, 30, true, 0))];
    // and, in the second read only, a run of three copies of the 171 bp
    // satellite and one of two of the 32 bp one (find would call them)
    let run_m: Vec<u8> = (0..3).flat_map(|_| one(&m, 0, false, 30)).collect();
    let run_s: Vec<u8> = (0..2).flat_map(|_| one(&s, 3, false, 0)).collect();
    let ga = named("A", vec![a1, a2]);
    // a second array of the related unit, on another sequence of C
    let mut c2 = r.seq(4000);
    for _ in 0..15 {
        let c = r.subst(&m2, 10);
        c2.extend(c);
    }
    c2.extend(r.seq(4000));
    let gc = named("C", vec![c1, c2]);
    let gb = named("B", vec![plant(&b1, &singles1), plant(&b2, &singles2)]);
    let gb2 = named("B", vec![plant(&b1, &[singles1.clone(), vec![(140_000, run_s)]].concat()), plant(&b2, &[singles2.clone(), vec![(130_000, run_m)]].concat())]);
    let tp = TraceParams { min_bp: 1_000, ..TraceParams::default() };
    let (c, t) = traced(&[("A", ga.clone()), ("B", gb), ("C", gc.clone())], &[ga, gb2, gc], tp);
    let fam = |lo: usize, hi: usize| {
        c.families.iter().position(|f| (lo..=hi).contains(&f.consensus.len()) && f.groups[0].arrays > 0).unwrap_or_else(|| panic!("no {lo}-{hi} bp family in A"))
    };
    let (fm, fs) = (fam(165, 178), fam(30, 34));
    // the single copies are too few for find: no arrays of either in B or C
    for f in [fm, fs] {
        assert_eq!((c.families[f].groups[1].arrays, c.families[f].groups[2].arrays), (0, 0), "{:?}", c.families[f].groups);
    }
    let x = trace_row(&c, &t, fm, "B");
    assert_eq!((x.traces, x.copies, x.longest, x.sequences, x.terminal, x.in_arrays), (4, 6, 3, 2, 1, 0), "{x:#?}");
    assert_eq!((x.null_traces, x.above_null), (0, 4), "{x:#?}");
    assert!(x.best_identity > 0.95 && x.median_identity > 0.9, "{x:#?}");
    assert!(x.bp > 6 * UNIT - 20 && x.bp < 6 * UNIT + 20, "{x:#?}");
    let x = trace_row(&c, &t, fs, "B");
    assert_eq!((x.traces, x.copies, x.longest, x.sequences, x.in_arrays), (6, 7, 2, 2, 0), "{x:#?}");
    assert_eq!(x.null_traces, 0, "{x:#?}");
    // in C, inside the two arrays of the 231 bp family: a trace in each (an
    // array is passed over once it has one)
    let f2 = fam_in(&c, 225, 237, 2);
    let x = trace_row(&c, &t, fm, "C");
    assert_eq!((x.traces, x.in_arrays, x.sequences, x.longest, x.copies), (2, 2, 2, 1, 2), "{x:#?}");
    assert_eq!(x.array_family, Some(f2), "{x:#?}");
    assert_eq!(trace_row(&c, &t, fs, "C").traces, 0);
}

/// The family of `lo..=hi` bp with arrays in group `g`.
fn fam_in(c: &Comparison, lo: usize, hi: usize, g: usize) -> usize {
    c.families.iter().position(|f| (lo..=hi).contains(&f.consensus.len()) && f.groups[g].arrays > 0).unwrap_or_else(|| panic!("no {lo}-{hi} bp family in group {g}"))
}

/// A long family (1,500 bp) outside arrays: whole copies on either strand
/// are found, while 150 fragments of 400 bp of it (as an interspersed
/// repeat sharing part of a long consensus would leave) are neither traces
/// nor aligned one by one: the seeds of a fragment lie too close together
/// to pass the gate.
#[test]
fn long_families_are_traced_whole_but_not_aligned_at_each_fragment() {
    let mut r = Rng(0x40_0303);
    let m = r.seq(1_500);
    let array = |r: &mut Rng| {
        let mut s = r.seq(5_000);
        for _ in 0..10 {
            let c = r.subst(&m, 10);
            s.extend(c);
        }
        s.extend(r.seq(5_000));
        s
    };
    let ga = named("A", vec![array(&mut r), array(&mut r)]);
    let b = r.seq(600_000);
    let mut ins: Vec<(usize, Vec<u8>)> = (0..150)
        .map(|i| {
            let at = (i * 7) % (m.len() - 400);
            (10_000 + i * 3_000, r.subst(&m[at..at + 400], 20))
        })
        .collect();
    ins.push((480_000, r.subst(&m, 30)));
    ins.push((520_000, rc(&r.subst(&rotation(&m, 700), 30))));
    ins.push((560_000, r.subst(&rotation(&m, 1_100), 30)));
    let gb = named("B", vec![plant(&b, &ins)]);
    let tp = TraceParams { min_bp: 1_000, ..TraceParams::default() };
    let (c, t) = traced(&[("A", ga.clone()), ("B", gb.clone())], &[ga, gb], tp);
    let f = fam_in(&c, 1_400, 1_600, 0);
    let x = trace_row(&c, &t, f, "B");
    assert_eq!((x.traces, x.copies, x.null_traces), (3, 3, 0), "{x:#?}");
    assert!(x.best_identity > 0.95, "{x:#?}");
    assert!(t.extensions < 30, "{} extensions for {} rows", t.extensions, t.rows.len());
}

/// Negative control: in 20 Mb of random sequence, the consensuses of
/// satellites of 20 to 171 bp give about as many traces as their shuffles
/// do: a few single copies at the default identity. At 0.55, random
/// sequence aligned with gaps to a repeated consensus scores about even,
/// so traces run on over several lengths (traces are only meaningful well
/// above that), still as often for the shuffles.
#[test]
fn traces_in_random_sequence_come_at_the_null_rate() {
    let mut r = Rng(0x40_0102);
    let mut a = r.seq(3000);
    for l in [20usize, 21, 22, 23, 24, 25, 26, 28, 30, 32, 36, 40, 50, 64, 100, 171] {
        let u = r.seq(l);
        for _ in 0..(2_000 / l) {
            let c = r.subst(&u, 10);
            a.extend(c);
        }
        a.extend(r.seq(3000));
    }
    let ga = named("A", vec![a]);
    let gb = named("B", (0..8).map(|_| r.seq(2_500_000)).collect());
    let mut c = Comparer::new(Params::default(), CompareParams::default());
    c.keep_array_spans();
    c.add_sequences("A", &ga, |_| Some("A".to_string()));
    c.add_sequences("B", &gb, |_| Some("B".to_string()));
    let mut c = c.finish();
    let spans = std::mem::take(&mut c.array_spans);
    // at the default identity, and at a low one where chance gives many
    for (t, fewest) in [(0.7, 0), (0.55, 10)] {
        let mut tr = Tracer::new(&c, spans.clone(), TraceParams { min_bp: 500, min_identity: t, ..TraceParams::default() });
        tr.add_sequences(0, &ga).unwrap();
        tr.add_sequences(1, &gb).unwrap();
        let x = tr.finish();
        let rows: Vec<&TraceRow> = x.rows.iter().filter(|x| c.groups[x.group] == "B").collect();
        let lens: Vec<usize> = rows.iter().map(|x| c.families[x.family].consensus.len()).collect();
        assert!(rows.len() >= 12 && lens.iter().filter(|&&l| l < 64).count() >= 8, "{lens:?}");
        let real: usize = rows.iter().map(|x| x.traces).sum();
        let null: usize = rows.iter().map(|x| x.null_traces).sum();
        let longest = rows.iter().map(|x| x.longest.max(x.null_longest)).max().unwrap();
        eprintln!("random sequence, identity {t}: {real} traces, {null} null traces over {} rows", rows.len());
        assert!(real + null >= fewest, "{real} {null}");
        assert!((real as f64 - null as f64).abs() <= 3.0 * ((real + null) as f64).sqrt() + 3.0, "{real} {null}");
        assert!(t < 0.6 || longest <= 1, "{longest}");
    }
}

/// Keeping the arrays' places for the traces changes no table.
#[test]
fn keeping_array_spans_changes_no_table() {
    let mut r = Rng(0x40_0103);
    let (a, b) = variants(&mut r);
    let ga = named("A", vec![chromosome(&mut r, &a), chromosome(&mut r, &b)]);
    let gb = named("B", vec![chromosome(&mut r, &b), chromosome(&mut r, &a)]);
    let run = |keep: bool| {
        let mut c = Comparer::new(Params::default(), CompareParams::default());
        if keep {
            c.keep_array_spans();
        }
        c.add_sequences("A", &ga, |_| Some("A".to_string()));
        c.add_sequences("B", &gb, |_| Some("B".to_string()));
        let mut r = c.finish();
        let spans = std::mem::take(&mut r.array_spans);
        assert_eq!(spans.len(), if keep { 2 } else { 0 });
        assert!(!keep || spans.iter().all(|s| !s.is_empty()));
        tables(&r)
    };
    assert_eq!(run(false), run(true));
}

/// A run found first and added after (`find_sequences` or `find_file`, then
/// `add_found`: how the command line reads its inputs) keeps the arrays'
/// places as adding the sequences does, only on grouped sequences. They
/// were lost that way once, so `--traces` saw no arrays at all.
#[test]
fn found_runs_keep_the_array_spans() {
    let mut r = Rng(0x40_0104);
    let (a, b) = variants(&mut r);
    let ga = named("A", vec![chromosome(&mut r, &a), chromosome(&mut r, &b)]);
    let gb = named("B", vec![chromosome(&mut r, &b), chromosome(&mut r, &a)]);
    // Bchr2 in no group
    let group = |g: &'static str| move |n: &str| (n != "Bchr2").then(|| g.to_string());
    let mut added = Comparer::new(Params::default(), CompareParams::default());
    added.keep_array_spans();
    added.add_sequences("A", &ga, group("A"));
    added.add_sequences("B", &gb, group("B"));
    let mut found = Comparer::new(Params::default(), CompareParams::default());
    found.keep_array_spans();
    for (name, seqs) in [("A", &ga), ("B", &gb)] {
        let f = found.find_sequences(seqs);
        found.add_found(name, f, group(name));
    }
    let (sa, sf) = (added.finish().array_spans, found.finish().array_spans);
    assert_eq!(sa.len(), 2);
    assert!(sa.iter().all(|s| !s.is_empty()));
    assert!(sa[1].iter().all(|s| s.seq == 0), "arrays of Bchr2 kept");
    assert_eq!(sa, sf);
}

/// Reading the inputs again from files, where a batch is searched while
/// the next is read, gives what adding their sequences gives: in batches
/// of one sequence or of several, on one thread or several, from a thread
/// outside the pool or inside `install` (where the reading thread is one
/// of the pool's own, and the only one at one thread).
#[cfg(feature = "fasta")]
#[test]
fn traces_read_from_files_are_those_of_the_sequences() {
    let mut r = Rng(0x40_0105);
    let (m, s, long) = (r.seq(UNIT), r.seq(32), r.seq(1_100));
    // A: arrays of the three
    let mut a = Vec::new();
    for (u, n) in [(&m, 40), (&s, 80), (&long, 12)] {
        let mut x = r.seq(3_000);
        for _ in 0..n {
            let c = r.mutate(u, 10);
            x.extend(c);
        }
        x.extend(r.seq(3_000));
        a.push(x);
    }
    // B: random, with copies whole and in part, on both strands, and
    // stretches of the long unit as an interspersed repeat would leave
    // them; one sequence of several pieces
    let mut b = Vec::new();
    for i in 0..7 {
        let len = if i == 3 { 2_300_000 } else { 120_000 };
        let mut ins = Vec::new();
        let mut at = 1_000;
        while at + 5_000 < len {
            let (u, minus) = ([&m, &s, &long][(r.next() % 3) as usize], r.next().is_multiple_of(2));
            let k = (r.next() as usize) % u.len();
            let part = if r.next().is_multiple_of(2) { u.len() } else { 150.min(u.len() / 2) + (r.next() as usize) % (u.len() / 2) };
            let pm = r.next() % 150;
            let mut c = r.mutate(&rotation(u, k), pm);
            c.truncate(part);
            ins.push((at, if minus { rc(&c) } else { c }));
            at += 1_500 + (r.next() as usize) % 40_000;
        }
        b.push(plant(&r.seq(len), &ins));
    }
    let (ga, gb) = (named("A", a.clone()), named("B", b.clone()));
    let mut c = Comparer::new(Params::default(), CompareParams::default());
    c.keep_array_spans();
    c.add_sequences("A", &ga, |_| Some("A".to_string()));
    c.add_sequences("B", &gb, |_| Some("B".to_string()));
    let mut c = c.finish();
    let spans = std::mem::take(&mut c.array_spans);
    let tp = TraceParams { min_bp: 1_000, ..TraceParams::default() };
    let mut tr = Tracer::new(&c, spans.clone(), tp.clone());
    tr.add_sequences(0, &ga).unwrap();
    tr.add_sequences(1, &gb).unwrap();
    let want = tr.finish();
    let traces: usize = want.rows.iter().map(|x| x.traces + x.null_traces).sum();
    assert!(want.rows.len() >= 3 && traces > 50, "{} rows, {traces} traces", want.rows.len());
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("traces_files");
    std::fs::create_dir_all(&dir).unwrap();
    let mut paths = Vec::new();
    for (g, seqs) in [("A", &a), ("B", &b)] {
        let mut fa = Vec::new();
        for (i, x) in seqs.iter().enumerate() {
            fa.extend(format!(">{g}chr{}\n", i + 1).bytes());
            fa.extend(x);
            fa.push(b'\n');
        }
        let p = dir.join(format!("{g}.fa"));
        std::fs::write(&p, fa).unwrap();
        paths.push(p);
    }
    let read = |batch_bp: usize| {
        let mut tr = Tracer::new(&c, spans.clone(), tp.clone());
        for (i, p) in paths.iter().enumerate() {
            tr.add_file(i, p, &mmsat::ReadOptions { batch_bp, threads: 1 }).unwrap();
        }
        tr.finish()
    };
    for (threads, batch_bp) in [(0, 1), (0, 1_000_000_000), (1, 1), (1, 300_000), (3, 1), (3, 300_000)] {
        let got = if threads == 0 { read(batch_bp) } else { rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| read(batch_bp)) };
        // (as text: NaN, for no null traces, is not equal to itself)
        assert_eq!(format!("{:?}", got.rows), format!("{:?}", want.rows), "{threads} threads, batches of {batch_bp} bp");
        assert_eq!((got.bp, got.extensions, got.cells), (want.bp, want.extensions, want.cells), "{threads} threads, batches of {batch_bp} bp");
    }
}
