//! `mmsat::compare` on planted genomes with known answers: two groups
//! sharing one satellite family whose copies are one pool (homogenised),
//! kept apart (separate), or of one group's type in both with a remnant of
//! the other's (takeover); a family in one group only; a complete
//! takeover told apart by a third group; one input split into groups; the
//! support of calls; traces of a family where a group has no arrays of it
//! (planted copies found and counted, random sequence at the null's rate).

use mmsat::compare::{Call, CompareParams, Comparer, Comparison, Multiple};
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
/// consensus. The 7- and 8-monomer families are within 15% of each other
/// and match as one family first; the 7-monomer one is still projected as
/// 7 monomers a copy, not 8. Unrelated satellites of twice and half the
/// monomer's length stay apart.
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
    let want: Vec<(String, usize, Multiple)> = [("A", 1, 1), ("A", 2, 2), ("A", 7, 7), ("A", 12, 12), ("B", 1, 1), ("B", 2, 2), ("B", 8, 8)]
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
    // without multiples: the 7- and 8-monomer families are one family
    // (within 15% of each other), the others apart from the monomer's
    let one = run(&CompareParams { multiples: false, ..cp.clone() }, &[("A", &ga), ("B", &gb)]);
    assert_eq!(member_multiples(&one, 0), [("A".to_string(), 1, Multiple::ONE), ("B".to_string(), 1, Multiple::ONE)]);
    let f78 = one.families.iter().position(|f| f.members.iter().any(|m| m.cons_len.abs_diff(7 * UNIT) < 30)).expect("the 7-monomer family");
    assert_eq!(member_multiples(&one, f78).iter().map(|x| x.1).collect::<Vec<_>>(), [7, 8]);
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
    let spans = c.take_array_spans();
    let r = c.finish();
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
/// (a 211 bp unit, too long to match) are found there, once per array, and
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
    // C: an array of a related unit, the 171 bp one and 40 bases more
    let m2: Vec<u8> = m.iter().copied().chain(r.seq(40)).collect();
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
    // in C, inside the two arrays of the 211 bp family: a trace in each (an
    // array is passed over once it has one)
    let f2 = fam_in(&c, 205, 215, 2);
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
    let spans = c.take_array_spans();
    let c = c.finish();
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
        let spans = c.take_array_spans();
        assert_eq!(spans.len(), if keep { 2 } else { 0 });
        assert!(!keep || spans.iter().all(|s| !s.is_empty()));
        tables(&c.finish())
    };
    assert_eq!(run(false), run(true));
}
