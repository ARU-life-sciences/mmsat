//! End-to-end regression test on a synthetic genome with planted arrays.

use mmsat::{Params, Sequence, find_arrays};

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
    /// substitutions and 1-bp indels at rate `per_mille`/1000
    fn mutate(&mut self, s: &[u8], per_mille: u64) -> Vec<u8> {
        let mut out = Vec::with_capacity(s.len() + 8);
        for &b in s {
            let r = self.next() % 1000;
            if r < per_mille * 8 / 10 {
                out.push(self.base());
            } else if r < per_mille * 9 / 10 {
                continue;
            } else if r < per_mille {
                out.push(b);
                out.push(self.base());
            } else {
                out.push(b);
            }
        }
        out
    }
}

/// (sequence, start, end) of planted features, 0-based half-open.
struct Planted {
    plain: (usize, usize, usize),
    hor: (usize, usize, usize),
    micro: (usize, usize, usize),
    split_a: (usize, usize, usize),
    split_b: (usize, usize, usize),
    dispersed: Vec<(usize, usize, usize)>,
}

fn genome() -> (Vec<Sequence>, Planted) {
    let mut r = Rng(2026);
    let mut chr: Vec<Vec<u8>> = (0..3).map(|_| r.seq(1_000_000)).collect();
    // plain 178 bp array, 8% divergence, 120 kb at chr0:200,000
    let mono = r.seq(178);
    let mut a = Vec::new();
    while a.len() < 120_000 {
        a.extend(r.mutate(&mono, 80));
    }
    chr[0].splice(200_000..200_000 + a.len(), a.iter().copied());
    let plain = (0, 200_000, 200_000 + a.len());
    // six-monomer HOR (types ~75% alike, copies ~99% alike), 100 kb at chr1:300,000
    let base = r.seq(171);
    let types: Vec<Vec<u8>> = (0..6).map(|_| r.mutate(&base, 250)).collect();
    let mut h = Vec::new();
    while h.len() < 100_000 {
        for t in &types {
            h.extend(r.mutate(t, 10));
        }
    }
    chr[1].splice(300_000..300_000 + h.len(), h.iter().copied());
    let hor = (1, 300_000, 300_000 + h.len());
    // (AATGG)n microsatellite, 4 kb at chr2:100,000
    let m: Vec<u8> = b"AATGG".iter().copied().cycle().take(4_000).collect();
    chr[2].splice(100_000..104_000, m);
    let micro = (2, 100_000, 104_000);
    // 60 kb array of a 340 bp monomer split by a 10 kb unique insertion, chr2:500,000
    let mono2 = r.seq(340);
    let mut s1 = Vec::new();
    while s1.len() < 30_000 {
        s1.extend(r.mutate(&mono2, 50));
    }
    let mut s2 = Vec::new();
    while s2.len() < 30_000 {
        s2.extend(r.mutate(&mono2, 50));
    }
    let ins = r.seq(10_000);
    let at = 500_000;
    let block: Vec<u8> = s1.iter().chain(&ins).chain(&s2).copied().collect();
    chr[2].splice(at..at + block.len(), block.iter().copied());
    let split_a = (2, at, at + s1.len());
    let split_b = (2, at + s1.len() + ins.len(), at + block.len());
    // a 5 kb "transposon" in 8 copies 40-80 kb apart on chr0, 2% divergent
    let te = r.seq(5_000);
    let mut dispersed = Vec::new();
    let mut pos = 500_000;
    for _ in 0..8 {
        let c = r.mutate(&te, 20);
        let n = c.len();
        chr[0].splice(pos..pos + n, c);
        dispersed.push((0, pos, pos + n));
        pos += 40_000 + (r.next() % 40_000) as usize;
    }
    let seqs = chr.iter().enumerate().map(|(i, c)| Sequence::from_ascii(format!("chr{i}"), c)).collect();
    (seqs, Planted { plain, hor, micro, split_a, split_b, dispersed })
}

fn overlap(a: (usize, usize), b: (usize, usize)) -> usize {
    a.1.min(b.1).saturating_sub(a.0.max(b.0))
}

#[test]
fn planted_arrays() {
    let (seqs, pl) = genome();
    let p = Params::default();
    let r = find_arrays(&seqs, &p);
    let near = |(s, a, b): (usize, usize, usize), tol: usize| {
        r.arrays
            .iter()
            .filter(|x| x.seq == s && overlap((x.start, x.end), (a, b)) > 0)
            .max_by_key(|x| overlap((x.start, x.end), (a, b)))
            .map(|x| (x.start.abs_diff(a) <= tol && x.end.abs_diff(b) <= tol, x))
    };

    // plain array: one array, ends within a monomer, period 178
    let (ends, x) = near(pl.plain, 200).expect("plain array found");
    assert!(ends, "plain array ends {}-{} vs {:?}", x.start, x.end, pl.plain);
    assert!((x.period() as i64 - 178).abs() <= 2, "period {}", x.period());
    assert!(x.identity() > 0.85, "identity {}", x.identity());
    assert!(x.hor.is_none(), "plain array called HOR {:?}", x.hor);

    // HOR: monomer ~171, six monomers per unit
    let (ends, x) = near(pl.hor, 400).expect("HOR array found");
    assert!(ends, "HOR array ends {}-{} vs {:?}", x.start, x.end, pl.hor);
    assert!((x.period() as i64 - 171).abs() <= 5, "HOR monomer period {}", x.period());
    let h = x.hor.as_ref().expect("HOR detected");
    assert_eq!(h.mult, 6, "{h:?}");

    // microsatellite found with period 5
    let (_, x) = near(pl.micro, 50).expect("microsatellite found");
    assert_eq!(x.period(), 5);

    // insertion splits the 340 bp array in two
    let (ends_a, xa) = near(pl.split_a, 400).expect("left half found");
    let (ends_b, xb) = near(pl.split_b, 400).expect("right half found");
    assert!(ends_a && ends_b, "split halves {}-{}, {}-{}", xa.start, xa.end, xb.start, xb.end);
    assert!(!std::ptr::eq(xa, xb), "insertion not split");
    assert!(xa.end <= pl.split_a.2 + 400 && xb.start + 400 >= pl.split_b.1);

    // dispersed transposon copies are not arrays
    for &(s, a, b) in &pl.dispersed {
        let bad: usize = r.arrays.iter().filter(|x| x.seq == s).map(|x| overlap((x.start, x.end), (a, b))).sum();
        assert!(bad < 1_000, "array over dispersed copy {a}-{b}: {bad} bp");
    }

    // families: the two halves share one, and differ from the plain array
    assert_eq!(xa.family, xb.family);
    let plain_fam = near(pl.plain, 200).unwrap().1.family;
    assert_ne!(plain_fam, xa.family);
}

/// MS-06: the satellite engine kept edge copies whole, so an array whose
/// consensus phase started mid-unit gained up to a period of flank at
/// each end (3 × 1 kb planted at 5000-8000 was reported as 4500-8500).
/// Edge copies are now trimmed (Params::trim_ends); off, 0.1's ends return.
#[test]
fn ms06_edge_copies_trimmed() {
    let mut r = Rng(0x5eed_0006);
    let unit = r.seq(1000);
    let mut s = r.seq(5000);
    for _ in 0..3 {
        s.extend_from_slice(&unit);
    }
    s.extend(r.seq(5000));
    let seqs = vec![Sequence::from_ascii("c", &s)];
    let base = Params { short: None, diverged: None, ..Params::default() };
    let rep = find_arrays(&seqs, &base);
    let a = rep.arrays.iter().find(|a| a.consensus.len() == 1000).expect("array found");
    assert!(a.start <= 5000 && a.start + 20 >= 5000 && a.end >= 8000 && a.end <= 8020, "{}-{}", a.start, a.end);
    // the old behaviour stays available for cdet
    let old = find_arrays(&seqs, &Params { trim_ends: false, ..base });
    let b = old.arrays.iter().find(|a| a.consensus.len() == 1000).expect("array found");
    assert!(b.start <= a.start && b.end >= a.end);
}

/// M4: with `keep_copies` off each array frees its copies after its batch
/// and keeps their statistics; every table but the monomers must come out
/// byte for byte as with the copies kept.
#[test]
fn dropped_copies_report_the_same() {
    use mmsat::report::{write_arrays, write_bed, write_families};
    let (mut seqs, _) = genome();
    // plus a sequence with a 360 bp microsatellite (short detector) and six
    // 250 bp copies 20% diverged (neighbour-copy detector)
    let mut r = Rng(0x5eed_0004);
    let mut s = r.seq(20_000);
    let micro = r.seq(9);
    for _ in 0..40 {
        s.extend(r.mutate(&micro, 50));
    }
    s.extend(r.seq(20_000));
    let unit = r.seq(250);
    for _ in 0..6 {
        s.extend(r.mutate(&unit, 200));
    }
    s.extend(r.seq(20_000));
    seqs.push(Sequence::from_ascii("extra", &s));
    let kept = find_arrays(&seqs, &Params::default());
    let dropped = find_arrays(&seqs, &Params { keep_copies: false, ..Params::default() });
    let tables = |r: &mmsat::Report| {
        let (mut a, mut b, mut f) = (Vec::new(), Vec::new(), Vec::new());
        write_arrays(&mut a, r).unwrap();
        write_bed(&mut b, r).unwrap();
        write_families(&mut f, r).unwrap();
        (String::from_utf8(a).unwrap(), String::from_utf8(b).unwrap(), String::from_utf8(f).unwrap())
    };
    let (k, d) = (tables(&kept), tables(&dropped));
    assert_eq!(k.0, d.0, "arrays.tsv differs");
    assert_eq!(k.1, d.1, "tandem.bed differs");
    assert_eq!(k.2, d.2, "families.tsv differs");
    // the comparison covers every detector, and the copies really went
    for det in [mmsat::Detector::Satellite, mmsat::Detector::Short, mmsat::Detector::Diverged] {
        assert!(kept.arrays.iter().any(|a| a.detector == det), "no {det:?} array in the synthetic genome");
    }
    assert_eq!(kept.arrays.len(), dropped.arrays.len());
    for (x, y) in kept.arrays.iter().zip(&dropped.arrays) {
        assert!(y.copies.is_empty() && y.summary.is_some());
        assert_eq!(x.copies.len(), y.n_copies());
        assert!(x.summary.is_none());
    }
}

/// Copy coordinates are 32-bit: a longer sequence is refused up front
/// instead of wrapping them. (Zeroed pages are mapped lazily, so the 4 Gb
/// sequence costs nothing unless something reads it.)
#[test]
#[should_panic(expected = "handles sequences of up to")]
fn sequences_beyond_32_bit_coordinates_are_refused() {
    let huge = Sequence { name: "huge".into(), codes: vec![0u8; mmsat::engine::MAX_SEQ + 1] };
    mmsat::Engine::new(Params::default()).push(&[huge]);
}
