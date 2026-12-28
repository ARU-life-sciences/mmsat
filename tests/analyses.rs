//! The analyses run once families are known (`Params::analyses`), through
//! the engine on planted sequences: a four-monomer HOR array, its inversion
//! on another sequence, a parallel copy on a third, and an unrelated
//! satellite. The analyses never change the arrays or families.

mod common;
use common::Rng;
use mmsat::{Analyses, HorPairParams, Params, Report, Sequence, Template, TemplateParams, find_arrays};

const UNIT: usize = 171;
const MULT: usize = 4;

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

/// `s` with substitutions at `pct`% of positions.
fn subst(r: &mut Rng, s: &[u8], pct: u64) -> Vec<u8> {
    s.iter()
        .map(|&b| {
            if r.next() % 100 < pct {
                let o: Vec<u8> = b"ACGT".iter().copied().filter(|&x| x != b).collect();
                o[(r.next() % 3) as usize]
            } else {
                b
            }
        })
        .collect()
}

struct Planted {
    seqs: Vec<Sequence>,
    /// the monomer the HOR units come from, and the unrelated satellite's
    base: Vec<u8>,
    other: Vec<u8>,
}

/// chr1: 12 copies of a 4-monomer HOR; chr2: 8 copies, reverse
/// complemented; chr3: 6 copies; chr4: an unrelated 178 bp satellite. Each
/// HOR copy has substitutions at `per_mille`/1000.
fn planted(per_mille: u64) -> Planted {
    let mut r = Rng(0x40e_0171);
    let base = r.seq(UNIT);
    let units: Vec<Vec<u8>> = (0..MULT).map(|_| subst(&mut r, &base, 15)).collect();
    let hor: Vec<u8> = units.concat();
    let chr = |copies: usize, rc: bool, r: &mut Rng| -> Vec<u8> {
        let mut s = r.seq(5000);
        let a = r.array(&hor, copies, per_mille);
        s.extend(if rc { revcomp(&a) } else { a });
        s.extend(r.seq(5000));
        s
    };
    let c1 = chr(12, false, &mut r);
    let c2 = chr(8, true, &mut r);
    let c3 = chr(6, false, &mut r);
    let other = r.seq(178);
    let mut c4 = r.seq(5000);
    c4.extend(r.array(&other, 30, 30));
    c4.extend(r.seq(5000));
    let seqs = [("chr1", c1), ("chr2", c2), ("chr3", c3), ("chr4", c4)]
        .into_iter()
        .map(|(n, s)| Sequence::from_ascii(n, &s))
        .collect();
    Planted { seqs, base, other }
}

fn analyses(p: &Planted) -> Analyses {
    let mut other = p.other[60..].to_vec();
    other.extend_from_slice(&p.other[..60]);
    Analyses {
        family_divergence: true,
        templates: Some(TemplateParams {
            templates: vec![Template::from_ascii("alpha_like", &p.base), Template::from_ascii("other", &revcomp(&other))],
            ..TemplateParams::default()
        }),
        // runs from 3 pairs: the planted arrays are short
        hor_pairs: Some(HorPairParams { min_run: 3, ..HorPairParams::default() }),
        superfamilies: None,
    }
}

fn tables(r: &Report) -> [Vec<u8>; 3] {
    let (mut a, mut f, mut b) = (Vec::new(), Vec::new(), Vec::new());
    mmsat::report::write_arrays(&mut a, r).unwrap();
    mmsat::report::write_families(&mut f, r).unwrap();
    mmsat::report::write_bed(&mut b, r).unwrap();
    [a, f, b]
}

#[test]
fn analyses_leave_arrays_and_families_alone() {
    let p = planted(4);
    let plain = find_arrays(&p.seqs, &Params::default());
    assert!(plain.divergence.is_none() && plain.templates.is_none() && plain.hor_pairs.is_none());
    for keep_copies in [true, false] {
        let r = find_arrays(&p.seqs, &Params { analyses: analyses(&p), keep_copies, ..Params::default() });
        assert_eq!(tables(&r), tables(&plain), "keep_copies {keep_copies}");
        // copies dropped as asked, the analyses done all the same
        assert_eq!(r.arrays.iter().all(|a| a.copies.is_empty()), !keep_copies);
        let d = r.divergence.as_ref().unwrap();
        assert_eq!(d.len(), r.arrays.len());
        assert!(d.iter().all(|x| x.costs.is_empty() != keep_copies));
    }
}

#[test]
fn planted_hor_pairs_templates_and_divergence() {
    let p = planted(4);
    let r = find_arrays(&p.seqs, &Params { analyses: analyses(&p), ..Params::default() });
    let on = |name: &str| r.arrays.iter().position(|a| r.seq_name(a) == name).unwrap_or_else(|| panic!("no array on {name}"));
    let (a1, a2, a3, a4) = (on("chr1"), on("chr2"), on("chr3"), on("chr4"));
    // one family for the HOR arrays, chr2's on the other strand
    let fam = r.arrays[a1].family;
    assert!([a2, a3].iter().all(|&i| r.arrays[i].family == fam));
    assert_ne!(r.arrays[a4].family, fam);
    assert_ne!(r.arrays[a1].strand, r.arrays[a2].strand);
    // names: the HOR family after its source monomer, chr4's after its
    // rotated reverse complement
    let t1 = r.template_of(&r.arrays[a1]).unwrap();
    assert_eq!(t1.name, "alpha_like");
    assert!(t1.identity > 0.9, "{t1:?}");
    let t4 = r.template_of(&r.arrays[a4]).unwrap();
    assert_eq!(t4.name, "other");
    assert!(t4.identity > 0.97, "{t4:?}");
    // the HOR arrays' copies are as alike to the family consensus as to
    // their own (all three consensuses come from the same units)
    let d = r.divergence.as_ref().unwrap();
    for &i in &[a1, a2, a3] {
        let a = &r.arrays[i];
        assert!(d[i].consensus_identity > 0.95, "{:?}", d[i]);
        assert!((d[i].identity - a.identity()).abs() < 0.03, "{:?} vs {}", d[i], a.identity());
        assert_eq!(d[i].identities(a).count(), a.copies.len());
    }
    let hp = r.hor_pairs.as_ref().unwrap();
    assert!(hp.iter().all(|x| x.family == fam && x.divergence() <= 0.03 && x.monomers >= 3));
    assert!(hp.iter().all(|x| x.a.array != a4 && x.b.array != a4));
    let hor_bp = MULT * UNIT;
    for x in hp.iter() {
        // within an array, and between same-strand arrays, monomers pair
        // with the same unit: the blocks lie a whole number of HORs apart
        // on the planted grid
        if x.a.array == x.b.array {
            assert!(!x.inverted && (x.b.start - x.a.start) % hor_bp == 0, "{x:?}");
        }
        // inverted runs only between the two strands
        assert_eq!(x.inverted, x.a.strand != x.b.strand, "{x:?}");
    }
    let between = |i: usize, j: usize, inv: bool| hp.iter().filter(|x| x.a.array == i && x.b.array == j && x.inverted == inv).count();
    assert!(between(a1, a1, false) >= 10);
    assert!(between(a1, a2, true) >= 5, "chr1 against the inverted chr2");
    assert!(between(a1, a3, false) >= 5, "chr1 against chr3");
    assert!(between(a2, a3, true) >= 3, "chr2 against chr3");
    // the longest within chr1 spans all but one HOR
    let longest = hp.iter().filter(|x| x.a.array == a1 && x.b.array == a1).map(|x| x.monomers).max().unwrap();
    assert!(longest >= 11 * MULT - 2, "{longest}");
}

#[test]
fn identical_copies_give_one_run_per_hor_offset() {
    // without variants every monomer pairs with each one a whole number of
    // HORs away: in chr1, one run per offset, all of its whole monomers
    let p = planted(0);
    let r = find_arrays(&p.seqs, &Params { analyses: analyses(&p), ..Params::default() });
    let a1 = r.arrays.iter().position(|a| r.seq_name(a) == "chr1").unwrap();
    let hp = r.hor_pairs.as_ref().unwrap();
    let mut within: Vec<(usize, usize)> = hp
        .iter()
        .filter(|x| x.a.array == a1 && x.b.array == a1)
        .map(|x| ((x.b.start - x.a.start) / UNIT, x.monomers))
        .collect();
    within.sort_unstable();
    assert!(hp.iter().all(|x| x.mismatches == 0));
    let whole = within[0].1 + within[0].0;
    let want: Vec<(usize, usize)> = (1..).map(|k| k * MULT).take_while(|&d| whole >= d + 3).map(|d| (d, whole - d)).collect();
    assert_eq!(within, want);
    assert!(whole >= 12 * MULT - 2, "{whole} whole monomers");
    // the summary: one group per run here, within chr1 at shifts of whole
    // HORs; between arrays every group pairs a strand with the other
    // strand only when inverted, and holds runs at one alignment
    let sum = hp.summary();
    let mut got: Vec<(usize, usize)> =
        sum.iter().filter(|x| x.a.array == a1 && x.b.array == a1).map(|x| (x.shift as usize, x.monomers)).collect();
    got.sort_unstable();
    assert_eq!(got, want);
    assert!(sum.iter().all(|x| x.inverted == (x.a.strand != x.b.strand) && x.runs >= 1 && x.longest <= x.monomers));
    assert_eq!(sum.iter().map(|x| x.runs).sum::<usize>(), hp.len());
    assert_eq!(sum.iter().map(|x| x.monomers).sum::<usize>(), hp.iter().map(|x| x.monomers).sum::<usize>());
    // chr1 (+) against the reverse-complemented chr2: inverted only, and
    // with identical copies every between-array group is a whole number of
    // HORs out of phase
    let a2 = r.arrays.iter().position(|a| r.seq_name(a) == "chr2").unwrap();
    let inv: Vec<&mmsat::HorPairSummary> = sum.iter().filter(|x| x.a.array == a1 && x.b.array == a2).collect();
    assert!(!inv.is_empty() && inv.iter().all(|x| x.inverted));
    let phases: std::collections::HashSet<i64> = inv.iter().map(|x| x.shift.rem_euclid(MULT as i64)).collect();
    assert_eq!(phases.len(), 1, "{phases:?}");
}
