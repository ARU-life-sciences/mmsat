//! Superfamilies (`Analyses::superfamilies`) through the engine on planted
//! sequences: arrays of a 171 bp monomer, arrays of a four-monomer HOR unit
//! made from it (its monomers 20% from the monomer, about 35% from each
//! other, so `find` calls them at the unit, in a family of their own), and
//! an unrelated 178 bp satellite.
//! The HOR family joins the monomer's at four times its length; the
//! unrelated satellite joins nothing; the arrays and families never change.

mod common;
use common::Rng;
use mmsat::superfamilies::Multiple;
use mmsat::{Analyses, Params, Report, Sequence, SuperfamilyParams, find_arrays};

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

/// mono1-3: 60 copies each of the monomer; hor1: 12 copies of the HOR
/// unit, hor2: 10, reverse complemented; other: 30 copies of an unrelated
/// satellite. Copies have substitutions at 0.4%.
fn planted() -> Vec<Sequence> {
    let mut r = Rng(0x5f_0171);
    let base = r.seq(171);
    let hor: Vec<u8> = (0..4).map(|_| subst(&mut r, &base, 20)).collect::<Vec<_>>().concat();
    let other = r.seq(178);
    let chr = |unit: &[u8], copies: usize, rc: bool, r: &mut Rng| -> Vec<u8> {
        let mut s = r.seq(5000);
        let a = r.array(unit, copies, 4);
        s.extend(if rc { revcomp(&a) } else { a });
        s.extend(r.seq(5000));
        s
    };
    let mut seqs = Vec::new();
    for i in 1..=3 {
        seqs.push(Sequence::from_ascii(format!("mono{i}"), &chr(&base, 60, false, &mut r)));
    }
    seqs.push(Sequence::from_ascii("hor1", &chr(&hor, 12, false, &mut r)));
    seqs.push(Sequence::from_ascii("hor2", &chr(&hor, 10, true, &mut r)));
    seqs.push(Sequence::from_ascii("other", &chr(&other, 30, false, &mut r)));
    seqs
}

fn params(on: bool) -> Params {
    Params { analyses: Analyses { superfamilies: on.then(SuperfamilyParams::default), ..Analyses::default() }, ..Params::default() }
}

fn tables(r: &Report) -> [Vec<u8>; 3] {
    let (mut a, mut f, mut b) = (Vec::new(), Vec::new(), Vec::new());
    mmsat::report::write_arrays(&mut a, r).unwrap();
    mmsat::report::write_families(&mut f, r).unwrap();
    mmsat::report::write_bed(&mut b, r).unwrap();
    [a, f, b]
}

fn superfamilies_table(r: &Report) -> String {
    let mut v = Vec::new();
    mmsat::report::write_superfamilies(&mut v, r).unwrap();
    String::from_utf8(v).unwrap()
}

#[test]
fn a_hor_unit_family_joins_its_monomer_family() {
    let seqs = planted();
    let r = find_arrays(&seqs, &params(true));
    let fam = |name: &str| r.arrays.iter().find(|a| r.seq_name(a) == name).unwrap_or_else(|| panic!("no array on {name}")).family;
    let (mono, hor, other) = (fam("mono1"), fam("hor1"), fam("other"));
    assert!(["mono2", "mono3"].iter().all(|n| fam(n) == mono));
    assert_eq!(fam("hor2"), hor);
    // the HOR arrays are a family of their own, at the unit
    assert_ne!(hor, mono);
    let lh = r.families[hor].consensus.len();
    assert!((4 * 171 - 20..=4 * 171 + 20).contains(&lh), "HOR family consensus {lh} bp");
    let sf = r.superfamilies.as_ref().expect("superfamilies asked for");
    assert_eq!(sf.len(), r.families.len());
    let m = sf[mono].expect("the monomer family founds one");
    assert_eq!((m.founder, m.relation, m.identity, m.array_identity), (mono, Multiple::ONE, 1.0, None));
    let h = sf[hor].expect("the HOR family joins it");
    assert_eq!((h.founder, h.relation, h.array_identity), (mono, Multiple::Times(4), None));
    // each of its monomers 20% from the monomer
    assert!(h.identity > 0.75 && h.identity < 0.9, "{h:?}");
    assert!(sf[other].is_none(), "{:?}", sf[other]);
    // the only superfamily, founder first
    let t = superfamilies_table(&r);
    let rows: Vec<Vec<&str>> = t.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    assert!(t.starts_with(mmsat::report::SUPERFAMILIES_HEADER), "{t}");
    assert_eq!(rows.len(), 2, "{t}");
    let (fm, fh) = (format!("F{}", mono + 1), format!("F{}", hor + 1));
    assert_eq!(rows[0][..6], [&fm[..], &fm[..], "1", "+", "1.0000", "NA"]);
    assert_eq!(rows[1][..3], [&fm[..], &fh[..], "4"]);
    assert_eq!(rows[1][6..8], [lh.to_string(), r.families[mono].consensus.len().to_string()]);
    let hf = &r.families[hor];
    assert_eq!(rows[1][8..], [hf.members.len().to_string(), hf.total_bp.to_string()]);
}

#[test]
fn superfamilies_leave_arrays_and_families_alone() {
    let seqs = planted();
    let plain = find_arrays(&seqs, &params(false));
    assert!(plain.superfamilies.is_none());
    assert_eq!(superfamilies_table(&plain), format!("{}\n", mmsat::report::SUPERFAMILIES_HEADER));
    let on = find_arrays(&seqs, &params(true));
    assert_eq!(tables(&on), tables(&plain));
    // copies kept or dropped as asked, whatever the superfamilies need
    for keep_copies in [true, false] {
        let r = find_arrays(&seqs, &Params { keep_copies, ..params(true) });
        assert_eq!(tables(&r), tables(&plain), "keep_copies {keep_copies}");
        assert_eq!(r.arrays.iter().all(|a| a.copies.is_empty()), !keep_copies);
        assert_eq!(r.superfamilies, on.superfamilies);
    }
    // nor do they depend on the thread count
    for nt in [1, 3] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(nt).build().unwrap();
        let r = pool.install(|| find_arrays(&seqs, &params(true)));
        assert_eq!(r.superfamilies, on.superfamilies, "{nt} threads");
    }
}
