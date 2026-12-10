//! The library's entry points: `find_file` on a file gives what
//! `find_arrays` gives on the same sequences, and the `Report` helpers
//! agree with the arrays they describe.

mod common;
use common::{fasta, records};
use mmsat::{Detector, Params, ReadOptions, Sequence, find_arrays, find_file, find_file_with};
use std::path::PathBuf;

fn dir() -> PathBuf {
    let d = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("api");
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn arrays_tsv(r: &mmsat::Report) -> String {
    let mut v = Vec::new();
    mmsat::report::write_arrays(&mut v, r).unwrap();
    String::from_utf8(v).unwrap()
}

#[test]
fn find_file_matches_find_arrays() {
    let path = dir().join("api.fa");
    std::fs::write(&path, fasta(60, "\n")).unwrap();
    let seqs: Vec<Sequence> = records().iter().map(|(n, s)| Sequence::from_ascii(*n, s)).collect();
    let p = Params::default();
    let want = arrays_tsv(&find_arrays(&seqs, &p));
    let got = find_file(&path, &p).unwrap();
    assert_eq!(arrays_tsv(&got), want);
    // a batch per sequence: same arrays
    let small = find_file_with(&path, &p, &ReadOptions { batch_bp: 1, threads: 1 }).unwrap();
    assert_eq!(arrays_tsv(&small), want);
    assert_eq!(got.seqs.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(), ["chr1", "empty", "chr2"]);
}

#[test]
fn report_helpers_agree_with_the_arrays() {
    let seqs: Vec<Sequence> = records().iter().map(|(n, s)| Sequence::from_ascii(*n, s)).collect();
    let r = find_arrays(&seqs, &Params::default());
    let s = r.summary();
    assert_eq!(s.arrays, r.arrays.len());
    assert_eq!(s.satellite + s.short + s.diverged, s.arrays);
    for d in [Detector::Satellite, Detector::Short, Detector::Diverged] {
        assert!(r.arrays_by(d).all(|a| a.detector == d));
    }
    assert_eq!(r.arrays_by(Detector::Short).count(), s.short);
    assert!(s.satellite > 0 && s.short > 0, "{s:?}");
    assert_eq!(s.bp, seqs.iter().map(|x| x.len()).sum::<usize>());
    // bases covered, counted base by base
    let mut covered = 0;
    for (i, q) in seqs.iter().enumerate() {
        let mut inside = vec![false; q.len()];
        for a in r.arrays.iter().filter(|a| a.seq == i) {
            inside[a.start..a.end].iter_mut().for_each(|x| *x = true);
        }
        covered += inside.iter().filter(|&&x| x).count();
    }
    assert_eq!(s.covered_bp, covered);
    assert!(s.covered_bp <= s.array_bp);
    assert_eq!(r.arrays_on("chr1").count() + r.arrays_on("chr2").count(), r.arrays.len());
    assert_eq!(r.arrays_on("empty").count(), 0);
    assert_eq!(r.arrays_on("no such sequence").count(), 0);
    for a in &r.arrays {
        assert!(r.family_of(a).members.iter().any(|&m| r.arrays[m].start == a.start && r.arrays[m].seq == a.seq));
        assert_eq!(a.consensus_seq().len(), a.consensus.len());
        assert!(a.consensus_family_seq().bytes().all(|b| b"ACGTN".contains(&b)));
        assert!(["chr1", "chr2"].contains(&r.seq_name(a)));
    }
    assert_eq!(r.families[0].consensus_seq().len(), r.families[0].consensus.len());
}

#[test]
fn satellites_only_has_no_other_detectors() {
    let seqs: Vec<Sequence> = records().iter().map(|(n, s)| Sequence::from_ascii(*n, s)).collect();
    let r = find_arrays(&seqs, &Params::satellites_only());
    assert!(!r.arrays.is_empty() && r.arrays.iter().all(|a| a.detector == Detector::Satellite));
}

#[test]
fn a_missing_file_is_an_error_naming_it() {
    let e = find_file("/nonexistent/x.fa", &Params::default()).unwrap_err();
    assert!(e.to_string().contains("/nonexistent/x.fa"), "{e}");
}
