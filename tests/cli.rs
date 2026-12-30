//! The `mmsat find` command on small inputs: every way of reading the same
//! sequences (wrapped, CRLF, one line, FASTQ, stdin, batch sizes) must give
//! the same tables, and `--monomers` one row per copy.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

mod common;
use common::{Rng, fasta, records};

fn fastq() -> Vec<u8> {
    let mut out = Vec::new();
    for (name, s) in records() {
        out.extend(format!("@{name}\n").bytes());
        out.extend_from_slice(&s);
        out.extend(b"\n+\n");
        out.extend(std::iter::repeat_n(b'I', s.len()));
        out.push(b'\n');
    }
    out
}

/// A table without its provenance line (`#mm {json}`, which names the command line and so
/// differs between runs).
fn body(text: String) -> String {
    match text.strip_prefix("#mm ") {
        Some(rest) => rest.split_once('\n').map_or(String::new(), |(_, b)| b.to_string()),
        None => text,
    }
}

/// PREFIX + suffix, read, without its provenance line.
fn read_table(prefix: &Path, suffix: &str) -> String {
    let mut p = prefix.as_os_str().to_owned();
    p.push(suffix);
    body(std::fs::read_to_string(p).unwrap())
}

fn dir() -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cli");
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Runs `mmsat find` with `stdin` (if any) piped in; the three tables.
fn find(input: &str, out: &Path, extra: &[&str], stdin: Option<&[u8]>) -> [String; 3] {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmsat"));
    c.args(["find", input, "-o"]).arg(out).args(["-j", "2"]).args(extra);
    c.stdin(if stdin.is_some() { Stdio::piped() } else { Stdio::null() }).stderr(Stdio::piped());
    let mut ch = c.spawn().unwrap();
    if let Some(data) = stdin {
        use std::io::Write;
        ch.stdin.take().unwrap().write_all(data).unwrap();
    }
    let o = ch.wait_with_output().unwrap();
    assert!(o.status.success(), "mmsat find {input} failed: {}", String::from_utf8_lossy(&o.stderr));
    [read_table(out, ".arrays.tsv"), read_table(out, ".tandem.bed"), read_table(out, ".families.tsv")]
}

#[test]
fn every_input_route_gives_the_same_tables() {
    let d = dir();
    let inputs: [(&str, Vec<u8>); 4] =
        [("wrapped.fa", fasta(60, "\n")), ("crlf.fa", fasta(70, "\r\n")), ("oneline.fa", fasta(usize::MAX, "\n")), ("reads.fq", fastq())];
    for (name, data) in &inputs {
        std::fs::write(d.join(name), data).unwrap();
    }
    let path = |n: &str| d.join(n).to_str().unwrap().to_owned();
    let base = find(&path("wrapped.fa"), &d.join("wrapped"), &[], None);
    let arrays: Vec<&str> = base[0].lines().skip(1).collect();
    // the satellite engine and the short detector both report something
    assert!(arrays.iter().any(|l| l.ends_with("\tsatellite")), "{}", base[0]);
    assert!(arrays.iter().any(|l| l.ends_with("\tshort")), "{}", base[0]);
    assert!(arrays.iter().any(|l| l.starts_with("chr2\t")), "{}", base[0]);
    for (name, _) in &inputs[1..] {
        assert_eq!(find(&path(name), &d.join(format!("{name}.out")), &[], None), base, "{name}");
    }
    let stdin = std::fs::read(d.join("wrapped.fa")).unwrap();
    assert_eq!(find("-", &d.join("stdin"), &[], Some(&stdin)), base, "stdin");
    // a batch per sequence, and copies kept for --monomers: same tables
    assert_eq!(find(&path("wrapped.fa"), &d.join("small"), &["--batch-mb", "0", "--monomers"], None), base, "batches");
    // batches worked on together: same tables
    for n in ["2", "3"] {
        assert_eq!(find(&path("wrapped.fa"), &d.join("flight"), &["--batch-mb", "0", "--in-flight", n], None), base, "{n} in flight");
    }
}

#[test]
fn monomers_have_one_row_per_copy() {
    let d = dir();
    std::fs::write(d.join("m.fa"), fasta(60, "\n")).unwrap();
    let t = find(d.join("m.fa").to_str().unwrap(), &d.join("m"), &["--monomers"], None);
    let copies: usize = t[0].lines().skip(1).map(|l| l.split('\t').nth(9).unwrap().parse::<usize>().unwrap()).sum();
    let rows = read_table(&d.join("m"), ".monomers.tsv").lines().skip(1).count();
    assert!(copies > 0);
    assert_eq!(rows, copies);
}

#[test]
fn missing_input_is_an_error() {
    let d = dir();
    let o = Command::new(env!("CARGO_BIN_EXE_mmsat"))
        .args(["find", "/nonexistent/x.fa", "-o"])
        .arg(d.join("none"))
        .output()
        .unwrap();
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("/nonexistent/x.fa"));
}

/// A record longer than mmft's 4 MiB pieces, with arrays across the first
/// piece boundary and near the end: FASTA read in pieces (mapped and from
/// stdin) must match FASTQ, which is read a whole record at a time.
#[test]
fn records_longer_than_a_piece() {
    let d = dir();
    let mut r = Rng(0x9_000_000);
    let mut s = r.seq(4_100_000);
    let mono = r.seq(171);
    s.extend(r.array(&mono, 600, 40)); // ~103 kb across base ~4.12 Mb (raw byte 4 MiB)
    s.extend(r.seq(4_000_000));
    s.extend(r.array(b"AATGG", 200, 20));
    s.extend(r.seq(50_000));
    let tail = r.seq(20_000);
    let recs = [("big", s), ("small", tail)];
    let (mut fa, mut fq) = (Vec::new(), Vec::new());
    for (name, s) in &recs {
        fa.extend(format!(">{name}\n").bytes());
        for line in s.chunks(60) {
            fa.extend_from_slice(line);
            fa.push(b'\n');
        }
        fq.extend(format!("@{name}\n").bytes());
        fq.extend_from_slice(s);
        fq.extend(b"\n+\n");
        fq.extend(std::iter::repeat_n(b'I', s.len()));
        fq.push(b'\n');
    }
    std::fs::write(d.join("big.fa"), &fa).unwrap();
    std::fs::write(d.join("big.fq"), &fq).unwrap();
    let whole = find(d.join("big.fq").to_str().unwrap(), &d.join("bigq"), &[], None);
    let arrays: Vec<&str> = whole[0].lines().skip(1).collect();
    let near = |at: usize, period: &str| {
        arrays.iter().any(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            f[0] == "big" && f[1].parse::<usize>().unwrap().abs_diff(at) < 2_000 && f[7] == period
        })
    };
    assert!(near(4_100_000, "171") && near(8_202_600, "5"), "{}", whole[0]);
    assert_eq!(find(d.join("big.fa").to_str().unwrap(), &d.join("bigf"), &[], None), whole, "mapped pieces");
    assert_eq!(find("-", &d.join("bigs"), &[], Some(&fa)), whole, "streamed pieces");
}

/// The value of a numeric JSON key (the first `"key":` followed by a digit).
fn json_num(json: &str, key: &str) -> usize {
    let pat = format!("\"{key}\":");
    json.match_indices(&pat)
        .find_map(|(i, _)| {
            let rest = &json[i + pat.len()..];
            let n: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            n.parse().ok()
        })
        .unwrap_or_else(|| panic!("no number for {key} in {json}"))
}

#[test]
fn json_summary_matches_the_tables() {
    let d = dir();
    std::fs::write(d.join("j.fa"), fasta(60, "\n")).unwrap();
    let out = d.join("j \"quoted\"");
    let o = Command::new(env!("CARGO_BIN_EXE_mmsat"))
        .args(["find", d.join("j.fa").to_str().unwrap(), "-j", "2", "--json", "--monomers", "-o"])
        .arg(&out)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let json = String::from_utf8(o.stdout).unwrap();
    // one object on one line, and nothing else on stdout
    assert!(json.starts_with('{') && json.ends_with("}\n") && json.lines().count() == 1, "{json}");
    // the output path's quotes are escaped
    assert!(json.contains("j \\\"quoted\\\".arrays.tsv"), "{json}");
    let read = |suf: &str| read_table(&out, suf);
    let arrays = read(".arrays.tsv");
    let rows: Vec<Vec<&str>> = arrays.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    let count = |det: &str| rows.iter().filter(|r| r[18] == det).count();
    assert_eq!(json_num(&json, "arrays"), rows.len());
    assert_eq!(json_num(&json, "satellite"), count("satellite"));
    assert_eq!(json_num(&json, "short"), count("short"));
    assert_eq!(json_num(&json, "diverged"), count("diverged"));
    assert_eq!(json_num(&json, "array_bp"), rows.iter().map(|r| r[3].parse::<usize>().unwrap()).sum::<usize>());
    assert!(json_num(&json, "covered_bp") <= json_num(&json, "array_bp"));
    assert_eq!(json_num(&json, "with_hor"), rows.iter().filter(|r| r[12] != "0").count());
    assert_eq!(json_num(&json, "families"), read(".families.tsv").lines().count() - 1);
    assert_eq!(json_num(&json, "sequences"), 3);
    assert_eq!(json_num(&json, "bp"), records().iter().map(|r| r.1.len()).sum::<usize>());
    assert!(json.contains("\"satellites_only\":false") && json.contains(".monomers.tsv\""), "{json}");
}

#[test]
fn satellites_only_runs_the_satellite_engine_alone() {
    let d = dir();
    std::fs::write(d.join("s.fa"), fasta(60, "\n")).unwrap();
    let t = find(d.join("s.fa").to_str().unwrap(), &d.join("s"), &["--satellites-only"], None);
    let rows: Vec<&str> = t[0].lines().skip(1).collect();
    assert!(!rows.is_empty() && rows.iter().all(|l| l.ends_with("\tsatellite")), "{}", t[0]);
}

/// `mmsat find` with `extra`, `--json` and `-j 2`: (exit code, stdout, stderr).
fn run(input: &str, out: &Path, extra: &[&str]) -> (Option<i32>, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mmsat"))
        .args(["find", input, "--json", "-j", "2", "-o"])
        .arg(out)
        .args(extra)
        .output()
        .unwrap();
    (o.status.code(), String::from_utf8(o.stdout).unwrap(), String::from_utf8(o.stderr).unwrap())
}

#[test]
fn analyses_write_their_tables_and_leave_the_rest() {
    let d = dir();
    let input = d.join("an.fa");
    std::fs::write(&input, fasta(60, "\n")).unwrap();
    // the 178 bp satellite of `records`, rotated and reverse complemented
    let mut r = Rng(0xc11);
    r.seq(10_000);
    let mono = r.seq(178);
    let mut t: Vec<u8> = mono[40..].iter().chain(&mono[..40]).rev().copied().collect();
    for c in t.iter_mut() {
        *c = match *c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        };
    }
    let tmpl = d.join("an_templates.fa");
    std::fs::write(&tmpl, [b">sat178 from the test\n".as_slice(), &t, b"\n>unrelated\nACGTTGCAACGT\n"].concat()).unwrap();
    let path = |x: &Path| x.to_str().unwrap().to_owned();
    let (code, plain_json, _) = run(&path(&input), &d.join("an_plain"), &[]);
    assert_eq!(code, Some(0));
    for key in ["divergence", "templates", "hor_pairs", "named_families", "hor_pair_runs"] {
        assert!(!plain_json.contains(&format!("\"{key}\"")), "{key} in {plain_json}");
    }
    let out = d.join("an_all");
    let args = ["--family-divergence", "--templates", &path(&tmpl), "--hor-pairs", "--monomers"];
    let (code, json, err) = run(&path(&input), &out, &args);
    assert_eq!(code, Some(0), "{err}");
    let read = |p: &Path, suf: &str| read_table(p, suf);
    let plain = d.join("an_plain");
    for suf in [".arrays.tsv", ".families.tsv", ".tandem.bed"] {
        assert_eq!(read(&out, suf), read(&plain, suf), "{suf}");
    }
    // the JSON line gains the analyses' keys, and nothing else changes
    let strip = |j: &str, p: &Path| {
        let s = j.replace(&path(p), "PREFIX");
        let cut = s.find(",\"seconds\":").unwrap();
        s[..cut].to_string()
    };
    let (a, b) = (strip(&json, &out), strip(&plain_json, &plain));
    let removed = a
        .replace(",\"divergence\":\"PREFIX.divergence.tsv\",\"templates\":\"PREFIX.templates.tsv\",\"hor_pairs\":\"PREFIX.hor_pairs.tsv\",\"hor_summary\":\"PREFIX.hor_summary.tsv\"", "")
        .replace(&format!(",\"named_families\":{}", json_num(&json, "named_families")), "")
        .replace(&format!(",\"hor_pair_runs\":{}", json_num(&json, "hor_pair_runs")), "")
        .replace("\"monomers\":\"PREFIX.monomers.tsv\"", "\"monomers\":null");
    assert_eq!(removed, b);
    // templates: the 178 bp family, named, an exact match (on whichever
    // strand its canonical consensus reads the template)
    let templates = read(&out, ".templates.tsv");
    let rows: Vec<Vec<&str>> = templates.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), json_num(&json, "named_families"));
    assert!(rows.iter().any(|r| r[1] == "sat178" && r[2] == "1.0000" && r[3] == "0" && r[6] == "178"), "{templates}");
    assert!(rows.iter().all(|r| r[1] != "unrelated"));
    // divergence: one row per array; monomers: a family_identity column
    let arrays = read(&out, ".arrays.tsv");
    assert_eq!(read(&out, ".divergence.tsv").lines().count(), arrays.lines().count());
    let monomers = read(&out, ".monomers.tsv");
    assert!(monomers.starts_with("#seq\tstart\tend\tarray\tidentity\tfamily_identity\n"));
    assert!(monomers.lines().skip(1).all(|l| l.split('\t').count() == 6 && !l.ends_with("NA")));
    // HOR pairs: as many rows as the JSON says (the test data has no HOR)
    assert_eq!(read(&out, ".hor_pairs.tsv").lines().count() - 1, json_num(&json, "hor_pair_runs"));
    assert!(read(&out, ".hor_summary.tsv").starts_with(mmsat::report::HOR_SUMMARY_HEADER));
}

#[test]
fn analyses_reject_bad_arguments() {
    let d = dir();
    let input = d.join("bad.fa");
    std::fs::write(&input, fasta(60, "\n")).unwrap();
    let inp = input.to_str().unwrap();
    for bad in [
        &["--hor-pairs", "--hor-pairs-div", "1"][..],
        &["--hor-pairs", "--hor-pairs-div", "-0.1"],
        &["--hor-pairs", "--hor-pairs-min", "0"],
        &["--template-identity", "0"],
        &["--template-identity", "1.5"],
    ] {
        let (code, out, _) = run(inp, &d.join("bad"), bad);
        assert_eq!(code, Some(2), "{bad:?}");
        assert!(out.is_empty());
    }
    // a templates file that cannot be read, or holds nothing: an error
    // before the genome is read
    let (code, _, err) = run(inp, &d.join("bad"), &["--templates", "/nonexistent/t.fa"]);
    assert_eq!(code, Some(1));
    assert!(err.contains("/nonexistent/t.fa"), "{err}");
    let empty = d.join("empty_templates.fa");
    std::fs::write(&empty, b">nothing\n\n").unwrap();
    let (code, _, err) = run(inp, &d.join("bad"), &["--templates", empty.to_str().unwrap()]);
    assert_eq!(code, Some(1));
    assert!(err.contains("no template sequences"), "{err}");
}

/// Every table starts with mm-io's provenance line (`#mm {json}`) unless `--no-provenance` or
/// `MM_NO_PROVENANCE=1` is given, and is otherwise unchanged; the `--json` line never has one;
/// stderr is mm-io's run log (`-q` silent on success, `--log FILE` everything).
#[test]
fn tables_carry_a_provenance_line_and_stderr_is_the_run_log() {
    let d = dir();
    let input = d.join("p.fa");
    std::fs::write(&input, fasta(60, "\n")).unwrap();
    let inp = input.to_str().unwrap();
    let raw = |prefix: &str, suf: &str| std::fs::read_to_string(d.join(format!("{prefix}{suf}"))).unwrap();
    let suffixes = [".tandem.bed", ".arrays.tsv", ".families.tsv", ".monomers.tsv"];
    let (code, json, err) = run(inp, &d.join("p_on"), &["--monomers"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(json.starts_with('{') && json.lines().count() == 1, "{json}");
    for suf in suffixes {
        let t = raw("p_on", suf);
        let first = t.lines().next().unwrap();
        assert!(first.starts_with("#mm {\"tool\":\"mmsat\",\"version\":\""), "{suf}: {first}");
        assert!(first.contains("\"cmd\":[\"find\",") && first.contains(inp) && first.contains("\"fp\":\"xxh3:"), "{first}");
        assert!(t.lines().nth(1).unwrap().starts_with('#'), "{suf}: no header after the provenance line");
    }
    let (code, _, _) = run(inp, &d.join("p_off"), &["--monomers", "--no-provenance"]);
    assert_eq!(code, Some(0));
    let o = Command::new(env!("CARGO_BIN_EXE_mmsat"))
        .args(["find", inp, "-j", "2", "--monomers", "-o"])
        .arg(d.join("p_env"))
        .env("MM_NO_PROVENANCE", "1")
        .output()
        .unwrap();
    assert!(o.status.success());
    for suf in suffixes {
        let off = raw("p_off", suf);
        assert!(!off.starts_with("#mm"), "{suf}");
        assert_eq!(off, body(raw("p_on", suf)), "{suf}");
        assert_eq!(raw("p_env", suf), off, "{suf} under MM_NO_PROVENANCE");
    }
    // the run log: a start line, steps and a summary
    assert!(err.starts_with("mmsat ") && err.contains(" find · started ") && err.contains("\nmmsat done in "), "{err}");
    assert!(err.contains(" arrays ("), "the counts of 0.3's summary line: {err}");
    let (code, _, err) = run(inp, &d.join("p_q"), &["-q"]);
    assert_eq!(code, Some(0));
    assert!(err.is_empty(), "{err}");
    let log = d.join("p.log");
    let (code, _, err) = run(inp, &d.join("p_log"), &["-q", "--log", log.to_str().unwrap()]);
    assert_eq!(code, Some(0));
    assert!(err.is_empty(), "{err}");
    let text = std::fs::read_to_string(&log).unwrap();
    assert!(text.starts_with("#mm {\"tool\":\"mmsat\""), "{text}");
    // timing lines (MMSAT_TIMING's) are debug lines, which the run log file always has
    assert!(text.contains("short_timing\t") && text.contains("mmsat done in "), "{text}");
}

/// `--mask-min N` writes PREFIX.mask.bed: the BED's arrays of at least N bp, merged where they
/// overlap or abut (what `awk '$3-$2>=N' tandem.bed | bedtools merge` gives), and changes no
/// other table.
#[test]
fn mask_min_writes_the_long_arrays_merged() {
    let d = dir();
    let input = d.join("mk.fa");
    std::fs::write(&input, fasta(60, "\n")).unwrap();
    let inp = input.to_str().unwrap();
    let plain = find(inp, &d.join("mk_plain"), &[], None);
    for n in ["1", "200", "5000"] {
        let out = d.join(format!("mk{n}"));
        let (code, json, err) = run(inp, &out, &["--mask-min", n]);
        assert_eq!(code, Some(0), "{err}");
        assert_eq!(find(inp, &out, &["--mask-min", n], None), plain, "other tables");
        let min: usize = n.parse().unwrap();
        // the BED, filtered and merged here
        let mut iv: Vec<(String, usize, usize)> = read_table(&out, ".tandem.bed")
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[0].to_string(), f[1].parse().unwrap(), f[2].parse().unwrap())
            })
            .filter(|x| x.2 - x.1 >= min)
            .collect();
        iv.sort_by_key(|x| x.1);
        let mut want = String::from("#seq\tstart\tend\n");
        let mut merged: Vec<(String, usize, usize)> = Vec::new();
        let order: Vec<String> = records().iter().map(|r| r.0.to_string()).collect();
        for name in &order {
            for x in iv.iter().filter(|x| &x.0 == name) {
                match merged.last_mut() {
                    Some(l) if &l.0 == name && x.1 <= l.2 => l.2 = l.2.max(x.2),
                    _ => merged.push(x.clone()),
                }
            }
        }
        for (s, b, e) in &merged {
            want += &format!("{s}\t{b}\t{e}\n");
        }
        let got = read_table(&out, ".mask.bed");
        assert_eq!(got, want, "--mask-min {n}");
        assert!(json.contains(".mask.bed\"") && json_num(&json, "mask_bp") == merged.iter().map(|x| x.2 - x.1).sum::<usize>());
        if n == "1" {
            assert!(merged.len() > 1, "the test data has arrays");
        }
    }
    let (code, _, _) = run(inp, &d.join("mk0"), &["--mask-min", "0"]);
    assert_eq!(code, Some(2));
}

/// `--trf` writes PREFIX.dat in TRF's .dat layout, which a reader keyed on `Sequence:` lines and
/// lines of 15 space-separated fields (as TRF .dat converters are) takes as it takes TRF's: one
/// line per array, 1-based inclusive coordinates, every sequence listed; no other table changes.
#[test]
fn trf_writes_the_dat_layout_one_line_per_array() {
    let d = dir();
    let input = d.join("trf.fa");
    std::fs::write(&input, fasta(60, "\n")).unwrap();
    let inp = input.to_str().unwrap();
    let out = d.join("trf");
    let (code, json, err) = run(inp, &out, &["--trf"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(json.contains("\"trf\":") && json.contains(".dat\""), "{json}");
    assert_eq!(find(inp, &out, &["--trf"], None), find(inp, &d.join("trf_plain"), &[], None), "other tables");
    let dat = read_table(&out, ".dat");
    assert!(dat.starts_with("Tandem repeats found by mmsat"), "{dat}");
    // a .dat reader
    let (mut seqs, mut rows) = (Vec::new(), Vec::new());
    for l in dat.lines() {
        if let Some(name) = l.strip_prefix("Sequence: ") {
            seqs.push(name.to_string());
        } else {
            let f: Vec<&str> = l.split(' ').collect();
            if f.len() == 15 && f[0].bytes().all(|b| b.is_ascii_digit()) {
                rows.push((seqs.last().unwrap().clone(), f.iter().map(|x| x.to_string()).collect::<Vec<_>>()));
            }
        }
    }
    let names: Vec<String> = records().iter().map(|r| r.0.to_string()).collect();
    assert_eq!(seqs, names, "every sequence, in input order");
    let arrays = read_table(&out, ".arrays.tsv");
    let arr: Vec<Vec<&str>> = arrays.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), arr.len());
    let genome: std::collections::HashMap<&str, Vec<u8>> = records().into_iter().collect();
    for ((seq, f), a) in rows.iter().zip(&arr) {
        let (start, end): (usize, usize) = (a[1].parse().unwrap(), a[2].parse().unwrap());
        assert_eq!((seq.as_str(), f[0].parse::<usize>().unwrap(), f[1].parse::<usize>().unwrap()), (a[0], start + 1, end));
        assert_eq!(f[4], a[8], "consensus size");
        // the consensus: the arrays table's (which reads on the family's strand), from another
        // position
        let c = f[13].as_bytes();
        let rc: Vec<u8> = a[17]
            .bytes()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => x,
            })
            .collect();
        let rotation_of = |c0: &[u8]| c.len() == c0.len() && (0..c.len()).any(|r| c[r..].iter().chain(&c[..r]).eq(c0));
        assert!(rotation_of(a[17].as_bytes()) || rotation_of(&rc), "{} {}", f[13], a[17]);
        assert_eq!(f[14].as_bytes(), &genome[seq.as_str()][start..end]);
        let pct: Vec<u32> = [5, 6, 8, 9, 10, 11].iter().map(|&i| f[i].parse().unwrap()).collect();
        assert!(pct.iter().all(|&p| p <= 100) && pct[2..].iter().sum::<u32>() <= 100);
        let e: f64 = f[12].parse().unwrap();
        assert!((0.0..=2.0).contains(&e) && !f[12].starts_with('-'));
        let _: f32 = f[3].parse().unwrap();
        let _: i64 = f[7].parse().unwrap();
    }
}

/// MS-09: PREFIX.dat and PREFIX.rm.out began with the `#mm` provenance line, so readers that
/// skip RepeatMasker's fixed three header lines (`tail -n +4`) or TRF's banner read a header
/// as data. With provenance on, the tables have the line and these two start with their
/// formats' own headers.
#[test]
fn ms09_trf_and_rm_out_start_with_their_own_headers() {
    let d = dir();
    let input = d.join("ms09.fa");
    std::fs::write(&input, fasta(60, "\n")).unwrap();
    let out = d.join("ms09");
    let o = Command::new(env!("CARGO_BIN_EXE_mmsat"))
        .args(["find", input.to_str().unwrap(), "-j", "2", "--trf", "--rm-out", "-o"])
        .arg(&out)
        .env_remove("MM_NO_PROVENANCE")
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    let raw = |suffix: &str| {
        let mut p = out.as_os_str().to_owned();
        p.push(suffix);
        std::fs::read_to_string(p).unwrap()
    };
    assert!(raw(".arrays.tsv").starts_with("#mm {"), "provenance is on");
    let dat = raw(".dat");
    assert!(
        dat.starts_with("Tandem repeats found by mmsat, in the .dat layout of Tandem Repeats Finder\n\nmmsat\n"),
        "{dat}"
    );
    let rm = raw(".rm.out");
    let header = "   SW  perc perc perc  query      position in query           matching       repeat              position in  repeat\n\
score  div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID\n\n";
    assert!(rm.starts_with(header), "{rm}");
    // `tail -n +4` gives the data lines alone
    let data: Vec<&str> = rm.lines().skip(3).collect();
    assert!(!data.is_empty());
    for l in data {
        let f: Vec<&str> = l.split_whitespace().collect();
        assert!(f.len() == 15 && f[0].parse::<u64>().is_ok() && f[14].parse::<u64>().is_ok(), "{l}");
    }
}

/// `--rm-out` writes PREFIX.rm.out in RepeatMasker's .out layout: its header, then one line per
/// array that a RepeatMasker reader (15 whitespace-separated fields, integer score and ID, as
/// `rep` reads them) takes; Simple_repeat `(unit)n` up to 20 bp, Satellite named after the
/// template with `--templates`; no other table changes.
#[test]
fn rm_out_writes_repeatmasker_lines_one_per_array() {
    let d = dir();
    let input = d.join("rm.fa");
    std::fs::write(&input, fasta(60, "\n")).unwrap();
    let inp = input.to_str().unwrap();
    // the 178 bp satellite of `records` as a template
    let mut r = Rng(0xc11);
    r.seq(10_000);
    let mono = r.seq(178);
    let tmpl = d.join("rm_templates.fa");
    std::fs::write(&tmpl, [b">sat178\n".as_slice(), &mono, b"\n"].concat()).unwrap();
    let out = d.join("rm");
    let (code, json, err) = run(inp, &out, &["--rm-out", "--templates", tmpl.to_str().unwrap()]);
    assert_eq!(code, Some(0), "{err}");
    assert!(json.contains("\"rm_out\":") && json.contains(".rm.out\""), "{json}");
    assert_eq!(find(inp, &d.join("rm_again"), &["--rm-out"], None), find(inp, &d.join("rm_plain"), &[], None), "other tables");
    let text = read_table(&out, ".rm.out");
    assert!(text.starts_with("   SW  perc perc perc  query      position in query"), "{text}");
    let lines: Vec<Vec<&str>> = text.lines().skip(3).map(|l| l.split_whitespace().collect()).collect();
    let arrays = read_table(&out, ".arrays.tsv");
    let arr: Vec<Vec<&str>> = arrays.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    assert_eq!(lines.len(), arr.len());
    let mut named = 0;
    for (i, (f, a)) in lines.iter().zip(&arr).enumerate() {
        assert_eq!(f.len(), 15, "{f:?}");
        assert!(f[0].parse::<u64>().is_ok() && f[14].parse::<usize>().unwrap() == i + 1);
        let (start, end): (usize, usize) = (a[1].parse().unwrap(), a[2].parse().unwrap());
        assert_eq!((f[4], f[5].parse::<usize>().unwrap(), f[6].parse::<usize>().unwrap()), (a[0], start + 1, end));
        for x in &f[1..4] {
            let p: f64 = x.parse().unwrap();
            assert!((0.0..=100.0).contains(&p));
        }
        let m: usize = a[8].parse().unwrap();
        if m <= 20 {
            assert_eq!((f[10], f[8]), ("Simple_repeat", "+"));
            assert!(f[9].starts_with('(') && f[9].ends_with(")n") && f[9].len() == m + 3, "{}", f[9]);
            assert_eq!((f[11], f[13]), ("1", "(0)"));
        } else {
            assert_eq!(f[10], "Satellite");
            if f[9] == "sat178" {
                named += 1;
            } else {
                assert_eq!(f[9], a[5], "family name");
            }
            // the repeat end column (consensus positions covered) on either strand
            let covered = f[12];
            assert!(covered.parse::<u64>().unwrap() > 0);
        }
    }
    assert!(named > 0, "{text}");
}

/// Two genomes of three chromosomes, each with an array of a 171 bp
/// satellite: A's of one variant, B's of another 15% apart.
fn compare_genomes(d: &Path) -> (PathBuf, PathBuf) {
    let mut r = Rng(0xc0_3ba7e);
    let a = r.seq(171);
    let b = r.array(&a, 1, 200);
    let genome = |r: &mut Rng, name: &str, v: &[u8]| -> Vec<u8> {
        let mut out = Vec::new();
        for c in 1..=3 {
            let founder = r.array(v, 1, 20);
            let mut s = r.seq(3000);
            s.extend(r.array(&founder, 40, 10));
            s.extend(r.seq(3000));
            out.extend(format!(">{name}{c}\n").bytes());
            out.extend(s);
            out.push(b'\n');
        }
        out
    };
    let (pa, pb) = (d.join("cmpA.fa"), d.join("cmpB.fasta"));
    std::fs::write(&pa, genome(&mut r, "a", &a)).unwrap();
    std::fs::write(&pb, genome(&mut r, "b", &b)).unwrap();
    (pa, pb)
}

fn compare_run(args: &[&str]) -> (Option<i32>, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mmsat")).arg("compare").args(args).args(["-j", "2"]).stdin(Stdio::null()).output().unwrap();
    (o.status.code(), String::from_utf8_lossy(&o.stdout).into_owned(), String::from_utf8_lossy(&o.stderr).into_owned())
}

#[test]
fn compare_writes_its_tables_and_calls_two_variants_separate() {
    let d = dir();
    let (pa, pb) = compare_genomes(&d);
    let out = d.join("cmp");
    let (code, json, err) = compare_run(&[pa.to_str().unwrap(), pb.to_str().unwrap(), "-o", out.to_str().unwrap(), "--json"]);
    assert_eq!(code, Some(0), "{err}");
    // every table starts with the provenance line, then its header
    let read = |suf: &str| {
        let mut p = out.as_os_str().to_owned();
        p.push(suf);
        let t = std::fs::read_to_string(p).unwrap();
        assert!(t.starts_with("#mm {\"tool\":\"mmsat\"") && t.contains("\"cmd\":[\"compare\","), "{suf}: {t}");
        body(t)
    };
    let fams = read(".compare_families.tsv");
    assert!(fams.starts_with("#family\tcons_len\tgroups\t") && fams.lines().next().unwrap().ends_with("\tcmpA.bp\tcmpB.arrays\tcmpB.copies\tcmpB.bp"), "{fams}");
    let pairs = read(".compare_pairs.tsv");
    let rows: Vec<Vec<&str>> = pairs.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    let head: Vec<&str> = pairs.lines().next().unwrap().split('\t').collect();
    let col = |name: &str| head.iter().position(|h| *h == name).unwrap();
    assert_eq!(rows.len(), 1, "{pairs}");
    assert_eq!((rows[0][col("group1")], rows[0][col("group2")], rows[0][col("call")]), ("cmpA", "cmpB", "separate"), "{pairs}");
    for suf in [".compare_members.tsv", ".compare_groups.tsv", ".compare_arrays.tsv", ".compare_exchange.tsv", ".compare_assign.tsv", ".compare_sequences.tsv"] {
        assert!(read(suf).starts_with('#'), "{suf}");
    }
    assert_eq!(read(".compare_arrays.tsv").lines().count(), 7);
    // two groups: four rows, X to X and to Y for each; six sequences, two rows each
    assert!(read(".compare_assign.tsv").starts_with("#family\tgroup\tnearest_group\t"));
    assert_eq!((read(".compare_assign.tsv").lines().count(), read(".compare_sequences.tsv").lines().count()), (5, 13));
    let mut nwk = out.as_os_str().to_owned();
    nwk.push(".compare_trees.nwk");
    assert!(!std::path::Path::new(&nwk).exists(), "trees only with --trees");
    assert!(json.contains("\"command\":\"compare\"") && json.contains("\"separate\":1"), "{json}");
    assert_eq!(json_num(&json, "analysed"), 1);
    assert!(err.contains(" compare · started ") && err.contains(" analysed; ") && err.contains("\nmmsat done in "), "{err}");

    // the same genomes as one input split by --groups: the same pair
    let both = d.join("cmpAB.fa");
    let mut all = std::fs::read(&pa).unwrap();
    all.extend(std::fs::read(&pb).unwrap());
    std::fs::write(&both, all).unwrap();
    let groups = d.join("cmp_groups.tsv");
    std::fs::write(&groups, "# sequence\tgroup\na1\tcmpA\na2\tcmpA\na3\tcmpA\ncmpAB\tb1\tcmpB\nb2\tcmpB\nb3\tcmpB\n").unwrap();
    let out2 = d.join("cmp2");
    let (code, json2, err) = compare_run(&[both.to_str().unwrap(), "--groups", groups.to_str().unwrap(), "-o", out2.to_str().unwrap(), "--trees", "--json"]);
    assert_eq!(code, Some(0), "{err}");
    let mut p = out2.as_os_str().to_owned();
    p.push(".compare_pairs.tsv");
    let pairs2 = body(std::fs::read_to_string(p).unwrap());
    let cut = |s: &str| s.lines().map(|l| l.split('\t').take(13).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
    assert_eq!(cut(&pairs2), cut(&pairs));
    // --trees: one Newick line for the family, its six sequences, no provenance line
    let mut p = out2.as_os_str().to_owned();
    p.push(".compare_trees.nwk");
    let nwk = std::fs::read_to_string(p).unwrap();
    assert!(nwk.starts_with('(') && nwk.ends_with(")X1;\n") && nwk.lines().count() == 1 && nwk.matches("'cmpAB:").count() == 6, "{nwk}");
    assert!(json2.contains("compare_trees.nwk\"") && json_num(&json2, "trees") == 1, "{json2}");
}

/// --homologues (chromosome c of each genome in one set): compare_tests.tsv gains the hom_*
/// columns, 2³ relabellings for three pairs, and the variants apart on every chromosome give the
/// smallest p, 2/8; its first 24 columns and every other table are as without; the log and the
/// JSON say how many sets and pairs.
#[test]
fn compare_homologues_add_tests_within_sets() {
    let d = dir();
    let (pa, pb) = compare_genomes(&d);
    let hom = d.join("cmp_hom.tsv");
    std::fs::write(&hom, "cmpA\ta1\tc1\ncmpA\ta2\tc2\ncmpA\ta3\tc3\nb1\tc1\nb2\tc2\nb3\tc3\n").unwrap();
    let (plain, with) = (d.join("hp0"), d.join("hp1"));
    let (code, json0, err) = compare_run(&[pa.to_str().unwrap(), pb.to_str().unwrap(), "-o", plain.to_str().unwrap(), "--json"]);
    assert_eq!(code, Some(0), "{err}");
    let (code, json1, err) = compare_run(&[pa.to_str().unwrap(), pb.to_str().unwrap(), "-o", with.to_str().unwrap(), "--json", "--homologues", hom.to_str().unwrap()]);
    assert_eq!(code, Some(0), "{err}");
    assert_eq!(compare_tables(&with), compare_tables(&plain));
    let (t0, t1) = (read_table(&plain, ".compare_tests.tsv"), read_table(&with, ".compare_tests.tsv"));
    let cut = |s: &str| s.lines().map(|l| l.split('\t').take(24).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
    assert_eq!(cut(&t1), cut(&t0));
    assert!(!t0.contains("hom_"), "{t0}");
    let head: Vec<&str> = t1.lines().next().unwrap().split('\t').collect();
    let row: Vec<&str> = t1.lines().nth(1).unwrap().split('\t').collect();
    let col = |name: &str| row[head.iter().position(|h| *h == name).unwrap_or_else(|| panic!("{name}: {t1}"))];
    let got: Vec<&str> = ["hom_sets", "hom_fixed1", "hom_fixed2", "hom_relabellings", "hom_permutations", "hom_min_p", "hom_p_fst"].iter().map(|c| col(c)).collect();
    assert_eq!(got, ["3", "0", "0", "8", "7", "0.250000", "0.250000"], "{t1}");
    assert_eq!(head.len(), 34);
    assert!(err.contains("homologues: 3 sets with sequences in a group; 1 of 1 pairs tested within them"), "{err}");
    assert!(json1.contains("\"homologues\":{\"sets\":3,\"tested\":1},") && !json0.contains("homologues"), "{json1}");
}

#[test]
fn compare_rejects_bad_arguments() {
    let d = dir();
    let (pa, pb) = compare_genomes(&d);
    let (a, b, o) = (pa.to_str().unwrap(), pb.to_str().unwrap(), d.join("cmpbad"));
    let o = o.to_str().unwrap();
    // one input and no groups; names that do not fit; the same name twice
    for (args, msg) in [
        (vec![a, "-o", o], "one input"),
        (vec![a, b, "-o", o, "--names", "x"], "1 names for 2 inputs"),
        (vec![a, a, "-o", o], "two inputs are named cmpA"),
        (vec![a, b, "-o", o, "--groups", "/nonexistent/g.tsv"], "/nonexistent/g.tsv"),
        (vec![a, b, "-o", o, "--homologues", "/nonexistent/h.tsv"], "/nonexistent/h.tsv"),
    ] {
        let (code, out, err) = compare_run(&args);
        assert_eq!(code, Some(1), "{args:?}");
        assert!(out.is_empty() && err.contains(msg), "{args:?}: {err}");
    }
    let (code, _, _) = compare_run(&[a, b, "-o", o, "--match-identity", "0"]);
    assert_eq!(code, Some(2));
}

/// The six compare tables of PREFIX, without provenance lines.
fn compare_tables(prefix: &Path) -> Vec<String> {
    ["families", "members", "groups", "pairs", "arrays", "exchange"].iter().map(|t| read_table(prefix, &format!(".compare_{t}.tsv"))).collect()
}

/// Saved runs (from `find --save-run` or `compare --save-runs`) give the tables the sequence
/// files give, alone or mixed with them; `--save-run` changes none of find's tables; runs of
/// other settings, damaged or truncated runs and runs of another format are refused.
#[test]
fn compare_from_saved_runs_gives_the_same_tables() {
    let d = dir().join("saved");
    std::fs::create_dir_all(&d).unwrap();
    let (pa, pb) = compare_genomes(&d);
    let (a, b) = (pa.to_str().unwrap(), pb.to_str().unwrap());
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let ok = |args: &[&str]| {
        let (code, json, err) = compare_run(args);
        assert_eq!(code, Some(0), "{args:?}: {err}");
        (json, err)
    };
    let (json, _) = ok(&[a, b, "-o", &p("fresh"), "--json", "--save-runs", &p("runs")]);
    let fresh = compare_tables(&d.join("fresh"));
    assert!(json.contains(&format!("\"saved_to\":\"{}\"", p("runs/cmpA.mmrun"))), "{json}");
    // find's tables are the same with --save-run
    let plain = find(a, &d.join("fa"), &[], None);
    let (code, fjson, err) = run(a, &d.join("fa2"), &["--save-run", &p("A.mmrun")]);
    assert_eq!(code, Some(0), "{err}");
    assert!(fjson.contains(&format!("\"saved_run\":\"{}\"", p("A.mmrun"))) && err.contains("saved the run for mmsat compare"), "{fjson}");
    for (t, suf) in plain.iter().zip([".arrays.tsv", ".tandem.bed", ".families.tsv"]) {
        assert_eq!(&read_table(&d.join("fa2"), suf), t, "{suf}");
    }
    // and with the tables that keep copies and bases
    let more = ["--monomers", "--rm-out", "--trf"];
    find(a, &d.join("fm"), &more, None);
    find(a, &d.join("fm2"), &[&more[..], &["--save-run", &p("M.mmrun")]].concat(), None);
    for suf in [".arrays.tsv", ".tandem.bed", ".families.tsv", ".monomers.tsv", ".rm.out", ".dat"] {
        assert_eq!(read_table(&d.join("fm2"), suf), read_table(&d.join("fm"), suf), "{suf}");
    }
    assert_eq!(run(b, &d.join("fb"), &["--save-run", &p("B.mmrun")]).0, Some(0));
    // from find's runs, compare's runs, and mixed
    for (i, inputs) in [[p("A.mmrun"), p("B.mmrun")], [p("runs/cmpA.mmrun"), p("runs/cmpB.mmrun")], [p("A.mmrun"), b.to_string()], [p("M.mmrun"), p("B.mmrun")]]
        .iter()
        .enumerate()
    {
        let o = p(&format!("from{i}"));
        let (json, err) = ok(&[&inputs[0], &inputs[1], "-o", &o, "--json"]);
        assert_eq!(compare_tables(Path::new(&o)), fresh, "{inputs:?}");
        assert!(json.contains("\"name\":\"cmpA\",\"path\":") && json.contains(&format!("\"path\":\"{a}\"")), "{json}");
        assert!(json.contains(&format!("\"saved_run\":\"{}\"", inputs[0])) && err.contains("cmpA: loaded the saved run"), "{json}");
    }
    // refused: other settings, another version's format, a damaged magic number, a truncated run,
    // a saved run with --traces
    let bytes = std::fs::read(p("A.mmrun")).unwrap();
    let write = |name: &str, f: &dyn Fn(&mut Vec<u8>)| {
        let mut v = bytes.clone();
        f(&mut v);
        std::fs::write(p(name), v).unwrap();
        p(name)
    };
    let cut = write("cut.mmrun", &|v| v.truncate(v.len() / 2));
    let magic = write("magic.mmrun", &|v| v[6] = b'\n');
    let format = write("format.mmrun", &|v| v[8] = 9);
    let (ra, rb) = (p("A.mmrun"), p("B.mmrun"));
    for (args, msg) in [
        (vec![ra.as_str(), rb.as_str(), "--min-len", "500"], "--min-len 1000 (this run: --min-len 500)"),
        (vec![ra.as_str(), b, "--satellites-only"], "(this run: --satellites-only)"),
        (vec![cut.as_str(), b], "truncated saved run"),
        (vec![magic.as_str(), b], "magic number is wrong"),
        (vec![format.as_str(), b], "saved run of format version 9"),
        // --traces reads the sequences again, which a saved run does not hold
        (vec![ra.as_str(), b, "--traces"], "--traces reads every input's sequences again"),
    ] {
        let o = p("bad");
        let (code, out, err) = compare_run(&[args.as_slice(), &["-o", &o]].concat());
        assert_eq!(code, Some(1), "{args:?}: {err}");
        assert!(out.is_empty() && err.contains(msg), "{args:?}: {err}");
    }
    std::fs::remove_dir_all(&d).unwrap();
}
