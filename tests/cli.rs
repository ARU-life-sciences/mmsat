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
    let read = |suf: &str| {
        let mut p = out.as_os_str().to_owned();
        p.push(suf);
        std::fs::read_to_string(p).unwrap()
    };
    [read(".arrays.tsv"), read(".tandem.bed"), read(".families.tsv")]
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
    let rows = std::fs::read_to_string(d.join("m.monomers.tsv")).unwrap().lines().skip(1).count();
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
    let read = |suf: &str| {
        let mut p = out.as_os_str().to_owned();
        p.push(suf);
        std::fs::read_to_string(p).unwrap()
    };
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
    let read = |p: &Path, suf: &str| {
        let mut s = p.as_os_str().to_owned();
        s.push(suf);
        std::fs::read_to_string(s).unwrap()
    };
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
    let read = |suf: &str| {
        let mut p = out.as_os_str().to_owned();
        p.push(suf);
        std::fs::read_to_string(p).unwrap()
    };
    let fams = read(".compare_families.tsv");
    assert!(fams.starts_with("#family\tcons_len\tgroups\t") && fams.lines().next().unwrap().ends_with("\tcmpA.bp\tcmpB.arrays\tcmpB.copies\tcmpB.bp"), "{fams}");
    let pairs = read(".compare_pairs.tsv");
    let rows: Vec<Vec<&str>> = pairs.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    let head: Vec<&str> = pairs.lines().next().unwrap().split('\t').collect();
    let col = |name: &str| head.iter().position(|h| *h == name).unwrap();
    assert_eq!(rows.len(), 1, "{pairs}");
    assert_eq!((rows[0][col("group1")], rows[0][col("group2")], rows[0][col("call")]), ("cmpA", "cmpB", "separate"), "{pairs}");
    for suf in [".compare_members.tsv", ".compare_groups.tsv", ".compare_arrays.tsv", ".compare_exchange.tsv"] {
        assert!(read(suf).starts_with('#'), "{suf}");
    }
    assert_eq!(read(".compare_arrays.tsv").lines().count(), 7);
    assert!(json.contains("\"command\":\"compare\"") && json.contains("\"separate\":1"), "{json}");
    assert_eq!(json_num(&json, "analysed"), 1);
    assert!(err.contains("mmsat compare:"), "{err}");

    // the same genomes as one input split by --groups: the same pair
    let both = d.join("cmpAB.fa");
    let mut all = std::fs::read(&pa).unwrap();
    all.extend(std::fs::read(&pb).unwrap());
    std::fs::write(&both, all).unwrap();
    let groups = d.join("cmp_groups.tsv");
    std::fs::write(&groups, "# sequence\tgroup\na1\tcmpA\na2\tcmpA\na3\tcmpA\ncmpAB\tb1\tcmpB\nb2\tcmpB\nb3\tcmpB\n").unwrap();
    let out2 = d.join("cmp2");
    let (code, _, err) = compare_run(&[both.to_str().unwrap(), "--groups", groups.to_str().unwrap(), "-o", out2.to_str().unwrap()]);
    assert_eq!(code, Some(0), "{err}");
    let mut p = out2.as_os_str().to_owned();
    p.push(".compare_pairs.tsv");
    let pairs2 = std::fs::read_to_string(p).unwrap();
    let cut = |s: &str| s.lines().map(|l| l.split('\t').take(13).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
    assert_eq!(cut(&pairs2), cut(&pairs));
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
    ] {
        let (code, out, err) = compare_run(&args);
        assert_eq!(code, Some(1), "{args:?}");
        assert!(out.is_empty() && err.contains(msg), "{args:?}: {err}");
    }
    let (code, _, _) = compare_run(&[a, b, "-o", o, "--match-identity", "0"]);
    assert_eq!(code, Some(2));
}
