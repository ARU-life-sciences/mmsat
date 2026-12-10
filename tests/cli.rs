//! The `mmsat find` command on small inputs: every way of reading the same
//! sequences (wrapped, CRLF, one line, FASTQ, stdin, batch sizes) must give
//! the same tables, and `--monomers` one row per copy.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize]).collect()
    }
    /// copies of `unit`, each with substitutions at rate `per_mille`/1000
    fn array(&mut self, unit: &[u8], copies: usize, per_mille: u64) -> Vec<u8> {
        let mut out = Vec::new();
        for _ in 0..copies {
            for &b in unit {
                out.push(if self.next() % 1000 < per_mille { b"ACGT"[(self.next() % 4) as usize] } else { b });
            }
        }
        out
    }
}

/// Two sequences, an empty one between them: a 178 bp satellite and a
/// (CA)n microsatellite in the first, a 9 bp microsatellite in the second.
fn records() -> Vec<(&'static str, Vec<u8>)> {
    let mut r = Rng(0xc11);
    let mut a = r.seq(10_000);
    let mono = r.seq(178);
    a.extend(r.array(&mono, 30, 50));
    a.extend(r.seq(20_000));
    a.extend(r.array(b"CA", 60, 20));
    a.extend(r.seq(20_000));
    let mut b = r.seq(15_000);
    let micro = r.seq(9);
    b.extend(r.array(&micro, 40, 30));
    b.extend(r.seq(15_000));
    vec![("chr1", a), ("empty", Vec::new()), ("chr2", b)]
}

fn fasta(width: usize, eol: &str) -> Vec<u8> {
    let mut out = Vec::new();
    for (name, s) in records() {
        out.extend(format!(">{name} some description{eol}").bytes());
        for line in s.chunks(width) {
            out.extend_from_slice(line);
            out.extend(eol.bytes());
        }
    }
    out
}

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
