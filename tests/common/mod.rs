//! Test inputs shared by the CLI and library tests.
#![allow(dead_code)]

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize]).collect()
    }
    /// copies of `unit`, each with substitutions at rate `per_mille`/1000
    pub fn array(&mut self, unit: &[u8], copies: usize, per_mille: u64) -> Vec<u8> {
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
pub fn records() -> Vec<(&'static str, Vec<u8>)> {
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

pub fn fasta(width: usize, eol: &str) -> Vec<u8> {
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

