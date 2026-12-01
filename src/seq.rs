//! Sequences as 2-bit codes (A=0, C=1, G=2, T=3, anything else 4).

/// Code for N and any non-ACGT byte.
pub const NB: u8 = 4;

/// ASCII to code (case-insensitive; IUPAC ambiguity codes become [`NB`]).
pub static ENC: [u8; 256] = {
    let mut t = [NB; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// Code to ASCII.
pub const DEC: [u8; 5] = *b"ACGTN";

/// A named sequence held as codes.
#[derive(Clone, Debug, Default)]
pub struct Sequence {
    /// Name (FASTA ID).
    pub name: String,
    /// Bases as codes: A=0, C=1, G=2, T=3, anything else [`NB`].
    pub codes: Vec<u8>,
}

impl Sequence {
    /// From ASCII bases (any case; IUPAC codes become [`NB`]).
    pub fn from_ascii(name: impl Into<String>, seq: &[u8]) -> Self {
        Self { name: name.into(), codes: encode(seq) }
    }

    /// From line-wrapped sequence text (line breaks skipped), without an
    /// intermediate unwrapped copy.
    pub fn from_lines(name: impl Into<String>, seq: &[u8], len_hint: usize) -> Self {
        let mut codes = Vec::with_capacity(len_hint);
        codes.extend(seq.iter().filter(|&&c| c != b'\n' && c != b'\r').map(|&c| ENC[c as usize]));
        Self { name: name.into(), codes }
    }
    /// Length in bp.
    pub fn len(&self) -> usize {
        self.codes.len()
    }
    /// True for an empty sequence.
    pub fn is_empty(&self) -> bool {
        self.codes.is_empty()
    }
}

/// ASCII bases to codes (see [`ENC`]).
pub fn encode(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&c| ENC[c as usize]).collect()
}

/// Codes to ASCII bases (`N` for [`NB`]).
pub fn decode(codes: &[u8]) -> String {
    codes.iter().map(|&c| DEC[c.min(NB) as usize] as char).collect()
}

/// Reverse complement of codes ([`NB`] stays [`NB`]).
pub fn revcomp(codes: &[u8]) -> Vec<u8> {
    codes.iter().rev().map(|&c| if c < NB { 3 - c } else { NB }).collect()
}

/// GC fraction over A, C, G and T only (0 when there are none).
pub fn gc(codes: &[u8]) -> f64 {
    let (mut gc, mut at) = (0usize, 0usize);
    for &c in codes {
        match c {
            1 | 2 => gc += 1,
            0 | 3 => at += 1,
            _ => {}
        }
    }
    if gc + at == 0 { 0.0 } else { gc as f64 / (gc + at) as f64 }
}

/// Start of the lexicographically least rotation (Booth's algorithm, O(n)).
pub fn least_rotation(s: &[u8]) -> usize {
    let n = s.len();
    if n < 2 {
        return 0;
    }
    let at = |i: usize| s[i % n];
    let mut f = vec![-1i64; 2 * n];
    let mut k = 0usize;
    for j in 1..2 * n {
        let sj = at(j);
        let mut i = f[j - k - 1];
        while i != -1 && sj != at(k + i as usize + 1) {
            if sj < at(k + i as usize + 1) {
                k = j - i as usize - 1;
            }
            i = f[i as usize];
        }
        // here i == -1 or sj == s[k + i + 1]
        let idx = (k as i64 + i + 1) as usize;
        if sj != at(idx) {
            // i == -1
            if sj < at(k) {
                k = j;
            }
            f[j - k] = -1;
        } else {
            f[j - k] = i + 1;
        }
    }
    k % n
}

/// `s` rotated left by `r`.
pub fn rotate(s: &[u8], r: usize) -> Vec<u8> {
    if s.is_empty() {
        return Vec::new();
    }
    let r = r % s.len();
    let mut v = Vec::with_capacity(s.len());
    v.extend_from_slice(&s[r..]);
    v.extend_from_slice(&s[..r]);
    v
}

/// The least rotation of `s` or of its reverse complement, whichever is
/// smaller; `true` when it is on the forward strand.
pub fn canonical_rotation(s: &[u8]) -> (Vec<u8>, bool) {
    let f = rotate(s, least_rotation(s));
    let rc = revcomp(s);
    let r = rotate(&rc, least_rotation(&rc));
    if f <= r { (f, true) } else { (r, false) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn booth_matches_brute_force() {
        let mut x = 12345u64;
        for n in 1..40 {
            for _ in 0..20 {
                let s: Vec<u8> = (0..n)
                    .map(|_| {
                        x ^= x << 13;
                        x ^= x >> 7;
                        x ^= x << 17;
                        (x % 3) as u8
                    })
                    .collect();
                let best = (0..n).map(|r| rotate(&s, r)).min().unwrap();
                assert_eq!(rotate(&s, least_rotation(&s)), best, "{s:?}");
            }
        }
    }

    #[test]
    fn revcomp_roundtrip() {
        let s = encode(b"ACGTNacgt");
        assert_eq!(decode(&revcomp(&s)), "ACGTNACGT");
        assert_eq!(revcomp(&revcomp(&s)), s);
    }
}
