//! Bases packed two bits each, for holding arrays' sequence after their
//! batch is gone (the analyses of [`crate::Analyses`] need it once
//! families are known).

use crate::seq::NB;

/// Codes (A=0, C=1, G=2, T=3) at two bits each; runs of anything else
/// ([`NB`]) listed apart.
#[derive(Clone, Debug, Default)]
pub struct Packed {
    bits: Vec<u64>,
    len: usize,
    /// half-open runs of [`NB`]
    ns: Vec<(u32, u32)>,
}

impl Packed {
    /// Packs `codes`.
    pub fn new(codes: &[u8]) -> Self {
        let mut bits = vec![0u64; codes.len().div_ceil(32)];
        let mut ns: Vec<(u32, u32)> = Vec::new();
        for (wi, ch) in codes.chunks(32).enumerate() {
            let mut w = 0u64;
            for (k, &c) in ch.iter().enumerate() {
                if c < 4 {
                    w |= (c as u64) << (2 * k);
                } else {
                    let p = (wi * 32 + k) as u32;
                    match ns.last_mut() {
                        Some(r) if r.1 == p => r.1 = p + 1,
                        _ => ns.push((p, p + 1)),
                    }
                }
            }
            bits[wi] = w;
        }
        bits.shrink_to_fit();
        ns.shrink_to_fit();
        Self { bits, len: codes.len(), ns }
    }

    /// Number of bases.
    pub fn len(&self) -> usize {
        self.len
    }

    /// True when empty.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The codes, into `out` (cleared first).
    pub fn unpack_into(&self, out: &mut Vec<u8>) {
        out.clear();
        out.reserve(self.len);
        for (wi, &w) in self.bits.iter().enumerate() {
            let n = (self.len - wi * 32).min(32);
            out.extend((0..n).map(|k| ((w >> (2 * k)) & 3) as u8));
        }
        for &(a, b) in &self.ns {
            out[a as usize..b as usize].fill(NB);
        }
    }

    /// The packed words (32 bases each, the first in the low bits) and the
    /// runs of [`NB`], for [`crate::compare::saved_run`] to write.
    pub(crate) fn parts(&self) -> (&[u64], &[(u32, u32)]) {
        (&self.bits, &self.ns)
    }

    /// Bases from [`Packed::parts`] and their number (the caller checks that
    /// the words and runs fit `len`).
    pub(crate) fn from_parts(bits: Vec<u64>, len: usize, ns: Vec<(u32, u32)>) -> Self {
        Self { bits, len, ns }
    }

    /// Heap bytes held.
    pub fn heap_bytes(&self) -> usize {
        self.bits.capacity() * 8 + self.ns.capacity() * 8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip() {
        let mut x = 0x9a_c4u64;
        for n in [0usize, 1, 31, 32, 33, 64, 100, 1000] {
            let v: Vec<u8> = (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    if x % 11 == 0 { NB } else { (x % 4) as u8 }
                })
                .collect();
            let p = Packed::new(&v);
            let mut out = vec![9; 3];
            p.unpack_into(&mut out);
            assert_eq!(out, v, "{n}");
        }
    }
}
