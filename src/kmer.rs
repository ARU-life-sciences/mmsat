//! Previous-occurrence scan: for each position, the distance back to the
//! last occurrence of the k-mer ending there.
//!
//! One direct-indexed table of 4^k positions per thread. Inside a tandem
//! array of period p most k-mers recur at distance p (or a multiple of it when
//! the copy before carries a variant); elsewhere they rarely recur within a
//! few kb. The table is never cleared between scans: entries are stamped
//! with a running offset, and anything older than the current scan reads as
//! absent.

use std::cell::RefCell;

/// Reusable previous-occurrence scanner; one per thread (see [`with_scanner`]).
pub struct PrevScanner {
    k: u32,
    mask: u32,
    table: Vec<u32>,
    base: u32,
}

impl PrevScanner {
    /// `k` from 4 to 13 (the table takes 4^k × 4 bytes: 16 MB at k = 11).
    pub fn new(k: usize) -> Self {
        assert!((4..=13).contains(&k), "k must be in 4..=13, got {k}");
        let size = 1usize << (2 * k);
        Self { k: k as u32, mask: (size - 1) as u32, table: vec![0; size], base: 0 }
    }

    /// The k-mer size.
    pub fn k(&self) -> usize {
        self.k as usize
    }

    /// Scans `s[ctx..to)` and calls `f(i, d)` for every `i` in `from..to`
    /// whose k-mer (the one ending at `i`) last occurred `d` bases earlier,
    /// `d <= dmax`, within the scanned span. `ctx..from` only primes the
    /// table. Codes above 3 break k-mers.
    pub fn scan<F: FnMut(usize, u32)>(
        &mut self,
        s: &[u8],
        ctx: usize,
        from: usize,
        to: usize,
        dmax: u32,
        mut f: F,
    ) {
        assert!(ctx <= from && from <= to && to <= s.len());
        let span = to - ctx;
        assert!((span as u64) < (u32::MAX as u64) / 2, "scan span too long");
        if self.base as u64 + span as u64 + 2 >= u32::MAX as u64 {
            self.table.fill(0);
            self.base = 0;
        }
        let base = self.base;
        let (k, mask) = (self.k, self.mask);
        let table = &mut self.table[..];
        let mut kmer = 0u32;
        let mut valid = 0u32;
        for (off, &c) in s[ctx..to].iter().enumerate() {
            if c > 3 {
                valid = 0;
                continue;
            }
            kmer = ((kmer << 2) | c as u32) & mask;
            if valid < k {
                valid += 1;
                if valid < k {
                    continue;
                }
            }
            let cur = base + off as u32 + 1;
            // kmer <= mask < table.len()
            let slot = &mut table[kmer as usize];
            let e = *slot;
            *slot = cur;
            if e > base {
                let i = ctx + off;
                let d = cur - e;
                if d <= dmax && i >= from {
                    f(i, d);
                }
            }
        }
        self.base = base + span as u32 + 1;
    }
}

thread_local! {
    static SCANNER: RefCell<Option<PrevScanner>> = const { RefCell::new(None) };
}

/// Runs `f` with this thread's scanner (created on first use). `f` must not
/// itself call into rayon, or a stolen job on this thread could re-enter.
pub fn with_scanner<R>(k: usize, f: impl FnOnce(&mut PrevScanner) -> R) -> R {
    SCANNER.with(|cell| {
        let mut slot = cell.borrow_mut();
        if slot.as_ref().is_none_or(|s| s.k() != k) {
            *slot = Some(PrevScanner::new(k));
        }
        f(slot.as_mut().expect("scanner"))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::encode;

    #[test]
    fn distances_in_a_tandem_repeat() {
        let unit = b"ACGTTGCAAGCTAGCTTACG"; // 20 bp
        let s = encode(&unit.repeat(10));
        let mut sc = PrevScanner::new(6);
        let mut ds = vec![0u32; s.len()];
        sc.scan(&s, 0, 0, s.len(), 1000, |i, d| ds[i] = d);
        // first copy: no previous occurrence; afterwards every k-mer recurs at 20
        assert!(ds[..20].iter().all(|&d| d == 0));
        assert!(ds[25..].iter().all(|&d| d == 20), "{ds:?}");
        // a second scan does not see the first one
        let mut n = 0;
        sc.scan(&s, 0, 0, 20, 1000, |_, _| n += 1);
        assert_eq!(n, 0);
    }

    #[test]
    fn n_breaks_kmers_and_context_primes() {
        let s = encode(b"ACGTACGTNNACGTACGT");
        let mut sc = PrevScanner::new(4);
        let mut hits = vec![];
        sc.scan(&s, 0, 10, s.len(), 100, |i, d| hits.push((i, d)));
        // k-mers after the Ns recur from the primed context before them
        assert!(hits.contains(&(13, 6)), "{hits:?}");
        assert!(hits.contains(&(17, 4)), "{hits:?}");
        assert!(hits.iter().all(|&(i, _)| i >= 10));
    }
}
