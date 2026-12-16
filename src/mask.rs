//! A mask for alignment: the arrays of at least a given length, merged (`--mask-min N` writes
//! them as `PREFIX.mask.bed`).
//!
//! Whole-genome aligners and SV callers lose their way in long tandem arrays: an array of an
//! 818 bp unit reads as dozens of identical "insertions". Masking the arrays first removes them.
//! Arrays shorter than the cut-off are left alone, and the rest are merged where they overlap or
//! abut (nested short arrays fall inside their satellite array), as `bedtools merge` does on the
//! length-filtered `tandem.bed`.

use crate::Report;
use std::io::{self, Write};

/// Header line of [`write_mask_bed`].
pub const MASK_HEADER: &str = "#seq\tstart\tend";

/// The arrays of `r` at least `min_len` bp long, merged where they overlap or abut: `(seq,
/// start, end)` with `seq` an index into `r.seqs`, in input sequence order, then by start.
/// 0-based, half-open.
pub fn mask_intervals(r: &Report, min_len: usize) -> Vec<(usize, usize, usize)> {
    let mut iv: Vec<(usize, usize, usize)> =
        r.arrays.iter().filter(|a| a.len() >= min_len).map(|a| (a.seq, a.start, a.end)).collect();
    iv.sort_unstable();
    let mut out: Vec<(usize, usize, usize)> = Vec::with_capacity(iv.len());
    for (s, b, e) in iv {
        match out.last_mut() {
            // overlapping or book-ended (bedtools merge's default, -d 0)
            Some(last) if last.0 == s && b <= last.2 => last.2 = last.2.max(e),
            _ => out.push((s, b, e)),
        }
    }
    out
}

/// Writes [`mask_intervals`] as BED3 with a header line: `seq`, `start`, `end`.
pub fn write_mask_bed<W: Write>(w: &mut W, r: &Report, min_len: usize) -> io::Result<()> {
    writeln!(w, "{MASK_HEADER}")?;
    for (s, b, e) in mask_intervals(r, min_len) {
        writeln!(w, "{}\t{b}\t{e}", r.seqs[s].name)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Array, Detector};

    fn arr(seq: usize, start: usize, end: usize) -> Array {
        Array::for_test(seq, start, end, vec![0, 1], Detector::Short)
    }

    fn report(arrays: Vec<Array>) -> Report {
        Report::for_test(&["c1", "c2"], arrays)
    }

    #[test]
    fn merges_overlapping_and_abutting_arrays_of_the_length() {
        let r = report(vec![
            arr(0, 100, 300),
            arr(0, 150, 200),  // nested, short: dropped, and inside anyway
            arr(0, 300, 500),  // abuts the first: merged
            arr(0, 520, 560),  // short: dropped
            arr(0, 600, 900),  // overlaps the next
            arr(0, 800, 1000),
            arr(1, 0, 100),    // another sequence, not merged across
            arr(0, 1000, 1040), // abuts, but short: dropped
        ]);
        assert_eq!(mask_intervals(&r, 100), vec![(0, 100, 500), (0, 600, 1000), (1, 0, 100)]);
        let mut b = Vec::new();
        write_mask_bed(&mut b, &r, 100).unwrap();
        assert_eq!(String::from_utf8(b).unwrap(), "#seq\tstart\tend\nc1\t100\t500\nc1\t600\t1000\nc2\t0\t100\n");
        // N = 0 or 1: every array
        assert_eq!(mask_intervals(&r, 1), vec![(0, 100, 500), (0, 520, 560), (0, 600, 1040), (1, 0, 100)]);
        assert!(mask_intervals(&r, 10_000).is_empty());
    }
}
