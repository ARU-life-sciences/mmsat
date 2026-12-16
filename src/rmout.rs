//! RepeatMasker's `.out` layout for every array ([`write_rm_out`]; `mmsat find --rm-out` writes
//! `PREFIX.rm.out`), with RepeatMasker's names and classes for tandem repeats.
//!
//! Written from RepeatMasker's documented output and its behaviour on human CHM13 (the UCSC
//! hs1 annotation), not from its code:
//!
//! - **Class** ([`rm_class`]): `Simple_repeat` for arrays of consensus length up to
//!   [`SIMPLE_MAX_PERIOD`], `Satellite` for the rest. RepeatMasker's `Low_complexity` (A-rich,
//!   GA-rich, polypurine stretches) is about composition, not periodicity, and is out of scope
//!   (`mmft dust` finds such stretches).
//! - **Name** ([`rm_name`]): `(CA)n` for a simple repeat, its consensus on the + strand from
//!   where the array starts (as RepeatMasker names them: `(CA)n` and `(TG)n`, `(AC)n` and
//!   `(CA)n` are all in use); for a satellite, the name of the template its family is named
//!   after (`--templates`), else its family ID (`F12`).
//! - **Columns**: SW score (TRF's score, [`crate::trf::TandemStats::score`], 0 at least), percent
//!   divergence, deletions and insertions ([`crate::trf::TandemStats::pct_div`] and the like),
//!   sequence, begin and end (1-based), bases left after the end in parentheses, strand (`+`, or
//!   `C` for a satellite on the other strand to its family consensus or template), name,
//!   class, then the position in the repeat: begin 1, end the consensus positions the alignment
//!   covers, nothing left `(0)` (for `C`: `(0)`, end, 1), as RepeatMasker writes simple repeats;
//!   and the array's number as the ID.

use crate::seq::{DEC, NB};
use crate::trf::TandemStats;
use crate::{Array, Report};
use std::io::{self, Write};

/// Longest consensus of a `Simple_repeat`; longer ones are `Satellite`. Set from RepeatMasker's
/// calls on human CHM13 (see `docs/output.md`).
pub const SIMPLE_MAX_PERIOD: usize = 20;

/// RepeatMasker's class of a tandem array.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RmClass {
    /// `Simple_repeat`: microsatellites, consensus up to [`SIMPLE_MAX_PERIOD`] bp.
    Simple,
    /// `Satellite`: longer units.
    Satellite,
}

impl RmClass {
    /// The class/family column's text.
    pub fn as_str(self) -> &'static str {
        match self {
            RmClass::Simple => "Simple_repeat",
            RmClass::Satellite => "Satellite",
        }
    }
}

/// The class of `a`, by its consensus length.
pub fn rm_class(a: &Array) -> RmClass {
    if a.consensus.len() <= SIMPLE_MAX_PERIOD { RmClass::Simple } else { RmClass::Satellite }
}

/// The repeat name and strand (`true` for `+`) of array `a` with statistics `st` in `r`.
pub fn rm_name(r: &Report, a: &Array, st: &TandemStats) -> (String, bool) {
    match rm_class(a) {
        RmClass::Simple => {
            let m = a.consensus.len();
            let p = st.phase as usize % m.max(1);
            let unit: String = a.consensus[p..].iter().chain(&a.consensus[..p]).map(|&c| DEC[c.min(NB) as usize] as char).collect();
            (format!("({unit})n"), true)
        }
        RmClass::Satellite => match r.template_of(a) {
            Some(t) => (t.name.clone(), a.strand == t.strand),
            None => (format!("F{}", a.family + 1), a.strand),
        },
    }
}

/// RepeatMasker's two header lines and the blank line after them.
pub const RM_HEADER: &str = "   SW  perc perc perc  query      position in query           matching       repeat              position in  repeat\n\
score  div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID\n\n";

/// Writes RepeatMasker's `.out` layout, one line per array (see the module docs), in
/// RepeatMasker's column widths. Needs [`crate::Report::tandem_stats`]
/// ([`crate::Params::tandem_stats`]); fails without them.
pub fn write_rm_out<W: Write>(w: &mut W, r: &Report) -> io::Result<()> {
    let Some(stats) = &r.tandem_stats else {
        return Err(io::Error::other("write_rm_out needs Params::tandem_stats"));
    };
    w.write_all(RM_HEADER.as_bytes())?;
    for (i, (a, st)) in r.arrays.iter().zip(stats).enumerate() {
        let (name, plus) = rm_name(r, a, st);
        let covered = st.matches + st.mismatches + st.deletions;
        let left = format!("({})", r.seqs[a.seq].len - a.end);
        let (rb, re, rl) = if plus {
            ("1".to_string(), covered.to_string(), "(0)".to_string())
        } else {
            ("(0)".to_string(), covered.to_string(), "1".to_string())
        };
        writeln!(
            w,
            "{:>5} {:>5.1} {:>4.1} {:>4.1}  {:<9} {:>7} {:>7} {:>9} {}  {:<14} {:<19} {:>6} {:>4} {:>6} {:>6}",
            st.score().max(0),
            st.pct_div(),
            st.pct_del(),
            st.pct_ins(),
            r.seqs[a.seq].name,
            a.start + 1,
            a.end,
            left,
            if plus { '+' } else { 'C' },
            name,
            rm_class(a).as_str(),
            rb,
            re,
            rl,
            i + 1
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::encode;
    use crate::{Detector, trf};

    #[test]
    fn simple_and_satellite_lines_in_repeatmasker_columns() {
        let s1 = encode("ACACACACACACACACACACACACACACAC".as_bytes()); // (AC)n from A
        let a1 = Array::for_test(0, 99, 129, encode(b"CA"), Detector::Short);
        let unit: Vec<u8> = encode(b"ACGTTGCAAGCTTAGCAGTCA");
        let s2: Vec<u8> = unit.iter().cycle().take(105).copied().collect();
        let mut a2 = Array::for_test(0, 1000, 1105, unit, Detector::Satellite);
        a2.strand = false;
        a2.family = 6;
        let st = vec![trf::tandem_stats(&a1, &s1), trf::tandem_stats(&a2, &s2)];
        let mut r = Report::for_test(&["chr1"], vec![a1, a2]);
        r.tandem_stats = Some(st);
        let mut out = Vec::new();
        write_rm_out(&mut out, &r).unwrap();
        let text = String::from_utf8(out).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[..3].join("\n") + "\n", RM_HEADER);
        assert_eq!(
            lines[3],
            "   60   0.0  0.0  0.0  chr1          100     129    (9871) +  (AC)n          Simple_repeat            1   30    (0)      1"
        );
        assert_eq!(
            lines[4],
            "  210   0.0  0.0  0.0  chr1         1001    1105    (8895) C  F7             Satellite              (0)  105      1      2"
        );
        // what RepeatMasker .out readers take: 15 fields, integers where they expect them
        for l in &lines[3..] {
            let f: Vec<&str> = l.split_whitespace().collect();
            assert_eq!(f.len(), 15);
            assert!(f[0].parse::<u64>().is_ok() && f[14].parse::<u64>().is_ok() && f[1].parse::<f64>().is_ok());
        }
    }
}
