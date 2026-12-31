//! Saved runs: what [`Comparer`] keeps of one input's `find` run, in a
//! file, so that `find` runs once per genome (`mmsat find --save-run`, or
//! `mmsat compare --save-runs`) and any set of genomes is compared later from
//! the files, with the same tables as from the sequence files.
//!
//! What is kept ([`Found`]) does not depend on the groups: the sequences'
//! names and lengths; every family's consensus; arrays, copies and bases per
//! family and sequence; and, in full (every field, the copies and the
//! bases), each array whose own consensus is in the range whose bases the
//! engine keeps and whose family's consensus is within reach of the analysed
//! lengths. [`Comparer::add_found`] puts the sequences in groups and keeps
//! what the comparison needs: a run from a sequence file and one loaded from
//! a saved run go through it alike.
//!
//! **The file.** The magic number [`MAGIC`], the format version [`FORMAT`]
//! (4 bytes, little-endian), then sections, each a 4-byte tag, the length
//! of its bytes (8 bytes, little-endian) and their checksum (8 bytes) before
//! them:
//! - `HEAD`: text, one `key<TAB>value` a line: the mmsat version, the command
//!   that wrote it, the input's name, path, size, sequences and length,
//!   find's time, every engine setting that changes arrays or families
//!   (`setting.*`), and the consensus lengths whose arrays are kept in full
//!   (`kept.*`, with the compare settings that gave them);
//! - `SEQS` (names, lengths), `FAMS` (consensuses), `CNTS` (arrays, copies
//!   and bases per family and sequence), `ARRS` (the arrays kept in full and
//!   their bases): integers as LEB128 varints, floats as their 64 bits,
//!   sequences two bits a base;
//! - `END `, empty.
//!
//! A reader refuses a section it does not know whose tag starts with an
//! upper-case letter, and skips one whose tag starts with a lower-case
//! letter. Anything more the comparison keeps of an input belongs in
//! [`Found`], in a new or changed section, with [`FORMAT`] bumped (files of
//! another format are refused).

use super::{Comparer, GroupCount, InFamily, Input, InputInfo, Kept};
use crate::array::{AlnStats, Array, CopySummary, Detector, MonomerCopy};
use crate::compare_traces::ArraySpan;
use crate::engine::{Engine, MAX_SEQ, Params, Report, SeqInfo};
use crate::hor::Hor;
use crate::packed::Packed;
use crate::period::PeriodEst;
use crate::seq::{NB, Sequence};
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// The first eight bytes of a saved run: as PNG's, a byte above ASCII, the
/// name, and a CR LF that a copy in text mode would change.
pub const MAGIC: [u8; 8] = *b"\x89mmsat\r\n";

/// The format this mmsat writes, and the only one it reads.
pub const FORMAT: u32 = 1;

/// The critical sections, in their order.
const ORDER: [[u8; 4]; 6] = [*b"HEAD", *b"SEQS", *b"FAMS", *b"CNTS", *b"ARRS", *b"END "];

/// Bytes before a section's own: tag, length, checksum.
const SECTION_HEAD: usize = 20;

/// The header section's largest size.
const MAX_HEAD: u64 = 1 << 20;

const VERSION: &str = env!("CARGO_PKG_VERSION");

/// One input's `find` run as [`Comparer`] keeps it, before its sequences
/// are put in groups: from [`Comparer::find_file`] or
/// [`Comparer::find_sequences`], or loaded from a saved run
/// ([`SavedRun::load`]); [`Comparer::add_found`] adds it to a comparison and
/// [`Comparer::save_found`] writes it.
#[derive(Clone, Debug)]
pub struct Found {
    seqs: Vec<SeqInfo>,
    /// consensus of each family of the run
    families: Vec<Vec<u8>>,
    /// by family, then sequence
    counts: Vec<Count>,
    /// arrays kept in full and their bases, in the run's order
    kept: Vec<(Array, Packed)>,
    seconds: f64,
    /// with [`Comparer::keep_array_spans`], the span of every array of the
    /// run (`--traces`); empty otherwise, and in a saved run, which keeps
    /// only some arrays
    spans: Vec<ArraySpan>,
}

impl Found {
    /// Sequences in the input.
    pub fn sequences(&self) -> usize {
        self.seqs.len()
    }

    /// Families of the input's own run.
    pub fn families(&self) -> usize {
        self.families.len()
    }

    /// Arrays kept in full (copies and bases).
    pub fn kept_arrays(&self) -> usize {
        self.kept.len()
    }

    /// Wall-clock seconds of `find` on the input, or of loading it from a
    /// saved run.
    pub fn seconds(&self) -> f64 {
        self.seconds
    }
}

/// Arrays, copies and bases of one family on one sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Count {
    family: usize,
    seq: usize,
    arrays: usize,
    copies: usize,
    bp: usize,
}

/// Consensus lengths of the arrays a comparison keeps in full: the array's
/// own within `own` (the engine keeps its copies and bases) and its
/// family's within `family` (within reach of the analysed lengths).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Ranges {
    own: (usize, usize),
    family: (usize, usize),
}

impl Ranges {
    pub(super) fn of(c: &Comparer) -> Self {
        let m = 1.0 + c.cp.max_len_diff;
        let family = ((c.cp.min_unit as f64 / m).floor() as usize, (c.cp.max_unit as f64 * m).ceil() as usize);
        Ranges { own: c.kept_range(), family }
    }

    fn keeps(&self, family_len: usize, own_len: usize) -> bool {
        (self.family.0..=self.family.1).contains(&family_len) && (self.own.0..=self.own.1).contains(&own_len)
    }

    fn covers(&self, o: &Ranges) -> bool {
        self.own.0 <= o.own.0 && o.own.1 <= self.own.1 && self.family.0 <= o.family.0 && o.family.1 <= self.family.1
    }
}

/// A run's counts per family and sequence, and the arrays it keeps in full
/// (indices into its arrays, ascending): those [`Ranges::keeps`], with
/// copies and with their bases.
fn select(r: &Report, bases: &[Packed], rg: Ranges) -> (Vec<Count>, Vec<usize>) {
    let mut v: Vec<Count> =
        r.arrays.iter().map(|a| Count { family: a.family, seq: a.seq, arrays: 1, copies: a.n_copies(), bp: a.len() }).collect();
    v.sort_unstable_by_key(|c| (c.family, c.seq));
    let mut counts: Vec<Count> = Vec::new();
    for c in v {
        match counts.last_mut() {
            Some(l) if (l.family, l.seq) == (c.family, c.seq) => {
                l.arrays += 1;
                l.copies += c.copies;
                l.bp += c.bp;
            }
            _ => counts.push(c),
        }
    }
    let kept = (0..r.arrays.len())
        .filter(|&i| {
            let a = &r.arrays[i];
            rg.keeps(r.families[a.family].consensus.len(), a.consensus.len())
                && !a.copies.is_empty()
                && bases.get(i).is_some_and(|b| b.len() == a.len())
        })
        .collect();
    (counts, kept)
}

impl Found {
    /// What a comparison keeping `rg` keeps of run `r` (`bases` parallel to
    /// its arrays) that took `seconds`, with every array's span if `spans`.
    pub(super) fn new(r: Report, mut bases: Vec<Packed>, rg: Ranges, spans: bool, seconds: f64) -> Self {
        let (counts, keep) = select(&r, &bases, rg);
        let spans = if spans {
            let at = |a: &Array| ArraySpan { seq: a.seq as u32, start: a.start as u32, end: a.end as u32, family: a.family as u32 };
            r.arrays.iter().map(at).collect()
        } else {
            Vec::new()
        };
        let mut next = keep.iter().copied().peekable();
        let mut kept = Vec::with_capacity(keep.len());
        for (i, a) in r.arrays.into_iter().enumerate() {
            if next.peek() == Some(&i) {
                next.next();
                kept.push((a, std::mem::take(&mut bases[i])));
            }
        }
        Found { seqs: r.seqs, families: r.families.into_iter().map(|f| f.consensus).collect(), counts, kept, seconds, spans }
    }
}

/// The input a saved run comes from, as its header records it.
#[derive(Clone, Debug, Default)]
pub struct InputMeta {
    /// The input's name: `mmsat compare`'s default name for it.
    pub name: String,
    /// Its path (absolute is best: the run may be compared from anywhere).
    pub path: String,
    /// Its size in bytes (0 when unknown, as for stdin).
    pub size: u64,
    /// The command writing the run (`find`, `compare`).
    pub command: String,
}

/// What a saved run says of itself (its `HEAD` section).
#[derive(Clone, Debug)]
pub struct SavedRun {
    /// The file it was read from.
    pub path: PathBuf,
    /// The mmsat version that wrote it.
    pub mmsat: String,
    /// The command that wrote it: `find` or `compare`.
    pub command: String,
    /// When it was written (seconds since 1970).
    pub created: u64,
    /// The input's name: `mmsat compare`'s default name for it.
    pub name: String,
    /// The input's path when it was found.
    pub input_path: String,
    /// The input's size in bytes (0 when unknown).
    pub input_size: u64,
    /// The input's sequences.
    pub sequences: usize,
    /// Their total length (bp).
    pub bp: u64,
    /// Wall-clock seconds of `find` on the input.
    pub find_seconds: f64,
    /// Engine settings, as [`settings`] lists them.
    settings: Vec<(String, String)>,
    ranges: Ranges,
    /// `--min-unit`, `--max-unit` and `--match-len-diff` that gave `ranges`
    kept_by: (usize, usize, f64),
}

/// Every engine setting that changes arrays or families, by name: those of
/// [`Params`] but the analyses, TRF's statistics, whether copies are kept
/// and batches in flight, none of which changes them.
fn settings(p: &Params) -> Vec<(String, String)> {
    // every field named: a new one must be placed here, as a setting or not
    let Params {
        k,
        max_period,
        scan_window,
        min_hit_frac,
        win2,
        min_len,
        min_copies,
        min_identity,
        cons_k,
        hor_k,
        family_identity,
        chunk,
        short,
        trim_ends,
        diverged,
        keep_copies: _,
        batches_in_flight: _,
        analyses: _,
        tandem_stats: _,
    } = p;
    [
        ("k", k.to_string()),
        ("max_period", max_period.to_string()),
        ("scan_window", scan_window.to_string()),
        ("min_hit_frac", min_hit_frac.to_string()),
        ("win2", win2.to_string()),
        ("min_len", min_len.to_string()),
        ("min_copies", min_copies.to_string()),
        ("min_identity", min_identity.to_string()),
        ("cons_k", cons_k.to_string()),
        ("hor_k", hor_k.to_string()),
        ("family_identity", family_identity.to_string()),
        ("chunk", chunk.to_string()),
        ("short", format!("{short:?}")),
        ("trim_ends", trim_ends.to_string()),
        ("diverged", format!("{diverged:?}")),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect()
}

fn get<'a>(kv: &'a [(String, String)], k: &str) -> Option<&'a str> {
    kv.iter().find(|x| x.0 == k).map(|x| x.1.as_str())
}

/// How the settings of a saved run differ from this run's, one phrase each.
fn differences(saved: &[(String, String)], here: &[(String, String)]) -> Vec<String> {
    let mut out = Vec::new();
    let so = |kv: &[(String, String)]| {
        get(kv, "short") == Some("None") && get(kv, "diverged") == Some("None") && get(kv, "trim_ends") == Some("false")
    };
    let detectors = |s: bool| if s { "--satellites-only" } else { "all three detectors (no --satellites-only)" };
    let mut skip: Vec<&str> = Vec::new();
    if so(saved) != so(here) {
        out.push(format!("{} (this run: {})", detectors(so(saved)), detectors(so(here))));
        skip = vec!["short", "diverged", "trim_ends"];
    }
    let mut keys: Vec<&str> = saved.iter().chain(here).map(|x| x.0.as_str()).collect();
    keys.dedup();
    let mut seen: Vec<&str> = Vec::new();
    for k in keys {
        if skip.contains(&k) || seen.contains(&k) {
            continue;
        }
        seen.push(k);
        let (a, b) = (get(saved, k), get(here, k));
        if a == b {
            continue;
        }
        let v = |x: Option<&str>| x.unwrap_or("(not recorded)").to_string();
        let flag = match k {
            "min_len" => "--min-len",
            "min_copies" => "--min-copies",
            "max_period" => "--max-period",
            "min_identity" => "--min-identity",
            _ => "",
        };
        out.push(if flag.is_empty() {
            format!("{k} = {} (this run: {})", v(a), v(b))
        } else {
            format!("{flag} {} (this run: {flag} {})", v(a), v(b))
        });
    }
    out
}

/// `s` with backslash, tab, CR and LF escaped, for a header value.
fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '\\' => o.push_str("\\\\"),
            '\t' => o.push_str("\\t"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            c => o.push(c),
        }
    }
    o
}

fn unesc(s: &str) -> Result<String, String> {
    let mut o = String::with_capacity(s.len());
    let mut it = s.chars();
    while let Some(c) = it.next() {
        if c != '\\' {
            o.push(c);
            continue;
        }
        o.push(match it.next() {
            Some('\\') => '\\',
            Some('t') => '\t',
            Some('n') => '\n',
            Some('r') => '\r',
            x => return Err(format!("bad escape \\{}", x.map_or(String::new(), String::from))),
        });
    }
    Ok(o)
}

impl Comparer {
    /// Runs the engine on sequences in memory (as [`Comparer::add_sequences`]
    /// does), keeping what the comparison needs of the run.
    pub fn find_sequences(&self, seqs: &[Sequence]) -> Found {
        let t0 = Instant::now();
        let mut e = self.engine();
        e.push(seqs);
        let (r, bases) = e.finish_with_bases();
        Found::new(r, bases, Ranges::of(self), self.spans.is_some(), t0.elapsed().as_secs_f64())
    }

    /// Runs the engine on a file (as [`Comparer::add_file`] does), keeping
    /// what the comparison needs of the run.
    ///
    /// # Errors
    /// As [`crate::find_file`].
    #[cfg(feature = "fasta")]
    pub fn find_file(&self, path: impl AsRef<Path>, o: &crate::ReadOptions) -> io::Result<Found> {
        let t0 = Instant::now();
        let mut e = self.engine();
        crate::input::read_into(path, &mut e, o)?;
        let (r, bases) = e.finish_with_bases();
        Ok(Found::new(r, bases, Ranges::of(self), self.spans.is_some(), t0.elapsed().as_secs_f64()))
    }

    /// Adds an input's run as input `name`; `group` gives each sequence's
    /// group by name (`None` leaves it out). With
    /// [`Comparer::keep_array_spans`] it keeps the spans of the arrays on
    /// grouped sequences, if the run has them (a run found after that call;
    /// not a saved run).
    pub fn add_found(&mut self, name: &str, f: Found, group: impl Fn(&str) -> Option<String>) {
        let Found { seqs, families, counts, kept, seconds, spans } = f;
        let seq_groups: Vec<Option<usize>> = seqs.iter().map(|s| group(&s.name).map(|g| self.group_id(g))).collect();
        if let Some(sp) = self.spans.as_mut() {
            sp.push(spans.into_iter().filter(|s| seq_groups[s.seq as usize].is_some()).collect());
        }
        let grouped_bp = seqs.iter().zip(&seq_groups).filter(|x| x.1.is_some()).map(|x| x.0.len).sum();
        let mut fams: Vec<InFamily> = families.into_iter().map(|c| InFamily { consensus: c, groups: Vec::new(), bp: 0 }).collect();
        let mut n_arrays = 0;
        for c in &counts {
            let Some(g) = seq_groups[c.seq] else { continue };
            n_arrays += c.arrays;
            let f = &mut fams[c.family];
            let gc = match f.groups.iter_mut().find(|x| x.0 == g) {
                Some(x) => &mut x.1,
                None => {
                    f.groups.push((g, GroupCount::default()));
                    &mut f.groups.last_mut().expect("just pushed").1
                }
            };
            gc.add(&GroupCount { arrays: c.arrays, copies: c.copies, bp: c.bp });
            f.bp += c.bp;
        }
        for f in fams.iter_mut() {
            f.groups.sort_unstable_by_key(|x| x.0);
        }
        // the arrays of the input families within reach of the analysed range
        let rg = Ranges::of(self);
        let mut ks = Vec::new();
        let mut by_fam = vec![Vec::new(); fams.len()];
        for (a, b) in kept {
            let Some(g) = seq_groups[a.seq] else { continue };
            if !rg.keeps(fams[a.family].consensus.len(), a.consensus.len()) {
                continue;
            }
            by_fam[a.family].push(ks.len() as u32);
            ks.push(Kept { a, group: g, bases: b });
        }
        let info = InputInfo {
            name: name.to_string(),
            bp: seqs.iter().map(|s| s.len).sum(),
            seq_names: seqs.into_iter().map(|s| s.name).collect(),
            seq_groups,
            grouped_bp,
            arrays: n_arrays,
            families: fams.len(),
            seconds,
        };
        let run_family = (0..fams.len()).collect();
        self.inputs.push(Input { info, fams, kept: ks, by_fam, run_family });
    }

    /// The header of a saved run from this comparer's settings.
    fn head(&self, input: &InputMeta, seqs: &[SeqInfo], seconds: f64) -> String {
        let rg = Ranges::of(self);
        let created = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs());
        let mut kv: Vec<(String, String)> = vec![
            ("mmsat".into(), VERSION.into()),
            ("command".into(), input.command.clone()),
            ("created".into(), created.to_string()),
            ("input.name".into(), input.name.clone()),
            ("input.path".into(), input.path.clone()),
            ("input.size".into(), input.size.to_string()),
            ("input.sequences".into(), seqs.len().to_string()),
            ("input.bp".into(), seqs.iter().map(|s| s.len as u64).sum::<u64>().to_string()),
            ("find.seconds".into(), format!("{seconds:.3}")),
            ("kept.own".into(), format!("{} {}", rg.own.0, rg.own.1)),
            ("kept.family".into(), format!("{} {}", rg.family.0, rg.family.1)),
            ("kept.min_unit".into(), self.cp.min_unit.to_string()),
            ("kept.max_unit".into(), self.cp.max_unit.to_string()),
            ("kept.match_len_diff".into(), self.cp.max_len_diff.to_string()),
        ];
        kv.extend(settings(&self.p).into_iter().map(|(k, v)| (format!("setting.{k}"), v)));
        kv.iter().map(|(k, v)| format!("{k}\t{}\n", esc(v))).collect()
    }

    /// Writes `f` to `path` as a saved run of `input` (through a temporary
    /// file beside it, renamed when complete); returns its size in bytes.
    ///
    /// # Errors
    /// When the file cannot be written.
    pub fn save_found(&self, f: &Found, path: impl AsRef<Path>, input: &InputMeta) -> io::Result<u64> {
        write_run(path.as_ref(), &self.sections_of(f, input))
    }

    /// A saved run's sections for `f`.
    fn sections_of(&self, f: &Found, input: &InputMeta) -> Vec<Vec<u8>> {
        let fams: Vec<&[u8]> = f.families.iter().map(|c| c.as_slice()).collect();
        let kept: Vec<(&Array, &Packed)> = f.kept.iter().map(|(a, b)| (a, b)).collect();
        sections(&self.head(input, &f.seqs, f.seconds), &f.seqs, &fams, &f.counts, &kept)
    }

    /// Makes `e` (an engine with `find`'s settings, which may differ from
    /// this comparer's only in what `settings` leaves out) keep what a
    /// saved run needs, for [`Comparer::finish_saving`].
    pub fn keep_for_saving(&self, e: &mut Engine) {
        let (lo, hi) = self.kept_range();
        e.keep_bases(lo, hi);
    }

    /// Finishes `e` (made ready by [`Comparer::keep_for_saving`]), writes
    /// its run to `path` as a saved run of `input`, and returns the report
    /// and the saved run's size in bytes; `t0` is when the run started.
    ///
    /// # Errors
    /// When the file cannot be written.
    pub fn finish_saving(&self, e: Engine, path: impl AsRef<Path>, input: &InputMeta, t0: Instant) -> io::Result<(Report, u64)> {
        let (r, bases) = e.finish_with_bases();
        let secs = t0.elapsed().as_secs_f64();
        // with TRF's statistics the report holds every array's bases
        let b: &[Packed] = match &r.bases {
            Some(b) if bases.is_empty() => b,
            _ => &bases,
        };
        let (counts, keep) = select(&r, b, Ranges::of(self));
        let fams: Vec<&[u8]> = r.families.iter().map(|f| f.consensus.as_slice()).collect();
        let kept: Vec<(&Array, &Packed)> = keep.iter().map(|&i| (&r.arrays[i], &b[i])).collect();
        let n = write_run(path.as_ref(), &sections(&self.head(input, &r.seqs, secs), &r.seqs, &fams, &counts, &kept))?;
        Ok((r, n))
    }

    /// Whether saved run `s` can join this comparison: made by this mmsat
    /// version (or any, with `any_version`), with the same engine settings,
    /// keeping the arrays of every consensus length this comparison needs.
    ///
    /// # Errors
    /// [`io::ErrorKind::InvalidInput`], saying what differs.
    pub fn check_saved(&self, s: &SavedRun, any_version: bool) -> io::Result<()> {
        let bad = |m: String| Err(io::Error::new(io::ErrorKind::InvalidInput, format!("{}: {m}", s.path.display())));
        if s.mmsat != VERSION && !any_version {
            return bad(format!(
                "saved run of mmsat {}, and this is mmsat {VERSION}, whose find may give other arrays: run find again, or give --any-version",
                s.mmsat
            ));
        }
        let d = differences(&s.settings, &settings(&self.p));
        if !d.is_empty() {
            return bad(format!("saved run made with {}: compare with the settings it was made with, or run find again", d.join(", ")));
        }
        let need = Ranges::of(self);
        if !s.ranges.covers(&need) {
            let (u0, u1, m) = s.kept_by;
            return bad(format!(
                "saved run keeps the arrays of families of {} to {} bp (made with --min-unit {u0} --max-unit {u1} --match-len-diff {m}), and this comparison needs {} to {} bp: save the runs with this comparison's settings (mmsat compare --save-runs)",
                s.ranges.family.0, s.ranges.family.1, need.family.0, need.family.1
            ));
        }
        Ok(())
    }
}

/// A saved run's sections, in [`ORDER`].
fn sections(head: &str, seqs: &[SeqInfo], fams: &[&[u8]], counts: &[Count], kept: &[(&Array, &Packed)]) -> Vec<Vec<u8>> {
    let mut sections: Vec<Vec<u8>> = Vec::with_capacity(ORDER.len());
    sections.push(head.as_bytes().to_vec());
    let mut w = W::default();
    w.uvar(seqs.len());
    for s in seqs {
        w.bytes(s.name.as_bytes());
        w.uvar(s.len);
    }
    sections.push(w.0);
    let mut w = W::default();
    w.uvar(fams.len());
    for c in fams {
        w.codes(c);
    }
    sections.push(w.0);
    let mut w = W::default();
    w.uvar(counts.len());
    let mut prev = 0;
    for c in counts {
        w.uvar(c.family - prev);
        prev = c.family;
        for x in [c.seq, c.arrays, c.copies, c.bp] {
            w.uvar(x);
        }
    }
    sections.push(w.0);
    let mut w = W::default();
    w.uvar(kept.len());
    for &(a, b) in kept {
        put_array(&mut w, a, b);
    }
    sections.push(w.0);
    sections.push(Vec::new());
    sections
}

/// Writes the magic number, the format and `sections` to `out`; returns the
/// bytes written.
fn write_sections(out: &mut impl Write, sections: &[Vec<u8>]) -> io::Result<u64> {
    out.write_all(&MAGIC)?;
    out.write_all(&FORMAT.to_le_bytes())?;
    let mut n = (MAGIC.len() + 4) as u64;
    for (tag, s) in ORDER.iter().zip(sections) {
        out.write_all(tag)?;
        out.write_all(&(s.len() as u64).to_le_bytes())?;
        out.write_all(&checksum(s).to_le_bytes())?;
        out.write_all(s)?;
        n += (SECTION_HEAD + s.len()) as u64;
    }
    Ok(n)
}

/// Writes a saved run to `path` through `path.tmp`, renamed when complete;
/// returns its size.
fn write_run(path: &Path, sections: &[Vec<u8>]) -> io::Result<u64> {
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    let mut out = io::BufWriter::new(std::fs::File::create(&tmp)?);
    let n = write_sections(&mut out, sections)?;
    out.into_inner().map_err(|e| e.into_error())?.sync_all()?;
    std::fs::rename(&tmp, path)?;
    Ok(n)
}

/// A 64-bit checksum of a section's bytes: not cryptographic, but a change
/// within one 8-byte word always changes it (each step is a bijection).
fn checksum(b: &[u8]) -> u64 {
    const M: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut h = (b.len() as u64).wrapping_mul(M);
    let mut it = b.chunks_exact(8);
    for c in &mut it {
        let w = u64::from_le_bytes(c.try_into().expect("8 bytes"));
        h = (h ^ w).wrapping_mul(M).rotate_left(29);
    }
    let mut last = [0u8; 8];
    last[..it.remainder().len()].copy_from_slice(it.remainder());
    h = (h ^ u64::from_le_bytes(last)).wrapping_mul(M);
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^= h >> 33;
    h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    h ^ (h >> 33)
}

fn zigzag(x: i64) -> u64 {
    ((x << 1) ^ (x >> 63)) as u64
}

fn unzigzag(u: u64) -> i64 {
    ((u >> 1) as i64) ^ -((u & 1) as i64)
}

/// A section being written.
#[derive(Default)]
struct W(Vec<u8>);

impl W {
    fn u8(&mut self, x: u8) {
        self.0.push(x);
    }

    fn var(&mut self, mut x: u64) {
        while x >= 0x80 {
            self.0.push(x as u8 | 0x80);
            x >>= 7;
        }
        self.0.push(x as u8);
    }

    fn uvar(&mut self, x: usize) {
        self.var(x as u64);
    }

    fn f64(&mut self, x: f64) {
        self.0.extend_from_slice(&x.to_bits().to_le_bytes());
    }

    fn bytes(&mut self, b: &[u8]) {
        self.uvar(b.len());
        self.0.extend_from_slice(b);
    }

    /// Codes (0–3, or [`NB`]): two bits each when none is [`NB`] (flag 0),
    /// else a byte each (flag 1).
    fn codes(&mut self, c: &[u8]) {
        self.uvar(c.len());
        if c.iter().all(|&x| x < 4) {
            self.u8(0);
            for ch in c.chunks(4) {
                self.u8(ch.iter().enumerate().fold(0u8, |b, (k, &x)| b | (x << (2 * k))));
            }
        } else {
            self.u8(1);
            self.0.extend_from_slice(c);
        }
    }
}

/// An array kept in full and its bases (every field: a new one must be
/// written here, and read in [`get_array`]).
fn put_array(w: &mut W, a: &Array, b: &Packed) {
    let Array {
        seq,
        start,
        end,
        consensus,
        consensus_family,
        hor_unit,
        period_est,
        copies,
        summary,
        score,
        family,
        strand,
        hor,
        gc,
        detector,
        stats,
    } = a;
    w.uvar(*seq);
    w.uvar(*start);
    w.uvar(end - start);
    w.codes(consensus);
    w.codes(consensus_family);
    match hor_unit {
        None => w.u8(0),
        Some(h) => {
            w.u8(1);
            w.codes(h);
        }
    }
    let PeriodEst { top, fund, mult, top_count, n } = *period_est;
    for x in [top, fund, mult, top_count, n] {
        w.var(x as u64);
    }
    w.uvar(copies.len());
    let mut prev = *start as i64;
    for &MonomerCopy { start: cs, end: ce, cost } in copies {
        w.var(zigzag(cs as i64 - prev));
        w.var(zigzag(ce as i64 - cs as i64));
        w.var(cost as u64);
        prev = ce as i64;
    }
    match summary {
        None => w.u8(0),
        Some(CopySummary { n, period, identity, identity_median }) => {
            w.u8(1);
            w.uvar(*n);
            w.var(*period as u64);
            w.f64(*identity);
            w.f64(*identity_median);
        }
    }
    w.f64(*score);
    w.uvar(*family);
    w.u8(*strand as u8);
    match hor {
        None => w.u8(0),
        Some(Hor { mult, unit_bp, fraction, sim, background, k }) => {
            w.u8(1);
            w.var(*mult as u64);
            w.var(*unit_bp as u64);
            w.f64(*fraction);
            w.f64(*sim);
            w.f64(*background);
            w.uvar(*k);
        }
    }
    w.f64(*gc);
    w.u8(match detector {
        Detector::Satellite => 0,
        Detector::Short => 1,
        Detector::Diverged => 2,
    });
    match stats {
        None => w.u8(0),
        Some(AlnStats { score, matches, mismatches, insertions, deletions }) => {
            w.u8(1);
            w.var(zigzag(*score as i64));
            for x in [matches, mismatches, insertions, deletions] {
                w.var(*x as u64);
            }
        }
    }
    // the bases: runs of NB, then the words
    let (bits, ns) = b.parts();
    w.uvar(ns.len());
    let mut p = 0u32;
    for &(x, y) in ns {
        w.var((x - p) as u64);
        w.var((y - x) as u64);
        p = y;
    }
    for x in bits {
        w.0.extend_from_slice(&x.to_le_bytes());
    }
}

/// A section being read: every read checks that the bytes are there and
/// every count that its items can fit in what is left, so a damaged file
/// gives an error, never a panic or a huge allocation.
struct R<'a> {
    b: &'a [u8],
    at: usize,
}

type Res<T> = Result<T, String>;

impl<'a> R<'a> {
    fn left(&self) -> usize {
        self.b.len() - self.at
    }

    fn take(&mut self, n: usize) -> Res<&'a [u8]> {
        if n > self.left() {
            return Err(format!("ends {} bytes early", n - self.left()));
        }
        let s = &self.b[self.at..self.at + n];
        self.at += n;
        Ok(s)
    }

    fn u8(&mut self) -> Res<u8> {
        Ok(self.take(1)?[0])
    }

    fn flag(&mut self) -> Res<bool> {
        match self.u8()? {
            0 => Ok(false),
            1 => Ok(true),
            x => Err(format!("flag {x}")),
        }
    }

    fn var(&mut self) -> Res<u64> {
        let mut x = 0u64;
        for i in 0..10 {
            let b = self.u8()?;
            if i == 9 && b > 1 {
                break;
            }
            x |= ((b & 0x7f) as u64) << (7 * i);
            if b < 0x80 {
                return Ok(x);
            }
        }
        Err("a number of more than 64 bits".into())
    }

    /// A number of at most `max`.
    fn num(&mut self, max: u64, what: &str) -> Res<usize> {
        let x = self.var()?;
        if x > max {
            return Err(format!("{what} {x}, over {max}"));
        }
        usize::try_from(x).map_err(|_| format!("{what} {x}"))
    }

    fn u32(&mut self, what: &str) -> Res<u32> {
        Ok(self.num(u32::MAX as u64, what)? as u32)
    }

    /// A count of items of at least `min` bytes each.
    fn count(&mut self, min: usize, what: &str) -> Res<usize> {
        let n = self.var()?;
        if n > (self.left() / min.max(1)) as u64 {
            return Err(format!("{n} {what} in {} bytes", self.left()));
        }
        Ok(n as usize)
    }

    fn f64(&mut self) -> Res<f64> {
        Ok(f64::from_bits(u64::from_le_bytes(self.take(8)?.try_into().expect("8 bytes"))))
    }

    fn codes(&mut self, what: &str) -> Res<Vec<u8>> {
        let n = self.var()?;
        if self.flag()? {
            if n > self.left() as u64 {
                return Err(format!("{what}: {n} codes in {} bytes", self.left()));
            }
            let s = self.take(n as usize)?;
            if s.iter().any(|&c| c > NB) {
                return Err(format!("{what}: a code over {NB}"));
            }
            Ok(s.to_vec())
        } else {
            if n.div_ceil(4) > self.left() as u64 {
                return Err(format!("{what}: {n} codes in {} bytes", self.left()));
            }
            let n = n as usize;
            let s = self.take(n.div_ceil(4))?;
            Ok((0..n).map(|i| (s[i / 4] >> (2 * (i % 4))) & 3).collect())
        }
    }

    fn done(&self) -> Res<()> {
        if self.left() > 0 {
            return Err(format!("{} bytes left over", self.left()));
        }
        Ok(())
    }
}

/// Reads an array written by [`put_array`], checking it against the
/// sequences and the number of families.
fn get_array(r: &mut R, seqs: &[SeqInfo], n_fams: usize) -> Res<(Array, Packed)> {
    let seq = r.var()?;
    let Some(s) = seqs.get(seq as usize).filter(|_| seq < seqs.len() as u64) else {
        return Err(format!("array on sequence {seq} of {}", seqs.len()));
    };
    let seq = seq as usize;
    let start = r.num(MAX_SEQ as u64, "array start")?;
    let len = r.num(MAX_SEQ as u64, "array length")?;
    let end = start + len;
    if end > s.len {
        return Err(format!("array {start}-{end} on a sequence of {} bp", s.len));
    }
    let consensus = r.codes("consensus")?;
    if consensus.is_empty() {
        return Err("an empty consensus".into());
    }
    let consensus_family = r.codes("consensus")?;
    let hor_unit = if r.flag()? { Some(r.codes("HOR unit")?) } else { None };
    let period_est = PeriodEst {
        top: r.u32("period")?,
        fund: r.u32("period")?,
        mult: r.u32("period")?,
        top_count: r.u32("period")?,
        n: r.u32("period")?,
    };
    let nc = r.count(3, "copies")?;
    if nc == 0 {
        return Err("an array without copies".into());
    }
    let mut copies = Vec::with_capacity(nc);
    let mut prev = start as i64;
    for _ in 0..nc {
        let cs = prev.checked_add(unzigzag(r.var()?));
        let ce = cs.and_then(|cs| cs.checked_add(unzigzag(r.var().ok()?)));
        let (Some(cs), Some(ce)) = (cs, ce) else { return Err("a copy out of range".into()) };
        if cs < 0 || ce < cs || ce > u32::MAX as i64 || (ce as usize) < start || cs as usize > end {
            return Err(format!("copy {cs}-{ce} of array {start}-{end}"));
        }
        copies.push(MonomerCopy { start: cs as u32, end: ce as u32, cost: r.u32("copy cost")? });
        prev = ce;
    }
    let summary = if r.flag()? {
        Some(CopySummary {
            n: r.num(u32::MAX as u64, "copies")?,
            period: r.u32("period")?,
            identity: r.f64()?,
            identity_median: r.f64()?,
        })
    } else {
        None
    };
    let score = r.f64()?;
    let family = r.var()?;
    if family >= n_fams as u64 {
        return Err(format!("array of family {family} of {n_fams}"));
    }
    let strand = r.flag()?;
    let hor = if r.flag()? {
        Some(Hor {
            mult: r.u32("HOR")?,
            unit_bp: r.u32("HOR")?,
            fraction: r.f64()?,
            sim: r.f64()?,
            background: r.f64()?,
            k: r.num(u32::MAX as u64, "HOR k")?,
        })
    } else {
        None
    };
    let gc = r.f64()?;
    let detector = match r.u8()? {
        0 => Detector::Satellite,
        1 => Detector::Short,
        2 => Detector::Diverged,
        x => return Err(format!("detector {x}")),
    };
    let stats = if r.flag()? {
        let score = unzigzag(r.var()?);
        let score = i32::try_from(score).map_err(|_| format!("score {score}"))?;
        Some(AlnStats {
            score,
            matches: r.u32("matches")?,
            mismatches: r.u32("mismatches")?,
            insertions: r.u32("insertions")?,
            deletions: r.u32("deletions")?,
        })
    } else {
        None
    };
    let nr = r.count(2, "runs of N")?;
    let mut ns = Vec::with_capacity(nr);
    let mut p = 0u64;
    for _ in 0..nr {
        let x = p + r.var()?.min(u32::MAX as u64);
        let y = x + r.var()?.min(u32::MAX as u64);
        if y <= x || y > len as u64 {
            return Err(format!("a run of N at {x}-{y} in {len} bases"));
        }
        ns.push((x as u32, y as u32));
        p = y;
    }
    let words = len.div_ceil(32);
    if words > r.left() / 8 {
        return Err(format!("{len} bases in {} bytes", r.left()));
    }
    let bits = r.take(words * 8)?.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().expect("8 bytes"))).collect();
    let a = Array {
        seq,
        start,
        end,
        consensus,
        consensus_family,
        hor_unit,
        period_est,
        copies,
        summary,
        score,
        family: family as usize,
        strand,
        hor,
        gc,
        detector,
        stats,
    };
    Ok((a, Packed::from_parts(bits, len, ns)))
}

/// Whether bytes start a saved run.
#[derive(Debug, PartialEq, Eq)]
enum Sniff {
    /// no: some other file
    Not,
    Yes,
    /// a prefix of the magic number
    Short,
    /// its first five bytes, then others
    Damaged,
}

fn sniff(b: &[u8]) -> Sniff {
    if b.len() >= MAGIC.len() {
        if b[..MAGIC.len()] == MAGIC {
            Sniff::Yes
        } else if b[..5] == MAGIC[..5] {
            Sniff::Damaged
        } else {
            Sniff::Not
        }
    } else if !b.is_empty() && MAGIC.starts_with(b) {
        Sniff::Short
    } else {
        Sniff::Not
    }
}

fn invalid(path: &Path, m: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("{}: {m}", path.display()))
}

/// The start of a file that is a saved run: `Ok(false)` when it is not
/// one, an error when it is one but damaged or of another format.
fn check_start(path: &Path, b: &[u8]) -> io::Result<bool> {
    match sniff(b) {
        Sniff::Not => return Ok(false),
        Sniff::Short => return Err(invalid(path, "truncated saved run: the file ends inside its magic number")),
        Sniff::Damaged => {
            return Err(invalid(path, "damaged saved run: its magic number is wrong (was it copied as text?)"));
        }
        Sniff::Yes => {}
    }
    if b.len() < MAGIC.len() + 4 {
        return Err(invalid(path, "truncated saved run: the file ends inside its format version"));
    }
    let v = u32::from_le_bytes(b[8..12].try_into().expect("4 bytes"));
    if v != FORMAT {
        return Err(invalid(
            path,
            format!(
                "saved run of format version {v}, and this mmsat ({VERSION}) reads version {FORMAT} only: {}",
                if v > FORMAT { "use the mmsat that made it, or a newer one" } else { "run find again with this mmsat" }
            ),
        ));
    }
    Ok(true)
}

fn parse_head(text: &[u8], path: &Path) -> Res<SavedRun> {
    let text = std::str::from_utf8(text).map_err(|_| "the header is not UTF-8".to_string())?;
    let mut kv: Vec<(String, String)> = Vec::new();
    for line in text.lines() {
        let (k, v) = line.split_once('\t').ok_or_else(|| format!("header line without a tab: {line}"))?;
        kv.push((k.to_string(), unesc(v)?));
    }
    let s = |k: &str| get(&kv, k).map(str::to_string).ok_or_else(|| format!("no {k} in the header"));
    let n = |k: &str| s(k)?.parse::<u64>().map_err(|_| format!("header {k} is not a number"));
    let f = |k: &str| s(k)?.parse::<f64>().map_err(|_| format!("header {k} is not a number"));
    let pair = |k: &str| -> Res<(usize, usize)> {
        let v = s(k)?;
        let mut it = v.split(' ').map(|x| x.parse::<usize>());
        match (it.next(), it.next(), it.next()) {
            (Some(Ok(a)), Some(Ok(b)), None) => Ok((a, b)),
            _ => Err(format!("header {k} is not two numbers")),
        }
    };
    Ok(SavedRun {
        path: path.to_path_buf(),
        mmsat: s("mmsat")?,
        command: s("command")?,
        created: n("created")?,
        name: s("input.name")?,
        input_path: s("input.path")?,
        input_size: n("input.size")?,
        sequences: n("input.sequences")? as usize,
        bp: n("input.bp")?,
        find_seconds: f("find.seconds")?,
        settings: kv.iter().filter_map(|(k, v)| k.strip_prefix("setting.").map(|k| (k.to_string(), v.clone()))).collect(),
        ranges: Ranges { own: pair("kept.own")?, family: pair("kept.family")? },
        kept_by: (n("kept.min_unit")? as usize, n("kept.max_unit")? as usize, f("kept.match_len_diff")?),
    })
}

fn tag_str(t: &[u8]) -> String {
    String::from_utf8_lossy(t).trim_end().to_string()
}

impl SavedRun {
    /// The header of the file at `path` when it is a saved run (it starts
    /// with [`MAGIC`]); `None` when it is not (a sequence file, say).
    ///
    /// # Errors
    /// When the file cannot be read, or is a saved run that is truncated,
    /// damaged or of another format.
    pub fn probe(path: impl AsRef<Path>) -> io::Result<Option<SavedRun>> {
        let path = path.as_ref();
        let mut f = std::fs::File::open(path)?;
        let mut b = Vec::with_capacity(MAGIC.len() + 4 + SECTION_HEAD);
        (&mut f).take((MAGIC.len() + 4 + SECTION_HEAD) as u64).read_to_end(&mut b)?;
        if !check_start(path, &b)? {
            return Ok(None);
        }
        let truncated = || invalid(path, "truncated saved run: the file ends inside section HEAD");
        if b.len() < MAGIC.len() + 4 + SECTION_HEAD {
            return Err(truncated());
        }
        let h = &b[MAGIC.len() + 4..];
        if h[..4] != ORDER[0] {
            return Err(invalid(path, "damaged saved run: it does not start with section HEAD"));
        }
        let len = u64::from_le_bytes(h[4..12].try_into().expect("8 bytes"));
        let sum = u64::from_le_bytes(h[12..20].try_into().expect("8 bytes"));
        if len > MAX_HEAD {
            return Err(invalid(path, format!("damaged saved run: section HEAD of {len} bytes")));
        }
        let mut text = Vec::with_capacity(len as usize);
        f.take(len).read_to_end(&mut text)?;
        if (text.len() as u64) < len {
            return Err(truncated());
        }
        if checksum(&text) != sum {
            return Err(invalid(path, "damaged saved run: section HEAD fails its checksum"));
        }
        parse_head(&text, path).map(Some).map_err(|m| invalid(path, format!("damaged saved run: {m}")))
    }

    /// The saved run at `path`, header and run, each section checked; the
    /// run's [`Found::seconds`] is the time it took to load.
    ///
    /// # Errors
    /// When the file cannot be read, is not a saved run, or is one that is
    /// truncated, damaged or of another format.
    pub fn load(path: impl AsRef<Path>) -> io::Result<(SavedRun, Found)> {
        let t0 = Instant::now();
        let path = path.as_ref();
        let data = std::fs::read(path)?;
        let (h, mut f) = decode(&data, path)?;
        f.seconds = t0.elapsed().as_secs_f64();
        Ok((h, f))
    }
}

/// A whole saved run from its bytes.
fn decode(data: &[u8], path: &Path) -> io::Result<(SavedRun, Found)> {
    if !check_start(path, data)? {
        return Err(invalid(path, "not a saved run (it does not start with mmsat's magic number)"));
    }
    let mut at = MAGIC.len() + 4;
    let mut next = 0;
    let mut head = None;
    let mut seqs: Vec<SeqInfo> = Vec::new();
    let mut families: Vec<Vec<u8>> = Vec::new();
    let mut counts: Vec<Count> = Vec::new();
    let mut kept: Vec<(Array, Packed)> = Vec::new();
    loop {
        let left = data.len() - at;
        if left < SECTION_HEAD {
            let what = if left == 0 { "before section" } else { "inside the header of section" };
            let tag = ORDER.get(next).map_or("END".to_string(), |t| tag_str(t));
            return Err(invalid(path, format!("truncated saved run: the file ends {what} {tag}")));
        }
        let tag: [u8; 4] = data[at..at + 4].try_into().expect("4 bytes");
        let len = u64::from_le_bytes(data[at + 4..at + 12].try_into().expect("8 bytes"));
        let sum = u64::from_le_bytes(data[at + 12..at + 20].try_into().expect("8 bytes"));
        at += SECTION_HEAD;
        if len > (data.len() - at) as u64 {
            return Err(invalid(path, format!("truncated saved run: the file ends inside section {}", tag_str(&tag))));
        }
        let body = &data[at..at + len as usize];
        at += len as usize;
        if checksum(body) != sum {
            return Err(invalid(path, format!("damaged saved run: section {} fails its checksum", tag_str(&tag))));
        }
        if tag[0].is_ascii_lowercase() {
            continue;
        }
        if ORDER.get(next) != Some(&tag) {
            let m = if ORDER.contains(&tag) {
                format!("damaged saved run: section {} out of place", tag_str(&tag))
            } else {
                format!("saved run with section {}, which this mmsat ({VERSION}) does not know", tag_str(&tag))
            };
            return Err(invalid(path, m));
        }
        next += 1;
        let bad = |m: String| invalid(path, format!("damaged saved run: section {}: {m}", tag_str(&tag)));
        let mut r = R { b: body, at: 0 };
        match &tag {
            b"HEAD" => head = Some(parse_head(body, path).map_err(bad)?),
            b"SEQS" => seqs = get_seqs(&mut r).map_err(bad)?,
            b"FAMS" => {
                let n = r.count(2, "families").map_err(bad)?;
                families = Vec::with_capacity(n);
                for _ in 0..n {
                    let c = r.codes("family consensus").map_err(bad)?;
                    if c.is_empty() {
                        return Err(bad("an empty family consensus".into()));
                    }
                    families.push(c);
                }
                r.done().map_err(bad)?;
            }
            b"CNTS" => counts = get_counts(&mut r, &seqs, families.len()).map_err(bad)?,
            b"ARRS" => {
                let n = r.count(40, "arrays").map_err(bad)?;
                kept = Vec::with_capacity(n);
                for _ in 0..n {
                    kept.push(get_array(&mut r, &seqs, families.len()).map_err(bad)?);
                }
                r.done().map_err(bad)?;
            }
            _ => {
                // END
                if at != data.len() {
                    return Err(invalid(path, format!("damaged saved run: {} bytes after section END", data.len() - at)));
                }
                break;
            }
        }
    }
    let head = head.expect("HEAD comes first");
    if head.sequences != seqs.len() {
        return Err(invalid(path, format!("damaged saved run: {} sequences, and the header says {}", seqs.len(), head.sequences)));
    }
    Ok((head, Found { seqs, families, counts, kept, seconds: 0.0, spans: Vec::new() }))
}

/// The largest total of an input's sequence lengths, or of its arrays',
/// copies' or bases' counts, that a saved run may hold: far from overflow
/// when the counts of many inputs are summed.
const MAX_TOTAL: u64 = 1 << 50;

fn get_seqs(r: &mut R) -> Res<Vec<SeqInfo>> {
    let n = r.count(2, "sequences")?;
    let mut v = Vec::with_capacity(n);
    let mut total = 0u64;
    for _ in 0..n {
        let l = r.count(1, "bytes of a name")?;
        let name = String::from_utf8(r.take(l)?.to_vec()).map_err(|_| "a sequence name that is not UTF-8".to_string())?;
        let len = r.num(MAX_SEQ as u64, "sequence length")?;
        total += len as u64;
        if total > MAX_TOTAL {
            return Err("sequences too long".into());
        }
        v.push(SeqInfo { name, len });
    }
    r.done()?;
    Ok(v)
}

fn get_counts(r: &mut R, seqs: &[SeqInfo], n_fams: usize) -> Res<Vec<Count>> {
    let n = r.count(5, "counts")?;
    let mut v: Vec<Count> = Vec::with_capacity(n);
    let mut family = 0u64;
    let mut sums = [0u64; 3];
    for _ in 0..n {
        family = family.saturating_add(r.var()?);
        let seq = r.var()?;
        if family >= n_fams as u64 || seq >= seqs.len() as u64 {
            return Err(format!("count of family {family} of {n_fams} on sequence {seq} of {}", seqs.len()));
        }
        let (arrays, copies, bp) = (r.num(MAX_TOTAL, "arrays")?, r.num(MAX_TOTAL, "copies")?, r.num(MAX_TOTAL, "bp")?);
        if arrays == 0 {
            return Err("a count of no arrays".into());
        }
        for (s, x) in sums.iter_mut().zip([arrays, copies, bp]) {
            *s += x as u64;
            if *s > MAX_TOTAL {
                return Err("counts too large".into());
            }
        }
        v.push(Count { family: family as usize, seq: seq as usize, arrays, copies, bp });
    }
    r.done()?;
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compare::CompareParams;

    /// A small run: three sequences with arrays of a 171 bp monomer and a
    /// 61 bp one, between random flanks, and one with an N.
    fn small() -> (Comparer, Found) {
        let mut x = 0x5a_7e_d0u64;
        let mut base = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x % 4) as usize]
        };
        let m1: Vec<u8> = (0..171).map(|_| base()).collect();
        let m2: Vec<u8> = (0..61).map(|_| base()).collect();
        let mut seqs = Vec::new();
        for i in 0..3 {
            let mut s: Vec<u8> = (0..3000).map(|_| base()).collect();
            for _ in 0..30 {
                s.extend(m1.iter().map(|&b| if base() == b'A' && base() == b'C' { base() } else { b }));
            }
            s.extend((0..2000).map(|_| base()));
            for _ in 0..40 {
                s.extend(m2.iter().map(|&b| if base() == b'A' && base() == b'C' { base() } else { b }));
            }
            if i == 1 {
                s[4000] = b'N';
            }
            s.extend((0..3000).map(|_| base()));
            seqs.push(Sequence::from_ascii(format!("chr{}", i + 1), &s));
        }
        let c = Comparer::new(Params::default(), CompareParams::default());
        let f = c.find_sequences(&seqs);
        (c, f)
    }

    /// The bytes of `f` saved by `c`.
    fn bytes(c: &Comparer, f: &Found) -> Vec<u8> {
        let meta = InputMeta { name: "small".into(), path: "/data/small.fa".into(), size: 123, command: "test".into() };
        let mut b = Vec::new();
        write_sections(&mut b, &c.sections_of(f, &meta)).unwrap();
        b
    }

    /// Written, read back and written again, a run gives the same bytes, and
    /// the header what was given.
    #[test]
    fn a_run_reads_back_as_written() {
        let (c, f) = small();
        assert!(f.kept_arrays() >= 3 && f.families() >= 2, "{f:?}");
        assert!(f.kept.iter().any(|(_, b)| !b.parts().1.is_empty()), "an N in the kept bases");
        let b = bytes(&c, &f);
        let (h, g) = decode(&b, Path::new("a.mmrun")).unwrap();
        assert_eq!((h.name.as_str(), h.input_path.as_str(), h.input_size, h.sequences), ("small", "/data/small.fa", 123, 3));
        assert_eq!(h.mmsat, VERSION);
        c.check_saved(&h, false).unwrap();
        let b2 = bytes(&c, &g);
        // the same but for the time written in the header
        let cut = |b: &[u8]| {
            let (h, rest) = b.split_at(12 + SECTION_HEAD);
            let hl = u64::from_le_bytes(h[16..24].try_into().unwrap()) as usize;
            rest[hl..].to_vec()
        };
        assert_eq!(cut(&b), cut(&b2));
        let pieces = |f: &Found| {
            let k: Vec<String> = f.kept.iter().map(|(a, p)| {
                let mut v = Vec::new();
                p.unpack_into(&mut v);
                format!("{a:?} {v:?}")
            }).collect();
            (format!("{:?} {:?} {:?}", f.seqs, f.families, f.counts), k)
        };
        assert_eq!(pieces(&f), pieces(&g));
    }

    /// Every truncation and every changed byte gives an error, never a
    /// panic.
    #[test]
    fn damaged_runs_are_errors() {
        let (c, f) = small();
        let b = bytes(&c, &f);
        let p = Path::new("d.mmrun");
        for n in 0..b.len() {
            let e = decode(&b[..n], p).err().unwrap_or_else(|| panic!("truncated at {n} reads"));
            let m = e.to_string();
            assert!(m.contains("truncated") || (n < 5 && m.contains("not a saved run")), "at {n}: {m}");
        }
        for i in (0..b.len()).filter(|i| i < &300 || i % 5 == 0) {
            let mut d = b.clone();
            d[i] ^= 0x10;
            assert!(decode(&d, p).is_err(), "byte {i} changed reads");
        }
        // trailing bytes, another format, a lost CR
        let mut d = b.clone();
        d.push(0);
        assert!(decode(&d, p).unwrap_err().to_string().contains("after section END"));
        let mut d = b.clone();
        d[8] = 2;
        assert!(decode(&d, p).unwrap_err().to_string().contains("format version 2"));
        let d: Vec<u8> = b.iter().enumerate().filter(|x| x.0 != 6).map(|x| *x.1).collect();
        assert!(decode(&d, p).unwrap_err().to_string().contains("magic number is wrong"));
    }

    /// A saved run of another version, other settings or another range of
    /// lengths is refused, naming what differs.
    #[test]
    fn other_versions_and_settings_are_refused() {
        let (c, f) = small();
        let b = bytes(&c, &f);
        let (h, _) = decode(&b, Path::new("s.mmrun")).unwrap();
        let mut old = h.clone();
        old.mmsat = "0.0.1".into();
        let e = c.check_saved(&old, false).unwrap_err().to_string();
        assert!(e.contains("saved run of mmsat 0.0.1") && e.contains("--any-version"), "{e}");
        c.check_saved(&old, true).unwrap();
        let other = Comparer::new(Params { min_len: 500, ..Params::satellites_only() }, CompareParams::default());
        let e = other.check_saved(&h, false).unwrap_err().to_string();
        assert!(e.contains("all three detectors (no --satellites-only) (this run: --satellites-only)") && e.contains("--min-len 1000 (this run: --min-len 500)"), "{e}");
        // narrower lengths are within what was kept; wider ones are not
        let narrow = Comparer::new(Params::default(), CompareParams { min_unit: 100, max_unit: 2000, ..CompareParams::default() });
        narrow.check_saved(&h, false).unwrap();
        let wide = Comparer::new(Params::default(), CompareParams { max_unit: 8000, ..CompareParams::default() });
        let e = wide.check_saved(&h, false).unwrap_err().to_string();
        assert!(e.contains("families of 43 to 5750 bp") && e.contains("needs 43 to 9200 bp"), "{e}");
    }
}
