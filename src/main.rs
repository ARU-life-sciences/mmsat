//! The mmsat command: tandem repeats of every period in a FASTA file.

use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use mmsat::{Engine, Params};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser)]
#[command(
    version,
    about = "Tandem repeats of every period, from microsatellites to satellites",
    long_about = "Tandem repeats of every period, from microsatellites to satellites.\n\n\
mmsat finds tandem arrays of periods 1 bp to 10 kb in genome assemblies, describes each \
(consensus, period, copies, identity, higher-order repeats, GC) and groups them into families \
across sequences. `mmsat find --help` lists the outputs and their columns."
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Find tandem arrays: writes PREFIX.tandem.bed, PREFIX.arrays.tsv and PREFIX.families.tsv
    #[command(long_about = FIND_LONG, after_long_help = FIND_AFTER)]
    Find(FindArgs),
}

const FIND_LONG: &str = "Find tandem arrays of every period (1 bp to 10 kb) and group them into families.\n\n\
Three detectors run on every sequence: the satellite engine (k-mer recurrence; long arrays of any \
period, with monomer copies and higher-order repeats), the short-period detector (periods 1-50, \
TRF's alignment scores) and the diverged-array detector (arrays of few copies, or of copies down to 60% \
alike). Arrays then join families by circular, strand-free alignment of their consensuses.\n\n\
Writes, for the output prefix PREFIX:\n  \
PREFIX.tandem.bed     one BED line per array: BED6, then period, copies, identity, cons_len\n  \
PREFIX.arrays.tsv     one row per array: family, period, copies, identity, HOR, consensus\n  \
PREFIX.families.tsv   one row per family, largest first\n  \
PREFIX.monomers.tsv   one row per monomer copy (with --monomers)\n\n\
Coordinates are 0-based and half-open, as in BED. Every column is described at \
https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md";

const FIND_AFTER: &str = "Examples:\n  \
mmsat find genome.fa.gz -o out/genome -j 8\n  \
mmsat find genome.fa -o sat --satellites-only       # the satellite engine alone, as mmsat 0.1\n  \
zcat genome.fa.gz | mmsat find - -o genome --json  # read stdin; a JSON summary on stdout\n\n\
Exit status: 0 on success; 1 on an error (unreadable input, a sequence over 4,294,967,295 bp, an \
output that cannot be written); 2 on bad arguments. A one-line summary goes to stderr; with \
--json, stdout holds only the JSON summary.";

#[derive(Args)]
struct FindArgs {
    /// FASTA, FASTQ or GenBank: plain, gzip or BGZF ('-' for stdin)
    fasta: PathBuf,
    /// Output prefix
    #[arg(short, long)]
    out: PathBuf,
    /// Threads (default: $LSB_DJOB_NUMPROC, else all cores)
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Sequence held in memory at once (Mb); a longer sequence is taken whole
    #[arg(long, default_value_t = 100)]
    batch_mb: usize,
    /// Batches worked on at once (2 keeps more threads busy; uses more memory)
    #[arg(long, default_value_t = 1, hide = true)]
    in_flight: usize,
    /// Also write PREFIX.monomers.tsv (one row per copy)
    #[arg(long)]
    monomers: bool,
    /// Print a JSON summary on stdout: output files, counts per detector, families, run time
    #[arg(long)]
    json: bool,
    /// The satellite engine alone, as mmsat 0.1: no short-period or diverged-array detector,
    /// edge copies kept whole
    #[arg(long)]
    satellites_only: bool,
    /// Shortest satellite array reported (bp)
    #[arg(long, default_value_t = 1_000)]
    min_len: usize,
    /// Fewest copies in a satellite array
    #[arg(long, default_value_t = 3)]
    min_copies: usize,
    /// Longest satellite period looked for (bp)
    #[arg(long, default_value_t = 10_000)]
    max_period: u32,
    /// Copies less alike than this to the consensus count against a satellite array
    #[arg(long, default_value_t = 0.65)]
    min_identity: f64,
}

fn threads(t: Option<usize>) -> usize {
    t.or_else(|| std::env::var("LSB_DJOB_NUMPROC").ok().and_then(|v| v.parse().ok()))
        .unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
        .max(1)
}

fn with_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    let mut s = prefix.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

fn create(prefix: &Path, suffix: &str) -> Result<BufWriter<File>> {
    let p = with_suffix(prefix, suffix);
    Ok(BufWriter::new(File::create(&p).with_context(|| format!("creating {}", p.display()))?))
}

/// With MMSAT_TIMING: every 2 s, the cores the process used since the
/// last line (from /proc/self/stat), to see where threads sit idle.
fn util_sampler() {
    fn ticks() -> Option<u64> {
        let st = std::fs::read_to_string("/proc/self/stat").ok()?;
        let f: Vec<&str> = st.rsplit_once(')')?.1.split_whitespace().collect();
        Some(f.get(11)?.parse::<u64>().ok()? + f.get(12)?.parse::<u64>().ok()?)
    }
    let Some(mut last) = ticks() else { return };
    std::thread::spawn(move || {
        let t0 = mmsat::engine::since_start();
        let mut prev = t0;
        loop {
            std::thread::sleep(std::time::Duration::from_secs(2));
            let Some(now) = ticks() else { return };
            let t = mmsat::engine::since_start();
            // clock ticks are 1/100 s on Linux
            eprintln!("util\t{t:.0}s\t{:.1} cores", (now - last) as f64 / 100.0 / (t - prev));
            (last, prev) = (now, t);
        }
    });
}

fn find(a: &FindArgs) -> Result<()> {
    let t0 = Instant::now();
    let nt = threads(a.threads);
    rayon::ThreadPoolBuilder::new().num_threads(nt).build_global()?;
    if std::env::var_os("MMSAT_TIMING").is_some() {
        util_sampler();
    }
    let base = if a.satellites_only { Params::satellites_only() } else { Params::default() };
    let p = Params {
        min_len: a.min_len,
        min_copies: a.min_copies,
        max_period: a.max_period,
        min_identity: a.min_identity,
        keep_copies: a.monomers,
        batches_in_flight: a.in_flight.max(1),
        ..base
    };
    let mut e = Engine::new(p);
    let opts = mmsat::ReadOptions { batch_bp: a.batch_mb.max(1) * 1_000_000, threads: nt.clamp(1, 8) };
    let (_, total) = mmsat::input::read_into(&a.fasta, &mut e, &opts)?;
    let r = e.finish();
    let t = &r.timings;
    let mut bed = create(&a.out, ".tandem.bed")?;
    mmsat::report::write_bed(&mut bed, &r)?;
    bed.flush()?;
    let mut w = create(&a.out, ".arrays.tsv")?;
    mmsat::report::write_arrays(&mut w, &r)?;
    w.flush()?;
    let mut w = create(&a.out, ".families.tsv")?;
    mmsat::report::write_families(&mut w, &r)?;
    w.flush()?;
    if a.monomers {
        let mut w = create(&a.out, ".monomers.tsv")?;
        mmsat::report::write_monomers(&mut w, &r)?;
        w.flush()?;
    }
    let arr_bp: usize = r.arrays.iter().map(|a| a.len()).sum();
    eprintln!(
        "mmsat find: {} sequences, {total} bp; {} arrays ({arr_bp} bp), {} families; scan {:.1}s, arrays {:.1}s, HOR {:.1}s, diverged {:.1}s ({} arrays), short {:.1}s ({} arrays), families {:.1}s; {:.1}s on {nt} threads",
        r.seqs.len(),
        r.arrays.len(),
        r.families.len(),
        t.scan_s,
        t.arrays_s,
        t.hor_s,
        t.diverged_s,
        t.diverged_arrays,
        t.short_s,
        t.short_arrays,
        t.families_s,
        t0.elapsed().as_secs_f64()
    );
    if std::env::var_os("MMSAT_TIMING").is_some() {
        eprintln!("{}", mmsat::diverged::timing_summary());
    }
    if a.json {
        let s = r.summary();
        let path = |suffix: &str| json_str(&with_suffix(&a.out, suffix).to_string_lossy());
        let monomers = if a.monomers { path(".monomers.tsv") } else { "null".to_string() };
        println!(
            "{{\"mmsat\":{},\"input\":{},\"outputs\":{{\"tandem_bed\":{},\"arrays\":{},\"families\":{},\"monomers\":{monomers}}},\
\"sequences\":{},\"bp\":{},\"arrays\":{},\"array_bp\":{},\"covered_bp\":{},\"by_detector\":{{\"satellite\":{},\"short\":{},\"diverged\":{}}},\
\"with_hor\":{},\"families\":{},\"satellites_only\":{},\"threads\":{nt},\"seconds\":{:.1}}}",
            json_str(env!("CARGO_PKG_VERSION")),
            json_str(&a.fasta.to_string_lossy()),
            path(".tandem.bed"),
            path(".arrays.tsv"),
            path(".families.tsv"),
            s.sequences,
            s.bp,
            s.arrays,
            s.array_bp,
            s.covered_bp,
            s.satellite,
            s.short,
            s.diverged,
            s.with_hor,
            s.families,
            a.satellites_only,
            t0.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

/// A JSON string literal.
fn json_str(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Find(a) => find(&a),
    }
}
