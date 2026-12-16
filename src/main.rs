//! The mmsat command: tandem repeats of every period in a FASTA file.

use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use mmsat::{Engine, Params};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

mod compare_cmd;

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
    /// Compare tandem repeats across genomes, haplotypes or subgenomes: shared and missing
    /// families, divergence within and between groups, and recent exchange
    #[command(long_about = compare_cmd::COMPARE_LONG, after_long_help = compare_cmd::COMPARE_AFTER)]
    Compare(compare_cmd::CompareArgs),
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
Optional analyses, once families are known (none changes the files above):\n  \
PREFIX.divergence.tsv one row per array: copies against the family consensus (--family-divergence;\n                        \
with --monomers, a family_identity column in PREFIX.monomers.tsv)\n  \
PREFIX.templates.tsv  families named after known repeats (--templates FASTA)\n  \
PREFIX.hor_pairs.tsv  runs of monomers matching another run, parallel (same strand) or inverted\n                        \
(opposite strands), within and between arrays and sequences (--hor-pairs)\n  \
PREFIX.hor_summary.tsv the runs by array pair, orientation and shift in monomers (--hor-pairs)\n\n\
Coordinates are 0-based and half-open, as in BED. Every column is described at \
https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md";

const FIND_AFTER: &str = "Examples:\n  \
mmsat find genome.fa.gz -o out/genome -j 8\n  \
mmsat find genome.fa -o sat --satellites-only       # the satellite engine alone, as mmsat 0.1\n  \
zcat genome.fa.gz | mmsat find - -o genome --json  # read stdin; a JSON summary on stdout\n  \
mmsat find chm13.fa.gz -o chm13 --templates known.fa --hor-pairs --family-divergence\n\n\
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
    /// Also write PREFIX.divergence.tsv: each array's copies against its family's consensus
    /// (and, with --monomers, each copy's identity to it)
    #[arg(long, help_heading = "Analyses")]
    family_divergence: bool,
    /// Name families after the known repeats in this FASTA (any rotation, either strand):
    /// writes PREFIX.templates.tsv
    #[arg(long, value_name = "FASTA", help_heading = "Analyses")]
    templates: Option<PathBuf>,
    /// Lowest identity (1 - circular edit distance / longer length) for a family to take a
    /// template's name; lengths must be within 15%
    #[arg(long, default_value_t = 0.7, value_parser = unit_interval, help_heading = "Analyses")]
    template_identity: f64,
    /// Also write PREFIX.hor_pairs.tsv: runs of monomers that pair with another run, in the same
    /// order on the same strand or in reverse order on the other, within and between arrays and
    /// sequences; and PREFIX.hor_summary.tsv, the runs by array pair, orientation and shift
    #[arg(long, help_heading = "Analyses")]
    hor_pairs: bool,
    /// Most differences between two paired monomers, as a fraction of the family consensus length
    #[arg(long, default_value_t = 0.03, value_parser = below_one, help_heading = "Analyses")]
    hor_pairs_div: f64,
    /// Fewest consecutive monomer pairs in a reported run
    #[arg(long, default_value_t = 10, value_parser = clap::value_parser!(u64).range(1..), help_heading = "Analyses")]
    hor_pairs_min: u64,
}

/// A number in (0, 1].
fn unit_interval(s: &str) -> std::result::Result<f64, String> {
    let x: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if x > 0.0 && x <= 1.0 { Ok(x) } else { Err(format!("{x} is not in (0, 1]")) }
}

/// A number in [0, 1).
fn below_one(s: &str) -> std::result::Result<f64, String> {
    let x: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if (0.0..1.0).contains(&x) { Ok(x) } else { Err(format!("{x} is not in [0, 1)")) }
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
    // templates are read before the genome, so a bad file fails at once
    let templates = match &a.templates {
        Some(path) => Some(mmsat::TemplateParams {
            templates: mmsat::read_templates(path)?,
            min_identity: a.template_identity,
            ..mmsat::TemplateParams::default()
        }),
        None => None,
    };
    let analyses = mmsat::Analyses {
        family_divergence: a.family_divergence,
        templates,
        hor_pairs: a.hor_pairs.then(|| mmsat::HorPairParams {
            max_div: a.hor_pairs_div,
            min_run: a.hor_pairs_min as usize,
            ..mmsat::HorPairParams::default()
        }),
    };
    let p = Params {
        min_len: a.min_len,
        min_copies: a.min_copies,
        max_period: a.max_period,
        min_identity: a.min_identity,
        keep_copies: a.monomers,
        batches_in_flight: a.in_flight.max(1),
        analyses,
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
        if a.family_divergence {
            mmsat::report::write_monomers_family(&mut w, &r)?;
        } else {
            mmsat::report::write_monomers(&mut w, &r)?;
        }
        w.flush()?;
    }
    if a.family_divergence {
        let mut w = create(&a.out, ".divergence.tsv")?;
        mmsat::report::write_divergence(&mut w, &r)?;
        w.flush()?;
    }
    if a.templates.is_some() {
        let mut w = create(&a.out, ".templates.tsv")?;
        mmsat::report::write_templates(&mut w, &r)?;
        w.flush()?;
    }
    if a.hor_pairs {
        let mut w = create(&a.out, ".hor_pairs.tsv")?;
        mmsat::report::write_hor_pairs(&mut w, &r)?;
        w.flush()?;
        let mut w = create(&a.out, ".hor_summary.tsv")?;
        mmsat::report::write_hor_summary(&mut w, &r)?;
        w.flush()?;
    }
    let named = r.templates.as_ref().map_or(0, |t| t.iter().flatten().count());
    let n_pairs = r.hor_pairs.as_ref().map_or(0, |v| v.len());
    let mut extra = String::new();
    if a.family_divergence || a.hor_pairs {
        extra += &format!(", family alignment {:.1}s", t.divergence_s);
    }
    if a.templates.is_some() {
        extra += &format!(", templates {:.1}s ({named} families named)", t.templates_s);
    }
    if a.hor_pairs {
        extra += &format!(", HOR pairs {:.1}s ({n_pairs} runs)", t.hor_pairs_s);
    }
    let arr_bp: usize = r.arrays.iter().map(|a| a.len()).sum();
    eprintln!(
        "mmsat find: {} sequences, {total} bp; {} arrays ({arr_bp} bp), {} families; scan {:.1}s, arrays {:.1}s, HOR {:.1}s, diverged {:.1}s ({} arrays), short {:.1}s ({} arrays), families {:.1}s{extra}; {:.1}s on {nt} threads",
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
        // the analyses' keys only when they ran, so the line is otherwise unchanged
        let mut more_out = String::new();
        let mut more = String::new();
        if a.family_divergence {
            more_out += &format!(",\"divergence\":{}", path(".divergence.tsv"));
        }
        if a.templates.is_some() {
            more_out += &format!(",\"templates\":{}", path(".templates.tsv"));
            more += &format!(",\"named_families\":{named}");
        }
        if a.hor_pairs {
            more_out += &format!(",\"hor_pairs\":{},\"hor_summary\":{}", path(".hor_pairs.tsv"), path(".hor_summary.tsv"));
            more += &format!(",\"hor_pair_runs\":{n_pairs}");
        }
        println!(
            "{{\"mmsat\":{},\"input\":{},\"outputs\":{{\"tandem_bed\":{},\"arrays\":{},\"families\":{},\"monomers\":{monomers}{more_out}}},\
\"sequences\":{},\"bp\":{},\"arrays\":{},\"array_bp\":{},\"covered_bp\":{},\"by_detector\":{{\"satellite\":{},\"short\":{},\"diverged\":{}}},\
\"with_hor\":{},\"families\":{}{more},\"satellites_only\":{},\"threads\":{nt},\"seconds\":{:.1}}}",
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
        Cmd::Compare(a) => compare_cmd::compare(&a),
    }
}
