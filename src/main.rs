//! The mmsat command: tandem repeats of every period in a FASTA file.

use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use mmsat::{Engine, Params, Sequence};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser)]
#[command(version, about = "Tandem repeats of every period, from microsatellites to satellites")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Find tandem arrays: writes PREFIX.tandem.bed, PREFIX.arrays.tsv and PREFIX.families.tsv
    Find(FindArgs),
}

#[derive(Args)]
struct FindArgs {
    /// FASTA, FASTQ or GenBank, plain or compressed ('-' for stdin)
    fasta: PathBuf,
    /// Output prefix
    #[arg(short, long)]
    out: PathBuf,
    /// Threads (default: $LSB_DJOB_NUMPROC, else all cores)
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Sequence held in memory at once (Mb); a longer sequence is taken whole
    #[arg(long, default_value_t = 500)]
    batch_mb: usize,
    /// Also write PREFIX.monomers.tsv (one row per copy)
    #[arg(long)]
    monomers: bool,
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

fn find(a: &FindArgs) -> Result<()> {
    let t0 = Instant::now();
    let nt = threads(a.threads);
    rayon::ThreadPoolBuilder::new().num_threads(nt).build_global()?;
    let p = Params {
        min_len: a.min_len,
        min_copies: a.min_copies,
        max_period: a.max_period,
        min_identity: a.min_identity,
        ..Params::default()
    };
    let mut rd = mmft::open_with_threads(&a.fasta, nt.clamp(1, 8))
        .with_context(|| format!("opening {}", a.fasta.display()))?;
    let mut e = Engine::new(p);
    let (mut batch, mut batch_bp, mut total) = (Vec::new(), 0usize, 0usize);
    let limit = a.batch_mb.max(1) * 1_000_000;
    while let Some(rec) = rd.next()? {
        let name = String::from_utf8_lossy(rec.id()).into_owned();
        let s = Sequence::from_lines(name, rec.raw, rec.seq_len());
        batch_bp += s.len();
        total += s.len();
        batch.push(s);
        if batch_bp >= limit {
            e.push(&batch);
            batch.clear();
            batch_bp = 0;
        }
    }
    if !batch.is_empty() {
        e.push(&batch);
    }
    drop(batch);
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
    Ok(())
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Find(a) => find(&a),
    }
}
