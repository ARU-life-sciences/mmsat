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

use mmsat::engine::MAX_SEQ;

/// Sequences gathered into batches of about `limit` bp for the engine.
struct Batches {
    e: Engine,
    seqs: Vec<Sequence>,
    bp: usize,
    total: usize,
    limit: usize,
}

impl Batches {
    fn add(&mut self, s: Sequence) -> Result<()> {
        anyhow::ensure!(
            s.len() <= MAX_SEQ,
            "{} is {} bp: mmsat reads sequences of up to {MAX_SEQ} bp (32-bit coordinates)",
            s.name,
            s.len()
        );
        self.bp += s.len();
        self.total += s.len();
        self.seqs.push(s);
        if self.bp >= self.limit {
            self.e.push_owned(std::mem::take(&mut self.seqs));
            self.bp = 0;
        }
        Ok(())
    }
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
    let p = Params {
        min_len: a.min_len,
        min_copies: a.min_copies,
        max_period: a.max_period,
        min_identity: a.min_identity,
        keep_copies: a.monomers,
        batches_in_flight: a.in_flight.max(1),
        ..Params::default()
    };
    let mut rd = mmft::open_with_threads(&a.fasta, nt.clamp(1, 8))
        .with_context(|| format!("opening {}", a.fasta.display()))?;
    let mut b = Batches { e: Engine::new(p), seqs: Vec::new(), bp: 0, total: 0, limit: a.batch_mb.max(1) * 1_000_000 };
    if rd.peek_format()? == Some(mmft::Format::Fastq) {
        while let Some(rec) = rd.next()? {
            b.add(Sequence::from_lines(String::from_utf8_lossy(rec.id()), rec.raw, rec.seq_len()))?;
        }
    } else {
        // FASTA (GenBank/EMBL read as FASTA) in pieces, encoded on all
        // threads: a chromosome is never held as text as well as codes
        type Pieces = Vec<(Option<String>, Vec<u8>, bool)>;
        let mut cur: Option<Sequence> = None;
        mmft::fasta_pieces(
            &mut rd,
            nt.clamp(1, 8),
            || (),
            Pieces::new,
            |_, out: &mut Pieces, pc| {
                let name = pc.id().map(|id| String::from_utf8_lossy(id).into_owned());
                out.push((name, Sequence::from_lines("", pc.raw, pc.seq_len()).codes, pc.last));
            },
            |out| {
                for (name, codes, last) in out {
                    match (name, cur.as_mut()) {
                        (Some(name), _) => cur = Some(Sequence { name, codes }),
                        (None, Some(s)) => s.codes.extend_from_slice(&codes),
                        (None, None) => anyhow::bail!("a FASTA piece without its record's header"),
                    }
                    if last {
                        let mut s = cur.take().expect("record in progress");
                        s.codes.shrink_to_fit();
                        b.add(s)?;
                    }
                }
                Ok(true)
            },
        )?;
    }
    drop(rd);
    let total = b.total;
    if !b.seqs.is_empty() {
        b.e.push_owned(std::mem::take(&mut b.seqs));
    }
    let r = b.e.finish();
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
