//! The mmsat command: tandem repeats of every period in a FASTA file.

use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use mmio::log::{self, Level, LogArgs, debug, detail, step};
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
    #[command(flatten)]
    log: LogArgs,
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
PREFIX.hor_summary.tsv the runs by array pair, orientation and shift in monomers (--hor-pairs)\n  \
PREFIX.superfamilies.tsv families that are one satellite at another length: units of k monomers\n                        \
(higher-order repeats) or fractions of a larger family's, each with its founder (--superfamilies)\n\n\
More outputs, each only when asked for (none changes the files above):\n  \
PREFIX.mask.bed       arrays of at least N bp, merged where they overlap or abut, for masking\n                        \
before alignment (--mask-min N)\n  \
PREFIX.dat            Tandem Repeats Finder's .dat layout: one line per array with TRF's statistics\n                        \
(copies, % matches and indels between adjacent copies, score, composition, entropy) (--trf)\n  \
PREFIX.rm.out         RepeatMasker's .out layout: one line per array, named (CA)n or after its family\n                        \
or template, class Simple_repeat or Satellite (--rm-out)\n\n\
Coordinates are 0-based and half-open, as in BED. Every table starts with a provenance line, \
`#mm {json}` (tool, version, git commit, command line, input fingerprints), then its header \
line; --no-provenance (or MM_NO_PROVENANCE=1) leaves it out. PREFIX.dat and PREFIX.rm.out have \
none, as TRF's and RepeatMasker's readers skip a fixed header; nor has the --json line on stdout. \
Every column is described at https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md";

const FIND_AFTER: &str = "Examples:\n  \
mmsat find genome.fa.gz -o out/genome -j 8\n  \
mmsat find genome.fa -o sat --satellites-only       # the satellite engine alone, as mmsat 0.1\n  \
zcat genome.fa.gz | mmsat find - -o genome --json  # read stdin; a JSON summary on stdout\n  \
mmsat find chm13.fa.gz -o chm13 --templates known.fa --hor-pairs --family-divergence\n  \
mmsat find chm13.fa.gz -o chm13 --superfamilies     # HOR-unit families linked to their monomer's\n\n\
Exit status: 0 on success; 1 on an error (unreadable input, a sequence over 4,294,967,295 bp, an \
output that cannot be written); 2 on bad arguments. stderr is the run log: a start line, the \
steps with their times (counts and time per stage once the arrays are found), then wall time, \
CPU time and peak memory. -q leaves only warnings and errors, -v adds details, -vv timing lines \
(as MMSAT_TIMING=1 does); MM_LOG=quiet|normal|verbose|debug sets the level for a whole \
pipeline, and --log FILE keeps everything, with clock times. With --json, stdout holds only the \
JSON summary.";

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
    /// Also write PREFIX.superfamilies.tsv: families that are one satellite at another length, k
    /// times a larger family's consensus (a higher-order repeat unit of k monomers) or 1/k of it,
    /// each linked to its superfamily's founder
    #[arg(long, help_heading = "Analyses")]
    superfamilies: bool,
    /// Also write PREFIX.mask.bed: the arrays of at least N bp, merged where they overlap or abut
    /// (seq, start, end), to mask before whole-genome alignment or SV calling
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..), help_heading = "More outputs")]
    mask_min: Option<u64>,
    /// Also write PREFIX.dat, Tandem Repeats Finder's .dat layout: one line per array with TRF's
    /// statistics (start and end 1-based, period, copies, consensus size, % matches and % indels
    /// between adjacent copies, score at +2/-7/-7, % A C G T, entropy, consensus, sequence)
    #[arg(long, help_heading = "More outputs")]
    trf: bool,
    /// Also write PREFIX.rm.out, RepeatMasker's .out layout: one line per array, class
    /// Simple_repeat (consensus up to 20 bp, named (CA)n) or Satellite (named after its template
    /// with --templates, else its family, F12), with % divergence, deletions and insertions
    #[arg(long, help_heading = "More outputs")]
    rm_out: bool,
    /// Also save what `mmsat compare` keeps of this run to FILE (a saved run: compare takes it as
    /// an input in place of the sequence file, without finding again)
    #[arg(long, value_name = "FILE", help_heading = "More outputs")]
    save_run: Option<PathBuf>,
    /// Leave out the provenance line (#mm {json}) at the top of every table (also
    /// MM_NO_PROVENANCE=1), as for byte-for-byte comparisons with mmsat 0.3; PREFIX.dat and
    /// PREFIX.rm.out never have one
    #[arg(long, help_heading = "Provenance")]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their first and last MiB
    #[arg(long, help_heading = "Provenance")]
    provenance_full: bool,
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

/// An output file: PREFIX + suffix, created, with the provenance line first when it is wanted
/// (on, and a file: mm-io's rule).
struct Out {
    path: PathBuf,
    w: BufWriter<File>,
}

impl Out {
    fn create(prefix: &Path, suffix: &str, prov: &mmio::Provenance) -> Result<Out> {
        let mut out = Out::create_foreign(prefix, suffix)?;
        if prov.wanted(Some(&out.path)) {
            prov.write_table(&mut out.w).with_context(|| format!("writing {}", out.path.display()))?;
        }
        Ok(out)
    }

    /// A file in another tool's format (TRF's .dat, RepeatMasker's .out), whose readers skip a
    /// fixed header: no provenance line (mm-io's CONVENTIONS.md).
    fn create_foreign(prefix: &Path, suffix: &str) -> Result<Out> {
        let path = with_suffix(prefix, suffix);
        let w = BufWriter::new(File::create(&path).with_context(|| format!("creating {}", path.display()))?);
        Ok(Out { path, w })
    }

    /// Writes with `f` and flushes, naming the file in an error; a detail line names it.
    fn write(mut self, f: impl FnOnce(&mut BufWriter<File>) -> std::io::Result<()>) -> Result<()> {
        f(&mut self.w).and_then(|()| self.w.flush()).with_context(|| format!("writing {}", self.path.display()))?;
        detail!("wrote {}", self.path.display());
        Ok(())
    }
}

/// With timing lines on (-vv, --log, MMSAT_TIMING): every 2 s, the cores the process used since
/// the last line (from /proc/self/stat), to see where threads sit idle.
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
            debug!("util\t{t:.0}s\t{:.1} cores", (now - last) as f64 / 100.0 / (t - prev));
            (last, prev) = (now, t);
        }
    });
}

fn find(a: &FindArgs, nt: usize, prov: &mmio::Provenance) -> Result<()> {
    let t0 = Instant::now();
    rayon::ThreadPoolBuilder::new().num_threads(nt).build_global()?;
    if log::enabled(Level::Debug) {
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
        superfamilies: a.superfamilies.then(mmsat::SuperfamilyParams::default),
    };
    let p = Params {
        min_len: a.min_len,
        min_copies: a.min_copies,
        max_period: a.max_period,
        min_identity: a.min_identity,
        keep_copies: a.monomers,
        batches_in_flight: a.in_flight.max(1),
        analyses,
        tandem_stats: a.trf || a.rm_out,
        ..base
    };
    // a saved run keeps what compare's default settings need (compare_cmd's defaults); its folder
    // is checked now, not after the run
    if let Some(d) = a.save_run.as_deref().and_then(Path::parent).filter(|d| !d.as_os_str().is_empty() && !d.is_dir()) {
        anyhow::bail!("--save-run: no folder {}", d.display());
    }
    let saver = a.save_run.as_ref().map(|_| mmsat::compare::Comparer::new(p.clone(), mmsat::compare::CompareParams::default()));
    let mut e = Engine::new(p);
    if let Some(c) = &saver {
        c.keep_for_saving(&mut e);
    }
    let opts = mmsat::ReadOptions { batch_bp: a.batch_mb.max(1) * 1_000_000, threads: nt.clamp(1, 8) };
    step!("finding tandem arrays in {}, {} Mb at a time", a.fasta.display(), a.batch_mb.max(1));
    let (nseq, total) = mmsat::input::read_into(&a.fasta, &mut e, &opts)?;
    step!("read {nseq} sequences, {total} bp; grouping arrays into families");
    let r = match (&saver, &a.save_run) {
        (Some(c), Some(path)) => {
            let meta = mmsat::compare::InputMeta {
                name: compare_cmd::stem(&a.fasta),
                path: if a.fasta.as_os_str() == "-" {
                    "-".to_string()
                } else {
                    std::path::absolute(&a.fasta).unwrap_or_else(|_| a.fasta.clone()).to_string_lossy().into_owned()
                },
                size: std::fs::metadata(&a.fasta).map_or(0, |m| m.len()),
                command: "find".into(),
            };
            let (r, n) = c.finish_saving(e, path, &meta, t0).with_context(|| format!("writing {}", path.display()))?;
            step!("saved the run for mmsat compare to {} ({:.1} MB)", path.display(), n as f64 / 1e6);
            r
        }
        _ => e.finish(),
    };
    let t = &r.timings;
    step!("writing tables to {}.*", a.out.display());
    Out::create(&a.out, ".tandem.bed", prov)?.write(|w| mmsat::report::write_bed(w, &r))?;
    Out::create(&a.out, ".arrays.tsv", prov)?.write(|w| mmsat::report::write_arrays(w, &r))?;
    Out::create(&a.out, ".families.tsv", prov)?.write(|w| mmsat::report::write_families(w, &r))?;
    if a.monomers {
        Out::create(&a.out, ".monomers.tsv", prov)?.write(|w| {
            if a.family_divergence { mmsat::report::write_monomers_family(w, &r) } else { mmsat::report::write_monomers(w, &r) }
        })?;
    }
    if a.family_divergence {
        Out::create(&a.out, ".divergence.tsv", prov)?.write(|w| mmsat::report::write_divergence(w, &r))?;
    }
    if a.templates.is_some() {
        Out::create(&a.out, ".templates.tsv", prov)?.write(|w| mmsat::report::write_templates(w, &r))?;
    }
    if a.hor_pairs {
        Out::create(&a.out, ".hor_pairs.tsv", prov)?.write(|w| mmsat::report::write_hor_pairs(w, &r))?;
        Out::create(&a.out, ".hor_summary.tsv", prov)?.write(|w| mmsat::report::write_hor_summary(w, &r))?;
    }
    if a.superfamilies {
        Out::create(&a.out, ".superfamilies.tsv", prov)?.write(|w| mmsat::report::write_superfamilies(w, &r))?;
    }
    let mut mask_bp = 0u64;
    if let Some(n) = a.mask_min {
        let iv = mmsat::mask::mask_intervals(&r, n as usize);
        mask_bp = iv.iter().map(|x| (x.2 - x.1) as u64).sum();
        step!("mask: {} intervals, {mask_bp} bp, from arrays of at least {n} bp", iv.len());
        Out::create(&a.out, ".mask.bed", prov)?.write(|w| mmsat::mask::write_mask_bed(w, &r, n as usize))?;
    }
    if a.trf {
        // TRF's scores and default probabilities and minimum score, then mmsat's longest period
        let params = format!("2 7 7 80 10 50 {}", a.max_period);
        Out::create_foreign(&a.out, ".dat")?.write(|w| mmsat::trf::write_dat(w, &r, &params))?;
    }
    if a.rm_out {
        Out::create_foreign(&a.out, ".rm.out")?.write(|w| mmsat::rmout::write_rm_out(w, &r))?;
    }
    let named = r.templates.as_ref().map_or(0, |t| t.iter().flatten().count());
    let n_pairs = r.hor_pairs.as_ref().map_or(0, |v| v.len());
    // superfamilies of two families or more, and the families that joined one
    let (n_super, n_joined) = r.superfamilies.as_ref().map_or((0, 0), |v| {
        let founders = v.iter().enumerate().filter(|(i, s)| s.is_some_and(|s| s.founder == *i)).count();
        (founders, v.iter().flatten().count() - founders)
    });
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
    if a.superfamilies {
        extra += &format!(", superfamilies {:.1}s ({n_super} superfamilies, {n_joined} families joined one)", t.superfamilies_s);
    }
    let arr_bp: usize = r.arrays.iter().map(|a| a.len()).sum();
    // what 0.3's one summary line said, less the time and threads, which the run log's start
    // line and summary give
    step!(
        "{} sequences, {total} bp; {} arrays ({arr_bp} bp), {} families; scan {:.1}s, arrays {:.1}s, HOR {:.1}s, diverged {:.1}s ({} arrays), short {:.1}s ({} arrays), families {:.1}s{extra}",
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
    );
    if log::enabled(Level::Debug) {
        debug!("{}", mmsat::diverged::timing_summary());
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
        if a.superfamilies {
            more_out += &format!(",\"superfamilies\":{}", path(".superfamilies.tsv"));
            more += &format!(",\"superfamilies\":{n_super},\"families_joined\":{n_joined}");
        }
        if a.trf {
            more_out += &format!(",\"trf\":{}", path(".dat"));
        }
        if a.rm_out {
            more_out += &format!(",\"rm_out\":{}", path(".rm.out"));
        }
        if let Some(sr) = &a.save_run {
            more_out += &format!(",\"saved_run\":{}", json_str(&sr.to_string_lossy()));
        }
        if a.mask_min.is_some() {
            more_out += &format!(",\"mask\":{}", path(".mask.bed"));
            more += &format!(",\"mask_bp\":{mask_bp}");
        }
        // a bare JSON object, with no provenance line, so JSON readers take it as it is
        writeln!(
            std::io::stdout().lock(),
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
        )?;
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

fn main() {
    let cli = Cli::parse();
    match &cli.cmd {
        Cmd::Find(a) => {
            let mut inputs = vec![a.fasta.clone()];
            inputs.extend(a.templates.clone());
            let nt = threads(a.threads);
            run_logged(&cli.log, "find", nt, &inputs, (a.no_provenance, a.provenance_full), |prov| find(a, nt, prov));
        }
        Cmd::Compare(a) => compare_cmd::run(&cli.log, a),
    }
}

/// A command under mm-io's run log: the start line now, the summary at the end (or the error,
/// and exit status 1). `inputs` are fingerprinted for the provenance line (`prov`: whether it
/// is off, and whether whole files are fingerprinted), which `body` writes atop its tables.
fn run_logged(
    la: &LogArgs,
    command: &str,
    nt: usize,
    inputs: &[PathBuf],
    (off, full): (bool, bool),
    body: impl FnOnce(&mmio::Provenance) -> Result<()>,
) {
    // MMSAT_TIMING, which printed timing lines before the run log, still does: as -vv
    let mut level = la.level();
    if std::env::var_os("MMSAT_TIMING").is_some() && level != Level::Quiet {
        level = Level::Debug;
    }
    // the inputs are fingerprinted now, before anything is written
    let prov = mmio::provenance!().args(std::env::args_os().skip(1)).off(off).full(full).inputs(inputs);
    let run = log::init(log::config!().command(command).level(level).log_file(la.file()).threads(nt).provenance(&prov).inputs(inputs))
        .unwrap_or_else(|e| {
            eprintln!("mmsat: error: --log: {e}");
            std::process::exit(1)
        });
    match body(&prov) {
        Ok(()) => drop(run),
        // the reader of the --json line went away (`| head`): status 0, as every mm* tool
        Err(e) if is_broken_pipe(&e) => run.exit(0),
        Err(e) => run.fail(e),
    }
}

fn is_broken_pipe(e: &anyhow::Error) -> bool {
    e.chain().any(|c| c.downcast_ref::<std::io::Error>().is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe))
}
