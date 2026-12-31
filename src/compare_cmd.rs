//! `mmsat compare`: tandem repeats compared across genomes, haplotypes or
//! subgenomes ([`mmsat::compare`]).

use crate::{Out, json_str, run_logged, threads, with_suffix};
use anyhow::{Context, Result, bail};
use clap::Args;
use mmio::log::{LogArgs, step};
use mmsat::compare::{Call, CompareParams, Comparer, HorParams, InputMeta, Orthologue, SavedRun};
use mmsat::compare_traces::{ArraySpan, TraceParams, Tracer, Traces, write_traces};
use mmsat::{HorPairParams, Params};
use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::time::Instant;

pub const COMPARE_LONG: &str = "Compare tandem repeats across genomes, haplotypes or subgenomes.\n\n\
Runs `mmsat find` on each input in turn (same detectors and settings), matches families across \
inputs (circular identity over every rotation and both strands, at least 0.7, lengths within 15%; \
a family whose consensus is k times another's joins it when it matches that consensus repeated k \
times, and one whose consensus is 1/k of another's when most of the bases of its largest arrays, read \
over two lengths of that consensus or more, read as it at 0.7 and as well as its own), then, for every family of 50 to 5,000 bp \
found in two groups or more, aligns every copy to the shared consensus (a copy of k monomers gives k, \
k copies of 1/k give one) and compares the groups: diversity within each (between sequences), divergence \
between them (d_xy, net divergence, F_ST), each group's consensus, nearest relatives at home and in \
the other group, a call (homogenised, separate, takeover, partial or few) with its support (the share \
of --replicates bootstrap replicates, each drawing every group's sequences again, that call it again) \
and runs of monomers copied between the groups recently (exchange); and per pair, permutation tests \
(--permutations relabellings of the sequences between the two groups: is F_ST, or are the private \
shares, more than chance gives?) and site classes (monomorphic, shared, private, partly fixed or \
fixed at each position).\n\n\
Homologues: with --homologues, a TSV naming sets of homologous sequences (sequence<TAB>set, or \
input<TAB>sequence<TAB>set; chromosome 1 of each accession or haplotype, say), the permutation tests \
are made again relabelling sequences only within each set (columns hom_* of compare_tests.tsv): do \
the groups differ the same way on every chromosome?\n\n\
Groups: each input is one group, named after its file (or --names); or, with --groups, a TSV maps \
sequences to groups (sequence<TAB>group, or input<TAB>sequence<TAB>group) and sequences not in it \
are left out.\n\n\
Saved runs: an input may be a saved run of find instead of a sequence file (recognised by its \
content; made by `mmsat find --save-run FILE`, or by --save-runs here), named after the input it \
was made from; it must have been made with this mmsat and the same find settings. Find runs once \
per genome, and any set of genomes is compared from the saved runs in minutes, with the same \
tables as from the sequence files.\n\n\
Writes, for the output prefix PREFIX:\n  \
PREFIX.compare_families.tsv  one row per family across inputs: arrays, copies and bp per group\n  \
PREFIX.compare_members.tsv   one row per input family: the family across inputs it joined\n  \
PREFIX.compare_groups.tsv    one row per analysed family and group: diversity, consensus\n  \
PREFIX.compare_pairs.tsv     one row per analysed family and pair of groups: divergence, call\n  \
PREFIX.compare_arrays.tsv    one row per array of an analysed family, on the shared consensus\n  \
PREFIX.compare_exchange.tsv  one row per pair of arrays of two groups with runs between them\n  \
PREFIX.compare_tests.tsv     one row per analysed family and pair of groups: p-values, site classes\n  \
PREFIX.compare_assign.tsv    one row per analysed family and pair of groups X, Y (Y may be X): X's monomers nearest Y\n  \
PREFIX.compare_sequences.tsv one row per analysed family, sequence and group: where its monomers' nearest relatives are\n  \
PREFIX.compare_trees.nwk     with --trees, one line per analysed family: a tree of its sequences (Newick)\n  \
PREFIX.compare_hors.tsv      (--hors) one row per analysed family with HOR units and pair of groups\n  \
PREFIX.compare_hor_assign.tsv    (--hor-assign) one row per analysed family and pair of groups X, Y: X's HOR units \
nearest Y, and nearest an orthologue of their sequence there\n  \
PREFIX.compare_hor_sequences.tsv (--hor-assign) one row per analysed family, sequence with HOR units and group: \
where its units' nearest relatives are, and whether on its orthologue\n  \
PREFIX.compare_traces.tsv    with --traces: one row per family and group with no arrays of it: its \
traces there (single copies, short arrays) and those of a shuffle of its consensus\n\n\
Every table starts with a provenance line, `#mm {json}` (tool, version, git commit, command \
line, input fingerprints), then its header line; --no-provenance (or MM_NO_PROVENANCE=1) leaves \
it out. Every column is described at \
https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md#mmsat-compare";

pub const COMPARE_AFTER: &str = "Examples:\n  \
mmsat compare chm13.fa.gz chimp.fa.gz gorilla.fa.gz -o apes -j 16\n  \
mmsat compare hap1.fa hap2.fa --names mat,pat -o trio\n  \
mmsat compare wheat.fa --groups subgenomes.tsv -o wheat --json\n  \
mmsat find chimp.fa.gz -o chimp --save-run chimp.mmrun   # once per genome, then any set:\n  \
mmsat compare human.mmrun chimp.mmrun gorilla.mmrun -o apes\n\n\
Exit status: 0 on success; 1 on an error; 2 on bad arguments. stderr is the run log, as for \
`mmsat find` (-q, -v, -vv, --log FILE); with --json, stdout holds only the JSON summary.";

#[derive(Args)]
pub struct CompareArgs {
    /// FASTA, FASTQ or GenBank files (plain, gzip or BGZF), or saved runs of find (mmsat find
    /// --save-run)
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
    /// Output prefix
    #[arg(short, long)]
    out: PathBuf,
    /// Names of the inputs, comma-separated (default: file names without extensions); without
    /// --groups, also the group names
    #[arg(long, value_delimiter = ',')]
    names: Option<Vec<String>>,
    /// TSV of sequence<TAB>group, or input<TAB>sequence<TAB>group; sequences not in it are left out
    #[arg(long, value_name = "TSV")]
    groups: Option<PathBuf>,
    /// Threads (default: $LSB_DJOB_NUMPROC, else all cores)
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Sequence held in memory at once (Mb); a longer sequence is taken whole
    #[arg(long, default_value_t = 100)]
    batch_mb: usize,
    /// Print a JSON summary on stdout: output files, counts, calls, time per stage
    #[arg(long)]
    json: bool,
    /// Leave out the provenance line (#mm {json}) at the top of every table (also
    /// MM_NO_PROVENANCE=1)
    #[arg(long, help_heading = "Provenance")]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their first and last MiB
    #[arg(long, help_heading = "Provenance")]
    provenance_full: bool,
    /// Save each sequence file's find run in DIR, as NAME.mmrun, to compare it again later
    /// without finding
    #[arg(long, value_name = "DIR", help_heading = "Saved runs")]
    save_runs: Option<PathBuf>,
    /// Compare saved runs made by another mmsat version (its find may give other arrays)
    #[arg(long, help_heading = "Saved runs")]
    any_version: bool,
    /// The satellite engine alone, as `mmsat find --satellites-only`
    #[arg(long, help_heading = "Finding")]
    satellites_only: bool,
    /// Shortest satellite array reported (bp)
    #[arg(long, default_value_t = 1_000, help_heading = "Finding")]
    min_len: usize,
    /// Fewest copies in a satellite array
    #[arg(long, default_value_t = 3, help_heading = "Finding")]
    min_copies: usize,
    /// Longest satellite period looked for (bp)
    #[arg(long, default_value_t = 10_000, help_heading = "Finding")]
    max_period: u32,
    /// Copies less alike than this to the consensus count against a satellite array
    #[arg(long, default_value_t = 0.65, help_heading = "Finding")]
    min_identity: f64,
    /// Lowest identity (1 - circular edit distance / longer length) for two inputs' families to
    /// be one
    #[arg(long, default_value_t = 0.7, value_parser = crate::unit_interval, help_heading = "Comparing")]
    match_identity: f64,
    /// Largest difference in consensus length for two inputs' families to be one (fraction)
    #[arg(long, default_value_t = 0.15, value_parser = crate::below_one, help_heading = "Comparing")]
    match_len_diff: f64,
    /// Families with shorter consensuses match by identical unit only and are not analysed (bp)
    #[arg(long, default_value_t = 50, help_heading = "Comparing")]
    min_unit: usize,
    /// Families with longer consensuses are not analysed (bp)
    #[arg(long, default_value_t = 5_000, help_heading = "Comparing")]
    max_unit: usize,
    /// Keep apart families whose consensus is k times another's (a higher-order repeat unit) or
    /// 1/k of it; by default they join it and their copies are analysed as its monomers
    #[arg(long, help_heading = "Comparing")]
    no_multiples: bool,
    /// Monomers per group and family whose nearest relatives are looked for
    #[arg(long, default_value_t = 500, help_heading = "Comparing")]
    sample: usize,
    /// A monomer is private to its group when its nearest relative in the other group has at
    /// least this many times the differences of its nearest at home, plus --private-add
    #[arg(long, default_value_t = 1.25, help_heading = "Comparing")]
    private_ratio: f64,
    /// See --private-ratio
    #[arg(long, default_value_t = 3, help_heading = "Comparing")]
    private_add: u32,
    /// Bootstrap replicates for each call's support: each draws every group's sequences again,
    /// with replacement (0: none, and the support columns read NA)
    #[arg(long, default_value_t = 200, help_heading = "Comparing")]
    replicates: usize,
    /// Seed of the replicates' draws
    #[arg(long, default_value_t = 1, help_heading = "Comparing")]
    seed: u64,
    /// Relabellings of each pair's sequences between its two groups for the permutation tests:
    /// every one when there are no more, else this many drawn at random (0: none, and the p
    /// columns read NA)
    #[arg(long, default_value_t = 999, value_parser = clap::value_parser!(u64).range(0..=999_999), help_heading = "Comparing")]
    permutations: u64,
    /// Lowest frequency (each sequence weighed alike) at which a symbol is present in a group,
    /// for the site classes (above 0, at most 0.2)
    #[arg(long, default_value_t = 0.1, value_parser = site_freq, help_heading = "Comparing")]
    site_freq: f64,
    /// TSV of sequence<TAB>set, or input<TAB>sequence<TAB>set, naming sets of homologous
    /// sequences: the permutation tests are made again relabelling sequences only within each set
    /// (columns hom_* of compare_tests.tsv)
    #[arg(long, value_name = "TSV", help_heading = "Comparing")]
    homologues: Option<PathBuf>,
    /// Skip the runs of monomers copied between groups
    #[arg(long, help_heading = "Comparing")]
    no_exchange: bool,
    /// Most differences between two paired monomers in a run, as a fraction of the consensus length
    #[arg(long, default_value_t = 0.03, value_parser = crate::below_one, help_heading = "Comparing")]
    exchange_div: f64,
    /// Fewest consecutive monomer pairs in a run
    #[arg(long, default_value_t = 10, value_parser = clap::value_parser!(u64).range(1..), help_heading = "Comparing")]
    exchange_min: u64,
    /// Also write PREFIX.compare_trees.nwk: per analysed family of three sequences or more, a
    /// neighbour-joining tree of its sequences from d_xy between them (Newick, one line each)
    #[arg(long, help_heading = "Comparing")]
    trees: bool,
    /// Compare higher-order repeat (HOR) units too, as monomers are (PREFIX.compare_hors.tsv): each
    /// HOR array's units of its period against every stretch of as many monomers elsewhere
    #[arg(long, help_heading = "Comparing")]
    hors: bool,
    /// With --hors: a unit shares its type with another group when its nearest stretch there
    /// differs at no more than this fraction of its positions
    #[arg(long, default_value_t = 0.03, value_parser = crate::below_one, help_heading = "Comparing")]
    hor_div: f64,
    /// With --hors: where each sampled HOR unit's nearest relatives are, by group and by sequence
    /// (PREFIX.compare_hor_assign.tsv, PREFIX.compare_hor_sequences.tsv); with --orthologues, how
    /// often on an orthologue of its sequence, against nulls
    #[arg(long, requires = "hors", help_heading = "Comparing")]
    hor_assign: bool,
    /// With --hor-assign: TSV of sequence<TAB>label or input<TAB>sequence<TAB>label; sequences
    /// sharing a label are orthologues (a sequence may be listed with several labels)
    #[arg(long, value_name = "TSV", requires = "hor_assign", help_heading = "Comparing")]
    orthologues: Option<PathBuf>,
    /// Look for traces (single copies, short arrays) of each family in the groups with no arrays of
    /// it, and of a shuffle of its consensus (the null); reads every input again, and writes
    /// PREFIX.compare_traces.tsv
    #[arg(long, help_heading = "Traces")]
    traces: bool,
    /// Lowest identity of a trace to its family's consensus, repeated
    #[arg(long, default_value_t = 0.7, value_parser = crate::unit_interval, help_heading = "Traces")]
    trace_identity: f64,
    /// Families with fewer bases in arrays (over all groups) are not looked for
    #[arg(long, default_value_t = 10_000, help_heading = "Traces")]
    trace_min_bp: usize,
    /// Families with shorter consensuses are not looked for (bp)
    #[arg(long, default_value_t = 20, value_parser = clap::value_parser!(u64).range(13..), help_heading = "Traces")]
    trace_min_unit: u64,
}

/// A file's name without directories and FASTA/compression extensions (`mmsat find --save-run`
/// names the input so too).
pub(crate) fn stem(p: &Path) -> String {
    let mut s = p.file_name().map_or_else(|| p.to_string_lossy().into_owned(), |f| f.to_string_lossy().into_owned());
    for ext in [".gz", ".bgz", ".zst"] {
        if let Some(x) = s.strip_suffix(ext) {
            s = x.to_string();
        }
    }
    for ext in [".fasta", ".fa", ".fna", ".fas", ".fastq", ".fq", ".gbk", ".gb", ".embl"] {
        if let Some(x) = s.strip_suffix(ext) {
            return x.to_string();
        }
    }
    s
}

/// `--site-freq`: above 0 and at most 0.2 (so that a position's commonest
/// symbol, at a fifth or more, is always present).
fn site_freq(s: &str) -> std::result::Result<f64, String> {
    match s.parse::<f64>() {
        Ok(x) if x > 0.0 && x <= 0.2 => Ok(x),
        _ => Err(format!("{s}: expected a number above 0 and at most 0.2")),
    }
}

/// Groups (or sets of homologues, `what`) by (input or "", sequence).
fn read_groups(path: &Path, what: &str) -> Result<HashMap<(String, String), String>> {
    let f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut m = HashMap::new();
    for (i, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let (input, seq, group) = match f.as_slice() {
            [s, g] => ("", *s, *g),
            [i, s, g] => (*i, *s, *g),
            _ => bail!("{} line {}: expected sequence<TAB>{what} or input<TAB>sequence<TAB>{what}", path.display(), i + 1),
        };
        if seq.is_empty() || group.is_empty() {
            bail!("{} line {}: empty sequence or {what}", path.display(), i + 1);
        }
        if m.insert((input.to_string(), seq.to_string()), group.to_string()).is_some() {
            bail!("{} line {}: {seq} listed twice", path.display(), i + 1);
        }
    }
    Ok(m)
}

/// `--orthologues`: one entry per line, input "" for any.
fn read_orthologues(path: &Path) -> Result<Vec<Orthologue>> {
    let f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut v: Vec<Orthologue> = Vec::new();
    for (i, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let (input, seq, label) = match f.as_slice() {
            [s, l] => (None, *s, *l),
            [i, s, l] => (Some(i.to_string()), *s, *l),
            _ => bail!("{} line {}: expected sequence<TAB>label or input<TAB>sequence<TAB>label", path.display(), i + 1),
        };
        if seq.is_empty() || label.is_empty() || input.as_ref().is_some_and(|x| x.is_empty()) {
            bail!("{} line {}: empty field", path.display(), i + 1);
        }
        let o = Orthologue { input, seq: seq.to_string(), label: label.to_string() };
        if v.contains(&o) {
            bail!("{} line {}: listed twice", path.display(), i + 1);
        }
        v.push(o);
    }
    Ok(v)
}

/// `mmsat compare` under mm-io's run log, as `mmsat find`.
pub fn run(la: &LogArgs, a: &CompareArgs) {
    let mut inputs = a.inputs.clone();
    inputs.extend(a.groups.clone());
    inputs.extend(a.homologues.clone());
    inputs.extend(a.orthologues.clone());
    let nt = threads(a.threads);
    run_logged(la, "compare", nt, &inputs, (a.no_provenance, a.provenance_full), |prov| compare(a, nt, prov));
}

fn compare(a: &CompareArgs, nt: usize, prov: &mmio::Provenance) -> Result<()> {
    let t0 = Instant::now();
    rayon::ThreadPoolBuilder::new().num_threads(nt).build_global()?;
    // saved runs among the inputs, known by their content and checked before any find runs
    let saved: Vec<Option<SavedRun>> = a
        .inputs
        .iter()
        // only regular files: a pipe's first bytes would be lost to the sequence reader
        .map(|p| if !p.is_file() { Ok(None) } else { SavedRun::probe(p).with_context(|| format!("reading {}", p.display())) })
        .collect::<Result<_>>()?;
    let names: Vec<String> = match &a.names {
        Some(n) if n.len() != a.inputs.len() => bail!("--names gives {} names for {} inputs", n.len(), a.inputs.len()),
        Some(n) => n.clone(),
        None => a.inputs.iter().zip(&saved).map(|(p, s)| s.as_ref().map_or_else(|| stem(p), |s| s.name.clone())).collect(),
    };
    for (i, n) in names.iter().enumerate() {
        if names[..i].contains(n) {
            bail!("two inputs are named {n}; give --names");
        }
    }
    let groups = a.groups.as_deref().map(|p| read_groups(p, "group")).transpose()?;
    let homologues = a.homologues.as_deref().map(|p| read_groups(p, "set")).transpose()?;
    let orthologues = a.orthologues.as_deref().map(read_orthologues).transpose()?.unwrap_or_default();
    if groups.is_none() && a.inputs.len() < 2 {
        bail!("one input: give --groups to split it into groups");
    }
    let base = if a.satellites_only { Params::satellites_only() } else { Params::default() };
    let p = Params { min_len: a.min_len, min_copies: a.min_copies, max_period: a.max_period, min_identity: a.min_identity, ..base };
    let cp = CompareParams {
        min_identity: a.match_identity,
        max_len_diff: a.match_len_diff,
        min_unit: a.min_unit,
        max_unit: a.max_unit,
        multiples: !a.no_multiples,
        sample: a.sample,
        private_ratio: a.private_ratio,
        private_add: a.private_add,
        replicates: a.replicates,
        seed: a.seed,
        permutations: a.permutations as usize,
        site_freq: a.site_freq,
        trees: a.trees,
        hors: a.hors.then(|| HorParams { shared_div: a.hor_div, assign: a.hor_assign, orthologues: orthologues.clone() }),
        exchange: (!a.no_exchange).then(|| HorPairParams {
            max_div: a.exchange_div,
            min_run: a.exchange_min as usize,
            ..HorPairParams::default()
        }),
        ..CompareParams::default()
    };
    let mut c = Comparer::new(p, cp);
    if let Some(h) = &homologues {
        let h = h.clone();
        c.homologues(move |input, seq| h.get(&(input.to_string(), seq.to_string())).or_else(|| h.get(&(String::new(), seq.to_string()))).cloned());
    }
    for s in saved.iter().flatten() {
        c.check_saved(s, a.any_version)?;
    }
    if let Some(d) = &a.save_runs {
        std::fs::create_dir_all(d).with_context(|| format!("creating {}", d.display()))?;
    }
    if a.traces {
        if saved.iter().any(|s| s.is_some()) {
            bail!("--traces reads every input's sequences again, so it needs sequence files, not saved runs");
        }
        c.keep_array_spans();
    }
    let opts = mmsat::ReadOptions { batch_bp: a.batch_mb.max(1) * 1_000_000, threads: nt.clamp(1, 8) };
    // per input: the path the JSON gives (a saved run's sequence file), and its keys on saved runs
    let mut json_inputs: Vec<(String, String)> = Vec::with_capacity(a.inputs.len());
    for ((path, name), s) in a.inputs.iter().zip(&names).zip(&saved) {
        let t = Instant::now();
        let group = |seq: &str| match &groups {
            Some(m) => m.get(&(name.clone(), seq.to_string())).or_else(|| m.get(&(String::new(), seq.to_string()))).cloned(),
            None => Some(name.clone()),
        };
        if s.is_some() {
            let (h, f) = SavedRun::load(path).with_context(|| format!("reading {}", path.display()))?;
            c.check_saved(&h, a.any_version)?;
            c.add_found(name, f, group);
            step!(
                "{name}: loaded the saved run {} in {:.1}s (found in {:.1}s by mmsat {})",
                path.display(),
                t.elapsed().as_secs_f64(),
                h.find_seconds,
                h.mmsat
            );
            let keys = format!(
                ",\"saved_run\":{},\"saved_by\":{},\"find_seconds\":{:.1}",
                json_str(&path.to_string_lossy()),
                json_str(&h.mmsat),
                h.find_seconds
            );
            json_inputs.push((h.input_path, keys));
            continue;
        }
        let f = c.find_file(path, &opts).with_context(|| format!("reading {}", path.display()))?;
        let mut msg = format!("{name}: found in {:.1}s", t.elapsed().as_secs_f64());
        let mut keys = String::new();
        if let Some(d) = &a.save_runs {
            let to = d.join(format!("{name}.mmrun"));
            let meta = InputMeta {
                name: name.clone(),
                path: std::path::absolute(path).unwrap_or_else(|_| path.clone()).to_string_lossy().into_owned(),
                size: std::fs::metadata(path).map_or(0, |m| m.len()),
                command: "compare".into(),
            };
            let n = c.save_found(&f, &to, &meta).with_context(|| format!("writing {}", to.display()))?;
            msg += &format!("; run saved to {} ({:.1} MB)", to.display(), n as f64 / 1e6);
            keys = format!(",\"saved_to\":{}", json_str(&to.to_string_lossy()));
        }
        c.add_found(name, f, group);
        step!("{msg}");
        json_inputs.push((path.to_string_lossy().into_owned(), keys));
    }
    if c.groups().len() < 2 {
        bail!("{} group(s) with sequences: nothing to compare", c.groups().len());
    }
    let mut r = c.finish();
    let spans = std::mem::take(&mut r.array_spans);
    type Writer = fn(&mut std::io::BufWriter<std::fs::File>, &mmsat::compare::Comparison) -> std::io::Result<()>;
    let files: [(&str, Writer); 9] = [
        (".compare_families.tsv", mmsat::compare::write_families),
        (".compare_members.tsv", mmsat::compare::write_members),
        (".compare_groups.tsv", mmsat::compare::write_groups),
        (".compare_pairs.tsv", mmsat::compare::write_pairs),
        (".compare_arrays.tsv", mmsat::compare::write_arrays),
        (".compare_exchange.tsv", mmsat::compare::write_exchange),
        (".compare_tests.tsv", mmsat::compare::write_tests),
        (".compare_assign.tsv", mmsat::compare::write_assign),
        (".compare_sequences.tsv", mmsat::compare::write_sequences),
    ];
    for (suffix, write) in files {
        Out::create(&a.out, suffix, prov)?.write(|w| write(w, &r))?;
    }
    if a.trees {
        // Newick, which has no comment line: no provenance
        Out::create_foreign(&a.out, ".compare_trees.nwk")?.write(|w| mmsat::compare::write_trees(w, &r))?;
    }
    if a.hors {
        Out::create(&a.out, ".compare_hors.tsv", prov)?.write(|w| mmsat::compare::write_hors(w, &r))?;
    }
    if a.hor_assign {
        Out::create(&a.out, ".compare_hor_assign.tsv", prov)?.write(|w| mmsat::compare::write_hor_assign(w, &r))?;
        Out::create(&a.out, ".compare_hor_sequences.tsv", prov)?.write(|w| mmsat::compare::write_hor_sequences(w, &r))?;
    }
    let traces = if a.traces { Some(trace_step(a, &r, spans, &opts, prov)?) } else { None };
    let shared = r.families.iter().filter(|f| f.n_groups() >= 2).count();
    let analysed = r.families.iter().filter(|f| f.analysed).count();
    let calls = [Call::Homogenised, Call::Separate, Call::Takeover, Call::Partial, Call::Few]
        .map(|k| (k.as_str(), r.pairs.iter().filter(|p| p.call == k).count()));
    let t = &r.timings;
    let hor_calls = [Call::Homogenised, Call::Separate, Call::Takeover, Call::Partial, Call::Few]
        .map(|k| (k.as_str(), r.hors.iter().filter(|p| p.call == k).count()));
    if a.hors {
        step!(
            "HOR units: {} pairs ({}); {:.1}s",
            r.hors.len(),
            hor_calls.iter().map(|(k, n)| format!("{n} {k}")).collect::<Vec<_>>().join(", "),
            t.hors_s
        );
    }
    // with --homologues: the sets with sequences in a group, and the rows tested within them
    let hom_sum = homologues.as_ref().map(|h| {
        let mut sets: Vec<&String> = r
            .inputs
            .iter()
            .flat_map(|x| x.seq_names.iter().zip(&x.seq_groups).filter(|g| g.1.is_some()).map(move |(s, _)| (x.name.clone(), s)))
            .filter_map(|(i, s)| h.get(&(i, s.clone())).or_else(|| h.get(&(String::new(), s.clone()))))
            .collect();
        sets.sort_unstable();
        sets.dedup();
        let tested = r.tests.iter().filter(|t| t.homologues.as_ref().is_some_and(|x| x.permutations > 0)).count();
        step!("homologues: {} sets with sequences in a group; {tested} of {} pairs tested within them", sets.len(), r.tests.len());
        format!("\"homologues\":{{\"sets\":{},\"tested\":{tested}}},", sets.len())
    });
    let hom_sum = hom_sum.unwrap_or_default();
    // with --hor-assign: the sequence-level orthologue test over the rows between two groups
    let tested: usize = r.hor_assign.iter().filter(|x| x.groups[0] != x.groups[1]).map(|x| x.seqs).sum();
    let near_orth: usize = r.hor_assign.iter().filter(|x| x.groups[0] != x.groups[1]).map(|x| x.seqs_orth).sum();
    let matched = mmsat::compare::matched_orthologues(&orthologues, &r.inputs);
    if a.hor_assign {
        step!(
            "HOR units by sequence: {} rows of compare_hor_assign.tsv, {} of compare_hor_sequences.tsv; of {tested} sequences tested between two groups, {near_orth} have their units' nearest relatives most often on an orthologue",
            r.hor_assign.len(),
            r.hor_sequences.len(),
        );
        if a.orthologues.is_some() {
            step!("orthologues: {matched} of {} lines name a sequence of the inputs", orthologues.len());
            if matched < orthologues.len() {
                mmio::log::warn!("{} lines of --orthologues name no sequence of the inputs", orthologues.len() - matched);
            }
        }
    }
    let secs = t0.elapsed().as_secs_f64();
    step!(
        "{} inputs, {} groups; {} families across inputs, {shared} in two groups or more, {analysed} analysed; {} pairs ({}); {} array pairs with exchange; find {:.1}s, match {:.1}s, project {:.1}s, stats {:.1}s, nearest {:.1}s, exchange {:.1}s, tests {:.1}s, assign {:.1}s; {secs:.1}s on {nt} threads",
        r.inputs.len(),
        r.groups.len(),
        r.families.len(),
        r.pairs.len(),
        calls.iter().map(|(k, n)| format!("{n} {k}")).collect::<Vec<_>>().join(", "),
        r.exchange.len(),
        t.find_s,
        t.match_s,
        t.project_s,
        t.stats_s,
        t.nearest_s,
        t.exchange_s,
        t.tests_s,
        t.assign_s,
    );
    if a.json {
        let path = |suffix: &str| json_str(&with_suffix(&a.out, suffix).to_string_lossy());
        let list = |v: &mut dyn Iterator<Item = String>| v.collect::<Vec<_>>().join(",");
        let inputs = list(&mut r.inputs.iter().zip(&json_inputs).map(|(x, (p, keys))| {
            format!(
                "{{\"name\":{},\"path\":{},\"sequences\":{},\"bp\":{},\"grouped_bp\":{},\"arrays\":{},\"families\":{},\"seconds\":{:.1}{keys}}}",
                json_str(&x.name),
                json_str(p),
                x.seq_names.len(),
                x.bp,
                x.grouped_bp,
                x.arrays,
                x.families,
                x.seconds
            )
        }));
        let groups = list(&mut r.groups.iter().map(|g| json_str(g)));
        let trees = if a.trees { format!(",\"trees\":{}", path(".compare_trees.nwk")) } else { String::new() };
        let calls = list(&mut calls.iter().map(|(k, n)| format!("\"{k}\":{n}")));
        // keys for --hors only, so that the line is otherwise as before
        let (hor_out, hor_rows, hor_secs) = if a.hors {
            let hc = list(&mut hor_calls.iter().map(|(k, n)| format!("\"{k}\":{n}")));
            (
                format!(",\"hors\":{}", path(".compare_hors.tsv")),
                format!("\"hors\":{},\"hor_calls\":{{{hc}}},", r.hors.len()),
                format!(",\"hors\":{:.1}", t.hors_s),
            )
        } else {
            (String::new(), String::new(), String::new())
        };
        // keys for --hor-assign only, after every other
        let (ha_out, ha_rows) = if a.hor_assign {
            (
                format!(",\"hor_assign\":{},\"hor_sequences\":{}", path(".compare_hor_assign.tsv"), path(".compare_hor_sequences.tsv")),
                format!(
                    "\"hor_assign\":{},\"hor_sequences\":{},\"hor_orthologues\":{{\"lines\":{},\"matched\":{matched},\"tested\":{tested},\"nearest_orthologue\":{near_orth}}},",
                    r.hor_assign.len(),
                    r.hor_sequences.len(),
                    orthologues.len()
                ),
            )
        } else {
            (String::new(), String::new())
        };
        // with --traces: the table, a summary and the stage's time
        let (tr_out, tr_sum, tr_stage) = match &traces {
            Some((x, s)) => (
                format!(",\"traces\":{}", path(".compare_traces.tsv")),
                format!(
                    "\"traces\":{{\"families\":{},\"rows\":{},\"with_traces\":{},\"more_than_null\":{},\"bp\":{}}},",
                    x.families,
                    x.rows.len(),
                    x.rows.iter().filter(|r| r.traces > 0).count(),
                    x.rows.iter().filter(|r| r.traces > r.null_traces).count(),
                    x.bp
                ),
                format!(",\"traces\":{s:.1}"),
            ),
            None => Default::default(),
        };
        println!(
            "{{\"mmsat\":{},\"command\":\"compare\",\"inputs\":[{inputs}],\"groups\":[{groups}],\"outputs\":{{\"families\":{},\"members\":{},\"groups\":{},\"pairs\":{},\"arrays\":{},\"exchange\":{},\"tests\":{},\"assign\":{},\"sequences\":{}{trees}{hor_out}{tr_out}{ha_out}}},\
\"families\":{},\"shared\":{shared},\"analysed\":{analysed},\"pairs\":{},\"calls\":{{{calls}}},\"exchange\":{},\"assign\":{},\"sequences\":{},\"trees\":{},{hor_rows}{tr_sum}{hom_sum}{ha_rows}\
\"stage_seconds\":{{\"find\":{:.1},\"match\":{:.1},\"project\":{:.1},\"stats\":{:.1},\"nearest\":{:.1},\"exchange\":{:.1},\"tests\":{:.1},\"assign\":{:.1}{hor_secs}{tr_stage}}},\"threads\":{nt},\"seconds\":{secs:.1}}}",
            json_str(env!("CARGO_PKG_VERSION")),
            path(".compare_families.tsv"),
            path(".compare_members.tsv"),
            path(".compare_groups.tsv"),
            path(".compare_pairs.tsv"),
            path(".compare_arrays.tsv"),
            path(".compare_exchange.tsv"),
            path(".compare_tests.tsv"),
            path(".compare_assign.tsv"),
            path(".compare_sequences.tsv"),
            r.families.len(),
            r.pairs.len(),
            r.exchange.len(),
            r.assign.len(),
            r.sequences.len(),
            r.trees.len(),
            t.find_s,
            t.match_s,
            t.project_s,
            t.stats_s,
            t.nearest_s,
            t.exchange_s,
            t.tests_s,
            t.assign_s,
        );
    }
    Ok(())
}

/// `--traces`: reads every input again (its sequences in the order of the
/// first read) for traces of the families its groups have no arrays of, and
/// writes PREFIX.compare_traces.tsv. Returns the traces and the seconds.
fn trace_step(
    a: &CompareArgs,
    r: &mmsat::compare::Comparison,
    spans: Vec<Vec<ArraySpan>>,
    opts: &mmsat::ReadOptions,
    prov: &mmio::Provenance,
) -> Result<(Traces, f64)> {
    let t0 = Instant::now();
    let tp = TraceParams {
        min_unit: a.trace_min_unit as usize,
        max_unit: a.max_unit,
        min_bp: a.trace_min_bp,
        min_identity: a.trace_identity,
        min_span: 1.0 - a.match_len_diff,
        seed: a.seed,
        ..TraceParams::default()
    };
    let mut tr = Tracer::new(r, spans, tp);
    step!("traces: {} families to look for, indexed in {:.1}s", tr.families(), t0.elapsed().as_secs_f64());
    let mut read = 0;
    for (i, path) in a.inputs.iter().enumerate() {
        if tr.needs(i) {
            let t = Instant::now();
            tr.add_file(i, path, opts).with_context(|| format!("reading {} again for --traces", path.display()))?;
            step!("{}: traces looked for in {:.1}s", r.inputs[i].name, t.elapsed().as_secs_f64());
            read += 1;
        }
    }
    let x = tr.finish();
    Out::create(&a.out, ".compare_traces.tsv", prov)?.write(|w| write_traces(w, r, &x))?;
    let secs = t0.elapsed().as_secs_f64();
    step!(
        "traces: {} families looked for in {} family-group pairs; {} with traces, {} with more than their null; {} inputs read again, {} bp searched in {:.1}s ({} extensions, {:.3e} cells, longest piece {:.1}s); {secs:.1}s",
        x.families,
        x.rows.len(),
        x.rows.iter().filter(|r| r.traces > 0).count(),
        x.rows.iter().filter(|r| r.traces > r.null_traces).count(),
        read,
        x.bp,
        x.search_s,
        x.extensions,
        x.cells as f64,
        x.longest_piece_s
    );
    Ok((x, secs))
}
