# mmsat

mmsat is a command-line tool and Rust library that finds tandem repeat arrays of every period, 1 bp
to 10 kb, in genome assemblies. It reads FASTA, FASTQ or GenBank (plain, gzip or BGZF) and writes
BED and TSV. For each array it gives the consensus, copies, any higher-order repeat (HOR) and a
family shared across the genome. It finds more planted arrays than TRF, FasTAN or TRASH_2, and runs
human CHM13 faster than FasTAN.

## Install

```sh
cargo install mmsat --locked                              # the mmsat command
cargo add mmsat --no-default-features --features fasta    # the library, reading files
```

`--locked` builds with the dependency versions mmsat was tested with. Building needs Rust 1.88 or
later. Binaries for Linux (x86_64), macOS (arm64 and x86_64) and Windows are on the
[releases page](https://github.com/ARU-life-sciences/mmsat/releases).

## Usage

```sh
mmsat find genome.fa.gz -o out -j 16                  # out.tandem.bed, out.arrays.tsv, out.families.tsv
mmsat find genome.fa.gz -o out --monomers --hor-pairs # also each copy, and runs of monomers copied between arrays
mmsat find genome.fa.gz -o out --templates known.fa   # name families after known repeats (out.templates.tsv)
mmsat find genome.fa.gz -o out --mask-min 10000       # out.mask.bed: arrays of 10 kb or more, merged, to mask
mmsat find genome.fa.gz -o out --trf --rm-out         # also TRF's .dat and RepeatMasker's .out layouts
mmsat compare human.fa.gz chimp.fa.gz gorilla.fa.gz -o apes -j 16   # satellites across genomes
mmsat compare clover.fa.gz --groups subgenomes.tsv -o clover -j 16  # or across one assembly's subgenomes
```

| Command or option | What it does |
|---|---|
| `find` | finds the arrays of one input, their copies, HORs and families |
| `compare` | runs `find` on each input and compares the families between groups |
| `--monomers` | one row per copy |
| `--family-divergence` | each array's copies against its family's consensus as well as its own |
| `--templates FASTA` | names families after the closest known repeat (identity 0.7 or more) |
| `--hor-pairs` | runs of 10 or more monomers that match another run, within and between arrays |
| `--mask-min N`, `--trf`, `--rm-out` | the arrays as a mask, a TRF `.dat` and a RepeatMasker `.out` |
| `--json` | a one-line JSON summary on stdout |
| `--satellites-only` | the satellite engine alone |
| `--min-len`, `--min-copies`, `--max-period`, `--min-identity` | tune the satellite engine (1 kb, 3 copies, 10 kb, 0.65) |
| `--batch-mb` | how much sequence is held at once (100 Mb) |

Three detectors run on each batch. The satellite engine finds arrays of any period up to 10 kb by
k-mer recurrence, with their HORs. The neighbour-copy detector finds arrays of a few or diverged
copies by aligning each copy with its neighbour, as FasTAN does. The short-period detector finds
periods 1 to 50 bp with TRF's scores. Families are then formed across the whole input, each named by
its canonical consensus, so the same satellite reads the same in every genome.
[docs/method.md](docs/method.md) has each step.

`compare` makes one group per input, or `--groups` assigns sequences to groups. For each family of
50 to 5,000 bp in two groups or more, it gives the diversity within each group and the divergence
between them (d_xy, net divergence, F_ST). Each pair of groups gets a call: `homogenised` (one
pool), `separate`, `takeover`, `partial` or `few`. Its support is the share of 200 bootstrap
replicates over each group's sequences that give the same call.

### Library

```rust,no_run
fn main() -> std::io::Result<()> {
    // a file: FASTA, FASTQ or GenBank, plain, gzip or BGZF
    let report = mmsat::find_file("genome.fa.gz", &mmsat::Params::default())?;
    for a in &report.arrays {
        println!("{}\t{}\t{}\t{}\t{}", report.seq_name(a), a.start, a.end, a.period(), a.detector.as_str());
    }
    let s = report.summary(); // counts per detector, bases covered, families
    println!("{} arrays covering {} bp in {} families", s.arrays, s.covered_bp, s.families);
    Ok(())
}
```

`Params` holds every threshold and turns detectors off (`short: None`, `diverged: None`).
`find_arrays` takes sequences already in memory, and `Engine` takes them in batches. Without the
`fasta` feature, the library depends only on rayon. API docs: [docs.rs/mmsat](https://docs.rs/mmsat).

## Output

Coordinates are 0-based and half-open, as in BED. Every table starts with a provenance line,
`#mm {json}` (version, git commit, command line, input fingerprint), then a header line starting
with `#`. bedtools reads the BED with it in place; pandas needs `skiprows=1`; `--no-provenance`
leaves it out.

| File | One row per | When |
|---|---|---|
| `PREFIX.tandem.bed` | array: BED6 (name = family), then period, copies, identity and consensus length | always |
| `PREFIX.arrays.tsv` | array: position, family, strand, period, copies, identity, HOR, GC, consensus, detector | always |
| `PREFIX.families.tsv` | family, largest first: consensus length, arrays, total bp, sequences, identity, consensus | always |
| `PREFIX.monomers.tsv` | copy | `--monomers` |
| `PREFIX.divergence.tsv`, `.templates.tsv`, `.hor_pairs.tsv`, `.hor_summary.tsv` | array; named family; run of paired monomers; array pair and shift | the analyses |
| `PREFIX.mask.bed` | stretch of arrays of at least N bp, merged | `--mask-min N` |
| `PREFIX.dat`, `PREFIX.rm.out` | array, in TRF's and RepeatMasker's layouts (no provenance line) | `--trf`, `--rm-out` |
| `PREFIX.compare_*.tsv` | six tables, from families across inputs to pairs of groups with their calls | `compare` |

stdout is empty without `--json`. stderr is the run log (`-q`, `-v`, `-vv`, `--log FILE`).
The exit status is 0 on success, 1 on an error and 2 for bad arguments.
[docs/output.md](docs/output.md) defines every column, with examples.

## Performance

| Task (data) | mmsat 0.2 | FasTAN 0.8 | TRF 4.09 | TRASH_2 (735bb6e) |
|---|---|---|---|---|
| Long planted arrays found, period right (of 336) | 293, 291 | 230, 203 | 167, 164 | 109, 107 |
| Short planted arrays found, period right (of 680) | 522, 518 | 464, 404 | 522, 511 | 71, 69 |
| False positives (bp per Mb of flank) | 44 | 8.5 | 64 | 23,532 |
| Planted set (12.7 Mb), time | 6 s on 2 threads | | | 5 min on 4 cores |
| *Arabidopsis thaliana* Kew-1 (133 Mb), 2 threads | 23 s, 228 MB | 41 s, 40 MB | not finished in 12 h | |
| Human CHM13 (3.1 Gb), 2 threads | 568 s, 1.17 GB | 881 s, 0.53 GB | not finished in 12 h | |
| Human CHM13 (3.1 Gb), 16 threads | 104 s, 2.33 GB | 179 s, 2.61 GB | | |

Planted arrays (`bench/planted.py`) have periods of 20 to 2,000 bp and up to 30% divergence (long),
or 1 to 50 bp (short). TRASH_2 looks for periods of 7 to 1,000 bp; its false positives are array
ends that stop at its window edges. Genome runs alternated mmsat and FasTAN on one node (AMD EPYC
7713); TRF stalls on arrays longer than its `-l` limit.

- **Threads.** Kew-1 gives identical output on 1, 4 and 8 threads (46, 14 and 8 s).
- **TRF layout.** On the 4,975 Kew-1 arrays both tools call at the same place, the `--trf` score
  agrees with TRF's for 4,875.
- **RepeatMasker layout.** The `--rm-out` class matches RepeatMasker's for 84% of the CHM13 arrays
  it calls either class.
- **HORs.** In CHM13 the `--hor-pairs` shifts within alpha-satellite arrays are multiples of the
  known HOR lengths (12 monomers on chrX, 6 on chr7, 16 on chr17, 34 on chrY).
- **compare.** On simulated groups 1,380 of 1,400 calls were right. Across CHM13 and six T2T apes,
  human alpha-satellite monomers are nearer their relatives in chimpanzee (0.083 differences per
  position) than in gorilla (0.095), the orangutans (0.137) and siamang (0.179).

[docs/benchmarks.md](docs/benchmarks.md) has the method, every result and the scripts (`bench/`).

## Limitations

- A sequence may be up to 4,294,967,295 bp long.
- Only satellite-engine arrays (1 kb and 3 copies or more by default) get HOR columns.
- Arrays from different detectors can overlap (a microsatellite inside a satellite monomer, say).
- Array and family IDs (`A1`, `F1`) hold within one run; compare families by consensus, or with
  `compare`.
- `--rm-out` writes `Simple_repeat` and `Satellite` lines, never `Low_complexity`.
- `compare` calls are noisy on families of degenerate copies (diversity 0.2 or more). Low support
  flags many such calls, but not all. Groups of two sequences cap support near 0.5. `compare` can join
  a small family at half or a quarter of a larger one's length by mistake (`--no-multiples` stops it).
- A `compare` call says whether two groups' monomers mix, not how long ago they split.

## More

- `PREFIX.tandem.bed` works directly as a mask (`mmft mask -b`, `bedtools maskfasta`).
- [llms.txt](llms.txt): a one-page summary for language models and scripts.
- [docs/notes/comparator_bugs.md](docs/notes/comparator_bugs.md): bugs found in the other tools.

## Citation and related tools

Cite the repository and the version used.

- [TRF](https://github.com/Benson-Genomics-Lab/TRF): Benson (1999), *Nucleic Acids Res* 27:573,
  [doi:10.1093/nar/27.2.573](https://doi.org/10.1093/nar/27.2.573). The short-period detector uses
  its scores; `--trf` writes its `.dat` layout.
- [FasTAN](https://github.com/thegenemyers/FASTAN): the neighbour-copy detector follows its method.
- [TRASH_2](https://github.com/vlothec/TRASH_2), the successor of TRASH (Wlodzimierz et al. 2023,
  *Bioinformatics* 39:btad308,
  [doi:10.1093/bioinformatics/btad308](https://doi.org/10.1093/bioinformatics/btad308)): the ideas
  for the three analyses.
- [cdet](https://github.com/ARU-life-sciences/cdet) finds centromeres with mmsat as its engine;
  mmsat knows nothing of centromeres.
- [mmft](https://github.com/ARU-life-sciences/mmft) reads the sequences;
  [mm-io](https://crates.io/crates/mm-io) writes the provenance line and the run log.

## Licence

MIT ([LICENSE](LICENSE)). The neighbour-copy detector takes FasTAN's method, not its code (BSD
3-clause, © 2020 Eugene W. Myers). The analyses take their ideas from TRASH_2 (MIT); the methods
and code are mmsat's own.
