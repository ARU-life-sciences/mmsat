# mmsat

Fast tandem-repeat detection for genome assemblies, from microsatellites to satellites with higher-order structure. mmsat finds tandem arrays of every period from 1 bp to 10 kb in one run. For each array it gives the consensus unit, the copies and their identity to it, any higher-order repeat (HOR), and a family shared with related arrays anywhere in the genome. It reads FASTA, FASTQ or GenBank, plain, gzip or BGZF, and the library depends only on rayon.

mmsat is also the engine behind [cdet](https://github.com/ARU-life-sciences/cdet), but it knows nothing about centromeres and can be used on its own.

**Documentation:** [output columns](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md) · [library API](https://docs.rs/mmsat) · [changelog](https://github.com/ARU-life-sciences/mmsat/blob/main/CHANGELOG.md) · [llms.txt](https://github.com/ARU-life-sciences/mmsat/blob/main/llms.txt), a one-page summary for language models and scripts.

## Install

```sh
cargo install mmsat --locked
```

`--locked` builds with the dependency versions mmsat was tested with. From 0.2.1, each [GitHub release](https://github.com/ARU-life-sciences/mmsat/releases) also has binaries for Linux (x86_64), macOS (arm64 and x86_64) and Windows.

## Use

```sh
mmsat find genome.fa.gz -o out -j 16
```

This writes three tables:

- `out.tandem.bed`: one line per array, sorted. BED6 (the name is the family, the score the array score capped at 1000, the strand the family's), then period, copies, identity to the consensus and consensus length. It works directly as a mask (`mmft mask -b`, `bedtools maskfasta`).
- `out.arrays.tsv`: one row per array: position and length, array and family names, strand, period, consensus length, copies, mean and median copy identity, HOR multiplicity, unit length, fraction and copy identity, GC, the consensus (turned to the family's strand and phase) and the detector that found it (`satellite`, `short` or `diverged`).
- `out.families.tsv`: one row per family, largest first: consensus length, arrays, total bp, sequences carrying it, the largest array and its sequence, mean identity, arrays with a HOR, and the family consensus.

[docs/output.md](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md) defines every column, with examples. Coordinates are 0-based and half-open, as in BED.

The options:

- `--monomers` adds `out.monomers.tsv`, one row per copy.
- `--json` prints a one-line JSON summary on stdout: the files written, the counts per detector, the families and the run time.
- `--satellites-only` runs the satellite engine alone, as mmsat 0.1 did.
- `--min-len`, `--min-copies`, `--max-period` and `--min-identity` tune the satellite engine.
- `--batch-mb` sets how much sequence is held at once (100 Mb by default; a longer sequence is taken whole).

Sequences may be up to 4,294,967,295 bp long. Results do not depend on the thread count or the batch size. `mmsat find --help` describes the outputs and the exit status (0 success, 1 error, 2 bad arguments).

### Analyses

Three analyses run once the families are known, each only when asked for. They never change the tables above, and each writes a table of its own. The ideas come from TRASH_2 (MIT licence); the methods are mmsat's own.

- `--family-divergence` writes `out.divergence.tsv`: each array's copies against its family's consensus as well as its own, so arrays that have drifted from the rest of their family stand out (with `--monomers`, each copy's too). In *A. thaliana* Kew-1, the 149 CEN178 arrays' copies are on average 0.920 identical to their own consensus and 0.880 to the family's; 49 arrays differ by more than 0.05.
- `--templates known.fa` names families after known repeats (`out.templates.tsv`): the template closest to the family consensus by exact circular edit distance, over every rotation and both strands, at identity 0.7 or more. CEN178 (GenBank X04322.1) names all 149 Kew-1 arrays; human alpha satellite (Dfam ALR) names six CHM13 families.
- `--hor-pairs` finds runs of at least 10 monomers that match another run monomer by monomer (at most 3% differences each): within an array, which gives its HORs, between arrays and between chromosomes, as direct copies (`parallel`, arrays on the same strand) or inversions (`inverted`, opposite strands). `out.hor_pairs.tsv` lists the runs and `out.hor_summary.tsv` gathers them by array pair and shift. In CHM13 the shifts within alpha-satellite arrays are multiples of the known HOR lengths (12 monomers on chrX, 6 on chr7, 16 on chr17, 34 on chrY), and between chromosomes the HORs shared by chr13 and chr21, and by chr14 and chr22, stand out. On CHM13 it adds 2% to the run time and writes 6.4 million runs (83 MB gzipped).

### More outputs

Every table starts with a provenance line, `#mm {json}` (mmsat's version and git commit, the command line, and the input's size and fingerprint), as every mm\* tool writes; bedtools reads the BED with it in place, pandas needs `skiprows=1`, and `--no-provenance` leaves it out. The TRF and RepeatMasker files below have none, as their readers skip a fixed header. stderr is the run log (`-q`, `-v`, `-vv`, `--log FILE`). Three more outputs, each only when asked for, for the tools that already read other formats:

- `--mask-min N` writes `out.mask.bed`: the arrays of at least N bp, merged, to mask before whole-genome alignment or SV calling. In the two haplotypes of silver birch (*Betula pendula*, dhBetPend1), a comparison called 77 insertions of 823 bp, one every 3.3 kb, in one 270 kb stretch: there hap1's array has a 3.34 kb unit where hap2's has a 2.52 kb one (two 1.26 kb monomers), so every hap1 unit is about 820 bp longer. `--mask-min 10000` covers all 77 in both haplotypes.
- `--trf` writes `out.dat` in Tandem Repeats Finder's `.dat` layout, with TRF's statistics (copies, percent matches and indels between adjacent copies, score, composition, entropy). On the 4,975 *A. thaliana* Kew-1 arrays both tools call at the same place, the score agrees with TRF's for 4,875 and percent matches for 4,921.
- `--rm-out` writes `out.rm.out` in RepeatMasker's `.out` layout: `Simple_repeat` named `(CA)n` for units up to 20 bp, `Satellite` named after the template or family above. That line matches RepeatMasker's own class for 84% of the CHM13 arrays it calls either class.

`--trf` and `--rm-out` share the statistics, computed only when one of them is asked for; on CHM13 at 16 threads the two together took 136 s and 2.36 GB against 132 s and 2.24 GB without them (medians of three runs, alternating on one node). Without the new flags, the tables are those of 0.3 byte for byte once the provenance line is removed.

### Comparing genomes

```sh
mmsat compare human.fa.gz chimp.fa.gz gorilla.fa.gz -o apes -j 16
mmsat compare clover.fa.gz --groups subgenomes.tsv -o clover -j 16
```

`mmsat compare` runs `find` on each input in turn and compares the satellites of **groups**: one per input (named after the file, or `--names`), or sequences assigned to groups with `--groups`, such as the subgenomes of one assembly. Families are matched across inputs as `--templates` matches them (circular identity of 0.7 or more over every rotation and both strands, lengths within 15%), so `apes.compare_families.tsv` shows which satellites each group has and how much of each. For each family of 50 to 5,000 bp in two groups or more, every copy is put on the family's coordinates, and `apes.compare_pairs.tsv` gives for each pair of groups the diversity within each and the divergence between them (d_xy, net divergence, F_ST), each monomer's nearest relative at home and in the other group, and a call: `homogenised` (one pool), `separate`, `takeover` (one group's type throughout both, with a remnant of the other's), `partial` or `few`. A satellite array is a clonal expansion, so diversity and nearest relatives are measured between monomers on different sequences. `apes.compare_exchange.tsv` lists runs of monomers copied between groups. On simulated groups 1,380 of 1,400 calls were right; [docs/output.md](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md#mmsat-compare) has the method and every column.

On human CHM13 and six T2T apes (chimpanzee, bonobo, gorilla, Bornean and Sumatran orangutans, siamang; 22.8 Gb), all 189 active alpha-satellite HOR arrays of the seven primary assemblies (CenSat annotations) fall in one family across all seven, of 168 bp: 185 directly, and four through families whose consensus is half a monomer, two or twelve monomers, which join it at that multiple. In that family the distance from a monomer to its nearest relative in the other species (differences per position, the median over 500 monomers, averaged over the two directions) follows the species tree: Bornean–Sumatran orangutan 0.012, chimpanzee–bonobo 0.030, human–chimpanzee 0.083, human–gorilla 0.095, human–orangutan 0.137, human–siamang 0.179. The two orangutans are called `homogenised`, as are chimpanzee and bonobo; the African apes `partial`; African apes against orangutans or siamang `separate`. Net divergence and F_ST give the same order; d_xy does not, because alpha-satellite monomers of one genome differ at 16–27% of positions, much more than between species. Two results depart from the species tree and follow the alpha-satellite suprachromosomal families (SF) of the active arrays instead. Siamang is nearer the orangutans (0.161 and 0.164) than the African apes (0.18 to 0.19): older SF5 and SF4 form the active centromeres of orangutans and siamang, younger SF1–3 those of African apes ([Makova et al. 2024](https://doi.org/10.1038/s41586-024-07473-2); in the CenSat labels, 24 of each orangutan's 25 active regions are SF5 and all 26 of siamang's SF4). And human and chimpanzee are `partial`, not `separate`, though their orthologous centromeres turned over their HORs almost completely ([Logsdon et al. 2024](https://doi.org/10.1038/s41586-024-07278-3)): `compare` reads monomers, and both build their HORs from SF1–3 monomers. The 32 bp subterminal satellite of chimpanzee, bonobo and gorilla (526 Mb) is absent from human, the orangutans and siamang, as FISH found ([Ventura et al. 2012](https://doi.org/10.1101/gr.136556.111)). The run took 30 minutes on 16 threads, 21 of them in `find`, and 7.7 GB.

Between two accessions of einkorn wheat (*Triticum monococcum* TA299 and TA10622, 5.1 Gb each), a within-species control, 1,312 of the 1,506 pairs called were `homogenised`, holding 305 of the 397 Mb analysed; 192 of the other 194 were on families of degenerate copies (diversity 0.2 or more), where calls are noisy (59 min on 7 threads, 4.2 GB). In white clover (*Trifolium repens* drTriRepe1, an allotetraploid), with each haplotype's 16 chromosomes split into its two subgenomes with `--groups`, the largest family is 347 bp and AT-rich (32% GC), like the clover centromeric satellite TrR350 (350 bp; [Ansari et al. 2004](https://doi.org/10.1023/B:CHRO.0000034099.19570.b7)). It is `homogenised` between the haplotypes of each subgenome (F_ST −0.02 and −0.01, with 97,268 and 13,952 runs of monomers copied between them) and `separate` or `partial` between the subgenomes (F_ST 0.23 to 0.25, no copied runs): each subgenome keeps its own variant (38 min on one thread, 0.81 GB, for 2 Gb).

## Library

```rust,no_run
// a file: FASTA, FASTQ or GenBank, plain, gzip or BGZF
let report = mmsat::find_file("genome.fa.gz", &mmsat::Params::default())?;
for a in &report.arrays {
    println!("{}\t{}\t{}\t{}\t{}", report.seq_name(a), a.start, a.end, a.period(), a.detector.as_str());
}
let s = report.summary(); // counts per detector, bases covered, families
println!("{} arrays covering {} bp in {} families", s.arrays, s.covered_bp, s.families);
# Ok::<(), std::io::Error>(())
```

```rust,no_run
use mmsat::{Engine, Params, Sequence, find_arrays};

// sequences already in memory
let seqs = vec![Sequence::from_ascii("chr1", b"ACGT...")];
let report = find_arrays(&seqs, &Params::default());
for a in &report.arrays {
    println!("{}:{}-{} period {} x{} identity {:.3}", report.seq_name(a), a.start, a.end, a.period(), a.n_copies(), a.identity());
    if let Some(h) = &a.hor {
        println!("  HOR: {} monomers, {} bp", h.mult, h.unit_bp);
    }
}

// or in batches, so only one batch of sequence is held in memory; without
// the copies themselves (counts and identities are kept)
let mut e = Engine::new(Params { keep_copies: false, ..Params::default() });
e.push(&seqs);
let report = e.finish();
mmsat::report::write_arrays(&mut std::io::stdout(), &report)?;
# Ok::<(), std::io::Error>(())
```

`Params` holds every threshold and turns detectors off (`short: None`, `diverged: None`). `Params::satellites_only()` gives mmsat 0.1's satellite engine. Consensuses are held as codes; `Array::consensus_seq()` and `Family::consensus_seq()` give bases. The `mmsat` command is behind the default `cli` feature. A library that reads files needs only `fasta`:

```toml
mmsat = { version = "0.3", default-features = false, features = ["fasta"] }
```

With `default-features = false` alone, the library depends only on rayon. The [API documentation](https://docs.rs/mmsat) has the data model, recipes (fewer threads, less memory, one detector) and what counts as a breaking change.

## Method

Three detectors run on each batch of sequences, then families are formed across the whole input.

1. **Satellite engine** (`scan`, `array`, `period`, `consensus`, `wrap`, `segment`, `hor`). One pass records the distance back to the last occurrence of each position's 11-mer; windows where many k-mers recur nearby become candidate regions. Windows whose distances cluster at one period form rough arrays, whose distance histograms give the period and any HOR multiple. A de Bruijn cycle seeds the consensus and star-alignment voting polishes it; bit-parallel wraparound alignment cuts the array into copies, and maximal scoring runs of copies set its ends, so flanks and inserted transposons fall outside. HORs come from k-mer containment between copy i and copy i+h.
2. **Neighbour-copy detector** (`diverged`). Arrays of a few copies, or of copies 15–30% diverged, escape the k-mer scan. Outside the arrays already found, 8-mer seed distances are binned and dense runs of them start banded X-drop alignments of the sequence with itself at that offset, so each copy only has to resemble its neighbour; the first copy is then polished into a consensus and the array realigned to it. This follows the method of FasTAN (BSD licence; see `src/diverged.rs`).
3. **Short-period detector** (`short`). For periods 1 to 50, bit planes of the sequence give, in one XOR per period, the positions that match the base p before; windows with a long enough run go to local wraparound alignment with TRF's scores (match +2, mismatch and indel −7), polished until the consensus stops changing. A short array that the satellite engine already reports with the same unit gives way to it.
4. **Families** (`family`). Consensuses are compared by circular, strand-free alignment; each family is named by its consensus's least rotation over both strands, so the same satellite reads the same in every genome. Diverged arrays find their candidate families through a k-mer index.

## Accuracy

Planted arrays between random flanks (`bench/planted.py`): 336 long arrays (periods 20–2000, 3 to 30 copies, 0–30% diverged) and 680 short ones (periods 1–50, 20–300 bp, 0–15% diverged), each in GC 50% and 35% backgrounds. An array is found when calls cover at least half of it, and its period is right when one of those calls has the planted period (exact below 10 bp, else within 2%).

| | Long found | Long period right | Short found | Short period right | False positives (bp per Mb of flank) |
|---|---|---|---|---|---|
| mmsat 0.2 | 293 | 291 | 522 | 518 | 44 |
| TRF 4.09 (`2 7 7 80 10 50 2000`) | 167 | 164 | 522 | 511 | 64 |
| FasTAN 0.8 | 230 | 203 | 464 | 404 | 8.5 |
| TRASH_2 (735bb6e, defaults) | 109 | 107 | 71 | 69 | 23,532 |

Most of the difference on long arrays is at high divergence: at 25% and 30% mmsat has the right period in 36 and 25 of 48 arrays, FasTAN in 1 and 0, TRF in none. FasTAN 0.8 ends every array one unit short (fixed after its 0.8 release), which costs it coverage but not finds.

TRASH_2 looks for satellites: periods 7 to 1,000 bp, in 1,111 bp windows whose 10-mers recur. Its false-positive bases are its array ends, which stop at window edges, 1.5 kb past the planted array on average for long arrays; it makes no call away from a planted array. On the 126 planted arrays it is designed for (periods 7–1,000, at least 2,222 bp long), it has the right period for 49 (65 with `-m 2000`), against 124 for mmsat, 80 for FasTAN and 65 for TRF. Its first pass never flags 70 of the 75 it misses, mostly at 15% divergence and over, or at a 1 kb period, where a window holds about one copy. It took 5 min on 4 cores for the 12.7 Mb planted set, where mmsat takes 6 s on 2 threads (`bench/trash2/run_trash2.sh`).

## Speed and memory

Each comparison ran in one LSF job on one node (AMD EPYC 7713, twice as many slots as threads), with mmsat and FasTAN alternating; times are medians (three runs on Kew-1, two on CHM13 at 2 threads, one at 16), FasTAN's including converting the FASTA with FAtoGDB (1.5 s on Kew-1, about 25 s on CHM13):

| Genome | Threads | mmsat 0.2 | FasTAN 0.8 | TRF 4.09 |
|---|---|---|---|---|
| *Arabidopsis thaliana* Kew-1 (133 Mb) | 2 | 23 s, 228 MB | 41 s, 40 MB | not finished in 12 h; 735–835 CPU s in 1 Mb windows |
| Human CHM13 (3.1 Gb) | 2 | 568 s, 1.17 GB | 881 s, 0.53 GB | not finished in 12 h; 53,015 CPU s in 1 Mb windows |
| Human CHM13 (3.1 Gb) | 16 | 104 s, 2.33 GB | 179 s, 2.61 GB | |

TRF stalls on arrays longer than its `-l` limit (`docs/notes/comparator_bugs.md`); in windows it took about 47 times mmsat's CPU time on CHM13. mmsat reads sequences in pieces and works on 100 Mb batches, so its memory grows with threads rather than genome size. On Kew-1, 1, 4 and 8 threads take 46, 14 and 8 s and peak at 214, 354 and 429 MB, with identical output.

## Benchmarks

`bench/` has the planted-array generator, the scripts that run TRF, FasTAN and mmsat and score them, an agreement measure for real genomes, and a script that runs TRF in windows over a genome it cannot finish whole. `docs/notes/comparator_bugs.md` lists the bugs found in the other tools along the way.

License: MIT.
