# mmsat

Fast tandem-repeat detection for genome assemblies, from microsatellites to satellites with higher-order structure. mmsat finds tandem arrays of every period from 1 bp to 10 kb in one run. For each array it gives the consensus unit, the copies and their identity to it, any higher-order repeat (HOR), and a family shared with related arrays anywhere in the genome. It reads FASTA, FASTQ or GenBank, plain, gzip or BGZF, and the library depends only on rayon.

mmsat is also the engine behind [cdet](https://github.com/ARU-life-sciences/cdet), but it knows nothing about centromeres and can be used on its own.

## Use

```sh
cargo install mmsat
mmsat find genome.fa.gz -o out -j 16
```

This writes three tables:

- `out.tandem.bed`: one line per array, sorted. BED6 (the name is the family, the score the array score capped at 1000, the strand the family's), then period, copies, identity to the consensus and consensus length.
- `out.arrays.tsv`: one row per array: position and length, array and family names, strand, period, consensus length, copies, mean and median copy identity, HOR multiplicity, unit length, fraction and copy identity, GC, the consensus (turned to the family's strand and phase) and the detector that found it (`satellite`, `short` or `diverged`).
- `out.families.tsv`: one row per family, largest first: consensus length, arrays, total bp, sequences carrying it, the largest array and its sequence, mean identity, arrays with a HOR, and the family consensus.

`--monomers` adds `out.monomers.tsv`, one row per copy. `--min-len`, `--min-copies`, `--max-period` and `--min-identity` tune the satellite engine. `--batch-mb` sets how much sequence is held at once (100 Mb by default; a longer sequence is taken whole). Sequences may be up to 4,294,967,295 bp long. Results do not depend on the thread count or the batch size.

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

Most of the difference on long arrays is at high divergence: at 25% and 30% mmsat has the right period in 36 and 25 of 48 arrays, FasTAN in 1 and 0, TRF in none. FasTAN 0.8 ends every array one unit short (fixed after its 0.8 release), which costs it coverage but not finds.

## Speed and memory

Each comparison ran in one LSF job on one node (AMD EPYC 7713, twice as many slots as threads), with mmsat and FasTAN alternating; times are medians (three runs on Kew-1, two on CHM13 at 2 threads, one at 16), FasTAN's including converting the FASTA with FAtoGDB (1.5 s on Kew-1, about 25 s on CHM13):

| Genome | Threads | mmsat 0.2 | FasTAN 0.8 | TRF 4.09 |
|---|---|---|---|---|
| *Arabidopsis thaliana* Kew-1 (133 Mb) | 2 | 23 s, 228 MB | 41 s, 40 MB | not finished in 12 h; 735–835 CPU s in 1 Mb windows |
| Human CHM13 (3.1 Gb) | 2 | 568 s, 1.17 GB | 881 s, 0.53 GB | not finished in 12 h; 53,015 CPU s in 1 Mb windows |
| Human CHM13 (3.1 Gb) | 16 | 104 s, 2.33 GB | 179 s, 2.61 GB | |

TRF stalls on arrays longer than its `-l` limit (`docs/notes/comparator_bugs.md`); in windows it took about 47 times mmsat's CPU time on CHM13. mmsat reads sequences in pieces and works on 100 Mb batches, so its memory grows with threads rather than genome size. On Kew-1, 1, 4 and 8 threads take 46, 14 and 8 s and peak at 214, 354 and 429 MB, with identical output.

## Library

```rust,no_run
use mmsat::{Engine, Params, Sequence, find_arrays};

// all at once
let seqs = vec![Sequence::from_ascii("chr1", b"ACGT...")];
let report = find_arrays(&seqs, &Params::default());
for a in &report.arrays {
    let name = &report.seqs[a.seq].name;
    println!("{name}:{}-{} period {} x{} identity {:.3}", a.start, a.end, a.period(), a.n_copies(), a.identity());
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

`Params` turns detectors off (`short: None`, `diverged: None`) and holds every threshold. Coordinates are 0-based and half-open; consensuses are codes (`seq::decode` turns them into bases).

## Benchmarks

`bench/` has the planted-array generator, the scripts that run TRF, FasTAN and mmsat and score them, an agreement measure for real genomes, and a script that runs TRF in windows over a genome it cannot finish whole. `docs/notes/comparator_bugs.md` lists the bugs found in the other tools along the way.

License: MIT.
