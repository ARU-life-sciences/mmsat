# mmsat

Fast satellite (tandem-repeat array) detection for genome assemblies. For each array it finds the monomer consensus and period, cuts it into monomer copies with their identity, detects higher-order repeats (HORs) and groups arrays into families across sequences. It depends only on rayon.

mmsat is the engine behind [cdet](https://github.com/ARU-life-sciences/cdet), but it knows nothing about centromeres and can be used on its own.

```rust,no_run
use mmsat::{Engine, Params, Sequence, find_arrays};

// all at once
let seqs = vec![Sequence::from_ascii("chr1", b"ACGT...")];
let report = find_arrays(&seqs, &Params::default());
for a in &report.arrays {
    let name = &report.seqs[a.seq].name;
    println!("{name}:{}-{} period {} x{} identity {:.3}", a.start, a.end, a.period(), a.copies.len(), a.identity());
    if let Some(h) = &a.hor {
        println!("  HOR: {} monomers, {} bp", h.mult, h.unit_bp);
    }
}

// or in batches, so only one batch of sequence is held in memory
let mut e = Engine::new(Params::default());
e.push(&seqs);
let report = e.finish();
mmsat::report::write_arrays(&mut std::io::stdout(), &report)?;
# Ok::<(), std::io::Error>(())
```

## Method

1. **Scan** (`kmer`, `scan`): one pass records the distance back to the last occurrence of each position's k-mer (k = 11). It uses one direct-indexed table per thread, never cleared. Windows where many k-mers recur nearby become candidate regions.
2. **Arrays** (`array`, `period`, `consensus`, `wrap`, `segment`):
   - Windows whose distances cluster at one period form rough arrays.
   - Their distance histograms give the period, and a HOR multiple through the KITE founder rule.
   - A de Bruijn cycle seeds the monomer consensus, and star-alignment voting polishes it. A consensus that is itself a tandem of diverged monomers (a dimer, a HOR unit) is split.
   - Wraparound DP cuts the array into copies. It is bit-parallel (Myers/Hyyrö) with a checkpointed traceback, so memory stays small at any consensus length.
   - Maximal scoring runs of copies set the array ends, so flanks and insertions such as transposons fall outside.
   - Stretches left uncovered get a consensus of their own ("peeling"), which catches subfamily switches inside an array.
3. **Structure** (`hor`, `family`):
   - HOR period and extent come from k-mer containment between monomer i and i+h.
   - Families come from circular, strand-free alignment of consensuses. Each family has a canonical consensus: the least rotation over both strands.

Overlapping arrays are resolved by score. Results are deterministic and independent of the thread count.

## Output

`Report` holds:
- `seqs`: name and length of each sequence;
- `arrays`: sorted by sequence and start;
- `families`: largest first;
- stage timings.

Each `Array` carries:
- its extent (0-based, half-open);
- its `consensus` (2-bit codes; `seq::decode` turns it back into bases), and also oriented to its family (`consensus_family`);
- `copies` (monomer copies with edit cost), `family` and `strand`;
- `hor`: multiplicity, unit length, fraction in HOR, copy identity;
- `gc`.

`report::write_arrays`, `write_families` and `write_monomers` write TSV.

## Performance

| Genome | Time | Peak memory |
|---|---|---|
| *Arabidopsis* (135 Mb) | about 2.5 s on 16 threads | 0.6 GB |
| Human CHM13 (3.1 Gb) | about 1 min on 24 threads | 2.4 GB in 500 Mb batches |

On CHM13 active α-satellite HOR arrays: 99.9% recall and precision, with HOR units as published. `tests/synthetic.rs` plants plain, HOR, microsatellite and split arrays and dispersed transposon copies, and checks every one.

License: MIT.
