# Changelog

## 0.2.1 (Hakea)

Release binaries for Linux, macOS and Windows; no change to the code or its output.

- `Cargo.lock` holds libdeflate (used by mmft to read gzip) at 1.26.1. libdeflate-sys 1.27.0 does not compile with MSVC ("C atomics require C11 or later"; [libdeflater#60](https://github.com/libdeflater/libdeflater/issues/60)), so the 0.2.0 Windows build failed and 0.2.0 has no GitHub release. `cargo install mmsat --locked`, which the README now gives, uses the pinned version.

## 0.2.0 (Kyhosia)

Tandem arrays of every period, 1 bp to 10 kb, and a command to find them.

- `mmsat find`: reads FASTA, FASTQ or GenBank (plain, gzip or BGZF, or stdin) and writes `PREFIX.tandem.bed`, `PREFIX.arrays.tsv`, `PREFIX.families.tsv` and, with `--monomers`, `PREFIX.monomers.tsv`. `--json` prints a one-line run summary on stdout. `--satellites-only` runs the satellite engine alone, as 0.1 did. `--help` describes every output and the exit status. [docs/output.md](docs/output.md) defines every column.
- Short-period detector (periods 1 to 50 bp): a bit-parallel filter, then wraparound alignment with TRF's scores (match +2, mismatch and indel −7).
- Diverged-array detector: finds arrays of a few copies, or of copies too diverged for the k-mer scan. It aligns each copy with its neighbour, following FasTAN's method (BSD licence; the method, not the code).
- Families hold all three kinds of array. Diverged arrays join satellite families through a k-mer index; short arrays group by their canonical unit.
- Edge trimming: the satellite engine's first and last copies now end where they stop matching the consensus. 0.1 kept them whole, which could add up to a period of flank.
- Library:
  - `find_file` and `find_file_with` read a file in batches and return a `Report` (feature `fasta`). `input::read_into` fills an `Engine` you drive yourself.
  - `Params::satellites_only()` gives 0.1's satellite engine.
  - `Report::summary()` counts arrays per detector and the bases they cover. `Report::seq_name`, `family_of`, `arrays_by` and `arrays_on` look things up.
  - `Array::consensus_seq()`, `Array::consensus_family_seq()` and `Family::consensus_seq()` give the consensus as bases.
  - The crate documentation has a quick start, the data model, recipes and a stability policy.
- Memory: FASTA is read in pieces and worked on in 100 Mb batches (`--batch-mb`, `ReadOptions::batch_bp`). `keep_copies: false` keeps only a summary of each array's copies. Human CHM13 on 2 threads peaks at 1.17 GB.
- Speed:
  - AVX2 kernels for the short-period and diverged-array alignments, with scalar fallbacks on other CPUs.
  - Family assignment aligns with a cost cut-off, and works out fits ahead on all threads.
  - Tables are formatted on all threads.
  - CHM13 runs in 104 s on 16 threads, against FasTAN 0.8's 179 s, and in 568 s on 2 threads, against 881 s.
- Accuracy on planted arrays (`bench/planted.py`):
  - long arrays: 293 of 336 found, against TRF 167 and FasTAN 230;
  - short arrays: 522 of 680 found, against TRF 522 and FasTAN 464.

### Changes for 0.1 users

- `arrays.tsv` has a 19th column, `detector`.
- With the default `Params`, short-period and diverged arrays appear, satellite array ends are trimmed, and family numbering changes. `Params::satellites_only()` (or `--satellites-only`) gives 0.1's tables. On human chr21 they are identical apart from the new column.
- New fields:
  - `Params`: `short`, `diverged`, `trim_ends`, `keep_copies` and `batches_in_flight`;
  - `Array`: `detector`, `stats` and `summary`;
  - `Timings`: the short and diverged stages.

  Code that builds `Params` with `..Params::default()` needs no change. `n_copies()`, `period()` and `identity()` work whether or not the copies were kept.
- The crate's default feature `cli` brings in clap, mmft and anyhow. A library user wants `default-features = false`, plus `features = ["fasta"]` to read files.

## 0.1.0 (Heteromera)

First release, as the satellite engine of [cdet](https://github.com/ARU-life-sciences/cdet): tandem-repeat array detection, monomer consensus, monomer decomposition, higher-order-repeat structure and satellite families. The library depends only on rayon.
