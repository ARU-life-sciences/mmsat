# Changelog

## Unreleased

`mmsat compare` compares tandem repeats across genomes, haplotypes or subgenomes. `mmsat find` output is unchanged: byte for byte as 0.3.1 on *A. thaliana* Kew-1 and human CHM13 (16 threads, `--monomers`, and the `--json` line apart from version and time).

- Each input is one group (named after its file, or `--names`), or `--groups TSV` maps sequences to groups, so one assembly can be split into subgenomes. Each input goes through `find` with the same detectors and settings; only family consensuses, counts, and the copies and bases of arrays within reach of the analysed lengths are kept between inputs.
- Families are matched across inputs by the rule of `--templates`: exact circular edit distance over every rotation and both strands, identity at least 0.7 (`--match-identity`), consensus lengths within 15% (`--match-len-diff`); largest first, candidates from shared k-mers. Families under 50 bp match by identical canonical unit. `PREFIX.compare_families.tsv` gives arrays, copies and bp per group for every family, so families present in one group and absent from another show directly; `PREFIX.compare_members.tsv` gives each input family's place.
- Families of 50 to 5,000 bp in two groups or more are analysed: every copy is aligned to the shared consensus, in its array's strand and phase, and put on its coordinates. From symbol counts per position: diversity within each group between monomers on different sequences (pairs within one array are near-clonal and would make any two groups look apart), the same within sequences, d_xy, net divergence and Hudson's F_ST (`PREFIX.compare_pairs.tsv`, `PREFIX.compare_groups.tsv` with each group's consensus). Up to 500 monomers per group are compared with every monomer of the family by XOR and popcount for their nearest relatives in the other group and at home on another sequence; from these come `mixing` and each group's share of `private` monomers (nearest relative in the other group at least 1.25 times as far as at home, plus 3 differences).
- Each pair of groups gets a call from the private shares: `homogenised`, `separate`, `takeover` (with the `donor`), `partial` or `few`. On simulations (one pool of one or two variants, separate variants, takeover, and two groups against an outgroup; 4 or 8 chromosomes per group, two drift levels, 50 replicates each), 1,380 of 1,400 calls were right: 16 of the 20 wrong calls were groups drawn from one pool of two variants (14 of them with 4 chromosomes per group), called partial or takeover, and 4 were takeovers called homogenised. A first version split monomers into two types by k-modes; it read each chromosome's own subfamily as a group type and called one pool a takeover, and was dropped.
- Runs of monomers copied between groups (as `--hor-pairs` finds them, between groups only) are summed per pair of groups and listed per pair of arrays in `PREFIX.compare_exchange.tsv`, with the longest run's divergence.
- `--json` prints the counts, calls and time per stage. [docs/output.md](docs/output.md#mmsat-compare) defines every column.
- Library: module `compare` (`Comparer`, `CompareParams`, `Comparison` and its row types, `write_*`); `MonomerSet::nearest` (differences at positions known in both monomers), `mismatches_known`, `mismatches_with` and `unknown`; `hor_pairs::find_runs_between`.
- Checked on human CHM13 and six T2T apes, two accessions of einkorn, and the subgenomes of white clover; the README gives the results.
- Bugs found on the way, each with a regression test: MS-08, the k-modes split above; MS-09, diversity within a group counted pairs of monomers of one array, so one pool of two groups read F_ST 0.107; MS-10, an exchange's divergence summed all runs between two arrays, so an array copied 0.3% apart read 1.8% diverged, and the longest run's divergence is now given apart; MS-11, exchange skipped families outside 50 to 5,000 bp even when `--min-unit` or `--max-unit` widened the families analysed, so they read as having no exchange; MS-12, nearest neighbours counted a position unknown in either monomer as a difference, at home and away alike, which pushed partial monomers towards not private (4 against 9 differences, private, read as 21 against 26 with 17 unknown positions); unknown positions are now left out of those counts, and `--hor-pairs` is unchanged.

## 0.3.1 (Athalamia)

A crash fix; output is otherwise unchanged.

- Edge trimming could remove both copies of a two-copy run of satellite copies, and the array was then read from an empty list: `mmsat find` panicked with "index out of bounds: the len is 0 but the index is 0" (`src/array.rs`). It happened on *Viscum album* (94 Gb) after 4.5 hours; 0.2.0 to 0.3.0 have the same code. Such runs are now dropped, as runs with too few copies always were. Regression test MS-07.
- mmft 0.8 (was 0.7) for reading FASTA; it brings mm-io 0.2.1. libdeflate stays at 1.26.1 in `Cargo.lock`.

## 0.3.0 (Pteropepon)

Three analyses after the families, each off unless asked for. They never change `arrays.tsv`, `families.tsv`, `tandem.bed` or the `--json` line, which stay byte for byte as 0.2.1 writes them (checked on *A. thaliana* Kew-1 and human CHM13). The ideas come from TRASH_2 (MIT licence, © 2024 TRASH); the methods and code are mmsat's own. [docs/output.md](docs/output.md#analyses) defines every new column.

- `--family-divergence` writes `PREFIX.divergence.tsv` and adds `family_identity` to `monomers.tsv`: each copy's identity to its family's consensus beside its identity to its array's. Each copy is aligned once, bit-parallel, to the family consensus in the array's strand and phase (found by an exact circular alignment of the two consensuses).
- `--templates FASTA` names families after known repeats and writes `PREFIX.templates.tsv`. A family takes the name of the template closest to its consensus by exact circular edit distance, over every rotation and both strands, at identity ≥ 0.7 (`--template-identity`) and with lengths within 15%. A q-gram filter and per-rotation lower bounds from one bit-parallel pass leave one or two rotations to align. The 0.7 cut-off is the identity at which arrays share a family; random sequence of the same length reaches at most 0.56–0.61 (50–75% AT), and TRASH_2's 0.6 lies within that reach.
- `--hor-pairs` writes `PREFIX.hor_pairs.tsv`: runs of at least 10 monomers (`--hor-pairs-min`) that match another run one to one, each pair differing at no more than 3% of the family consensus (`--hor-pairs-div`), within arrays, between arrays and between sequences: in the same order between arrays on the same strand (a duplication), or in reverse order between arrays on opposite strands (an inversion). Reversed order on one strand is not reported: in homogeneous arrays it turns up everywhere and means nothing. It also writes `PREFIX.hor_summary.tsv`, the runs gathered by array pair, orientation and shift in monomers (within an array, the HOR's length and its multiples). Monomers are put on their family's coordinates, cut where the family consensus starts and packed as bit-planes; pairs are compared by XOR and popcount (AVX2 where present) among candidates from pigeonhole bands, from anchor rows only (1 in `--hor-pairs-min`), and no n × n matrix is built.
- `--json` gains the new files under `outputs`, and `named_families` and `hor_pair_runs`, only when the analyses run.
- Library: `Params::analyses` (`Analyses`, default off); `Report::divergence`, `Report::templates` (and `Report::template_of`), `Report::hor_pairs` (`HorPairs`); `Timings::divergence_s`, `templates_s` and `hor_pairs_s`; `read_templates`; `HorPairs::summary` (`HorPairSummary`); `report::write_divergence`, `write_templates`, `write_hor_pairs`, `write_hor_summary` and `write_monomers_family`; building blocks `align::Profile`, `align::circular_start`, `templates::circular_distance` and `hor_pairs::find_runs`. New fields in `Params`, `Report` and `Timings` make this a minor release (0.3.0).
- README: TRASH_2 (735bb6e) joins TRF and FasTAN on the planted set; `bench/trash2/run_trash2.sh` runs it.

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
