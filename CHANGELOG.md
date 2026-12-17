# Changelog

## Unreleased

An output change: every table now starts with a provenance line, so the next release is 0.4.0.

- Every table and BED that `mmsat find` writes starts with `#mm {json}`, the provenance line of every mm\* tool (mm-io 0.2.1): tool, version, git commit, the command line, and each input's path, size and xxh3 fingerprint ([docs/output.md](docs/output.md#provenance-line)). The header line follows it. `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it out, and the tables are then byte for byte those of 0.3.1; `--provenance-full` fingerprints whole input files. bedtools `sort`, `merge` and `maskfasta`, `sort -k1,1 -k2,2n` and `mmft mask -b` read the BED with the line in place. pandas needs `skiprows=1`. The `--json` line on stdout stays a bare JSON object, with no provenance line, and so do `PREFIX.dat` and `PREFIX.rm.out`, which TRF's and RepeatMasker's readers read by skipping a fixed header.
- stderr is mm-io's run log: a start line, the steps, a line with what 0.3's one summary line held (sequences, arrays, families, time per stage), then wall time, CPU time and peak memory. `-q`, `-v`, `-vv`, `MM_LOG` and `--log FILE` set what it shows. The timing lines `MMSAT_TIMING=1` printed are debug lines (`-vv`, and always in `--log FILE`); `MMSAT_TIMING=1` still shows them. An error ends the log with `mmsat: error: …`, and the exit status is 1 as before.
- `--mask-min N` writes `PREFIX.mask.bed`: the arrays of at least N bp, merged where they overlap or abut, for masking before whole-genome alignment or SV calling. It equals `awk '$3-$2>=N' PREFIX.tandem.bed | bedtools merge`. `--json` gains `outputs.mask` and `mask_bp` with it. Library: `mask::mask_intervals` and `mask::write_mask_bed`.
- `--trf` writes `PREFIX.dat`, every array in the layout of Tandem Repeats Finder's `.dat` file with TRF's statistics: copies, percent matches and indels between adjacent copies, score at +2/−7/−7, composition and entropy, the consensus from where the array starts and the array's sequence. The definitions were worked out from TRF's output as a black box: recomputed from TRF's own consensus and sequence they give TRF's score for 14,732 of its 14,791 *A. thaliana* Kew-1 arrays, and on the 4,975 Kew-1 arrays both tools call at the same place and consensus size the two agree on copies for 4,971, percent matches 4,921, percent indels 4,916, score 4,875, composition and entropy for all. The statistics are computed only when asked for (`Params::tandem_stats`), in each batch, and the arrays' bases are then kept two bits a base; `-vv` shows the time they take. On CHM13 at 16 threads, `--trf --rm-out` took 136 s and 2.36 GB against 132 s and 2.24 GB without (medians of three runs on one node). Library: `trf::TandemStats`, `trf::tandem_stats`, `trf::write_dat`, `Report::tandem_stats`, `Report::bases`. `trf::tandem_stats` keeps its traceback within 16.8 MB: an array longer than that in cells (length × consensus length) is aligned copy by copy, or, when its copies have been dropped (`Params::keep_copies: false`), in overlapping pieces that each start where the last ended (MS-10).
- `--rm-out` writes `PREFIX.rm.out`, every array as a line of RepeatMasker's `.out` file, in its column widths: TRF's score, percent divergence, deletions and insertions, coordinates, strand, name and class. Arrays with a consensus of up to 20 bp are `Simple_repeat`, named `(CA)n`; longer ones are `Satellite`, named after their template (`--templates`) or family (`F12`). The 20 bp line agrees best with RepeatMasker's own calls on human CHM13: 84.0% of the 314,875 arrays it calls either class, and 75.3% of their bases. `Low_complexity` is not produced. `rep relabel` reads the file. Library: `rmout::rm_class`, `rmout::rm_name`, `rmout::write_rm_out`.
- Library: timing lines go to the program's mm-io run log when it has started one, else to stderr under `MMSAT_TIMING` as before. The `fasta` feature now depends on mm-io (which mmft already brought).
- mmft 0.9 (was 0.8) for reading FASTA; its changes only add to its API. libdeflate stays at 1.26.1 in `Cargo.lock`.

A new command, `mmsat compare`, compares tandem repeats across genomes, haplotypes or subgenomes. It changes nothing `mmsat find` writes: with `--no-provenance`, `find`'s tables are byte for byte those of 0.3.1 on *A. thaliana* Kew-1 and human CHM13 (16 threads, `--monomers`, and the `--json` line apart from version and time). Its six tables start with the provenance line too, and its stderr is the same run log.

- Each input is one group (named after its file, or `--names`), or `--groups TSV` maps sequences to groups, so one assembly can be split into subgenomes. Each input goes through `find` with the same detectors and settings; only family consensuses, counts, and the copies and bases of arrays within reach of the analysed lengths are kept between inputs.
- Families are matched across inputs by the rule of `--templates`: exact circular edit distance over every rotation and both strands, identity at least 0.7 (`--match-identity`), consensus lengths within 15% (`--match-len-diff`); largest first, candidates from shared k-mers. Families under 50 bp match by identical canonical unit. `PREFIX.compare_families.tsv` gives arrays, copies and bp per group for every family, so families present in one group and absent from another show directly; `PREFIX.compare_members.tsv` gives each input family's place.
- After the matching, a family whose consensus is k times a larger family's (a higher-order repeat unit of k monomers, which `find` calls when the unit's monomer types are about 20% apart or more) joins it when it matches that consensus repeated k times at 0.7; one whose consensus is 1/k of it (an array `find` calls at half a monomer) joins it when, of its eight largest arrays of their own unit, those whose middle (4,000 bp, or two lengths of that consensus if more; an array shorter than two lengths is not read) reads as that consensus at 0.7 and at least as well as its own hold half their bases or more. Each member keeps its own multiple, so units of 12 and 13 monomers, or 7 and 8 (matched as one family, being within 15%), are each read at theirs. Copies of k monomers are aligned to the shared consensus repeated k times and cut into k monomers; copies of 1/k are joined k at a time. `compare_members.tsv` and `compare_arrays.tsv` gain a `multiple` column (`1`, `12`, `1/2`), and `compare_families.tsv` counts copies in monomers. `--no-multiples` keeps such families apart, as before. On the seven primates, the four active alpha-satellite HOR arrays that were outside the 168 bp family (in families of 87 and 80 bp, at half a monomer; 340 bp, at two; 2,053 bp, at twelve) now join it, so all 189 are in it; the step joins 860 families to 501 others there in 194 s on 4 threads. Library: `Multiple`, `Member::multiple`, `CrossArray::multiple`, `CompareParams::multiples`.
- Families of 50 to 5,000 bp in two groups or more are analysed: every copy is aligned to the shared consensus, in its array's strand and phase, and put on its coordinates. From symbol counts per position: diversity within each group between monomers on different sequences (pairs within one array are near-clonal and would make any two groups look apart), the same within sequences, d_xy, net divergence and Hudson's F_ST (`PREFIX.compare_pairs.tsv`, `PREFIX.compare_groups.tsv` with each group's consensus). Up to 500 monomers per group are compared with every monomer of the family by XOR and popcount for their nearest relatives in the other group and at home on another sequence; from these come `mixing` and each group's share of `private` monomers (nearest relative in the other group at least 1.25 times as far as at home, plus 3 differences).
- Each pair of groups gets a call from the private shares: `homogenised`, `separate`, `takeover` (with the `donor`), `partial` or `few`. On simulations (one pool of one or two variants, separate variants, takeover, and two groups against an outgroup; 4 or 8 chromosomes per group, two drift levels, 50 replicates each), 1,380 of 1,400 calls were right: 16 of the 20 wrong calls were groups drawn from one pool of two variants (14 of them with 4 chromosomes per group), called partial or takeover, and 4 were takeovers called homogenised. A first version split monomers into two types by k-modes; it read each chromosome's own subfamily as a group type and called one pool a takeover, and was dropped.
- Runs of monomers copied between groups (as `--hor-pairs` finds them, between groups only) are summed per pair of groups and listed per pair of arrays in `PREFIX.compare_exchange.tsv`, with the longest run's divergence.
- `--json` prints the counts, calls and time per stage. [docs/output.md](docs/output.md#mmsat-compare) defines every column.
- Library: module `compare` (`Comparer`, `CompareParams`, `Comparison` and its row types, `write_*`); `MonomerSet::nearest` (differences at positions known in both monomers), `mismatches_known`, `mismatches_with` and `unknown`; `hor_pairs::find_runs_between`.
- Checked on human CHM13 and six T2T apes, two accessions of einkorn, and the subgenomes of white clover; the README gives the results.
- Bugs found on the way, each with a regression test: MS-11, the k-modes split above; MS-12, diversity within a group counted pairs of monomers of one array, so one pool of two groups read F_ST 0.107; MS-13, an exchange's divergence summed all runs between two arrays, so an array copied 0.3% apart read 1.8% diverged, and the longest run's divergence is now given apart; MS-14, exchange skipped families outside 50 to 5,000 bp even when `--min-unit` or `--max-unit` widened the families analysed, so they read as having no exchange; MS-15, nearest neighbours counted a position unknown in either monomer as a difference, at home and away alike, which pushed partial monomers towards not private (4 against 9 differences, private, read as 21 against 26 with 17 unknown positions); unknown positions are now left out of those counts, and `--hor-pairs` is unchanged.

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
