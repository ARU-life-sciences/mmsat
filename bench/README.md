# mmsat benchmarks

Planted arrays with known truth, and whole genomes, against TRF 4.09 and FasTAN. Data and outputs live
on Lustre (`/lustre/scratch122/tol/teams/blaxter/users/mb39/mmsat_bench`), not in the repo.

## Scripts
- `planted.py OUTDIR [--flank 5000] [--seed 1]`: one array per sequence between random flanks;
  writes `planted.fa` and `truth.tsv`. Short set: periods 1–50, 20–300 bp, divergence 0–15% (680
  arrays). Long set: periods 20–2000, 3/10/30 copies, divergence 0–30% (336). Each setting in uniform
  (GC 50%) and AT-rich (GC 35%) background. Divergence is per copy from the unit: 80% substitutions,
  20% 1 bp indels.
- `run_tools.sh FASTA OUTDIR THREADS TOOL...`: runs `trf`, `fastan` or `mmsat:LABEL:BIN[:ARGS]` with
  `/usr/bin/time -v`, and writes `LABEL.calls.tsv` (seq, start, end, period, score). TRF gets gzip input
  decompressed to node-local scratch. Run it as an LSF job (`bq`), with `TMPDIR=/tmp`.
- `trash2/run_trash2.sh FASTA OUT CORES LABEL[=ARGS]...`: TRASH_2 (vlothec/TRASH_2 @735bb6edfd) in a throwaway
  conda env built in node-local /tmp from cdet's `comparators/trash2/env_explicit.txt`, once per LABEL
  (e.g. `trash2 'trash2m2000=-m 2000'`); writes TRASH_2's files to `OUT/LABEL/` and `OUT/LABEL.calls.tsv`
  (its 1-based arrays as BED-style starts, period = `top_N`). The planted runs are in
  `$B/planted/trash2/` (5 min for the defaults on 4 cores).
- `evaluate.py TRUTH OUTPREFIX LABEL=CALLS...`: per case `covered`, `found` (≥ half covered),
  `period_ok` (a call covering ≥ half with the planted period; exact below 10 bp, else within 2%),
  end error, and false-positive bp and calls in the flanks; writes `.cases.tsv` and `.summary.tsv`.
- `ano2bed.awk`: FasTAN `.1ano` (via `ONEview`) to BED (from cdet).
- `decoys.py iid OUT.fa [--at 0.5,0.6,0.7,0.8,0.85,0.9] [--mb 20]` and `decoys.py markov OUT.fa
  GENOME --name NAME [--order 4] [--mb 100]`: sequence with no tandem arrays, as 1 Mb records:
  i.i.d. bases at each AT fraction, or an order-k Markov chain trained per chromosome (pseudocount
  1) on a genome read with `mmft seq`, so it keeps the genome's composition and short-range
  structure. Records are named `iid_at0.8_3` or `NAME_CHROM_m4_0`.
- `decoy_table.py OUTPREFIX SEQ_GC.tsv LABEL=DIR...`: false arrays on the decoys per run (DIR holds
  `dec_*.arrays.tsv`), per set and detector: arrays and bp, per Mb, and arrays of 1 kb or more
  (`.summary.tsv`), and binned by identity, copies, length and period (`.bins.tsv`). Every array
  on a decoy counts as false, though a Markov chain makes short periodic runs by chance (the
  period bins show them).
- `copy_contrast.rs`: the diverged detector's copy-pair contrast on any mmsat run's copies
  (`--monomers`): per array, the pairs below the line, the runs that would be kept, and the
  interior runs of background copies that splitting would cut out (`rustc -O --edition 2021`;
  usage in the file).
- `agree.py OUTPREFIX LABEL=CALLS...`: agreement between call sets on a real genome (no truth): per
  pair and period class, the share of A's bp inside B's calls and of A's calls at least half covered,
  and whether B has the same period or a multiple. Agreement is not accuracy.
- `trf_windows.sh setup|run|merge`: TRF in overlapping 1 Mb windows as an LSF array, for genomes it
  can't finish whole (Kew-1 stalls for over 12 h on the 3.6 Mb chr3 centromere array, see below). Each
  element runs a group of windows (`setup FASTA OUTDIR 1000000 10000 20`) to keep the file count
  down; `merge` stitches arrays cut at window ends back into consecutive pieces and writes
  `trf.calls.tsv` (run_tools.sh columns) and `windows.time.tsv` (TRF time and peak RSS per window).
  On Kew-1 chr1 and chr2 it reproduces the whole-chromosome run: chr2 base for base, chr1 99.8%
  (the rest is where a 2.8 Mb centromere array is cut differently).

### Speed
The farm's nodes are shared (AMD EPYC 7713), and the same binary's time varies by up to a quarter
between jobs, so every comparison runs its tools in one job, on one node; FasTAN and a reference
mmsat run in the same job as the build being timed.
Run them as LSF jobs (`bq`): they copy inputs to node-local `/tmp` and remove them on exit. They
set `MM_NO_PROVENANCE=1`, so the tables of mmsat 0.4 and later have no `#mm` provenance line and
compare byte for byte with those of 0.3 builds (which never had one).
- `speed_vs_fastan.sh THREADS FASTA OUT ROUNDS REF_BIN NEW_BIN`: one run of a reference mmsat, then
  ROUNDS of the new build and FasTAN (FAtoGDB + FasTAN -vamp) alternating; checks the new build's
  tables against the reference's.
- `speed_configs.sh THREADS FASTA OUT "label=BIN[,ARGS]"...`: several builds or options in turn (e.g.
  `--in-flight 2`), outputs compared with the first, then FasTAN (unless `NOFASTAN=1`).
- `speed_cmp.sh REF NEW THREADS ROUNDS FASTA|CHR...`: two builds alternating on files or CHM13
  chromosomes, with the arrays compared by content.
- Scripts taking chromosome names extract them from `$CHM13` with `$MMFT` (defaults: the farm paths).
- `perf.sh BIN THREADS OUT CHR...|all`: a `perf` profile by symbol (`ANNOTATE="sym"` adds the hottest
  instructions).
- `speed_threads.sh BIN FASTA OUT THREADS...`: wall time, CPU and peak memory at each thread count,
  with each output checked against the first.
- `serial_profile.sh BIN THREADS OUT CHR...` then `serial_profile.py BIN OUT/CHR.samples.gz [N]`: the
  source lines and functions that run while at most N threads (default 2) are busy, in half-second
  windows. BIN needs line tables (`CARGO_PROFILE_RELEASE_DEBUG=line-tables-only cargo build --release`).
  It found the period estimator scanning every peak window (about 3 s on one thread on chr9).
- `lat_probe.rs`: latency of AVX2 instructions on the node it runs on (build and run it there): on
  EPYC 7713 `vpermd` takes 8.5 cycles, `vpermq` 6.5 and `vperm2i128` 3.8 against 1 for shuffles within
  128-bit halves, which is why the kernels keep cross-lane permutes off their dependency chains.

## Typical run
```sh
B=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmsat_bench
python3 bench/planted.py $B/planted
cp target/release/mmsat $B/bin/mmsat-dev   # freeze the binary first
bq -q yesterday -n 2 -m 4G -t 2h -J planted -- \
  "export TMPDIR=/tmp; $PWD/bench/run_tools.sh $B/planted/planted.fa $B/planted/run 2 trf fastan mmsat:dev:$B/bin/mmsat-dev"
python3 bench/evaluate.py $B/planted/truth.tsv $B/planted/eval trf=$B/planted/run/trf.calls.tsv \
  fastan=$B/planted/run/fastan.calls.tsv dev=$B/planted/run/dev.calls.tsv
```
`MMSAT_TIMING=1` (from 0.4, the run log's debug lines, as `-vv`; each line then starts with
`mmsat [h:mm:ss] `) prints each stage's time, the short detector's per sequence, the family step's
parts, each batch's span, and every 2 s the cores the process used (to find idle threads);
`MMSAT_DEBUG=1` prints every candidate and alignment.

## Comparator notes
- FasTAN 0.8 (the farm module) ends every mask one unit short; see `docs/notes/comparator_bugs.md` (F1).
  Its `found` is unaffected, but its `covered` and end errors are worse than FasTAN 0.9's would be.
- TRF reports overlapping calls at several periods; `period_ok` credits any of them.
