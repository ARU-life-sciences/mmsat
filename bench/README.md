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
- `evaluate.py TRUTH OUTPREFIX LABEL=CALLS...`: per case `covered`, `found` (≥ half covered),
  `period_ok` (a call covering ≥ half with the planted period; exact below 10 bp, else within 2%),
  end error, and false-positive bp and calls in the flanks; writes `.cases.tsv` and `.summary.tsv`.
- `ano2bed.awk`: FasTAN `.1ano` (via `ONEview`) to BED (from cdet).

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
`MMSAT_TIMING=1` prints the short detector's stage times; `MMSAT_DEBUG=1` prints every candidate and
alignment.

## Comparator notes
- FasTAN 0.8 (the farm module) ends every mask one unit short; see `docs/notes/comparator_bugs.md` (F1).
  Its `found` is unaffected, but its `covered` and end errors are worse than FasTAN 0.9's would be.
- TRF reports overlapping calls at several periods; `period_ok` credits any of them.
