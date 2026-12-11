#!/bin/bash
# TRASH_2 (github.com/vlothec/TRASH_2 @735bb6edfd, MIT) on a FASTA, for the planted benchmark.
# Builds the exact conda env cdet used on Kew-1 (comparators/trash2/env_explicit.txt) in node-local
# /tmp, then runs TRASH_2 once per LABEL. For each it writes OUT/LABEL/ (TRASH_2's files),
# OUT/LABEL.calls.tsv (run_tools.sh columns: seq, start 0-based, end, period = top_N, score) and
# OUT/LABEL.time (/usr/bin/time -v of Rscript; its max RSS is the master process only, not the
# workers).
#
# Usage: run_trash2.sh FASTA OUT CORES LABEL[=TRASH_2 ARGS] ...
#   bq -q yesterday -n 4 -m 16G -t 12h -J trash2_planted -- \
#     "$PWD/bench/trash2/run_trash2.sh $B/planted/planted.fa $B/planted/trash2 4 trash2 'trash2m2000=-m 2000'"
# TRASH_2's defaults: periods 7 to 1000 (-i 7, -m 1000).
set -uo pipefail
FA=$(readlink -f "$1"); OUT=$2; NC=$3; shift 3
C=/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/comparators/trash2
export TMPDIR=/tmp
W=$TMPDIR/trash2_${LSB_JOBID:-$$}
mkdir -p "$W" "$OUT"
trap 'rm -rf "$W"' EXIT
unset R_HOME R_LIBS R_LIBS_SITE   # a stray R_HOME breaks Bioconductor post-link scripts
export CONDA_PKGS_DIRS=$W/pkgs R_LIBS_USER=$W/none R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null

t0=$(date +%s)
~/miniconda3/bin/conda create -y -q -p "$W/env" --file "$C/env_explicit.txt" > "$OUT/conda_create.log" 2>&1 \
  || { echo "conda create failed"; tail -30 "$OUT/conda_create.log"; exit 2; }
echo "env_build_s=$(( $(date +%s) - t0 ))"
tar xzf "$C/TRASH_2-735bb6edfd.tar.gz" -C "$W"
export PATH=$W/env/bin:$PATH
Rscript --version 2>&1 | head -1

st=0
for spec in "$@"; do
  label=${spec%%=*}; args=""; [ "$spec" != "$label" ] && args=${spec#*=}
  d=$OUT/$label; rm -rf "$d"; mkdir -p "$d"
  echo "== $label: TRASH.R -f $FA -o $d -p $NC $args"
  ( cd "$W/TRASH_2-735bb6edfd/src" && /usr/bin/time -v -o "$OUT/$label.time" \
      Rscript TRASH.R -f "$FA" -o "$d" -p "$NC" $args > "$d/trash2.stdout" 2> "$d/trash2.stderr" )
  rc=$?; [ $rc -ne 0 ] && st=$rc
  rg 'Elapsed|Maximum resident' "$OUT/$label.time"; echo "exit $rc"; tail -3 "$d/trash2.stderr"
  csv=$(ls "$d"/*_arrays.csv 2>/dev/null | head -1)
  [ -n "$csv" ] && python3 - "$csv" > "$OUT/$label.calls.tsv" <<'EOF'
import csv, sys
for r in csv.DictReader(open(sys.argv[1])):   # TRASH_2 is 1-based inclusive
    print(r["seqID"], int(r["start"]) - 1, r["end"], r["top_N"], r["score"], sep="\t")
EOF
  [ -n "$csv" ] && echo "$(wc -l < "$OUT/$label.calls.tsv") arrays"
done
exit $st
