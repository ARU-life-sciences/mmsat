#!/bin/bash
# TRF over a genome in overlapping windows, as an LSF array (a group of windows per element): for
# genomes TRF cannot finish whole in a queue's time limit, and to find the windows where it stalls.
#
#   trf_windows.sh setup FASTA OUTDIR [WINDOW [OVERLAP [GROUP]]]  # OUTDIR/windows.tsv; prints the
#                                                       # number of array elements (GROUP windows each)
#   trf_windows.sh run FASTA OUTDIR [TIMEOUT]           # element $LSB_JOBINDEX: its GROUP windows
#   trf_windows.sh merge OUTDIR                         # OUTDIR/trf.calls.tsv + per-window times
#
# e.g. n=$(trf_windows.sh setup g.fa out 1000000 10000 20); bq -a 1-$n%40 -m 2G -t 24h -J trfw -- \
#        bash -c 'export TMPDIR=/tmp; trf_windows.sh run g.fa out 2h'; then trf_windows.sh merge out
#
# Parameters as run_tools.sh (TRF 4.09, 2 7 7 80 10 50 2000 -h -ngs). Windows are WINDOW+OVERLAP
# long (default 1 Mb + 10 kb) and start every WINDOW; each array element runs GROUP (default 1)
# consecutive windows one after another, to keep the file count down. run keeps every call
# (OUTDIR/gE.tsv: window index, then genome coordinates) and TRF's time per window (gE.time);
# merge keeps a call in the window whose share
# [start+OVERLAP/2, next start+OVERLAP/2) holds its start, so each call is reported once. A call
# that starts before its window's share and runs past the end of the previous window is the rest
# of an array the previous window cut at its end: merge keeps it from that end on. So an array
# longer than a window comes out as consecutive pieces, as TRF reports arrays over its -l limit.
# A window still running at TIMEOUT (default 6h; per window) is killed and reports what TRF had written
# (usually nothing). trf.calls.tsv has run_tools.sh's columns (seq, 0-based start, end, period, score).
set -euo pipefail
TRF=${TRF:-/software/team301/repeat-annotation/trf409.linux64}
MMFT=${MMFT:-/software/team301/user/mb39/.cargo/bin/mmft}
cmd=$1; shift
case $cmd in
  setup)
    fa=$1; out=$2; win=${3:-1000000}; ovl=${4:-10000}; grp=${5:-1}
    mkdir -p "$out"
    "$MMFT" len "$fa" > "$out/lengths.tsv"
    "$MMFT" windows -W $((win + ovl)) -s "$win" -b "$fa" |
      awk -v OFS='\t' -v w="$win" -v o="$ovl" 'NR == FNR {len[$1] = $2; next}
        {lo = $2 == 0 ? 0 : $2 + o / 2; hi = $3 == len[$1] ? len[$1] : $2 + w + o / 2
         pe = $1 == ps ? pend : 0; ps = $1; pend = $3
         print $1, $2, $3, lo, hi, pe}' "$out/lengths.tsv" - > "$out/windows.tsv"
    echo "$grp" > "$out/group"
    echo $(( ($(wc -l < "$out/windows.tsv") + grp - 1) / grp ))
    ;;
  run)
    fa=$1; out=$2; lim=${3:-6h}; e=${LSB_JOBINDEX:?run as an LSF array element}
    grp=$(cat "$out/group"); n=$(wc -l < "$out/windows.tsv")
    w=$(mktemp -d "${TMPDIR:-/tmp}/trfw.XXXXXX"); trap 'rm -rf "$w"' EXIT
    : > "$w/calls"; : > "$w/times"
    for ((i = (e - 1) * grp + 1; i <= e * grp && i <= n; i++)); do
      read -r chr beg end _ < <(sed -n "${i}p" "$out/windows.tsv")
      "$MMFT" extract "$fa" "$chr:$((beg + 1))-$end" > "$w/in.fa"
      rc=0
      ( cd "$w" && /usr/bin/time -v -o "$w/time" timeout "$lim" "$TRF" in.fa 2 7 7 80 10 50 2000 -h -ngs > out.ngs ) || rc=$?
      awk -v OFS='\t' -v k="$i" -v c="$chr" -v o="$beg" '/^@/ {next} NF >= 8 {print k, c, o + $1 - 1, o + $2, $5, $8}' \
        "$w/out.ngs" >> "$w/calls"
      { echo "window $i $chr $beg $end exit $rc"; cat "$w/time"; } >> "$w/times"
      rm -f "$w/in.fa" "$w/out.ngs" "$w"/in.fa.*
    done
    cp "$w/calls" "$out/g$e.tsv"; cp "$w/times" "$out/g$e.time"
    ;;
  merge)
    out=$1
    cat "$out"/g[0-9]*.tsv | awk -F'\t' -v OFS='\t' 'NR == FNR {lo[FNR] = $4; hi[FNR] = $5; pe[FNR] = $6; next}
      {k = $1; if ($3 >= lo[k] && $3 < hi[k]) print $2, $3, $4, $5, $6
       else if ($3 < lo[k] && $4 > pe[k]) print $2, pe[k], $4, $5, $6}' "$out/windows.tsv" - |
      sort -k1,1 -k2,2n > "$out/trf.calls.tsv"
    # one line per window: index, seq, start, end, TRF exit (124 = timeout), wall s, CPU s, max RSS kB
    cat "$out"/g[0-9]*.time | awk -v OFS='\t' 'function out() {if (i) printf "%d\t%s\t%d\t%d\t%d\t%.1f\t%.1f\t%d\n", i, s, b, e, x, wall, u + sy, m}
        /^window/ {out(); i = $2; s = $3; b = $4; e = $5; x = $7; wall = u = sy = m = 0}
        /Elapsed \(wall/ {n = split($NF, t, ":"); wall = n == 3 ? t[1] * 3600 + t[2] * 60 + t[3] : t[1] * 60 + t[2]}
        /User time/ {u = $NF} /System time/ {sy = $NF} /Maximum resident/ {m = $NF}
        END {out()}' | sort -k1,1n > "$out/windows.time.tsv"
    awk -F'\t' '{w += $6; c += $7; if ($7 > mc) {mc = $7; mi = $2 ":" $3 "-" $4}; if ($5 == 124) t++}
      END {printf "%d windows, %d timed out; CPU %.0f s in all, slowest %s (%.0f s)\n", NR, t, c, mi, mc}' \
      "$out/windows.time.tsv"
    ;;
  *) echo "usage: trf_windows.sh setup|run|merge ..." >&2; exit 2 ;;
esac
