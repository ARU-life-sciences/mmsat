#!/bin/bash
# Wall time and peak memory of one binary at several thread counts: speed_threads.sh BIN FASTA OUT THREADS...
set -euo pipefail
# tables without the provenance line (#mm, mmsat 0.4), so they compare byte for byte with 0.3's
export MM_NO_PROVENANCE=1
bin=$1 in=$2 out=$3; shift 3
w=$(mktemp -d /tmp/mmsat_sc.XXXXXX); trap 'rm -rf "$w"' EXIT
cp $in $w/in.fa
for j in "$@"; do
  /usr/bin/time -f "%e %U %M" -o $w/t $bin find $w/in.fa -o $w/o$j -j $j 2>/dev/null
  echo "threads $j: $(awk '{printf "%.1f s wall, %.1f s CPU, %.0f MB", $1, $2, $3/1024}' $w/t)" >> $out
  [ "$j" = "$1" ] || cmp -s $w/o$1.arrays.tsv $w/o$j.arrays.tsv || echo "threads $j: arrays.tsv differs from threads $1" >> $out
done
