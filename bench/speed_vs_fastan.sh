#!/bin/bash
# mmsat against FasTAN on one node, alternating, ROUNDS times, after one run of a reference mmsat:
#   speed_vs_fastan.sh THREADS FASTA OUT ROUNDS REF_BIN NEW_BIN
# Writes OUT/{ref,new.R,fastan.R,fatogdb.R}.time; outputs of new.1 are compared with ref.
set -euo pipefail
# tables without the provenance line (#mm, mmsat 0.4), so they compare byte for byte with 0.3's
export MM_NO_PROVENANCE=1
j=$1 fa=$2 out=$3 rounds=$4 ref=$5 new=$6
mkdir -p $out
w=$(mktemp -d /tmp/mmsat_alt.XXXXXX); trap 'rm -rf "$w"' EXIT
cp $fa $w/x.fa.gz
T() { /usr/bin/time -f "%e s wall, %U user, %S sys, %M kB" -o "$1" "${@:2}"; }
source /etc/profile.d/modules.sh
module load fastan/0.8--h118bc1c_1 fastga/1.2-c1
T $out/ref.time $ref find $w/x.fa.gz -o $w/ref -j $j 2> /dev/null
for r in $(seq 1 $rounds); do
  MMSAT_TIMING=1 T $out/new.$r.time $new find $w/x.fa.gz -o $w/new -j $j 2> $out/new.$r.timing.log
  grep -v short_timing $out/new.$r.timing.log > $out/x && mv $out/x $out/new.$r.timing.log
  if [ $r = 1 ]; then
    for t in arrays.tsv tandem.bed families.tsv; do
      cmp -s $w/ref.$t $w/new.$t && echo "$t identical" || echo "$t DIFFERS"
    done > $out/compare.txt
  fi
  ( cd $w && rm -f x.1gdb .x.* && T $out/fatogdb.$r.time FAtoGDB x.fa.gz && T $out/fastan.$r.time FasTAN -vamp -T$j x.1gdb )
done
cat $out/compare.txt; for f in $out/*.time; do echo "$(basename $f): $(cat $f)"; done
