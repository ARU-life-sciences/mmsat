#!/bin/bash
# Whole-genome timings on one node: each config "LABEL=BINARY[,EXTRA ARGS]" in turn (extra args go after
# `find`'s own; input copied to node-local /tmp), then FasTAN unless NOFASTAN=1; all on THREADS threads.
# Outputs of every config are compared with the first. Timing logs keep batch/util lines.
#   speed_configs.sh THREADS FASTA OUT "label=bin" "label2=bin,--in-flight 2" ...
set -euo pipefail
# tables without the provenance line (#mm, mmsat 0.4), so they compare byte for byte with 0.3's
export MM_NO_PROVENANCE=1
j=$1 fa=$2 out=$3; shift 3
mkdir -p $out
w=$(mktemp -d /tmp/mmsat_genome.XXXXXX); trap 'rm -rf "$w"' EXIT
cp $fa $w/x.fa.gz
T() { /usr/bin/time -f "%e s wall, %U user, %S sys, %M kB" -o "$1" "${@:2}"; }
first=""
for cfg in "$@"; do
  label=${cfg%%=*}; rest=${cfg#*=}; bin=${rest%%,*}; extra=""; [[ $rest == *,* ]] && extra=${rest#*,}
  MMSAT_TIMING=1 T $out/$label.time $bin find $w/x.fa.gz -o $w/$label -j $j $extra 2> $w/$label.err || true
  grep -v -e short_timing $w/$label.err > $out/$label.timing.log || true
  if [ -z "$first" ]; then first=$label; else
    for t in arrays.tsv tandem.bed families.tsv; do
      cmp -s $w/$first.$t $w/$label.$t && echo "$label $t identical to $first" || echo "$label $t DIFFERS from $first"
    done >> $out/compare.txt
  fi
done
if [ -z "${NOFASTAN:-}" ]; then
  source /etc/profile.d/modules.sh
  module load fastan/0.8--h118bc1c_1 fastga/1.2-c1
  ( cd $w && T $out/fatogdb.time FAtoGDB x.fa.gz && T $out/fastan.time FasTAN -vamp -T$j x.1gdb )
fi
cat $out/compare.txt 2>/dev/null || true; for f in $out/*.time; do echo "$(basename $f): $(cat $f)"; done
