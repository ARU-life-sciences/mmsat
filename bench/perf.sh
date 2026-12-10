#!/bin/bash
# perf profile of one binary on CHM13 chromosomes: perf.sh BIN THREADS OUT CHR...
set -euo pipefail
bin=$1 j=$2 out=$3; shift 3
C=${CHM13:-/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies/chm13v2.0.fa.gz}
MMFT=${MMFT:-/software/team301/user/mb39/.cargo/bin/mmft}
w=$(mktemp -d /tmp/mmsat_perf.XXXXXX); trap 'rm -rf "$w"' EXIT
if [ "$1" = all ]; then cp $C $w/in.fa.gz; in=$w/in.fa.gz; else $MMFT extract $C "$@" > $w/in.fa; in=$w/in.fa; fi
MMSAT_TIMING=1 /usr/bin/perf record -F ${FREQ:-499} -o $w/perf.data $bin find $in -o $w/o -j $j 2> $w/err
grep -v short_timing $w/err | tail -3
grep short_timing $w/err | cut -f2- | cut -c1-260
/usr/bin/perf report -i $w/perf.data --sort symbol --stdio 2>/dev/null | grep -v "^#" | grep -v "^$" | awk "NR<=40" > $out
cat $out
# annotate named symbols (ANNOTATE="sym1 sym2"), summed by 64-byte block, with the hottest lines
for sym in ${ANNOTATE:-}; do
  /usr/bin/perf annotate -i $w/perf.data --stdio -s "$sym" 2>/dev/null > $w/ann.txt || true
  echo "== $sym"; cp $w/ann.txt $out.$(echo $sym | tr -c 'a-z0-9_\n' '_').ann
done
