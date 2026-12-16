#!/bin/bash
# Raw perf samples (tid, time, mangled symbol+offset) of BIN on CHM13 chromosomes, for serial_profile.py:
#   serial_profile.sh BIN THREADS OUT CHR...   (BIN built with line tables)
set -euo pipefail
bin=$1 j=$2 out=$3; shift 3
C=${CHM13:-/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies/chm13v2.0.fa.gz}
MMFT=${MMFT:-/software/team301/user/mb39/.cargo/bin/mmft}
w=$(mktemp -d /tmp/mmsat_sl.XXXXXX); trap 'rm -rf "$w"' EXIT
mkdir -p $out
for chr in "$@"; do
  $MMFT extract $C $chr > $w/in.fa
  MMSAT_TIMING=1 /usr/bin/perf record -F 999 -o $w/perf.data $bin find $w/in.fa -o $w/o -j $j 2> $w/err
  # 0.3 printed bare lines; 0.4's run log puts "mmsat [h:mm:ss] " before each
  sed -E 's/^mmsat \[[0-9:]+\] //' $w/err | grep -E '^(batch|mmsat find|[0-9]+ sequences, )' | cut -c1-250 > $out/$chr.timing || true
  /usr/bin/perf script -i $w/perf.data -F tid,time,ip,sym,symoff --no-demangle 2>/dev/null | gzip > $out/$chr.samples.gz
done
