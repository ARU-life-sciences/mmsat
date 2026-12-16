#!/bin/bash
# Time REF and NEW on the same node (alternating, ROUNDS rounds), then compare the
# arrays by content (seq, start, end, period, copies, detector, consensus) and the families table.
#   speed_cmp.sh REF NEW THREADS ROUNDS FASTA...   (binaries are paths; FASTA is a file or chr name of CHM13)
set -euo pipefail
# tables without the provenance line (#mm, mmsat 0.4), so they compare byte for byte with 0.3's
export MM_NO_PROVENANCE=1
ref=$1 new=$2 j=$3 rounds=$4; shift 4
C=${CHM13:-/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies/chm13v2.0.fa.gz}
MMFT=${MMFT:-/software/team301/user/mb39/.cargo/bin/mmft}
w=$(mktemp -d /tmp/mmsat_cmp.XXXXXX); trap 'rm -rf "$w"' EXIT
for f in "$@"; do
  if [ -e "$f" ]; then in=$f; name=$(basename $f); else $MMFT extract $C $f > $w/$f.fa; in=$w/$f.fa; name=$f; fi
  for r in $(seq 1 $rounds); do
    for b in ref new; do
      bin=$ref; [ $b = new ] && bin=$new
      MMSAT_TIMING=1 /usr/bin/time -f "%e %U %M" -o $w/t $bin find $in -o $w/$b -j $j 2> $w/$b.err
      st=$(grep -o 'short [0-9.]*s' $w/$b.err | head -1); dv=$(grep -o 'diverged [0-9.]*s' $w/$b.err | head -1); fa=$(grep -o 'families [0-9.]*s' $w/$b.err | tail -1); ar=$(grep -o 'arrays [0-9.]*s' $w/$b.err | head -1)
      echo "$name r$r $b wall,user,rss=$(cat $w/t) | $ar $dv $st $fa"
    done
  done
  k() { awk -F'\t' '!/^#/ {print $1, $2, $3, $8, $10, $19, $18}' $1 | sort; }
  k $w/ref.arrays.tsv > $w/a.k; k $w/new.arrays.tsv > $w/b.k
  echo "$name arrays: ref $(wc -l < $w/a.k), new $(wc -l < $w/b.k); only ref $(comm -23 $w/a.k $w/b.k | wc -l), only new $(comm -13 $w/a.k $w/b.k | wc -l); bytes $(cmp -s $w/ref.arrays.tsv $w/new.arrays.tsv && echo identical || echo differ), families $(cmp -s $w/ref.families.tsv $w/new.families.tsv && echo identical || echo differ)"
  comm -3 $w/a.k $w/b.k | awk -v n=${SHOW:-6} "NR<=n" | cut -c1-160
  grep short_timing $w/new.err | cut -f2,4,5 | awk "NR<=3"
done
