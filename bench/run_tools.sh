#!/usr/bin/env bash
# Run tandem-repeat finders on one FASTA and write normalised calls:
#   OUTDIR/<label>.calls.tsv   seq  start(0-based)  end  period  score
#   OUTDIR/<label>.time        /usr/bin/time -v of each step
#
#   run_tools.sh FASTA OUTDIR THREADS TOOL...
# TOOL is one of
#   trf                 TRF 4.09, 2 7 7 80 10 50 2000 -h -ngs (one thread; period = consensus size)
#   fastan              FAtoGDB, then FasTAN -vamp -T THREADS, masks via ONEview + ano2bed.awk
#   mmsat:LABEL:BIN[:ARGS]  BIN find FASTA -o OUTDIR/LABEL -j THREADS ARGS (ARGS split on spaces)
# FasTAN needs the modules fastan/0.8--h118bc1c_1 and fastga/1.2-c1 (loaded here).
set -euo pipefail
mkdir -p "$2"
fa=$(readlink -f "$1"); out=$(readlink -f "$2"); nt=$3; shift 3
here=$(cd "$(dirname "$0")" && pwd)
TRF=${TRF:-/software/team301/repeat-annotation/trf409.linux64}
T() { local f=$1; shift; /usr/bin/time -v -a -o "$f" "$@"; }
for tool in "$@"; do
  case $tool in
    trf)
      rm -f "$out/trf.time"
      tin=$fa
      if [[ $fa == *.gz ]]; then  # TRF reads plain FASTA only: decompress to node-local scratch
        tin=$(mktemp "${TMPDIR:-/tmp}/trf_in.XXXXXX.fa"); trap 'rm -f "$tin"' EXIT
        gzip -dc "$fa" > "$tin"
      fi
      ( cd "$out" && T "$out/trf.time" "$TRF" "$tin" 2 7 7 80 10 50 2000 -h -ngs > "$out/trf.ngs" ) || true
      awk -v OFS='\t' '/^@/ {s=substr($1,2); next} NF>=8 {print s, $1-1, $2, $5, $8}' "$out/trf.ngs" > "$out/trf.calls.tsv"
      ;;
    fastan)
      source /etc/profile.d/modules.sh
      module load fastan/0.8--h118bc1c_1 fastga/1.2-c1
      d="$out/fastan"; mkdir -p "$d"; rm -f "$out/fastan.time"
      x=x.fa; [[ $fa == *.gz ]] && x=x.fa.gz  # FAtoGDB goes by the extension
      ln -sf "$fa" "$d/$x"
      ( cd "$d" && T "$out/fastan.time" FAtoGDB "$x" && T "$out/fastan.time" FasTAN -vamp -T"$nt" x.1gdb )
      ONEview "$d/x.1ano" | awk -v OFS='\t' -f "$here/ano2bed.awk" > "$d/x.bed"
      awk -v OFS='\t' '{print $1, $2, $3, $4, $5}' "$d/x.bed" > "$out/fastan.calls.tsv"
      ;;
    mmsat:*)
      IFS=: read -r _ label bin args <<< "$tool"
      rm -f "$out/$label.time"
      # shellcheck disable=SC2086
      T "$out/$label.time" "$bin" find "$fa" -o "$out/$label" -j "$nt" $args
      awk -v OFS='\t' '!/^#/ {print $1, $2, $3, $7, $5}' "$out/$label.tandem.bed" > "$out/$label.calls.tsv"
      ;;
    *) echo "unknown tool $tool" >&2; exit 2 ;;
  esac
done
