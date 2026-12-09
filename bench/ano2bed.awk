# ONEview FILE.1ano | awk -f ano2bed.awk > FILE.bed : BED6 (chrom, beg, end, period, score, .) from FasTAN masks
$1=="S" {names[ns++]=$3; next}
$1=="M" {if (have) print c, b, e, p, x, "."; c=names[$2]; b=$3; e=$4; p="."; x=0; have=1; next}
$1=="L" {p=$3; next}
$1=="X" {x=$2; next}
END {if (have) print c, b, e, p, x, "."}
