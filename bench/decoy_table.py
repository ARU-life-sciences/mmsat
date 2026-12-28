#!/usr/bin/env python3
"""False arrays on decoy sequence (decoys.py), per detector.

    decoy_table.py OUTPREFIX SEQ_GC.tsv LABEL=DIR [LABEL=DIR ...]

SEQ_GC.tsv: sequence and GC fraction (`mmft gc` of the decoy files). DIR holds one mmsat run per
decoy file as DIR/dec_*.arrays.tsv; a label may be given more than once, with different DIRs. Sequences are grouped by name: iid_at0.8_3 -> iid_at0.8,
chm13_chr1_m4_0 -> chm13. Every array on a decoy counts as false, though a Markov chain makes
short periodic runs by chance (see the period bins). Writes OUTPREFIX.summary.tsv (per label, set
and detector: arrays, bp, both per Mb, arrays of at least 1 kb) and OUTPREFIX.bins.tsv (arrays and
bp by identity, copies, length and period), and prints the summary. A set with no run file in a
label's DIR (dec_iid or dec_iid_at0.8 for iid_at0.8, dec_chm13 for chm13, ...) is left out for that
label.
"""
import glob
import sys
from collections import defaultdict

BINS = {
    "identity": [(0, 0.6, "<0.6"), (0.6, 0.7, "0.6-0.7"), (0.7, 0.8, "0.7-0.8"), (0.8, 0.9, "0.8-0.9"), (0.9, 2, ">=0.9")],
    "copies": [(0, 3, "<3"), (3, 5, "3-5"), (5, 10, "5-10"), (10, 100, "10-100"), (100, 1e18, ">=100")],
    "length": [(0, 100, "<100"), (100, 500, "100-499"), (500, 1000, "500-999"), (1000, 5000, "1k-5k"), (5000, 20000, "5k-20k"), (20000, 1e18, ">=20k")],
    "period": [(1, 7, "1-6"), (7, 20, "7-19"), (20, 51, "20-50"), (51, 501, "51-500"), (501, 1e18, ">500")],
}
DETS = ["satellite", "short", "diverged"]


def group(name):
    x = name.split("_")
    return "_".join(x[:2]) if x[0] == "iid" else x[0]


def main():
    outp, gcp = sys.argv[1], sys.argv[2]
    bp_of, at_sum = defaultdict(int), defaultdict(float)
    gc = {}
    for line in open(gcp):
        s, g = line.split()[:2]
        gc[s] = float(g)
    # decoys.py writes sequences of --len bp, 1 Mb by default
    seqlen = 1_000_000
    for s, g in gc.items():
        bp_of[group(s)] += seqlen
        at_sum[group(s)] += (1 - g) * seqlen
    summ = defaultdict(lambda: [0, 0, 0])
    bins = defaultdict(lambda: [0, 0])
    labels = []
    ran = defaultdict(set)
    for arg in sys.argv[3:]:
        label, d = arg.split("=", 1)
        if label not in labels:
            labels.append(label)
        for path in sorted(glob.glob(f"{d}/dec_*.arrays.tsv")):
            ran[label].add(path.rsplit("/", 1)[1][len("dec_"):-len(".arrays.tsv")])
            hdr = None
            for line in open(path):
                x = line.rstrip("\n").split("\t")
                if line.startswith("#"):
                    if line.startswith("#seq"):
                        hdr = [h.lstrip("#") for h in x]
                    continue
                r = dict(zip(hdr, x))
                g, det = group(r["seq"]), r["detector"]
                L = int(r["length"])
                v = {"identity": float(r["identity"]), "copies": float(r["copies"]), "length": L, "period": int(r["period"])}
                s = summ[(label, g, det)]
                s[0] += 1
                s[1] += L
                s[2] += L >= 1000
                for dim, bl in BINS.items():
                    for lo, hi, name in bl:
                        if lo <= v[dim] < hi:
                            b = bins[(label, g, det, dim, name)]
                            b[0] += 1
                            b[1] += L
    groups = sorted(bp_of)
    with open(outp + ".summary.tsv", "w") as f:
        f.write("label\tset\tAT\tMb\tdetector\tarrays\tbp\tarrays_per_Mb\tbp_per_Mb\tarrays_ge_1kb\n")
        print(f"{'label':<10}{'set':<11}{'AT':>6}{'Mb':>5}  {'detector':<10}{'arrays':>8}{'bp':>11}{'arr/Mb':>9}{'bp/Mb':>10}{'>=1kb':>7}")
        for label in labels:
            for g in groups:
                if g not in ran[label] and g.split("_")[0] not in ran[label]:
                    continue
                mb = bp_of[g] / 1e6
                at = at_sum[g] / bp_of[g]
                for det in DETS:
                    n, bp, big = summ.get((label, g, det), [0, 0, 0])
                    f.write(f"{label}\t{g}\t{at:.3f}\t{mb:.0f}\t{det}\t{n}\t{bp}\t{n / mb:.3f}\t{bp / mb:.1f}\t{big}\n")
                    print(f"{label:<10}{g:<11}{at:>6.3f}{mb:>5.0f}  {det:<10}{n:>8}{bp:>11}{n / mb:>9.3f}{bp / mb:>10.1f}{big:>7}")
    with open(outp + ".bins.tsv", "w") as f:
        f.write("label\tset\tdetector\tdimension\tbin\tarrays\tbp\n")
        for label in labels:
            for g in groups:
                for det in DETS:
                    for dim, bl in BINS.items():
                        for _, _, name in bl:
                            n, bp = bins.get((label, g, det, dim, name), [0, 0])
                            if n:
                                f.write(f"{label}\t{g}\t{det}\t{dim}\t{name}\t{n}\t{bp}\n")


if __name__ == "__main__":
    main()
