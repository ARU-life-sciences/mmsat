#!/usr/bin/env python3
"""Where the time goes while few threads run: serial_profile.py BIN SAMPLES.gz [MAX_THREADS=2]
Buckets samples by 0.5 s; in buckets where at most MAX_THREADS threads were seen, counts samples by
source line (innermost inlined frame) and by the outermost mmsat function, via one addr2line call."""
import gzip, re, subprocess, sys, collections
binp, samp = sys.argv[1], sys.argv[2]
maxth = int(sys.argv[3]) if len(sys.argv) > 3 else 2
rows = []
for line in gzip.open(samp, "rt"):
    m = re.match(r"\s*(\d+)\s+([\d.]+):\s+[0-9a-f]+\s+(\S+)\+0x([0-9a-f]+)", line)
    if m:
        rows.append((int(m[1]), float(m[2]), m[3], int(m[4], 16)))
t0 = min(r[1] for r in rows)
th = collections.defaultdict(set)
for tid, t, _, _ in rows:
    th[int((t - t0) * 2)].add(tid)
low = {b for b, s in th.items() if len(s) <= maxth}
wins, prev = [], None
for b in sorted(low):
    if prev is not None and b == prev + 1:
        wins[-1][1] = b
    else:
        wins.append([b, b])
    prev = b
print("windows with <= %d threads: %s" % (maxth, ", ".join("%.1f-%.1fs" % (a / 2, (b + 1) / 2) for a, b in wins)))
sel = [r for r in rows if int((r[1] - t0) * 2) in low]
print("samples in them: %d of %d" % (len(sel), len(rows)))
syms = {}
for l in subprocess.run(["nm", binp], capture_output=True, text=True).stdout.splitlines():
    p = l.split()
    if len(p) == 3:
        syms[p[2]] = int(p[0], 16)
addrs = sorted({syms[s] + o for _, _, s, o in sel if s in syms})
res = subprocess.run(["addr2line", "-a", "-f", "-i", "-C", "-e", binp], capture_output=True, text=True,
                     input="".join("%x\n" % a for a in addrs)).stdout.splitlines()
# -a prints each address (0x...) before its (function, file:line) pairs, innermost first
info, cur = {}, None
i = 0
while i < len(res):
    if res[i].startswith("0x"):
        cur = int(res[i], 16)
        info[cur] = []
        i += 1
    else:
        info[cur].append((res[i], re.sub(r".*/(src|rayon[^/]*|library)/", r"\1/", res[i + 1])))
        i += 2
lines, outer = collections.Counter(), collections.Counter()
for _, _, s, o in sel:
    fr = info.get(syms.get(s, -1) + o, [])
    if not fr:
        lines["?? " + s[:60]] += 1
        continue
    lines["%s  [%s]" % (fr[0][1], fr[0][0][:60])] += 1
    mm = [f for f, loc in fr if loc.startswith("src/")]
    outer[mm[-1][:90] if mm else fr[-1][0][:90]] += 1
print("\nby source line (innermost):")
for k, n in lines.most_common(25):
    print("%6d  %s" % (n, k))
print("\nby outermost mmsat function:")
for k, n in outer.most_common(15):
    print("%6d  %s" % (n, k))
