# FasTAN: how it works (notes for porting)

Read at 2bd2e939c0 (2026-12-01, version 0.9). Licence: BSD-style 3-clause, "Copyright (c) 2020,
Dr. Eugene W. Myers (EWM). All rights reserved." Code ported from FasTAN.c/align.c must keep that notice,
the conditions and the disclaimer, and EWM's name may not promote mmsat. alncode.c/ONElib are Durbin's;
FasTACO/TACO are Chenxi Zhou's; FasTIR is Zhou and Myers'.

## Interface
`FasTAN [-vamp] [-T8] [-o root] input` with `-a` → .1aln, `-m` → .1ano (needs a .1gdb), `-p` adds unit cut
points. No user settings for period, length or identity: periods 2–29,999 (DIAG_MIN/MAX), at least 1.95
copies, alignment identity 0.7. Ns split contigs; other IUPAC codes read as A.

.1ano M = scaffold, beg (earlier copy start), end (later copy end; `bepos` in 0.8, see comparator_bugs.md F1);
L = period (string); X = ⌊100 · diffs / (aepos − abpos)⌋, the **percent difference between neighbouring
copies** (not identity, despite the README); P = cut offsets from M.beg.

## Detection
1. **Blocks**: 32,768 bp seeding blocks stepped by 24,576 (8 kb overlap). If the block's last array ends
   beyond the next block start, jump past it. Alignments themselves run over the whole contig.
2. **Seeds** (`spectrum_block`), all counting sorts in a fixed 576 KB per-thread scratch area:
   - count 8-mers (65,536 u16 counters), place positions in (8-mer, position) order;
   - consecutive positions in a bucket are next occurrences of the 8-mer: emit (diag = f − e, ibeg = e) if
     d < 30,000;
   - two-pass LSD radix sort → seeds ordered by (diag, ibeg);
   - keep diagonal d if its seed count > 1 and > d/64; sort kept diagonals by count, descending.
3. **Seed choice**: walk diagonals by support; for each seed (but the first) skip it if it is inside an
   alignment already made on this diagonal, if the previous seed on the diagonal is more than d upstream
   (each seed needs a confirming seed within one period), or if masked.
4. **Self-alignment at the unit offset**: DALIGNER's adaptive wavefront (`Local_Alignment`, align.c) from
   (a = p + d, b = p), path kept within diagonals d ± max(1, ⌊0.2d⌋). Per diagonal a 60-event history of
   match/edit; a point counts when ≥ ave_path of the last 60 events are matches (42/60 at 50% AT, 43/60
   at 59%, 44/60 at 70%: `Bias_Factor` adjusts for composition). End = trim point (last 30 events
   suffix-positive); stop after ~125 bp without progress (TRIM_MLAG 250 antidiagonals); drop diagonals
   > ~35 bp behind the leader. diffs = wave number (approximate edits; no exact DP).
5. **Accept** if the alignment contains the seed and spans ≥ 1.95 d. Unit = rounded mean of a − b at the
   start, every 100 bp trace point and the end. Array = [bbpos, aepos). Nothing is chained: one
   alignment = one array; a stretch below ~70% identity longer than ~125 bp splits it.
6. **Near tandem**: if bepos < abpos the copies have a spacer (≤ ~5% of the copy); still reported.
7. **Masking**: the array span is set to 4 in the thread's contig buffer, so later seeds and alignments
   stop there. Diagonals are tried by support, so a HOR region gets either the monomer or the HOR period,
   whichever had more 8-mer pairs: no nested calls.
8. **Units (`-p`)**: pattern = the x-mer whose 8-mers are most frequent (capped at copies+1); Myers
   bit-parallel edit distance scan; each cut = best end within unit ± (unit−2)/3+1; cuts refined to
   minimise ED of both neighbouring copies.

## Memory and threads
One contig per thread (pthreads, no parallelism inside a contig); per thread: contig buffer (1 B/base),
576 KB seeding scratch, aligner trace ≈ 0.1 B/base. Sequence stays 2-bit on disk (.bps), each thread
reads its contig. Resident ≈ T × 1.1 × longest contig: 0.54 GB on CHM13 at T=2.

## Limits
No period 1; band ±1 for d ≤ 4; ≥ 1.95 copies and ≥ ~d + 23 bp; support counted on exact diagonals
(indels scatter it); periods > ~8 kb lose seeds at block edges (both seeds must be in one block);
neighbouring copies need ~70–75% identity; one period per region.

## Worth porting (ranked)
1. Verify/extend candidates by banded self-alignment at the unit offset with a match-density floor:
   needs only neighbouring copies to be similar (the fix for 70–85% arrays). In Rust: banded
   bit-parallel or wavefront with X-drop, differences per 100 bp kept.
2. 8-mer next-occurrence seeds in L2-sized blocks, diagonal histogram, confirming seed within d — but
   pool support over d ± δ (as FasTIR does for anti-diagonals) so indels don't scatter it.
3. Mask found arrays and jump the block (no redundant 2d, 3d calls) — after mmsat's HOR step.
4. Report neighbour-copy divergence (overall + per-100-bp profile) beside consensus identity: low
   identity at p with high at k·p is a HOR signal; profile breaks split compound arrays.
5. Mean diagonal as the period; composition-adjusted identity floor; memory model (T × longest contig).
