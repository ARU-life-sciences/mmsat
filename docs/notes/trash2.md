# TRASH_2: how it works (notes for porting)

Read at 735bb6edfd (2026-10-22, current main). Licence MIT, "Copyright (c) 2024 TRASH". Bugs are in
comparator_bugs.md. Note: "N" in TRASH means the period; `settings.json` is a VS Code file; the main
pipeline aligns with ClustalOmega (Bioconductor `msa`), not MAFFT (only HORT calls MAFFT); later
source files override earlier same-named functions (`repeats/rm_shift_sequence.R` k=6 wins over
`array/shift_sequence.R`).

## Pipeline (main.R)
1. **Windows**: 10-mers in 1,111 bp blocks (W = round((max_rep + 10) × 1.1), max_rep 1000); score =
   % of positions whose 10-mer is a singleton in the block; repetitive if < 90. Repetitive windows
   (each spanning 2W) merge into regions (min 2,222 bp).
2. **Split regions into arrays** by directional k-mer containment (window A's k-mers explaining what
   follows) with hysteresis: detach > 0.08, bottom ≤ 0.04, break at the minimum between bottom and the
   next top.
3. **Period**: count 10-mers (≥ 2 copies; top 5,000), collapse into Hamming ≤ 2 families, take
   recurrence distances 7–1000 of each family's occurrences, vote per 1 kb window (step 100) for the
   mode, merge p/p+1 bins, report the top 5 period groups; period = median distance of the best family.
4. **Representative**: 10 copies of the best family at the period, ClustalOmega, consensus forced to
   period length (most-occupied columns, majority base).
5. **Canonical rotation/strand**; optional template naming (circular Levenshtein / length ≤ 0.4, length
   within ±15%).
6. **Families**: greedy by importance (width × score); candidates within ±15% length share ≥ 15% of
   circular 7-mers with the seed (either strand); not transitive. Phase within a family aligned by
   circular 6-mer cross-correlation against the top member (commit 4896fb99f7 fixed first-hit offsets
   for k-mers repeated inside a monomer).
7. **Copies**: nhmmer (unit ≥ 14) or matchPattern with ≤ 10% substitutions (unit < 14, no indels);
   overlaps resolved, small gaps absorbed (< period/2), gaps of 0.5–1.5 periods tested as diverged
   copies (Levenshtein / L < 0.8), edges re-cut by k-mer change points.
8. **Per copy**: score = % edit distance to the array representative (`Arry_EDS`) and to the
   family/template (`Family_EDS`).
9. **HORs (HORT)**: MAFFT of all copies of a class on a chromosome, then a closed binary finds diagonal
   (parallel) and anti-diagonal (head-to-head) runs of ≥ 3 monomer pairs with ≤ 25% × width SNVs;
   reports block pairs, SNVs/kb, a dot plot; horb compares two chromosomes.

## Worth taking (ranked)
1. Hamming ≤ 2 k-mer families before recurrence distances: in diverged arrays exact k-mers rarely recur
   but their families do (a diverged-array mode; seed from the most frequent k-mer).
2. Two levels of per-copy divergence: to the array consensus and to the family consensus or a named
   template; template naming for known families. Makes divergence comparable across arrays,
   chromosomes and species (fits `mmsat compare`).
3. Splitting abutting arrays of different families with similar periods by directional k-mer
   containment with hysteresis (O(n) with rolling counts).
4. Robust period voting: per-window modes, p/p+1 bins merged, top-5 period groups reported.
5. Consistent phase and strand within a family by circular k-mer cross-correlation.
6. Singleton-fraction prefilter (O(n), period-free).
7. HORs as a 2-D monomer divergence matrix with parallel and inverted runs, and a cross-chromosome
   mode: adds inverted HORs and HOR-pair divergence (bit-parallel Hamming on DP-aligned copies, no MSA).
8. Gap conventions: absorb gaps < 0.5 period; test 0.5–1.5 period gaps as diverged copies.

Not to copy: random unseeded sampling; consensus forced to the period by column occupancy; quadratic
loops; per-task RData files; per-k-mer strings; substitution-only mapping for short units; nhmmer at
E ≤ 10; closed-source HOR binary.
