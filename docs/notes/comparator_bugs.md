# Bugs found in the comparators

Found while benchmarking mmsat against TRF, FasTAN and TRASH_2 (2026-12-09). Each entry says how it was
established: **ran** (seen in real output), **code** (read in the source, consequence argued, not run), or
**behaviour** (TRF, whose source is not read: AGPL-3.0).

## FasTAN (github.com/thegenemyers/FASTAN; BSD-style, © 2020 Eugene W. Myers)

Source read at 2bd2e939c0 (2026-12-01, reports version 0.9). The farm module is `fastan/0.8--h118bc1c_1`.

| # | Bug | Evidence | Consequence |
|---|-----|----------|-------------|
| F1 | **Mask ends one unit short in 0.8.** The .1ano M line ended at `bepos` (end of the earlier copy) instead of `aepos`. Fixed upstream in 843d0ed (2026-08-09), after the 0.8 release (64344c5, 2026-04-25). | **ran**: bioconda 0.8 on 82 perfect planted arrays (periods 20–2000): median end offset −1.0 unit, start offset 0; TRF 0. | Every 0.8 mask misses its last unit: 20 bp at a 20 bp period, 2 kb at 2 kb. Affects cdet's FasTAN comparator BEDs and any masking done with FasTAN 0.8 (e.g. before whole-genome alignment). |
| F2 | `-p` cuts are garbage when the pattern length is a multiple of 64: `nblocks=1, patrem=0` leaves `fort[s][1]` unset and `bit = 1<<-1` is undefined (FasTAN.c 182–186, 215–238). Pattern length = unit for units ≤ 64, else ⌊64+0.07(unit−64)⌋, so units 64–78, 979–992, ~1,893–1,907 … | code | Wrong unit boundaries (P lines) for those unit lengths. |
| F3 | `Score[128]` can be overrun at unit 64 (FasTAN.c 377). | code | Stack overwrite in `-p` refinement. |
| F4 | `fqi[u]` indexed with u = 4 for masked bases (681–691): writes past the array on the stack; `freq` is computed but never used. | code | Undefined behaviour when a block overlaps an earlier mask. |
| F5 | Masks inside an 8-mer: only `seq[p]` and `seq[p+7]` are checked, so a mask (value 4) in the middle corrupts the k-mer code. | code | Spurious or missed seeds next to earlier arrays. |
| F6 | 32-bit contig lengths (`int clen`, `int` fields in `Path`). | code | Contigs ≥ 2³¹ bp unsupported (some plant chromosomes approach this). |
| F7 | `-T0` is accepted (`ARG_NON_NEGATIVE`) and looks like it waits forever in the dispatch loop. | code | Hang on a typo. |

## FastGA's FAtoGDB (module fastga/1.2-c1; used to make FasTAN's input)

| # | Bug | Evidence | Consequence |
|---|-----|----------|-------------|
| G1 | Compression is taken from the file name, not the content: a gzip file named `x.fa` fails with "First header in fasta file ./x.fa is missing". | **ran**: CHM13 (`chm13v2.0.fa.gz`) linked as `x.fa`, job 604577. | Misleading error; name gzip inputs `.gz`. |

## TRASH_2 (github.com/vlothec/TRASH_2; MIT, © 2024 TRASH)

Source read at 735bb6edfd (2026-10-22, current main). "ran" checks use cdet's Kew-1 run
(`/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/comparators/trash2/ddAraThal4`).

| # | Bug | Evidence | Consequence |
|---|-----|----------|-------------|
| T1 | **Copies duplicated at chunk boundaries.** `arrays_chunk_IDs <- array_chunk[j] : array_chunk[j+1]` is inclusive at both ends (main.R 343–347), so arrays 101, 201, … of each chromosome are mapped twice; the last array of each chunk also reads its sequence to `end − 1` of the next chunk's first array. | **ran**: 7,459 of 117,169 rows of `_repeats.csv` are exact duplicates; one array (2062) accounts for 14,200 of the duplicated rows. | Copy counts, coverage and any per-copy statistic inflated for those arrays; downstream HOR analysis sees each copy twice. |
| T2 | **GFF line endings are a bare CR**: `write.table(..., eol = "\r")` (export_gff.R 63). | **ran**: the arrays GFF has 1,888 `\r` and no `\n`. | Standard tools read each GFF as one line. |
| T3 | **Region splitting compares each window with the rest of the region**: `window_ends_compare[window_ends_compare <= end] <- end` (split_and_check_arrays.R 52) should cap the ends beyond the region (`> end`). | code | Quadratic in region length: the "split into arrays" step, 84% of the 6,036 s Kew-1 run. Splits still roughly work, but on the wrong statistic. |
| T4 | **Re-consensus is never applied**: accepted only if `length(consensus) == top_N` (main.R 404), but `consensus` is one string, so `length()` is 1. | code | One ClustalOmega alignment per array wasted; the consensus is never polished from the mapped copies. |
| T5 | **Unreproducible representatives**: copies sampled with `runif(n, 1, length)` (split_and_check_arrays.R 335): non-integer indices truncated, with replacement, never the last; workers' RNG is not seeded (`set.seed(0)` only in the master). | code | The representative, and so family names and copy calls, can differ between runs. |
| T6 | Arrays GFF attribute labels are shifted: `Repeat_no=` holds array_num_ID, `Repeat_median_width=` holds repeats_number. | code | Mislabelled GFF attributes. |
| T7 | `handle_overlaps` keeps widths stale after trimming; `arrays_chr$class[i_r]` indexes arrays with a repeat index (main.R 437); minus-strand left edges are refined against the forward representative; new left edge copies use absolute coordinates on a chunk substring. | code | Edge copies and merged copies wrong in some arrays. |
| T8 | `top_kmers` fallback keeps only the single top k-mer when the count filter leaves none (`1:seq_len(...)`, split_and_check_arrays.R 183–184). | code | Period estimated from one k-mer in sparse arrays. |
| T9 | `collapse_kmers` seeds from the rarest k-mer (sorted by increasing count), contrary to repeats.md. | code | k-mer families anchored on noise. |
| T10 | HOR (HORT) needs a `new_class` column TRASH_2 never writes; a single HOR is treated as none (`nrow(hors) > 1`); SNVs/kb divides by block A twice; the HOR algorithm exists only as a binary (`dep/HOR.V3.3`) with no source. | code | HORT cannot run on TRASH_2 output as is. |

## TRF 4.09 (behaviour only)

One looks like a bug:
- **Stalls on an array longer than `-l`** (the longest array expected, in Mb; 2 by default). It neither truncates nor stops: it runs for hours. Arabidopsis Kew-1 (ddAraThal4.1) centromeres, cut out with `mmft extract`, TRF `2 7 7 80 10 50 2000 -h -ngs` (2026-12-10, farm job 677580 and 702847):

  | region | longest array (period) | `-l 2` | `-l 10` |
  |---|---|---|---|
  | OW119596.1:14200001-17200000 (chr2) | 1.996 Mb (178) | 126 s | |
  | OW119598.1:13300001-17100000 (chr3) | 3.61 Mb (178) | still running at the 5 h timeout | 291 s |
  | OW119600.1:12300001-15900000 (chr5) | 3.10 Mb (355) | still running at the 5 h timeout | 238 s |

  So whole plant genomes need `-l` above their longest satellite array (our whole-genome TRF runs use windows instead).

The rest are not bugs in the strict sense, but they matter when comparing:
- **Redundant periods**: the same array is reported at several periods (e.g. a 20 bp array at 20, 59 and 78).
- **Overfitted units on diverged short-period arrays**: a 40 bp poly-A run, 15% diverged, is reported only at periods 12 and 20 (scores 51 and 70), never at period 1, where it scores about 26 under TRF's own rule. The planted bench counts these as "found" but with the wrong period.
- **Single-threaded, plain FASTA only** (no gzip input).
