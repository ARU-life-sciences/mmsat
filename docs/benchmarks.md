# Benchmarks

Accuracy on planted arrays and speed on whole genomes against TRF, FasTAN and TRASH_2, and `mmsat compare` on primates, einkorn and white clover. The scripts are in [`bench/`](../bench/); [notes/comparator_bugs.md](notes/comparator_bugs.md) lists the bugs found in the other tools.

## Accuracy

Planted arrays between random flanks (`bench/planted.py`): 336 long arrays (periods 20–2000, 3 to 30 copies, 0–30% diverged) and 680 short ones (periods 1–50, 20–300 bp, 0–15% diverged), each in GC 50% and 35% backgrounds. An array is found when calls cover at least half of it, and its period is right when one of those calls has the planted period (exact below 10 bp, else within 2%).

| | Long found | Long period right | Short found | Short period right | False positives (bp per Mb of flank) |
|---|---|---|---|---|---|
| mmsat 0.2 | 293 | 291 | 522 | 518 | 44 |
| TRF 4.09 (`2 7 7 80 10 50 2000`) | 167 | 164 | 522 | 511 | 64 |
| FasTAN 0.8 | 230 | 203 | 464 | 404 | 8.5 |
| TRASH_2 (735bb6e, defaults) | 109 | 107 | 71 | 69 | 23,532 |

Most of the difference on long arrays is at high divergence: at 25% and 30% mmsat has the right period in 36 and 25 of 48 arrays, FasTAN in 1 and 0, TRF in none. FasTAN 0.8 ends every array one unit short (fixed after its 0.8 release), which costs it coverage but not finds.

TRASH_2 looks for satellites: periods 7 to 1,000 bp, in 1,111 bp windows whose 10-mers recur. Its false-positive bases are its array ends, which stop at window edges, 1.5 kb past the planted array on average for long arrays; it makes no call away from a planted array. On the 126 planted arrays it is designed for (periods 7–1,000, at least 2,222 bp long), it has the right period for 49 (65 with `-m 2000`), against 124 for mmsat, 80 for FasTAN and 65 for TRF. Its first pass never flags 70 of the 75 it misses, mostly at 15% divergence and over, or at a 1 kb period, where a window holds about one copy. It took 5 min on 4 cores for the 12.7 Mb planted set, where mmsat takes 6 s on 2 threads (`bench/trash2/run_trash2.sh`).

## Speed and memory

Each comparison ran in one LSF job on one node (AMD EPYC 7713, twice as many slots as threads), with mmsat and FasTAN alternating; times are medians (three runs on Kew-1, two on CHM13 at 2 threads, one at 16), FasTAN's including converting the FASTA with FAtoGDB (1.5 s on Kew-1, about 25 s on CHM13):

| Genome | Threads | mmsat 0.2 | FasTAN 0.8 | TRF 4.09 |
|---|---|---|---|---|
| *Arabidopsis thaliana* Kew-1 (133 Mb) | 2 | 23 s, 228 MB | 41 s, 40 MB | not finished in 12 h; 735–835 CPU s in 1 Mb windows |
| Human CHM13 (3.1 Gb) | 2 | 568 s, 1.17 GB | 881 s, 0.53 GB | not finished in 12 h; 53,015 CPU s in 1 Mb windows |
| Human CHM13 (3.1 Gb) | 16 | 104 s, 2.33 GB | 179 s, 2.61 GB | |

TRF stalls on arrays longer than its `-l` limit (`docs/notes/comparator_bugs.md`); in windows it took about 47 times mmsat's CPU time on CHM13. mmsat reads sequences in pieces and works on 100 Mb batches, so its memory grows with threads rather than genome size. On Kew-1, 1, 4 and 8 threads take 46, 14 and 8 s and peak at 214, 354 and 429 MB, with identical output.

## Comparing genomes

The method is in [method.md](method.md#comparing-genomes).

On human CHM13 and six T2T apes (chimpanzee, bonobo, gorilla, Bornean and Sumatran orangutans, siamang; 22.8 Gb), all 189 active alpha-satellite HOR arrays of the seven primary assemblies (CenSat annotations) fall in one family across all seven, of 168 bp: 185 directly, and four through families whose consensus is half a monomer, two or twelve monomers, which join it at that multiple. In that family the distance from a monomer to its nearest relative in the other species (differences per position, the median over 500 monomers, averaged over the two directions) follows the species tree: Bornean–Sumatran orangutan 0.012, chimpanzee–bonobo 0.030, human–chimpanzee 0.083, human–gorilla 0.095, human–orangutan 0.137 and 0.140, human–siamang 0.179. The two orangutans are called `homogenised`, as are chimpanzee and bonobo; the African apes `partial`; African apes against orangutans or siamang `separate`. Net divergence and F_ST give the same order; d_xy does not, because alpha-satellite monomers of one genome differ at 16–27% of positions, much more than between species. Two results depart from the species tree and follow the alpha-satellite suprachromosomal families (SF) of the active arrays instead. Siamang is nearer the orangutans than the African apes, but only from the orangutans' side: orangutan monomers have their nearest siamang relatives at a median of 0.143 and 0.149 differences per position, African apes' at 0.179 to 0.196, while siamang's monomers are as far from every great ape (0.179 to 0.185; `nn_between1` and `nn_between2` in `compare_pairs.tsv`). Older SF5 and SF4 form the active centromeres of orangutans and siamang, younger SF1–3 those of African apes ([Makova et al. 2024](https://doi.org/10.1038/s41586-024-07473-2); in the CenSat labels, 24 of each orangutan's 25 active regions are SF5 and all 26 of siamang's SF4). And human and chimpanzee are `partial`, not `separate`, though their orthologous centromeres turned over their HORs almost completely ([Logsdon et al. 2024](https://doi.org/10.1038/s41586-024-07278-3)): `compare` reads monomers, and both build their HORs from SF1–3 monomers. The 32 bp subterminal satellite of chimpanzee, bonobo and gorilla (526 Mb) is absent from human, the orangutans and siamang, as FISH found ([Ventura et al. 2012](https://doi.org/10.1101/gr.136556.111)). The run took 22 minutes on 16 threads, 18 of them in `find`, and 7.7 GB.

Between two accessions of einkorn wheat (*Triticum monococcum* TA299 and TA10622, 5.1 Gb each), a within-species control, 1,073 of the 1,215 pairs called were `homogenised`, holding 291 of the 377 Mb analysed; 140 of the other 142 were on families of degenerate copies (diversity 0.2 or more), where the differences are shared across each accession's chromosomes (98 of the 142 with p_fst < 0.05 in `compare_tests.tsv`; 14 min on 8 threads, 4.1 GB). Those differences come from running each accession as its own input, not from the lineages or the assemblies: with both accessions' chromosomes in one input and `--groups`, 1,589 of the 1,616 pairs called are `homogenised` and 8 have p_fst < 0.05 ([output.md](output.md#within-sets-of-homologues)). In white clover (*Trifolium repens* drTriRepe1, an allotetraploid), with each haplotype's 16 chromosomes split into its two subgenomes with `--groups`, the largest family is 347 bp and AT-rich (32% GC), like the clover centromeric satellite TrR350 (350 bp; [Ansari et al. 2004](https://doi.org/10.1023/B:CHRO.0000034099.19570.b7)). It is `homogenised` between the haplotypes of each subgenome (F_ST −0.02 and −0.01, with 97,268 and 13,952 runs of monomers copied between them) and `separate` or `partial` between the subgenomes (F_ST 0.23 to 0.25, no copied runs): each subgenome keeps its own variant (11 min on 4 threads, 1.5 GB, for 2 Gb).

## Scripts

`bench/` has the planted-array generator, the scripts that run TRF, FasTAN and mmsat and score them, an agreement measure for real genomes, and a script that runs TRF in windows over a genome it cannot finish whole. `docs/notes/comparator_bugs.md` lists the bugs found in the other tools along the way.
