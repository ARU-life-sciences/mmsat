# How mmsat works

How `mmsat find` finds tandem arrays and groups them into families, the analyses and outputs it adds when asked, and how `mmsat compare` compares groups. [output.md](output.md) defines every column; [benchmarks.md](benchmarks.md) has accuracy, speed and results on real genomes.

## Detectors and families

Three detectors run on each batch of sequences, then families are formed across the whole input.

1. **Satellite engine** (`scan`, `array`, `period`, `consensus`, `wrap`, `segment`, `hor`). One pass records the distance back to the last occurrence of each position's 11-mer; windows where many k-mers recur nearby become candidate regions. Windows whose distances cluster at one period form rough arrays, whose distance histograms give the period and any HOR multiple. A de Bruijn cycle seeds the consensus and star-alignment voting polishes it; bit-parallel wraparound alignment cuts the array into copies, and maximal scoring runs of copies set its ends, so flanks and inserted transposons fall outside. HORs come from k-mer containment between copy i and copy i+h.
2. **Neighbour-copy detector** (`diverged`). Arrays of a few copies, or of copies 15–30% diverged, escape the k-mer scan. Outside the arrays already found, 8-mer seed distances are binned and dense runs of them start banded X-drop alignments of the sequence with itself at that offset, so each copy only has to resemble its neighbour; the first copy is then polished into a consensus and the array realigned to it. This follows the method of FasTAN (BSD licence; see `src/diverged.rs`).
3. **Short-period detector** (`short`). For periods 1 to 50, bit planes of the sequence give, in one XOR per period, the positions that match the base p before; windows with a long enough run go to local wraparound alignment with TRF's scores (match +2, mismatch and indel −7), polished until the consensus stops changing. A short array that the satellite engine already reports with the same unit gives way to it.
4. **Families** (`family`). Consensuses are compared by circular, strand-free alignment; each family is named by its consensus's least rotation over both strands, so the same satellite reads the same in every genome. Diverged arrays find their candidate families through a k-mer index.

## Analyses

Three analyses run once the families are known, each only when asked for. They never change the main tables (`tandem.bed`, `arrays.tsv`, `families.tsv`), and each writes a table of its own. The ideas come from TRASH_2 (MIT licence); the methods are mmsat's own.

- `--family-divergence` writes `out.divergence.tsv`: each array's copies against its family's consensus as well as its own, so arrays that have drifted from the rest of their family stand out (with `--monomers`, each copy's too). In *A. thaliana* Kew-1, the 149 CEN178 arrays' copies are on average 0.920 identical to their own consensus and 0.880 to the family's; 49 arrays differ by more than 0.05.
- `--templates known.fa` names families after known repeats (`out.templates.tsv`): the template closest to the family consensus by exact circular edit distance, over every rotation and both strands, at identity 0.7 or more. CEN178 (GenBank X04322.1) names all 149 Kew-1 arrays; human alpha satellite (Dfam ALR) names six CHM13 families.
- `--hor-pairs` finds runs of at least 10 monomers that match another run monomer by monomer (at most 3% differences each): within an array, which gives its HORs, between arrays and between chromosomes, as direct copies (`parallel`, arrays on the same strand) or inversions (`inverted`, opposite strands). `out.hor_pairs.tsv` lists the runs and `out.hor_summary.tsv` gathers them by array pair and shift. In CHM13 the shifts within alpha-satellite arrays are multiples of the known HOR lengths (12 monomers on chrX, 6 on chr7, 16 on chr17, 34 on chrY), and between chromosomes the HORs shared by chr13 and chr21, and by chr14 and chr22, stand out. On CHM13 it adds 2% to the run time and writes 6.4 million runs (83 MB gzipped).

## More outputs

Every table starts with a provenance line, `#mm {json}` (mmsat's version and git commit, the command line, and the input's size and fingerprint), as every mm\* tool writes; bedtools reads the BED with it in place, pandas needs `skiprows=1`, and `--no-provenance` leaves it out. The TRF and RepeatMasker files below have none, as their readers skip a fixed header. stderr is the run log (`-q`, `-v`, `-vv`, `--log FILE`). Three more outputs, each only when asked for, for the tools that already read other formats:

- `--mask-min N` writes `out.mask.bed`: the arrays of at least N bp, merged, to mask before whole-genome alignment or SV calling. In the two haplotypes of silver birch (*Betula pendula*, dhBetPend1), a comparison called 77 insertions of 823 bp, one every 3.3 kb, in one 270 kb stretch: there hap1's array has a 3.34 kb unit where hap2's has a 2.52 kb one (two 1.26 kb monomers), so every hap1 unit is about 820 bp longer. `--mask-min 10000` covers all 77 in both haplotypes.
- `--trf` writes `out.dat` in Tandem Repeats Finder's `.dat` layout, with TRF's statistics (copies, percent matches and indels between adjacent copies, score, composition, entropy). On the 4,975 *A. thaliana* Kew-1 arrays both tools call at the same place, the score agrees with TRF's for 4,875 and percent matches for 4,921.
- `--rm-out` writes `out.rm.out` in RepeatMasker's `.out` layout: `Simple_repeat` named `(CA)n` for units up to 20 bp, `Satellite` named after the template or family above. That line matches RepeatMasker's own class for 84% of the CHM13 arrays it calls either class.

`--trf` and `--rm-out` share the statistics, computed only when one of them is asked for; on CHM13 at 16 threads the two together took 136 s and 2.36 GB against 132 s and 2.24 GB without them (medians of three runs, alternating on one node). Without these flags, the tables are those of 0.3 byte for byte once the provenance line is removed.

## Comparing genomes

```sh
mmsat compare human.fa.gz chimp.fa.gz gorilla.fa.gz -o apes -j 16
mmsat compare clover.fa.gz --groups subgenomes.tsv -o clover -j 16
```

`mmsat compare` runs `find` on each input in turn and compares the satellites of **groups**: one per input (named after the file, or `--names`), or sequences assigned to groups with `--groups`, such as the subgenomes of one assembly. Families are matched across inputs as `--templates` matches them (circular identity of 0.7 or more over every rotation and both strands, lengths within 15%), so `apes.compare_families.tsv` shows which satellites each group has and how much of each. For each family of 50 to 5,000 bp in two groups or more, every copy is put on the family's coordinates, and `apes.compare_pairs.tsv` gives for each pair of groups the diversity within each and the divergence between them (d_xy, net divergence, F_ST), each monomer's nearest relative at home and in the other group, and a call: `homogenised` (one pool), `separate`, `takeover` (one group's type throughout both, with a remnant of the other's), `partial` or `few`, with its support: the share of 200 bootstrap replicates, each drawing every group's sequences again with replacement, that give the same call. A satellite array is a clonal expansion, so diversity and nearest relatives are measured between monomers on different sequences, and sequences, not monomers, are what the replicates draw. `apes.compare_exchange.tsv` lists runs of monomers copied between groups. On simulated groups 1,380 of 1,400 calls were right; [docs/output.md](https://github.com/ARU-life-sciences/mmsat/blob/main/docs/output.md#mmsat-compare) has the method and every column.
