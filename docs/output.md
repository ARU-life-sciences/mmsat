# mmsat output reference

`mmsat find GENOME -o PREFIX` writes three tables, and a fourth with `--monomers`:

| File | One row per | Sorted by |
|---|---|---|
| `PREFIX.tandem.bed` | array | input sequence order, then start |
| `PREFIX.arrays.tsv` | array | input sequence order, then start |
| `PREFIX.families.tsv` | family | total length, largest first |
| `PREFIX.monomers.tsv` (`--monomers`) | monomer copy | array, then start |

Four analyses run after the families are known, each only when asked for ([Analyses](#analyses)). They never change the four tables above, and each writes a table of its own:

| File | One row per | Sorted by |
|---|---|---|
| `PREFIX.divergence.tsv` (`--family-divergence`) | array | as `arrays.tsv` |
| `PREFIX.templates.tsv` (`--templates FASTA`) | family named after a template | as `families.tsv` |
| `PREFIX.hor_pairs.tsv` (`--hor-pairs`) | run of paired monomers | family, then first block, then second |
| `PREFIX.hor_summary.tsv` (`--hor-pairs`) | array pair, orientation and shift | family, first array, second array, orientation, shift |
| `PREFIX.superfamilies.tsv` (`--superfamilies`) | family in a superfamily of two families or more | founder (as `families.tsv`), founder first, then family |

More outputs, each only when asked for, also never change the tables above ([More outputs](#more-outputs)):

| File | One row per | Sorted by |
|---|---|---|
| `PREFIX.mask.bed` (`--mask-min N`) | stretch of arrays of at least N bp, merged | input sequence order, then start |
| `PREFIX.dat` (`--trf`) | array, in Tandem Repeats Finder's `.dat` layout | input sequence order, then start |
| `PREFIX.rm.out` (`--rm-out`) | array, in RepeatMasker's `.out` layout | input sequence order, then start |

With `--json` it also prints a one-line JSON summary on stdout (below).

Conventions shared by every table:

- **Text format.** Tab-separated. The first line is the provenance line, `#mm {json}` ([below](#provenance-line)), then one header line starting with `#`. Sequence names are the FASTA IDs (the header up to the first space).
- **Coordinates** are 0-based and half-open, as in BED: an array at `start = 100`, `end = 250` covers bases 101 to 250 in 1-based terms and is 150 bp long.
- **IDs.** Arrays are numbered `A1`, `A2`, … in table order and families `F1`, `F2`, … in table order. These IDs link the tables to each other within one run. They are not stable between runs or genomes: to compare families across genomes, compare their consensuses (each family's consensus is canonical, see below).
- **Overlaps.** Arrays from one detector never overlap. Arrays from different detectors can:
  - a short-period array of another period inside a satellite or diverged array is kept (a microsatellite inside a satellite monomer, say);
  - a diverged array may run into the edge of a satellite array.

  Where two detectors find the same repeat (a short array of the satellite's period, or a diverged array whose unit is a few short units), one array is kept. On human chr21, 1,854 of 12,202 arrays overlap another, mostly short arrays nested in satellite or diverged arrays. `bedtools merge` gives the bases covered.
- **Detectors.** Three detectors find arrays, and the `detector` column says which one found each array:
  - `satellite` (the satellite engine): k-mer recurrence, any period up to 10 kb, long arrays (at least 1 kb and 3 copies by default). Only these arrays get higher-order-repeat (HOR) columns.
  - `short` (the short-period detector): periods 1 to 50 bp, aligned with TRF's scores (match +2, mismatch and indel −7).
  - `diverged` (the diverged-array detector): periods 20 bp to 10 kb, arrays of a few copies, or of copies too diverged for the k-mer scan (down to 60% identity), found by aligning the sequence with itself one period along (each copy only has to resemble its neighbour). It follows FasTAN's plan.

## Provenance line

Every table mmsat writes to a file starts with one line that says how it was made, the record every mm\* tool (mmft, mmhm, mmst, …) writes ([mm-io](https://crates.io/crates/mm-io)):

```
#mm {"tool":"mmsat","version":"0.4.0","git":"a1b2c3d4e5f6","cmd":["find","chm13.fa.gz","-o","chm13","-j","16"],"inputs":[{"path":"chm13.fa.gz","size":935099249,"fp":"xxh3:9f3c…"}]}
```

| Key | Meaning |
|---|---|
| `tool`, `version` | `mmsat` and its version |
| `git` | the commit mmsat was built from (12 characters), with `-dirty` if the build had uncommitted changes; absent in a build from a plain tarball |
| `cmd` | the arguments after the program name, as a JSON array |
| `inputs` | the genome, and the `--templates` file when given: `path` as given, `abs` when that differs from the path as given, `size` in bytes and `fp`, an xxh3-64 fingerprint of the size and the first and last MiB (`xxh3full:`, the whole file, with `--provenance-full`); stdin is `{"path":"-"}` |

It has no date, host or thread count, so the same build, arguments and inputs give the same bytes. `--no-provenance`, or `MM_NO_PROVENANCE=1` in the environment, leaves it out, and the tables are then byte for byte those of mmsat 0.3.

`PREFIX.dat` (`--trf`) and `PREFIX.rm.out` (`--rm-out`) never have the line: they are made for TRF's and RepeatMasker's readers, which skip a fixed number of header lines (`tail -n +4` for a RepeatMasker `.out`) and would read the line as data. mm-io's conventions leave the record out of such outputs.

Readers: bedtools (`sort`, `merge`, `maskfasta`, `intersect`), `sort -k1,1 -k2,2n`, `mmft mask -b`, tabix and DuckDB's `read_csv` take the line as they take the header line. pandas does not: use `pd.read_csv(path, sep="\t", skiprows=1)` (the header then names the first column `#seq` or `#family`), or `skiprows=0` for a table written with `--no-provenance`. `grep -v '^#'` drops both lines.

## Copy identity

Several columns report an *identity* of a monomer copy to its array's consensus:

    identity = max(0, 1 − edits / max(copy length, consensus length))

`edits` counts mismatches, insertions and deletions in the copy's alignment to the consensus. An array's `identity` is the mean over its copies, weighted by copy length. `identity_median` is the median over its *interior* copies, which are all copies but the first and last when there are more than two (edge copies are often partial).

## PREFIX.tandem.bed

BED6, then four extra columns. It sorts and merges as plain BED (`sort -k1,1 -k2,2n`, `bedtools merge`), and works as a mask (`mmft mask -b`, `bedtools maskfasta`).

| # | Column | Meaning |
|---|---|---|
| 1 | `seq` | sequence name |
| 2 | `start` | start (0-based) |
| 3 | `end` | end (exclusive) |
| 4 | `name` | the array's family (`F…`, as in `families.tsv`) |
| 5 | `score` | the array's score, rounded and capped at 0–1000; higher is better. Satellite arrays: the sum over copies of `(1 − min_identity) × copy length − edits`. Short arrays: the alignment score with TRF's weights (match +2, mismatch and indel −7). Diverged arrays: the alignment score with match +2, mismatch and indel −3. |
| 6 | `strand` | `+` if the array reads the same way as its family consensus, `-` if it reads as its reverse complement |
| 7 | `period` | median length of the interior copies (bp) |
| 8 | `copies` | number of monomer copies |
| 9 | `identity` | mean copy identity, 4 decimals |
| 10 | `cons_len` | length of the monomer consensus (bp) |

```
#seq	start	end	name	score	strand	period	copies	identity	cons_len
chr21	0	3010	F52	923	+	6	499	0.9568	6
```

## PREFIX.arrays.tsv

| # | Column | Meaning |
|---|---|---|
| 1 | `seq` | sequence name |
| 2 | `start` | start (0-based) |
| 3 | `end` | end (exclusive) |
| 4 | `length` | `end − start` (bp) |
| 5 | `array` | array ID, `A1`, `A2`, … in table order; `monomers.tsv` uses it |
| 6 | `family` | family ID (`F…`) in `families.tsv` |
| 7 | `strand` | `+` or `-`: the array's orientation relative to its family consensus |
| 8 | `period` | median length of the interior copies (bp) |
| 9 | `cons_len` | length of the monomer consensus (bp); can differ from `period` by indels |
| 10 | `copies` | number of monomer copies |
| 11 | `identity` | length-weighted mean copy identity, 4 decimals |
| 12 | `identity_median` | median identity of the interior copies, 4 decimals |
| 13 | `hor_mult` | monomers per higher-order-repeat unit; `0` when there is no HOR (always 0 for short and diverged arrays) |
| 14 | `hor_unit_bp` | median HOR unit length (bp); `0` without a HOR |
| 15 | `hor_fraction` | fraction of monomers in runs of at least four consecutive HOR-supported monomers: a monomer is supported when its 12-mer containment in the monomer one HOR unit back is at least 0.6 (about 96% identity); 3 decimals |
| 16 | `hor_identity` | identity between consecutive HOR copies, estimated from their 12-mer containment (containment ≈ identity^12); 4 decimals |
| 17 | `gc` | GC fraction of the array, counted over A, C, G and T only; 3 decimals |
| 18 | `consensus` | the monomer consensus (`ACGTN`), turned to its family's strand and, roughly, its family's phase, so the members of a family line up |
| 19 | `detector` | `satellite`, `short` or `diverged` |

```
#seq	start	end	length	array	family	strand	period	cons_len	copies	identity	identity_median	hor_mult	hor_unit_bp	hor_fraction	hor_identity	gc	consensus	detector
chr21	468927	516000	47073	A113	F3	+	68	65	692	0.7965	0.7941	28	1906	0.182	0.9253	0.469	ACTCTTGTCTAGGCTCTGCCTACAGGGGACATTGAGACATCTGCACTGATCACCCAGGTGATGTA	satellite
chr21	6588	6619	31	A4	F15	-	2	2	16	1.0000	1.0000	0	0	0.000	0.0000	0.484	AC	short
chr21	249993	252627	2634	A75	F32	+	75	74	36	0.7572	0.7632	0	0	0.000	0.0000	0.424	TCCTTTTCCCCATGGATATTAGGAACAATATCACAGGGGGGTGTACACTTCCTGCGCTATTTGGAGTAATATCA	diverged
```

In the first row, a 65 bp monomer is organised into HOR units of 28 monomers (1,906 bp). 18% of its monomers lie in runs of supported monomers, and successive units are about 93% alike.

## PREFIX.families.tsv

A family is a group of arrays whose monomer consensuses match in some rotation, on either strand:

- **Satellite arrays** join a family when their consensuses are at least 70% identical by circular alignment (`family_identity` in the library).
- **Diverged arrays** join the same families through a k-mer index, or found new ones.
- **Short arrays** group by their exact canonical unit, so (CA)n and (TG)n share one family. These families hold short arrays only: an (AATGG)n microsatellite and an AATGG satellite array sit in different families.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | family ID, `F1` the largest by total length |
| 2 | `cons_len` | length of the family consensus (bp) |
| 3 | `arrays` | number of member arrays |
| 4 | `total_bp` | total length of the member arrays |
| 5 | `seqs` | number of distinct sequences carrying the family |
| 6 | `largest_bp` | length of the largest member array |
| 7 | `largest_seq` | the sequence holding it |
| 8 | `identity` | mean copy identity of the members, weighted by array length; 4 decimals |
| 9 | `hor_arrays` | members with higher-order structure |
| 10 | `consensus` | the family consensus in canonical form: its least rotation over both strands. The same satellite therefore reads the same in every genome, and families can be matched across runs by this column. |

```
#family	cons_len	arrays	total_bp	seqs	largest_bp	largest_seq	identity	hor_arrays	consensus
F1	5	175	1289730	1	53995	chr21	0.8205	0	AATGG
```

## PREFIX.monomers.tsv (with `--monomers`)

| # | Column | Meaning |
|---|---|---|
| 1 | `seq` | sequence name |
| 2 | `start` | start of the copy (0-based) |
| 3 | `end` | end (exclusive) |
| 4 | `array` | the array (`A…`) in `arrays.tsv` |
| 5 | `identity` | the copy's identity to its array's consensus, 4 decimals |

Copies of an array are contiguous and in sequence order. The first and last copies may be partial. An array's rows number its `copies` value in `arrays.tsv`.

With `--family-divergence` a sixth column follows:

| # | Column | Meaning |
|---|---|---|
| 6 | `family_identity` | the copy's identity to its family's consensus, 4 decimals ([Family identity](#family-identity-prefixdivergencetsv)) |

## Analyses

`--family-divergence`, `--templates`, `--hor-pairs` and `--superfamilies` each add a table. They run once the families are known, on the arrays as they are, so the arrays, families and BED are byte for byte what a run without them writes. The idea of the first three comes from TRASH_2 (MIT licence, © 2024 TRASH); the methods are mmsat's own.

### Family identity (`PREFIX.divergence.tsv`)

Each copy is aligned once more, to its family's consensus: the consensus turned to the array's strand and rotated to where the array's own consensus starts (an exact circular alignment of the two consensuses finds that place). The copy keeps the cut it had, and aligns globally, except that the first copy may start, and the last end, anywhere in the consensus, as partial copies can. The identity is computed as above, against the family consensus. One row per array, in the order of `arrays.tsv`:

| # | Column | Meaning |
|---|---|---|
| 1–3 | `seq`, `start`, `end` | the array, as in `arrays.tsv` |
| 4 | `array` | `A…` |
| 5 | `family` | `F…` |
| 6 | `strand` | the array's strand relative to its family's consensus |
| 7 | `copies` | copies in the array |
| 8 | `identity` | length-weighted mean copy identity to the array's consensus (as in `arrays.tsv`) |
| 9 | `identity_median` | median over interior copies, to the array's consensus (as in `arrays.tsv`) |
| 10 | `cons_identity` | identity of the array's consensus to the family's: 1 − circular edit distance / longer length |
| 11 | `family_identity` | length-weighted mean copy identity to the family's consensus |
| 12 | `family_identity_median` | median over interior copies, to the family's consensus |

`family_identity` well below `identity` marks an array that has drifted from its family: its copies agree with each other more than with the family's consensus.

### Template names (`PREFIX.templates.tsv`)

`--templates FASTA` names each family after the known repeat (template) its consensus is closest to, in any rotation and on either strand, so the same satellite gets the same name in every run and every genome. The distance is the exact circular edit distance: the least edit distance of the consensus to any rotation of the template or of its reverse complement. A family takes the template's name when

    identity = 1 − distance / max(consensus length, template length) ≥ --template-identity (default 0.7)

and the consensus length is within ±15% of the template's. Ties go to the higher identity, then the earlier template in the file, then the forward strand, then the smaller rotation. Arrays take their family's name.

The default 0.7 is the identity at which arrays join one family, so a template names the families that would have joined a family it had founded. Unrelated sequence scores well below it: over every rotation and both strands, 2,000 random pairs of 150–200 bp (lengths within 15%) reached at most 0.56 at 50% AT, 0.58 at 64% AT and 0.61 at 75% AT, and human alpha satellite (Dfam DF000000029.4) against *A. thaliana* CEN178 (GenBank X04322.1) scores 0.49. TRASH_2 names arrays at distance up to 0.4 (identity 0.6), within reach of random AT-rich pairs.

The FASTA may be plain or compressed; IUPAC codes other than ACGT count as N, which matches nothing. One row per named family, largest family first (families without a name are left out):

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `F…` |
| 2 | `template` | the template's name (its FASTA ID) |
| 3 | `identity` | as above, 4 decimals |
| 4 | `distance` | circular edit distance |
| 5 | `strand` | `+`: the consensus matches the template as given; `-`: its reverse complement |
| 6 | `offset` | the rotation: the consensus's first base aligns to this position of the template (or of its reverse complement, for `-`), 0-based |
| 7 | `cons_len` | family consensus length |
| 8 | `template_len` | template length |
| 9 | `arrays` | arrays in the family |
| 10 | `total_bp` | their total length |

### HOR pairs (`PREFIX.hor_pairs.tsv`, `PREFIX.hor_summary.tsv`)

`--hor-pairs` finds runs of monomers that match another run monomer by monomer: within an array (higher-order repeats), between arrays of one sequence, and between sequences; a direct copy (`parallel`) or an inverted one (`inverted`). It covers every family whose consensus is 50 to 5,000 bp, and writes the runs (`hor_pairs.tsv`) and the runs gathered by array pair and alignment (`hor_summary.tsv`).

Monomers are compared on their family's coordinates. Each copy's alignment to the family consensus (as for [family identity](#family-identity-prefixdivergencetsv)) puts a base, a deletion or nothing known at each consensus position, in the family's orientation (copies of arrays on the `-` strand are reverse complemented); inserted bases are left out. The copies are then cut again where the *family* consensus starts, so that every array's monomers begin at the same place in the repeat: an array of n copies gives n + 1 monomers, the first and last partial. Positions outside a partial monomer, and Ns, are unknown.

Two monomers **pair** when they differ at no more than t = ⌊`--hor-pairs-div` × L⌋ of the L consensus positions (default 0.03: 5 of 171 bp). A deletion matches a deletion; an unknown position differs from everything, so partial monomers rarely pair. A **run** is a maximal series of pairs between neighbouring monomers of two arrays (or of one), where i and j count monomers in sequence order along each array:

- `parallel`, between arrays on the same strand (or within one array): monomers i, i+1, i+2, … with j, j+1, j+2, …, as a duplication leaves them;
- `inverted`, between arrays on opposite strands: monomers i, i+1, i+2, … with j, j−1, j−2, …, as an inversion leaves them (order and strand both reversed).

Runs of at least `--hor-pairs-min` pairs (default 10) are reported, each once.

Reversed order on one strand, or the same order on opposite strands, is no duplication or inversion and is not looked for. In an array whose monomers are all alike (no HOR), every monomer pairs with every other, so such runs would turn up along every diagonal of the comparison and mean nothing: in CHM13 they were 6.08 million of 42.7 million runs before this rule (at a minimum of 3), among them 4.97 million within single arrays and 487,432 "inverted" runs between a chr1 and a chr19 alpha-satellite array that are both on the `+` strand.

**Strand convention.** Blocks are given on the forward strand of their sequences, and the order of monomers is their order along the sequence, after every monomer has been put in the family's orientation; `strand1` and `strand2` are the arrays' strands relative to the family consensus. `orientation` is `inverted` exactly when they differ.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `F…` |
| 2–4 | `seq1`, `start1`, `end1` | the first block: from the first base of its first monomer to the end of its last (0-based, half-open, forward strand) |
| 5 | `array1` | `A…` |
| 6 | `strand1` | its array's strand relative to the family consensus |
| 7–11 | `seq2` … `strand2` | the second block, likewise |
| 12 | `orientation` | `parallel` or `inverted` |
| 13 | `monomers` | monomers in each block: pairs in the run |
| 14 | `mismatches` | differences summed over the pairs |
| 15 | `max_mismatches` | the most differences in one pair (at most t) |
| 16 | `divergence` | mismatches / (monomers × family consensus length), 4 decimals |

The first block comes first in the order of `arrays.tsv` (an earlier array, or earlier in the same array). Blocks are cut at the family consensus's start, so their ends need not match rows of `monomers.tsv`.

Within an HOR array every copy of the HOR pairs with every other copy, so the table grows with the square of the number of HOR copies: CHM13 gives 6.4 million runs at the default minimum of 10 (83 MB gzipped; 42.7 million at a minimum of 3). Raise `--hor-pairs-min`, or lower `--hor-pairs-div`, for fewer; `hor_summary.tsv` is the compact view.

**Summary** (`PREFIX.hor_summary.tsv`). The runs gathered by array pair, orientation and **shift**. Count each array's monomers from its start along the family consensus's orientation (from its last monomer, for an array on the `-` strand); a run whose k-th monomer in the first array pairs with the (k + shift)-th in the second has that shift, and all runs at one shift lie on one alignment of the two arrays. Within one array the shift is the distance between paired monomers: the HOR's length and its multiples. CHM13: 953,629 rows (19 MB gzipped).

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `F…` |
| 2–4 | `seq1`, `start1`, `end1` | the first array's monomers in the runs: from the start of the first run's block to the end of the last (0-based, half-open, forward strand) |
| 5–6 | `array1`, `strand1` | as in `hor_pairs.tsv` |
| 7–11 | `seq2` … `strand2` | the second array's, likewise |
| 12 | `orientation` | `parallel` or `inverted` |
| 13 | `shift` | monomers from a monomer of the first array to its partner in the second, counted as above; positive within an array |
| 14 | `runs` | runs at this shift |
| 15 | `monomers` | monomer pairs summed over the runs |
| 16 | `longest` | pairs in the longest run |
| 17 | `mismatches` | differences summed over the pairs |
| 18 | `divergence` | mismatches / (monomers × family consensus length), 4 decimals |

### Superfamilies (`PREFIX.superfamilies.tsv`)

`--superfamilies` links families that are one satellite at another length. Arrays share a family when their consensuses are 0.7 alike and their lengths within a ratio of 1.3, so an array that `find` calls at a higher-order repeat unit of k monomers (when the unit's monomer types are about 20% or more apart), or at half a monomer (when the monomer's halves are alike), makes a family of its own. Largest family first, a family of 50 to 10,000 bp joins a larger one by the rule `mmsat compare` uses to join families across genomes ([below](#mmsat-compare)):

- at **k times** its length (k ≥ 2, within 15% of k times) when its consensus matches the larger consensus repeated k times at identity 0.7 or more (exact circular edit distance, over every rotation and both strands);
- at **1/k** of its length when its own arrays read as the larger consensus: of its eight largest arrays of its own unit, those whose middle (4,000 bp, or two lengths of the larger consensus if more) aligns to that consensus, read circularly, at identity 0.7 or more and at least as well as to the family's own consensus must hold half their bases or more. Shorter arrays are not read: a short repeat inside a longer unit matches part of it. A fraction's consensus blends the parts of the monomer its copies alternate between, so it is not compared repeated.

Candidates come from shared k-mers. A family joins the one it fits best (multiples before fractions, then fewer differences per base) that has not itself joined another, so every member is linked directly to its superfamily's **founder**, the largest family in it, and loosely similar families cannot chain into one superfamily. Units that are not multiples of one another (HOR units of 12 and 16 monomers, say) are linked only through a founder at the monomer.

One row per family in a superfamily of two families or more, superfamily by superfamily (in the founders' order in `families.tsv`), founder first, then in family order. A family not in the table is a superfamily on its own.

| # | Column | Meaning |
|---|---|---|
| 1 | `superfamily` | the founder's `F…` |
| 2 | `family` | `F…` |
| 3 | `relation` | the family's unit against the founder's consensus: `1` (the founder), `k` (k times it: a unit of k monomers) or `1/k` |
| 4 | `strand` | `+`: the family's consensus matches the founder's as given; `-`: its reverse complement does |
| 5 | `identity` | for `k`, of the family's consensus to the founder's repeated k times; for `1/k`, of the family's consensus repeated k times to the founder's (it can be below 0.7: fractions join by their arrays); 1 for the founder; 4 decimals |
| 6 | `array_identity` | for `1/k`, of the arrays read to the founder's consensus: 1 − edits / bases, summed over the arrays that read as it; `NA` otherwise |
| 7 | `cons_len` | the family's consensus length |
| 8 | `founder_len` | the founder's consensus length |
| 9 | `arrays` | arrays in the family |
| 10 | `total_bp` | their total length |

In human CHM13 the 171 bp alpha-satellite family F1 (81.2 Mb) founds a superfamily with families of 7 monomers (1,192 bp, 21 arrays of a few copies each, from the neighbour-copy detector, in monomeric alpha satellite) and 13 monomers (2,214 bp, 2 arrays). The active HOR arrays themselves are in F1 already: `find` calls them at the monomer and gives the HOR in `hor_mult` (12 on chrX, 6 on chr7, 16 on chr17, 34 on chrY). Checked with blastn (each family's consensus against its founder's, repeated; e ≤ 10⁻⁵), 142 of CHM13's 147 links hold, 16 of 17 on *A. thaliana* Kew-1, 245 of 246 on white clover and 72 of 74 on the fly *Loewia submetallica*; of as many unlinked pairs of the same shape (a family k times, or 1/k of, a founder's length that did not join it), 4, 0, 1 and 0. The links blastn does not support join short families (founders of 50 to 123 bp, or fractions of 50 to 71 bp) near identity 0.7, the same limit as in `mmsat compare`. On CHM13 at 16 threads `--superfamilies` took 131.5 s against 121.0 s without it (medians of three runs, alternating on one node; the step itself 13.5 s) and 2.29 GB against 2.19 GB; on Kew-1, 6.3 s against 5.9 s.

## More outputs

### Mask (`PREFIX.mask.bed`, `--mask-min N`)

The arrays of at least N bp, merged where they overlap or abut, for masking before whole-genome alignment or SV calling (`bedtools maskfasta -bed PREFIX.mask.bed`, `mmft mask -b PREFIX.mask.bed`). An array of an 818 bp unit, say, otherwise reads as dozens of identical insertions. Shorter arrays are left out whole, even where they abut a long one; nested short arrays fall inside their long array anyway. It is what `awk '$3-$2 >= N' PREFIX.tandem.bed | bedtools merge` gives (BED3, input sequence order). On human CHM13, `--mask-min 10000` gives 2,125 stretches, 189.3 Mb, starting:

```
#seq	start	end
chr1	156078	167245
chr1	2131420	2142000
```

| Column | Meaning |
|---|---|
| `seq`, `start`, `end` | a merged stretch, 0-based, half-open |

### TRF layout (`PREFIX.dat`, `--trf`)

Every array in the layout of Tandem Repeats Finder's `.dat` file (TRF 4.09, `-d`), with TRF's statistics, so tools written for TRF output take mmsat's. It has no provenance line: six banner lines naming mmsat and two blank lines come first; then, for every sequence (those without arrays too), `Sequence: NAME`, three blank lines, `Parameters: 2 7 7 80 10 50 10000`, two blank lines and one line per array; two blank lines separate sequences. In the `Parameters:` line only the scores (match 2, mismatch 7, indel 7) and the longest period (`--max-period`) describe mmsat's run; 80, 10 and 50 are TRF's defaults, kept for the shape. A data line has 15 fields separated by single spaces:

```
301 420 20 6.0 20 96 0 222 48 20 10 21 1.78 GCTAAAGACAATTACATAAC GCTAAAGACAATTACATAACGCTAAAGACATTTACATAACGCTAAA…
```

| Field | Meaning |
|---|---|
| start, end | 1-based, inclusive (start = BED start + 1) |
| period | the array's period (`period` of `arrays.tsv`) |
| copies | consensus positions the alignment covers (matches, mismatches, deletions) / consensus size, one decimal |
| consensus size | `cons_len` |
| % matches, % indels | between **adjacent copies** (TRF's definition), truncated |
| score | the alignment's score: +2 a match, −7 a mismatch or an indel |
| A, C, G, T | percent of the array's A, C, G and T, truncated |
| entropy | Shannon entropy of those four fractions, bits (0–2), two decimals |
| consensus | the array's consensus on the + strand, from the position the array starts at |
| sequence | the array's bases |

How they are computed: the array is aligned to its consensus, wrapping around from one copy to the next, end to end, with TRF's scores, starting at whichever position of the consensus scores best (the phase). Copies are cut where the alignment comes back to that position, and copy *k* is compared with copy *k* + 1 column by column through their alignments to the consensus: two bases a match or mismatch, a base against a deletion an indel; inserted bases after a position both cover are compared in order, the surplus counted as indels. These definitions were worked out from TRF's own output, run as a black box; recomputed from TRF's consensus and sequence they give TRF's value for 14,732 of TRF's 14,791 *A. thaliana* Kew-1 arrays (score), 14,765 (copies), 14,579 and 14,581 (% matches, % indels), 14,790 (composition) and 14,790 (entropy). The differences come from ties between equally good alignments and, for the score, from a phase that scores better than the one TRF fixed. Arrays longer than 16.8 million cells (length × consensus size) are aligned copy by copy at unit cost instead, and the counts are taken from those alignments; their score can be below TRF's minimum of 50, even negative, and arrays of the other detectors can also score below 50.

On the 5,034 Kew-1 arrays that mmsat and TRF call at the same start, end and consensus size, the two agree on copies for 5,029, % matches 4,977, % indels 4,971, score 4,925, composition 5,034 and entropy 5,034; where the consensus is also the same (4,251 arrays), on copies, score, composition and entropy for all, and % matches for 4,245 and % indels for 4,240 (each within 3). `period` agrees for 4,915 (TRF estimates it from the distances between matches; mmsat takes its median copy length).

### RepeatMasker layout (`PREFIX.rm.out`, `--rm-out`)

Every array as a line of RepeatMasker's `.out` file, after RepeatMasker's two header lines and a blank line (and no provenance line, so `tail -n +4` gives the data lines), in RepeatMasker's column widths, so tools that read RepeatMasker annotations (`rep relabel`, RepeatMasker's own utilities, genome browsers' converters) take mmsat's arrays with the rest of a repeat annotation:

```
   SW  perc perc perc  query      position in query           matching       repeat              position in  repeat
score  div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID

 8492   4.3  0.0  0.0  chr1        10061   15340   (40120) +  sat178         Satellite                1 5280    (0)      1
  226   1.6  0.0  0.0  chr1        35339   35460   (20000) +  (CA)n          Simple_repeat            1  122    (0)      2
  625   3.0  0.0  0.0  chr2        15000   15361   (14999) +  (CTGTACAGA)n   Simple_repeat            1  362    (0)      3
```

| Field | Meaning |
|---|---|
| SW score | the TRF score of `PREFIX.dat` (+2 a match, −7 a mismatch or indel), 0 at least |
| perc div., del., ins. | of the same alignment to the consensus: mismatches / (matches + mismatches); deletions and insertions / the array bases aligned (matches, mismatches, insertions); one decimal |
| query sequence, begin, end, (left) | the sequence, 1-based inclusive coordinates, and the bases after the end |
| strand | `+`; `C` for a satellite on the other strand to its family consensus (or its template) |
| matching repeat | `Simple_repeat`: the consensus on the + strand from where the array starts, `(CA)n`; `Satellite`: the name of the template its family is named after (`--templates`), else the family, `F12` |
| class/family | `Simple_repeat` for a consensus of up to 20 bp, `Satellite` above |
| position in repeat | `1`, the consensus positions the alignment covers, `(0)`, as RepeatMasker writes simple repeats (for `C`: `(0)`, covered, `1`) |
| ID | the array's number (`A12` is 12) |

**The class line.** RepeatMasker's `Simple_repeat` units go up to 13 bp in human CHM13, but the bases of mmsat's arrays with longer units are often its `Simple_repeat` too. Against the RepeatMasker annotation of CHM13 that UCSC serves for hs1 (`hs1.repeatMasker.out.gz`), each mmsat array was labelled `Simple_repeat` or `Satellite` by which of RepeatMasker's two classes covers more of its bases (305,738 of 680,740 arrays are covered by either). The rule "`Simple_repeat` up to T bp of consensus" agrees with that label for most bases at T = 20: 263,997 of the 305,738 arrays (86.3%) and 225.3 of their 294.2 Mb (76.6%), against 246,106 (80.5%) and 223.1 Mb (75.8%) at T = 13 and 285,401 (93.3%) but 198.0 Mb (67.3%) at T = 50. Adding an array-length cap only lowered agreement. Most of the disagreeing bases are RepeatMasker `Simple_repeat` calls inside mmsat arrays of longer units (57.4 Mb); the rest are arrays of units up to 20 bp that RepeatMasker calls `Satellite` (11.5 Mb). RepeatMasker is not consistent there either: it calls `(GAATG)n`, the HSat3 unit, `Satellite` for 9.5 Mb and `Simple_repeat` for 15.2 Mb. `Low_complexity` (A-rich, GA-rich and polypurine stretches) is about composition rather than periodicity, and mmsat leaves it out; `mmft dust` finds such stretches.

## JSON summary (`--json`)

One object on one line on stdout, with no provenance line, so any JSON reader takes it as it is; the table files are written as usual. Paths are as given on the command line.

```json
{
  "mmsat": "0.4.0",
  "input": "chr21.fa",
  "outputs": {
    "tandem_bed": "v2.tandem.bed",
    "arrays": "v2.arrays.tsv",
    "families": "v2.families.tsv",
    "monomers": null
  },
  "sequences": 1,
  "bp": 45090682,
  "arrays": 12202,
  "array_bp": 6890400,
  "covered_bp": 6417826,
  "by_detector": {"satellite": 541, "short": 9866, "diverged": 1795},
  "with_hor": 48,
  "families": 4316,
  "satellites_only": false,
  "threads": 4,
  "seconds": 8.3
}
```

| Key | Meaning |
|---|---|
| `mmsat` | version |
| `input` | the input path (`-` for stdin) |
| `outputs` | the files written; `monomers` is `null` without `--monomers` |
| `sequences`, `bp` | sequences read and their total length |
| `arrays`, `array_bp` | arrays found, and the sum of their lengths (bases in two overlapping arrays count twice) |
| `covered_bp` | bases inside at least one array |
| `by_detector` | arrays per detector; the three add up to `arrays` |
| `with_hor` | arrays with higher-order structure (`hor_mult > 0`) |
| `families` | rows of `families.tsv` |
| `satellites_only` | whether `--satellites-only` was given |
| `threads`, `seconds` | threads used and wall-clock time |

With `--trf`, `outputs` gains `trf` (the `.dat` file), and with `--rm-out`, `rm_out`. With `--mask-min`, `outputs` gains `mask` and, after `families` (and the analyses' keys), `mask_bp` gives the bases in `mask.bed`. The analyses add keys only when they run, so without them the line is exactly as above: `outputs` gains `divergence`, `templates`, `hor_pairs`, `hor_summary` and `superfamilies` (the tables' paths), and after `families` come `named_families` (rows of `templates.tsv`, with `--templates`), `hor_pair_runs` (rows of `hor_pairs.tsv`, with `--hor-pairs`), and `superfamilies` and `families_joined` (superfamilies of two families or more, and the families that joined a founder, with `--superfamilies`).

## Exit status and messages

| Status | Meaning |
|---|---|
| 0 | success |
| 1 | an error: the input cannot be read or parsed, a sequence is longer than 4,294,967,295 bp, or an output cannot be written. The message on stderr names the file. |
| 2 | bad command-line arguments |

stderr is the run log, in the form every mm\* tool writes. For `mmsat find chm13v2.0.fa.gz -o chm13 -j 16 --monomers` on a shared node:

```
mmsat 0.4.0 find · started 2026-12-28 20:53:07 UTC · 16 threads · chm13v2.0.fa.gz (981 MB)
mmsat [0:00:00] finding tandem arrays in chm13v2.0.fa.gz, 100 Mb at a time
mmsat [0:02:14] read 25 sequences, 3117292070 bp; grouping arrays into families
mmsat [0:02:37] writing tables to chm13.*
mmsat [0:02:44] 25 sequences, 3117292070 bp; 680740 arrays (366231967 bp), 201788 families; scan 13.9s, arrays 74.4s, HOR 17.8s, diverged 55.8s (165042 arrays), short 116.1s (560929 arrays), families 9.7s
mmsat done in 2m46s · CPU 25m25s (9.2 cores) · peak memory 2.4 GB
```

The second-last line holds what 0.3's one summary line held (sequences, arrays and their bases, families, time per stage); the last gives wall time, CPU time and peak memory. Stage times are wall seconds summed over batches, and the stages overlap: within a batch the short-period detector runs alongside the satellite engine and the diverged detector, and HOR analysis alongside the diverged detector, on one pool of threads. HOR is timed from its start until its last array is done (17.8 s above, and about 65 thread-seconds); in 0.4.0 its time also took in diverged work that its thread picked up while it waited for the others, and read 70.2 s on CHM13. The short-period and diverged times can still take in work of the other stages in the same way. With `--mask-min`, a line before them gives the mask (`mask: 2125 intervals, 189257110 bp, from arrays of at least 10000 bp` on CHM13). An error ends the log with `mmsat failed after …` and `mmsat: error: …` naming the file. The level:

| Flag | Environment | Shows |
|---|---|---|
| `-q` | `MM_LOG=quiet` | warnings and errors only |
| (none) | `MM_LOG=normal` | the lines above |
| `-v` | `MM_LOG=verbose` | also each file written |
| `-vv` | `MM_LOG=debug` | also timing lines: per batch, per stage, per sequence for the slow ones, and every 2 s the cores in use |

`MMSAT_TIMING=1`, which printed the timing lines in 0.3, now sets `-vv`. `--log FILE` writes everything at the debug level, with clock times and the provenance line at the top, whatever stderr shows. Flags come before or after `find`: `mmsat -q find …` and `mmsat find … -q` are the same.

## mmsat compare

`mmsat compare A.fa B.fa … -o PREFIX` compares tandem repeats across **groups**: genomes, haplotypes or subgenomes. Each input is one group, named after its file without extensions (or `--names a,b,…`); or `--groups TSV` maps sequences to groups, one per line as `sequence<TAB>group`, or `input<TAB>sequence<TAB>group` for one input's sequences, and leaves out sequences it does not list (unplaced contigs, say). One input with `--groups` splits a polyploid assembly into subgenomes.

Each input goes through `mmsat find` in turn, with the same detectors and the same settings (`--min-len`, `--min-copies`, `--max-period`, `--min-identity`, `--satellites-only`). Only what the comparison needs is kept between inputs: every family's consensus and counts, and the copies and bases of arrays whose consensus is within reach of the analysed lengths.

**Families across inputs.** The inputs' families are matched by the rule of `--templates`: identity = 1 − circular edit distance / longer length ≥ `--match-identity` (0.7), over every rotation and both strands, consensus lengths within `--match-len-diff` (15%). Largest family first (bases in groups), each joins the family across inputs whose founder it matches best, or founds one. Candidates are the founders sharing the most k-mers with it (up to 32); the decision is the exact distance. Families shorter than `--min-unit` (50 bp) match only by identical canonical unit, as `find` groups short arrays. The result does not depend on the order of the inputs except in ties, nor on the threads.

**Multiples and fractions.** `find` calls an array of higher-order repeats at its unit of k monomers when the unit's monomer types are about 20% or more apart, and some arrays at half a monomer when the monomer's two halves are alike enough (its period is the smallest one supported). Lengths within 15% keep these apart from the monomer's family, so after the matching, largest family first, a family of `--min-unit` to `--max-unit` bp whose consensus is k times a larger family's (k ≥ 2, within `--match-len-diff` of the multiple) joins it when it matches that consensus repeated k times at `--match-identity`. One whose consensus is 1/k of a larger family's joins it by its arrays: of its members' eight largest arrays of their own unit (within `--match-len-diff` of their consensus), those whose middle (4,000 bp, or two lengths of the larger consensus if more) reads as that consensus at `--match-identity`, and at least as well as the family's own, must hold half their bases or more. A fraction's consensus blends the parts of the monomer its copies alternate between, so its repeat says little. An array shorter than two lengths of the larger consensus is not read, since a short repeat inside a longer unit matches part of that unit's consensus; nor is an array of another unit, which a family may hold. A family may also hold arrays of a related repeat of its own length beside arrays called at half a longer unit (on white clover, a 169 bp family held both: a 292 kb array whose copies fit half of the 347 bp satellite's consensus at 0.97, and arrays of 88 to 311 kb that blastn aligns to their own consensus at 97–98% identity and to the 347 bp one at 73–74%), so it goes with what most of its bases are. Candidates come from shared k-mers; a family joins the candidate it fits best (multiples before fractions) that has not itself joined another. Each member keeps its own multiple (`multiple` in `compare_members.tsv`), so units of 12 and 13 monomers, or of 7 and 8 (within 15% of each other, so matched as one family), are each read at their own. The test can err on small families whose arrays read the larger consensus and their own about equally, near `--match-identity`: on the seven primates, where 372 input families joined others as fractions, blastn found two arrays wrongly joined (3.3 kb in siamang, 5.5 kb in gorilla), and most of the doubtful joins were of 50–57 bp families at half or a quarter of a monomer. `--no-multiples` skips this step.

**Analysed families.** Families of `--min-unit` to `--max-unit` bp (50 to 5,000) with arrays in two groups or more. Every copy of every array is aligned to the family's shared consensus (the founder's), in the array's strand and phase, and put on its coordinates as for [HOR pairs](#hor-pairs-prefixhor_pairstsv-prefixhor_summarytsv): a base, a deletion or unknown at each position, the copies cut again where the shared consensus starts (n copies give n + 1 monomers). A copy of k monomers is aligned to the shared consensus repeated k times and cut into its k monomers (a monomer it lacks is left out); copies of 1/k are joined k at a time, starting at whichever of the first k copies aligns with the fewest edits, and aligned as one. Every group's monomers then read in the same coordinates.

**Statistics.** A satellite array is a clonal expansion: the copies of one array, and the arrays of one sequence, are near-copies of each other whatever the groups. Diversity within a group is therefore measured between monomers on *different* sequences, like divergence between groups, and the nearest relatives of a monomer are looked for on other sequences only. From symbol counts at each position (A, C, G, T, deletion; unknown left out), without comparing monomers pair by pair:

- `diversity` (π): mean differences per position between two monomers of one group on different sequences, averaged over the positions where there are such pairs (Nei's nucleotide diversity, with a deletion as a fifth state);
- `array_diversity`: the same between two monomers of one sequence;
- `dxy`: mean differences per position between a monomer of each group;
- `fst` = 1 − mean(π₁, π₂) / d_xy, from sums over positions (Hudson, Slatkin & Maddison 1992, Genetics 132:583; the estimator Bhatia et al. 2013, Genome Res 23:1514, recommend): about 0 for one pool, towards 1 for groups apart, and below 0 when the groups hold the same chromosomes (two haplotypes or accessions) and arrays are closer to their orthologue in the other group than to the arrays of other chromosomes at home;
- `net_divergence` = d_xy − mean(π₁, π₂) (Nei & Li 1979).

**Nearest relatives.** Up to `--sample` monomers of each group (500, evenly spaced, among those with known bases at 90% of positions or more) are compared with every such monomer of the family, one XOR and popcount per pair: their fewest differences to the other group (`nn_between`), and to their own group on another sequence (`nn_within`). Differences are counted only at positions known in both monomers: a position unknown in either (a partial copy) is left out rather than counted as a difference at home and away alike. A monomer is **private** to its group when its nearest relative in the other group has at least `--private-ratio` (1.25) times the differences of its nearest at home, plus `--private-add` (3). `mixing` is the share of a group's monomers nearer the other group than home (ties a half), over the share expected if both groups' monomers were one pool (the other group's share of the monomers, leaving out the monomer's own sequence): about 1 for one pool, 0 for groups apart (after Hudson's 2000 nearest-neighbour statistic, Genetics 155:2011).

**Call**, from the two groups' private shares, in order:

| Call | Rule | Reading |
|---|---|---|
| `few` | a group has fewer than 20 eligible monomers, or all on one sequence | too little to say |
| `separate` | both private shares ≥ 0.5 | each group's monomers have their nearest relatives at home |
| `homogenised` | both < 0.2 | one pool |
| `takeover` | one < 0.2, the other 0.2–0.5 | the first group's type (`donor`) is found throughout the second, which keeps a remnant of its own |
| `partial` | anything else | each keeps much of its own, or one has taken in some of the other's type |

The thresholds were set on simulations (50 replicates each of one pool, two groups apart, and a takeover leaving two fifths of the receiving group's chromosomes of its own type, at 4 or 8 chromosomes per group and 3% or 6% between chromosomes within a type, types 12% apart): 1,380 of 1,400 calls were right. Of the 20 wrong calls, 16 were groups drawn at random from one pool of two types, called `partial` or `takeover` (14 with 4 chromosomes per group, where a group draws one type alone 1 time in 8, which is the pattern of a takeover), and 4 were takeovers called `homogenised`. A takeover that left nothing of the replaced type is one pool and reads as `homogenised`: only a third group with the replaced type (a diploid progenitor, say) tells the two apart, as `separate` from both.

The call compares a group with the other group, not with time: two species whose arrays stayed with their chromosomes since they split read as one pool when an array's orthologue in the other species is closer than its paralogues at home. Use `nn_between`, `dxy` and `net_divergence` to order pairs of groups by divergence.

Calls are sound for families of tight copies and noisy for loose ones. Between two accessions of einkorn (*Triticum monococcum* TA299 and TA10622), where every shared family should read as one pool, 118 of the 119 calls on families whose two groups' mean `diversity` is under 0.15 were `homogenised`, and 238 of the 240 under 0.2. Of the 142 calls that were not, 140 were on families of diversity 0.2 or more, and 130 on families whose copies are far from the shared consensus (`family_identity` under 0.8 in `compare_groups.tsv`): degenerate copies, whose nearest relatives at home and away are both distant, so that the private margin is crossed by chance. Satellites with higher-order repeats are an exception: human alpha-satellite monomers on different chromosomes differ at 27% of positions on average (diversity 0.274), but a monomer's nearest relative on another chromosome is much closer (`nn_within` 0 to 0.08 in CHM13 and six T2T apes), and the calls follow the species tree ([benchmarks.md](benchmarks.md#comparing-genomes)). In *A. thaliana* Kew-1 (chromosomes 1–2 against 3–5), four families of 50 to 75 bp with 280 to 450 monomers each have diversity 0.31 to 0.39 in both groups: their statistics measure the scatter of the copies.

**Support.** The independent units of a comparison are the sequences, not the monomers: the copies of one array are near-clones. So each pair's call is made again on `--replicates` bootstrap replicates (200), each of which draws every group's sequences again, as many as the group has, with replacement. A replicate finds each sampled monomer's nearest relatives again among the sequences it drew: at home on the nearest other sequence drawn, in the other group on the nearest sequence drawn. A sequence drawn twice is one sequence (its copy is not *another* sequence, which would give each of its monomers a relative at 0 differences) and its sampled monomers count twice; the monomers of a sequence not drawn are left out, of the private shares and of the eligible monomers that decide `few`. `support` is the share of replicates giving the pair's call, `alt_call` the call they give most often otherwise and `alt_support` its share. The replicates reuse each sampled monomer's fewest differences to every sequence, worked out once (in full for a group's eight nearest sequences; a further one only when a replicate drew none of those), and walk down that list to the first sequence drawn, so they cost little: on the seven primates (16 threads) the nearest-relative step took 49.7 s with replicates against 47.6 s without (54.6 s in 0.4.0 on the same node: it varies by a few seconds from run to run), on white clover (4 threads) 2.3 s against 1.2 s (1.2 s in 0.4.0), in runs of 25 and 10 minutes. The draws are seeded (`--seed`, with the family's number), so the columns are the same on any thread count; `--replicates 0` leaves them `NA`. Keeping each monomer's nearest relatives from the full data and only weighting monomers by their sequence's draws would be simpler, but it misses that a monomer is private only while a relative of its own type is at home: on the simulations above it gave the 16 wrong calls of one pool support of 0.51 to 0.96 (10 of them under 0.7), against 0.07 to 0.62 (all 16 under 0.7) when the relatives are found again.

On those simulations the 20 wrong calls had a mean support of 0.47 and the 1,380 right ones 0.87; 17 of the 20 had support under 0.7, against 220 of the 1,380, 196 of them takeovers. Takeovers get low support even when right (a mean of 0.15 when two of the receiving group's five chromosomes keep its own type, 0.54 when four of ten do): a remnant monomer is private only while another remnant sequence is drawn, and the remnant's share swings across the 0.2 and 0.5 lines. The four takeovers called `homogenised` had support 0.635 to 0.925. Between the einkorn accessions, the 1,073 `homogenised` calls had a median support of 0.965 and the 142 others 0.675; support under 0.7 marks 74 of the 142 and 224 of the 1,073, under 0.5 47 and 95. Support thus flags much of the noise on degenerate families but does not separate it from sound calls: read a call with support under about 0.7 as one the sequences do not settle, with `alt_call` as the other reading, and do not read a high support as confirming a call (20 of the 142 have 0.95 or more). In the seven primates, the alpha-satellite family's 14 `separate` calls have support 0.935 to 1 and its three `partial` calls with gorilla 0.975 to 0.99 and the two orangutans' `homogenised` call 0.975; lower are the calls whose private shares lie near a line: human–chimpanzee and human–bonobo `partial` (0.58 and 0.52: in 40.5% and 41% of the replicates the lower private share, 0.278 and 0.274 in the data, falls under 0.2 and the call is `takeover`) and chimpanzee–bonobo `homogenised` (0.75, `alt_call` `takeover`). Between the haplotypes of each white clover subgenome the 347 bp satellite is `homogenised` with support 0.995 and 1.000; between the subgenomes its four calls are `separate` or `partial` with support 0.45 to 0.795, the other one being `alt_call` each time: their private shares lie near 0.5.

A replicate that draws only one sequence of a group finds no relatives at home and calls `few`: half the replicates of a group of two sequences, 1 in 9 of three, 1 in 64 of four, so support there is at most about 0.5, 0.9 and 0.98, with `alt_call` `few`. In *A. thaliana* Kew-1 (chromosomes 1–2 against 3–5) all 19 calls have support 0.13 to 0.48 for that reason; read support with the groups' `sequences` (`compare_groups.tsv`).

**Exchange.** Runs of monomers that pair one to one between arrays of two groups, in every analysed family (whatever `--min-unit` and `--max-unit` are), as `--hor-pairs` finds them (each pair differs at no more than `--exchange-div` of the positions, 0.03; at least `--exchange-min` pairs, 10), between groups only: stretches copied between groups too recently to have diverged. `--no-exchange` skips them.

**Traces** (`--traces`). A family with arrays in some groups and none in another may still be in the other below `find`'s thresholds, as single copies or runs of two or three: the library hypothesis holds that related genomes share a library of satellites in very different abundances (Fry & Salser 1977, Cell 12:1069). After the six tables are written, every input with sequences in such a group is read again (so `--traces` needs the sequence files; a second, separate pass) and each group's sequences are searched for the families it has no arrays of: families of `--trace-min-unit` to `--max-unit` bp (20 to 5,000) with `--trace-min-bp` (10,000) bases in arrays over all groups. Families under `--min-unit` are included because short satellites are where the question often arises (the 32 bp subterminal satellite of the African apes, say); each family is set against a null of its own length and make-up, so a short consensus that chance matches often is no more convincing for it. The search covers every rotation of the consensus and both strands. Seeds are exact k-mers shared with the consensus read round the circle (12-mers for consensuses under 64 bp, 14-mers for longer ones; a k-mer that repeats with a period of 6 bp or less is not a seed). A seed whose diagonal matches at 40% or more of up to 32 bases on each side is extended both ways by gapped X-drop alignment along the consensus repeated, a match scoring 1 − t and a mismatch, insertion or deletion −t, t being `--trace-identity` (0.7), so that a stretch scores above 0 when more than t of its columns match; an extension stops ten edits' worth below its best. A **trace** is the best-scoring stretch through a seed when it covers at least 1 − `--match-len-diff` (0.85) of a consensus length at an identity (1 − edits / the longer of its length and the consensus bases it covers) of t or more. Its copies are its consensus bases in consensus lengths, rounded down after adding 0.15. Of overlapping traces of one family in one group the higher-scoring is kept. The **null** is each consensus shuffled with its circular dinucleotide counts kept (a random Euler circuit, as in Altschul & Erickson 1985, Mol Biol Evol 2:526), drawn again (up to 20 times) while it still matches the consensus at t, and seeded with `--seed` and the family's number. It is searched in the same sequences the same way: its traces are what chance and composition give a sequence of that length and make-up. Each trace is also placed against the arrays `find` reported in the group, of any family (overlapping arrays merged). A trace inside another family's array says that a related family is there, in arrays of its own, at a length or identity that the matching kept apart (families under 50 bp match only by identical unit); a trace outside arrays is a copy or short run below `find`'s thresholds. An extension keeps within four consensus lengths or 300 bp of its seed, whichever is more, on each side, so a trace covers at most about eight lengths or 600 bp (a longer run gives several) and reaches at most that far into an array. Inside an array, once a trace lies in it (by its seed or its middle), or four extensions have failed there, the rest of the array is passed over for that consensus and strand, so a related family's array counts once, as one trace, rather than being aligned along its whole length. Outside arrays, a seed of a consensus of 850 bp or more is extended only when an earlier seed of the same consensus and strand lies on about the same diagonal (within 32 bp, or an eighth of the distance between them if more) and between 0.85 lengths less twice 250 bp or a fifth of the length (whichever is more) and 1.25 lengths back; the extension then runs back over the earlier seeds. Interspersed repeats that share a few hundred bases with a long consensus, and so cannot make a trace, are then not aligned at each of their copies. The cost is traces whose outermost seeds lie closer together than that: if exact 14-mers fall at random along a trace (substitutions only), a trace spanning 0.85 lengths at identity 0.7 is missed about one time in seven at 1,000 bp and one in 35 at 2,000 bp, and at identity 0.8 almost never. On white clover (4 threads) the gate cut the search from 215 to 116 seconds, with 4 of the 256 rows of consensuses of 850 bp or more that had traces left without, and 208 of their 13,406 traces (1.6%) gone, mostly of lower identity. On the seven apes, where some arrays run to megabases and many families resemble them or interspersed repeats, the search took 33 to 35 minutes a genome on 16 threads with the limits inside arrays alone, and 18 to 22 minutes a genome with all of them (2 hours 23 minutes for the seven; peak memory 7.6 GB, against 7.5 GB without `--traces`); there the gate cost 4% of the traces of consensuses of 850 to 1,999 bp (37,037 of 980,609; 9 of 425 rows left without) and 3% of those of 2 to 5 kb (5,738 of 216,949; no row left without).

Planted single copies at any rotation and on either strand, and runs of two and three copies, are found and counted (`traces_count_planted_copies_and_short_arrays` in `tests/compare.rs`); in two arrays of a related 211 bp unit carrying the 171 bp one, one trace each is found and placed in that family's arrays. In 20 Mb of random sequence, 14 families of 20 to 171 bp gave 3 traces and their nulls 3, all single copies; at `--trace-identity 0.55`, 7 and 11.

On Kew-1, 17 families were looked for in 17 family-group pairs; 4 had traces, all more than their null (13 seconds on one thread). On white clover, with the two haplotypes of each subgenome as four groups, 549 families were looked for in 1,195 family-group pairs: 574 had traces and 562 more than their null; the search read 1.9 Gb again in 120 seconds on 4 threads, and the run's peak memory was 1.3 GB, as without `--traces`. Of the 136 families with arrays in one subgenome only (71 in S1, 65 in S2), 31 have traces in both haplotypes of the other subgenome (14 and 17), 10 in one and 95 in neither; their nulls gave 0 traces for the S1 families and 8 for the S2 ones. Every trace of these families of 50 bp or more is a single copy: in the 49 rows with traces of the families of 1 to 5 kb (2,943 traces), at a median identity of 0.95 (median over rows; 0.83 to 1.00), as interspersed repeats would be; X765 (4,954 bp) has 463 and 479. Two 34 bp S2 families, X731 and X1354, have 2,094 to 2,244 traces in each S1 haplotype (nulls 0 to 5), runs of up to five copies at a median identity of 0.86 and 0.88, of which 776 to 934 lie in arrays of X110, a 34 bp family in all four groups that differs from them at a few bases: under 50 bp families match only by identical unit, and the traces join them up again.

On the seven apes, one group per species, 2,676 families were looked for in 12,189 family-group pairs: 11,288 had traces and 10,018 more than their null. Short consensuses draw many null traces (8.7 million against 15.1 million real ones for families under 50 bp; 86,000 against 56.6 million for longer ones), so a row is better read against its own null. Taking a row as clear when it has at least twice its null's traces plus three, one of them closer to the consensus than any of the null's, 1,520 of the 2,676 families have clear traces in some ape without arrays of them (670 of 1,210 under 50 bp, 850 of 1,466 longer), and 1,078 in every such ape; in 2,896 rows (919 families) the traces include runs of two copies or more where the null has none. The 32 bp subterminal satellite of the African apes (X2, `AAACATGGAAATATCTACACCGCTATCTGTAT`; 132, 134 and 261 Mb in arrays in chimpanzee, bonobo and gorilla) has 10, 12, 14 and 8 traces in human, the Bornean and Sumatran orangutans and siamang (581, 423, 486 and 255 bp, in 7 to 10 sequences, none near an end), against 3, 1, 1 and 1 traces of its null. The best in each is at identity 0.89 and the null's best at 0.83 to 0.84; 3 to 6 traces per genome are closer than any of the null's. Most are single copies. The longest, 8 copies, lies in human chr1 in a 593 bp array of a related 34 bp repeat; one or two per genome lie in arrays of other short satellites that share `AAACATG` with it; and one, a 44 bp stretch on chrX at identity 0.85, is the same but for one base in human, both orangutans and siamang. These genomes hold a few hundred bases of X2-like sequence, about a millionth of what the African apes carry.

The six tables follow the text format of `find`'s (above): the [provenance line](#provenance-line) first (left out with `--no-provenance` or `MM_NO_PROVENANCE=1`), then one header line starting with `#`. stderr is the same run log as `find`'s (`-q`, `-v`, `-vv`, `--log FILE`): a line per input once it is found, then a summary of families, calls and time per stage. With `--traces` a seventh table, `compare_traces.tsv`, follows in the same format, and the log adds a line for the families looked for, one per input read again, and a summary (rows with traces, rows with more than their null, bases searched, seeds extended, alignment cells and the longest piece's time: a sequence is searched in pieces of about 1 Mb on all threads, each ending outside arrays).

### PREFIX.compare_families.tsv

One row per family across inputs, largest first (bases in groups):

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2 | `cons_len` | length of the founder's consensus |
| 3 | `groups` | groups with arrays of the family |
| 4–6 | `arrays`, `copies`, `bp` | over all groups; copies in lengths of the founder's consensus (a copy of a member at `multiple` k counts k, k copies at 1/k count one, rounded per member and group) |
| 7 | `inputs` | inputs with arrays of the family |
| 8 | `analysed` | `yes` or `no` (above) |
| 9 | `consensus` | the founder's consensus, canonical (least rotation over both strands, as in `families.tsv`) |
| 10… | `G.arrays`, `G.copies`, `G.bp` | for each group G in order of first appearance; 0 where the group has none |

### PREFIX.compare_members.tsv

One row per input family that has arrays in a group:

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2 | `input` | the input's name |
| 3 | `input_family` | its number in that input's own run, `F…`, as `mmsat find` with the same settings numbers it |
| 4 | `strand` | `+` when its consensus matches the founder's as given, `-` its reverse complement |
| 5 | `identity` | to the founder's consensus (1 for the founder); at a multiple k, its consensus against the founder's repeated k times; at 1/k, its consensus repeated k times against the founder's (fractions join by their arrays, so this can be under `--match-identity`) |
| 6 | `cons_len` | its consensus length |
| 7 | `multiple` | its consensus against the founder's: `1`, `k` for a unit of k monomers (`12`), or `1/k` (`1/2`) |

### PREFIX.compare_groups.tsv

One row per analysed family and group that has it:

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2 | `group` | group name |
| 3 | `arrays` | arrays |
| 4 | `sequences` | sequences with them |
| 5 | `monomers` | monomers on the shared consensus |
| 6 | `eligible` | of which with known bases at 90% of positions or more |
| 7 | `bp` | bases in the arrays |
| 8 | `diversity` | π between sequences (above); `NA` with one sequence |
| 9 | `array_diversity` | the same within sequences |
| 10 | `family_identity` | length-weighted mean copy identity to the shared consensus |
| 11 | `cons_identity` | positions where the group's consensus has the shared consensus's symbol, over those it knows |
| 12 | `consensus` | the group's consensus: the most common symbol at each position of the shared consensus, deletions left out, `N` where no monomer has a base |

### PREFIX.compare_pairs.tsv

One row per analysed family and pair of groups that both have it. Columns ending in 1 are for `group1`, in 2 for `group2`; `NA` where there was nothing to measure.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2 | `cons_len` | shared consensus length |
| 3–4 | `group1`, `group2` | in order of first appearance |
| 5–6 | `monomers1`, `monomers2` | eligible monomers |
| 7 | `sites` | positions with pairs on different sequences in both groups |
| 8–9 | `diversity1`, `diversity2` | π over those positions |
| 10 | `dxy` | d_xy |
| 11 | `net_divergence` | d_xy − mean(π) |
| 12 | `fst` | Hudson's F_ST |
| 13 | `cons_identity` | positions where the two groups' consensuses agree, over those both know |
| 14–15 | `sampled1`, `sampled2` | monomers whose nearest relatives were looked for |
| 16–17 | `nn_within1`, `nn_within2` | median differences per consensus position (at positions known in both) to the nearest monomer of the same group on another sequence |
| 18–19 | `nn_between1`, `nn_between2` | median differences per consensus position (at positions known in both) to the nearest monomer of the other group |
| 20–21 | `mixing1`, `mixing2` | above |
| 22–23 | `private1`, `private2` | share of sampled monomers private to their group |
| 24 | `call` | `homogenised`, `separate`, `takeover`, `partial` or `few` |
| 25 | `donor` | for `takeover`, the group whose type is in both; else `-` |
| 26 | `runs` | runs of paired monomers between the groups (exchange) |
| 27 | `run_monomers` | monomer pairs in them |
| 28 | `longest` | pairs in the longest |
| 29 | `run_divergence` | differences per position over all the pairs |
| 30 | `support` | share of the bootstrap replicates (above) giving `call`; `NA` with `--replicates 0` |
| 31 | `alt_call` | the call the replicates gave most often other than `call` (ties to the first of `homogenised`, `separate`, `takeover`, `partial`, `few`); `-` when there is none or with `--replicates 0` |
| 32 | `alt_support` | share of the replicates giving `alt_call` (0 when there is none); `NA` with `--replicates 0` |

### PREFIX.compare_arrays.tsv

One row per array of an analysed family, by family, group, input, sequence and start:

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2 | `array` | `C…`, numbered over the whole table |
| 3–4 | `group`, `input` | |
| 5–7 | `seq`, `start`, `end` | 0-based, half-open |
| 8 | `strand` | relative to the shared consensus |
| 9 | `copies` | copies, of the array's own unit |
| 10 | `identity` | length-weighted mean copy identity to the array's own consensus |
| 11 | `family_identity` | the same to the shared consensus (repeated k times at a multiple k; at 1/k, of the copies joined k at a time) |
| 12 | `family_identity_median` | median over interior copies, to the shared consensus |
| 13 | `cons_identity` | identity of the array's consensus to the shared one (circular) |
| 14 | `detector` | `satellite`, `short` or `diverged` |
| 15 | `multiple` | its input family's `multiple` (`compare_members.tsv`) |

### PREFIX.compare_exchange.tsv

One row per pair of arrays, of two groups, with runs between them:

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2–6 | `array1`, `group1`, `seq1`, `start1`, `end1` | the array of the earlier group (`C…` as in `compare_arrays.tsv`) |
| 7–11 | `array2` … `end2` | the other |
| 12 | `runs` | runs |
| 13 | `inverted` | of which inverted (opposite strands) |
| 14 | `monomers` | monomer pairs in them |
| 15 | `longest` | pairs in the longest |
| 16 | `longest_divergence` | differences per position in the longest (the fewest among runs as long) |
| 17 | `mismatches` | differences summed over all pairs |
| 18 | `divergence` | mismatches / (monomers × consensus length) |

Arrays whose copies differ from each other by less than `--exchange-div` give runs at many offsets, not only the copied one: `longest` and `longest_divergence` single out the copy.

### PREFIX.compare_traces.tsv

With `--traces` only ([above](#mmsat-compare)). One row per family looked for and group with no arrays of it, by family then group:

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2 | `cons_len` | length of the founder's consensus, the one looked for |
| 3 | `group` | a group with no arrays of the family |
| 4 | `traces` | traces found |
| 5 | `copies` | copies in them, in consensus lengths |
| 6 | `bp` | bases they cover |
| 7 | `sequences` | sequences with traces |
| 8 | `best_identity` | highest identity of a trace (`NA` with none) |
| 9 | `median_identity` | median identity (the upper middle; `NA` with none) |
| 10 | `longest` | copies in the longest trace (a trace covers at most about eight consensus lengths or 600 bp, so a longer run counts as several) |
| 11 | `terminal` | traces whose middle lies within 5% of its sequence's length of either end (a tenth of the traces if they fall anywhere) |
| 12 | `in_arrays` | traces whose middle lies inside an array `find` reported in the group, of any family (one per array, above) |
| 13 | `array_family` | the family across inputs of the arrays holding most of those traces (`X…`; `-` for none) |
| 14–17 | `null_traces`, `null_copies`, `null_best_identity`, `null_longest` | the same for the null, the consensus shuffled |
| 18 | `above_null` | traces of higher identity than every null trace (all of them when the null has none) |

Read `traces` against `null_traces`, and the traces outside arrays (`traces` − `in_arrays`) apart from those inside: a trace inside another family's array stands for that array (its copies, bases and identity are those of a window of it), and says a related family is there in arrays of its own; traces outside arrays are what is left of the family itself.

### JSON summary (`mmsat compare --json`)

One object on one line on stdout: `mmsat` (version), `command` (`"compare"`), `inputs` (per input: `name`, `path`, `sequences`, `bp`, `grouped_bp` in a group, `arrays` on sequences in a group, `families` of its own run, `seconds` for its `find`), `groups` (names), `outputs` (the six tables' paths), `families` (rows of `compare_families.tsv`), `shared` (families in two groups or more), `analysed`, `pairs` (rows of `compare_pairs.tsv`), `calls` (pairs per call), `exchange` (rows of `compare_exchange.tsv`), `stage_seconds` (`find`, summed over inputs; `match`; `project`, the copies aligned to the shared consensuses; `stats`; `nearest`; `exchange`), `threads` and `seconds`. With `--traces` only: `outputs.traces`; `traces`, an object of `families` looked for, `rows` of `compare_traces.tsv`, `with_traces` (rows with a trace), `more_than_null` (rows with more traces than their null) and `bp` searched; and `stage_seconds.traces` (reading again and searching).
