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
#mm {"tool":"mmsat","version":"0.5.0","git":"a1b2c3d4e5f6","cmd":["find","chm13.fa.gz","-o","chm13","-j","16"],"inputs":[{"path":"chm13.fa.gz","size":935099249,"fp":"xxh3:9f3c…"}]}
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
  "mmsat": "0.5.0",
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

With `--trf`, `outputs` gains `trf` (the `.dat` file), and with `--rm-out`, `rm_out`. With `--mask-min`, `outputs` gains `mask` and, after `families` (and the analyses' keys), `mask_bp` gives the bases in `mask.bed`. With `--save-run FILE`, `outputs` gains `saved_run` ([saved runs](#saved-runs---save-run---save-runs)). The analyses add keys only when they run, so without them the line is exactly as above: `outputs` gains `divergence`, `templates`, `hor_pairs`, `hor_summary` and `superfamilies` (the tables' paths), and after `families` come `named_families` (rows of `templates.tsv`, with `--templates`), `hor_pair_runs` (rows of `hor_pairs.tsv`, with `--hor-pairs`), and `superfamilies` and `families_joined` (superfamilies of two families or more, and the families that joined a founder, with `--superfamilies`).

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

Each input goes through `mmsat find` in turn, with the same detectors and the same settings (`--min-len`, `--min-copies`, `--max-period`, `--min-identity`, `--satellites-only`). Only what the comparison needs is kept between inputs: every family's consensus and counts, and the copies and bases of arrays whose consensus is within reach of the analysed lengths. That is what a [saved run](#saved-runs---save-run---save-runs) holds, so an input may also be a saved run, and `find` need run only once per genome.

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

Calls are steady for families of tight copies and less so for loose ones. Between two accessions of einkorn (*Triticum monococcum* TA299 and TA10622), where shared families were expected to read as one pool, 118 of the 119 calls on families whose two groups' mean `diversity` is under 0.15 were `homogenised`, and 238 of the 240 under 0.2. Of the 142 calls that were not, 140 were on families of diversity 0.2 or more, and 130 on families whose copies are far from the shared consensus (`family_identity` under 0.8 in `compare_groups.tsv`): degenerate copies, whose nearest relatives at home and away are both distant. The differences on those families are not scattered among the fourteen chromosomes at random: 98 of the 142 have p_fst < 0.05 in the permutation tests (below), so they are shared across each accession's chromosomes. They come from running each accession as its own input, not from the lineages or the assemblies: with all fourteen chromosomes in one input and `--groups`, 1,589 of the 1,616 calls are `homogenised` (the others 25 takeovers and 2 `partial`) and 8 have p_fst < 0.05 ([below](#within-sets-of-homologues)). Satellites with higher-order repeats are an exception: human alpha-satellite monomers on different chromosomes differ at 27% of positions on average (diversity 0.274), but a monomer's nearest relative on another chromosome is much closer (`nn_within` 0 to 0.08 in CHM13 and six T2T apes), and the calls follow the species tree ([benchmarks.md](benchmarks.md#comparing-genomes)). In *A. thaliana* Kew-1 (chromosomes 1–2 against 3–5), four families of 50 to 75 bp with 280 to 450 monomers each have diversity 0.31 to 0.39 in both groups: their statistics measure the scatter of the copies.

**Support.** The independent units of a comparison are the sequences, not the monomers: the copies of one array are near-clones. So each pair's call is made again on `--replicates` bootstrap replicates (200), each of which draws every group's sequences again, as many as the group has, with replacement. A replicate finds each sampled monomer's nearest relatives again among the sequences it drew: at home on the nearest other sequence drawn, in the other group on the nearest sequence drawn. A sequence drawn twice is one sequence (its copy is not *another* sequence, which would give each of its monomers a relative at 0 differences) and its sampled monomers count twice; the monomers of a sequence not drawn are left out, of the private shares and of the eligible monomers that decide `few`. `support` is the share of replicates giving the pair's call, `alt_call` the call they give most often otherwise and `alt_support` its share. The replicates reuse each sampled monomer's fewest differences to every sequence, worked out once (in full for a group's eight nearest sequences; a further one only when a replicate drew none of those), and walk down that list to the first sequence drawn, so they cost little: on the seven primates (16 threads) the nearest-relative step took 49.7 s with replicates against 47.6 s without (54.6 s in 0.4.0 on the same node: it varies by a few seconds from run to run), on white clover (4 threads) 2.3 s against 1.2 s (1.2 s in 0.4.0), in runs of 25 and 10 minutes. The draws are seeded (`--seed`, with the family's number), so the columns are the same on any thread count; `--replicates 0` leaves them `NA`. Keeping each monomer's nearest relatives from the full data and only weighting monomers by their sequence's draws would be simpler, but it misses that a monomer is private only while a relative of its own type is at home: on the simulations above it gave the 16 wrong calls of one pool support of 0.51 to 0.96 (10 of them under 0.7), against 0.07 to 0.62 (all 16 under 0.7) when the relatives are found again.

On those simulations the 20 wrong calls had a mean support of 0.47 and the 1,380 right ones 0.87; 17 of the 20 had support under 0.7, against 220 of the 1,380, 196 of them takeovers. Takeovers get low support even when right (a mean of 0.15 when two of the receiving group's five chromosomes keep its own type, 0.54 when four of ten do): a remnant monomer is private only while another remnant sequence is drawn, and the remnant's share swings across the 0.2 and 0.5 lines. The four takeovers called `homogenised` had support 0.635 to 0.925. Between the einkorn accessions, the 1,073 `homogenised` calls had a median support of 0.965 and the 142 others 0.675; support under 0.7 marks 74 of the 142 and 224 of the 1,073, under 0.5 47 and 95. Support thus flags many of the 142 but does not separate them from the rest: read a call with support under about 0.7 as one the sequences do not settle, with `alt_call` as the other reading, and do not read a high support as confirming a call (20 of the 142 have 0.95 or more). In the seven primates, the alpha-satellite family's 14 `separate` calls have support 0.935 to 1 and its three `partial` calls with gorilla 0.975 to 0.99 and the two orangutans' `homogenised` call 0.975; lower are the calls whose private shares lie near a line: human–chimpanzee and human–bonobo `partial` (0.58 and 0.52: in 40.5% and 41% of the replicates the lower private share, 0.278 and 0.274 in the data, falls under 0.2 and the call is `takeover`) and chimpanzee–bonobo `homogenised` (0.75, `alt_call` `takeover`). Between the haplotypes of each white clover subgenome the 347 bp satellite is `homogenised` with support 0.995 and 1.000; between the subgenomes its four calls are `separate` or `partial` with support 0.45 to 0.795, the other one being `alt_call` each time: their private shares lie near 0.5.

A replicate that draws only one sequence of a group finds no relatives at home and calls `few`: half the replicates of a group of two sequences, 1 in 9 of three, 1 in 64 of four, so support there is at most about 0.5, 0.9 and 0.98, with `alt_call` `few`. In *A. thaliana* Kew-1 (chromosomes 1–2 against 3–5) all 19 calls have support 0.13 to 0.48 for that reason; read support with the groups' `sequences` (`compare_groups.tsv`).

**Permutation tests.** Support says how stable a call is when the sequences are drawn again, not whether the two groups differ more than two sets of chromosomes taken from one pool would; `compare_tests.tsv` asks that. Each pair's sequences are dealt out again between its two groups, as many to each as the group has, every sequence keeping all its monomers, and two statistics are worked out again for each relabelling: `fst`, from the sequences' symbol counts summed per new group exactly as for the data, and the mean of the two private shares, every sampled monomer's nearest relatives found again among the other sequences of its new group and the sequences of the other (from the replicates' list of its fewest differences to every sequence; a new group's monomers come from both old groups, sampled at different rates, so each counts its old group's eligible monomers over those sampled, which changes nothing for the data's own labels). The null hypothesis is that the pair's sequences are exchangeable: one pool of chromosomes split at random into groups of these sizes. A sequence moves with all its arrays, so the test is exact under that hypothesis however alike the copies within a sequence are. Both tests are one-sided (groups apart give large values), and p is the share of the relabellings, the data's own among them, whose statistic is at least the data's. F_ST asks how much of the variation lies between the groups, the mean private share (the analogue of Hudson's nearest-neighbour statistic S_nn, 2000) whether monomers find their nearest relatives at home; they see different departures, and a takeover makes only the receiving group's monomers private, so `p_private1` and `p_private2` test each group's share alone. When the sequences can be dealt out in no more than `--permutations` ways (999), C(n₁ + n₂, n₁), every way is worked out, and the smallest p is 1/C, or 2/C for groups of one size, where a relabelling and its swap give the same F_ST and mean: in Kew-1 (chromosomes 1–2 against 3–5) 10 relabellings and 0.1, or 6 and 0.333 for a family on two chromosomes of each group, so no pair there can reach 0.05. Otherwise `--permutations` relabellings are drawn (seeded by `--seed` and the family's number, so the same on any thread count) and p = (1 + k) / (1 + 999) when k of them are at least the data's (Phipson & Smyth 2010, Stat Appl Genet Mol Biol 9:39), so the smallest p is 0.001; `min_p` gives each row's. A relabelling where a statistic cannot be worked out (a group without two sequences, or without a sampled monomer that has relatives at home and away) is left out of both counts. The private test is `NA` for pairs called `few`, the F_ST test where `fst` is `NA`, and both with `--permutations 0`.

On the simulations above, run again with 200 replicates of each setting (`permutation_tests_over_replicates` in `tests/compare.rs`), the tests hold their level and find groups apart. With both groups drawn from one pool (of one type or of two), 54 of 1,600 F_ST tests and 43 of 1,600 private tests had p < 0.05. At 4 chromosomes per group there are 70 relabellings and the attainable level under 0.05 is 2/70 = 0.029: 20 and 21 of 800 tests were under 0.05 (2.5% and 2.6%); at 8, 34 and 22 of 800 (4.3% and 2.8%), and 7 and 5 under 0.01. With the groups apart, all 800 replicates had p < 0.05 in both tests, and at 8 chromosomes all 400 had p = 0.001. Takeovers are where the tests are weak, and must be: the only evidence independent across chromosomes is which of them carry the remnant type. With 8 and 10 chromosomes, 4 of the 10 keeping the receiving group's type, a random relabelling puts all four remnants in the smaller group, which gives a larger F_ST, 1,001 times in 43,758 (0.023): p_fst was 0.020 or more in all 400 replicates and under 0.05 in 186. The receiving group's own private share does better (`p_private2` under 0.05 in 177 of 400, down to 0.001), the donor's under 0.05 in 8. With 4 and 5 chromosomes (2 remnants) 3 F_ST tests and 5 private tests of 400 were under 0.05. A small p does not make a call right: of the 123 calls other than `homogenised` on one pool, 23 had p_fst < 0.05 and 20 p_private_mean < 0.05 (31 either), since a random split that happens to give one group most of a type looks like groups apart to both.

Where both groups hold the same chromosomes (two accessions, two haplotypes), the null hypothesis is conservative for differences that follow the chromosomes: the data's split keeps each chromosome's two homologues apart, which random relabellings do not, so arrays more like their homologue than the other chromosomes give the data a small F_ST and small private shares. A small p there means the groups differ in a way shared across their chromosomes. `--homologues` asks that directly ([below](#within-sets-of-homologues)). Between white clover's subgenomes the 347 bp satellite's four pairs have p_fst and p_private_mean of 0.001 to 0.002 (6 to 8 chromosomes a group, smallest p 0.001), and its two haplotype pairs 0.71 and 0.86 (S1) and 0.896 and 1 (S2). Over all families, of the calls other than `few`, 328 of 1,037 subgenome pairs have p_fst < 0.05 and 387 p_private_mean < 0.05 (9 of the 10 `separate` calls both), against 50 and 37 of 540 haplotype pairs. In the seven primates, the alpha-satellite family's 14 `separate` calls all have p = 0.001 in both tests (24 to 26 chromosomes a group), as do its three `partial` calls with gorilla; human–chimpanzee and human–bonobo `partial` have p_fst 0.018 and 0.12 and p_private_mean 0.003 and 0.018, chimpanzee–bonobo `homogenised` 0.884 and 1, and the two orangutans 0.973 and 1. Between the einkorn accessions, 98 of the 142 calls that were not `homogenised` have p_fst < 0.05 (81 under 0.01, 34 at 0.001; 96 of the 140 on families of diversity 0.2 or more) and 68 have p_private_mean < 0.05 (57 under 0.01, 24 at 0.001), against 96 and 12 of the 1,073 `homogenised` calls (767 of the 1,215 pairs are 7 chromosomes against 7, and 895 drew 999 relabellings). So what crosses the private margin on those degenerate families is shared by the chromosomes of one accession, not scattered among the fourteen at random. The tests cannot say why; it is neither the lineages nor the assemblies but the two inputs ([below](#within-sets-of-homologues)).

<a id="within-sets-of-homologues"></a>**Within sets of homologues (`--homologues`).** `--homologues TSV` names sets of homologous sequences, one per line as `sequence<TAB>set`, or `input<TAB>sequence<TAB>set` for one input's sequence (chromosome 1 of each accession or haplotype in set `1`, say), and the permutation tests are made again dealing sequences out only within each set. A set's sequences in the pair's two groups are dealt out again between them, as many to each group as it has there; sequences in no set, or in a set with sequences in one of the two groups only, stay where they are. For two accessions or haplotypes with one pair of homologues per set, that is the 2ᵏ ways of keeping or swapping each of the k pairs. The null hypothesis is that within each set the sequences are exchangeable, so differences that follow the chromosomes (arrays more like their homologue's than other chromosomes') are part of the null rather than evidence against it, and a small p says that the groups differ in the same way on all or most of their chromosomes. The test does not say why: a difference between two lineages, between two assemblies, or between the two inputs' runs of `find` all look alike to it. Every relabelling, the product over sets of C(m, m₁) for a set of m sequences with m₁ in `group1`, is worked out when there are no more than `--permutations`; otherwise that many are drawn (seeded by `--seed`, the family and the pair, so the same on any thread count) and p = (1 + k) / (1 + `--permutations`) as above. The smallest p is 1/R for R relabellings, or 2/R when every set has as many sequences in each group and none stays where it is, since a relabelling and its swap then give the same F_ST and mean private share: 2/128 = 1/64 for seven pairs of homologues, 1/128 for eight, 1/16 for five, so a family on five pairs or fewer cannot reach 0.05. The ten `hom_*` columns of `compare_tests.tsv` give the sets, the fixed sequences, the relabellings, the smallest p and the four p values; the other columns and tables are unchanged.

On the simulations above (200 replicates a setting, 8 chromosomes a group, smallest p 1/128), groups drawn from one pool gave hom_p_fst < 0.05 in 21 of 800 tests and hom_p_private_mean < 0.05 in 13; groups whose chromosome c both descend from one founder, so that homologues are alike and chromosomes differ, gave 25 of 400 and 0 (the free tests 0 of 400, being conservative there); groups apart, 400 of 400. At 4 chromosomes a group the smallest p is 2/16 and no test can reach 0.05. Takeovers gave 0 of 400 F_ST tests and 5 of 400 private tests under 0.05 at 8 chromosomes: most pairs of homologues are then of the donor's type, so swapping them changes little, and swapping a remnant with its homologue only moves the remnant type to the other group.

Between the einkorn accessions, 1,040 of the 1,215 called pairs have enough pairs of homologues to reach p < 0.05; 325 of them have hom_p_fst < 0.05 (105 of the 135 calls not `homogenised`, most at the smallest p, 1/64) and 260 hom_p_private_mean < 0.05. Between white clover's haplotypes (S1_h1 against S1_h2, S2_h1 against S2_h2, eight pairs of homologues each) 72 of 416 have hom_p_fst < 0.05, where 50 of 540 had p_fst < 0.05; of the 150 families that can reach 0.05 in both subgenomes, 17 have hom_p_fst < 0.05 in both, against 5.9 expected if the two were independent, though the subgenomes share no chromosomes. With a smallest p of 1/64, Benjamini–Hochberg at 5% over 1,215 rows passes a row only if 380 of them or more have p = 1/64; 227 do, so no row passes. The rows share chromosomes and relabellings, so they are not independent either; to ask whether the count of small p values exceeds chance, the same runs were made again with the groups' labels swapped within pairs of homologues, every one of the 63 other labellings for einkorn and 39 drawn at random for clover. They gave 17 to 138 einkorn pairs with hom_p_fst < 0.05 (median 32) and 7 to 42 clover pairs (median 19), fewer the more pairs were swapped (einkorn: median 117 with one pair swapped, 39 with two, 29 with three), so the data's labelling has the most of all labellings, p = 1/64 for einkorn and 1/40 for clover (and likewise for p_fst and the private shares).

What the data's labelling has that the others lack is the inputs: each accession, and each clover haplotype, was its own input, run through `find` on its own. Run again with inputs that cut across the groups (TA299's chromosomes 1–4 and TA10622's 5–7 in one input, the rest in the other, so that each input holds one of every pair of homologues; and likewise for clover's haplotypes), the differences follow the inputs. Grouped by accession, 23 of 1,102 einkorn pairs have hom_p_fst < 0.05, 66 of 1,534 calls are not `homogenised` and 13 have p_fst < 0.05; grouped by input, 319 of 1,056, 152 of 1,224 and 199, as many as between the accessions as inputs. Clover grouped by haplotype gives 16 of 418 and 5 of 636 with p_fst < 0.05, grouped by input 62 of 406 and 53 of 534. With all of a dataset's chromosomes in one input and `--groups`, 55 of 1,396 einkorn pairs (27 of 1,616 calls not `homogenised`, 8 with p_fst < 0.05) and 19 of 500 clover haplotype pairs (6 of 650 with p_fst < 0.05) have hom_p_fst < 0.05, under 5%. The arrays are the same either way (554,074 of the 560,139 einkorn arrays in analysed families have the same ends and copies with the inputs mixed); what changes is how `find` sorts each input's arrays of a family of degenerate copies into families, which are then matched across inputs whole. In clover the 105 bp family X105 had 25 arrays on hap1's chromosomes and 586 on hap2's; with the inputs mixed those arrays fall in two families with 798 and 857 arrays on hap1's and hap2's chromosomes and 396 and 351, which also take in arrays of the first run's X43 and X111. Every chromosome of an input shares how its families were cut, so the groups differ the same way on every chromosome, and a family's amount can differ twofold or more between groups (10.4% of clover's haplotype pairs as inputs, 4.1% with the inputs mixed). Groups to be compared closely, such as two accessions of a species or two haplotypes, belong in one input with `--groups`.

The rows are not independent tests. The pairs of one family share groups (the alpha-satellite family's 21 pairs reuse seven), and the families of a run share chromosomes, so one unusual chromosome can move many rows. To read a run's rows together, control the false discovery rate, and raise `--permutations` to do it: with 999 the smallest p is 0.001, and Benjamini–Hochberg at 5% over einkorn's 1,215 called pairs passes 137 F_ST tests but no private test, though 24 have p = 0.001, since 0.001 is above 0.05 × 24 / 1,215. Bonferroni over 1,215 tests at 0.05 needs p ≤ 4.1 × 10⁻⁵, so 24,299 permutations or more. Their cost grows with `--permutations` (each relabelling sums the counts of the smaller group's sequences at the positions where the pair has more than one symbol, and walks every sampled monomer's list of sequences again): on white clover (4 threads) the tests took 11.0 s, against 2.9 s for the nearest relatives, in a run of 13 minutes; between the einkorn accessions (8 threads) 9.0 s against 3.8 s, in 19 minutes; on the seven primates (16 threads) 57.8 s against 48.8 s, in 22 minutes.

**Site classes.** After the stages that Strachan, Webb & Dover (1985, EMBO J 4:1701) traced a variant through as it spreads among the arrays of a lineage, in some chromosomes and then in all, each position of the shared consensus with a symbol in both groups is put in one class. A group's frequency of each symbol (A, C, G, T, deletion) is the mean, over its sequences with a symbol there, of the share of their monomers with it: sequences are weighed alike, as the independent units, so one large array does not decide a group's frequencies. A symbol is present in a group at a frequency of `--site-freq` (0.1) or more; it can be set above 0 and up to 0.2, where every group has a symbol present at every position, since five frequencies summing to 1 cannot all be under 0.2. With present sets S₁ and S₂, the position is `fixed` when they share no symbol (a diagnostic difference, listed in `diagnostic`), `shared` when they share two or more (a polymorphism in both), and `monomorphic` when both are the same single symbol. When one group has a single symbol and the other has it and another, the position is `partly_fixed` in the second group if the first's symbol is under half its frequency there (a variant has spread to most of it) and `private_poly` if not (a variant in part of it); `private_poly_both` when they share one symbol and each has another. The classes count positions, which are not independent either (copies descend as whole monomers): they describe a pair and do not test it. In the simulations, groups apart had a mean of 16.5 to 19.3 fixed positions per setting (none 0), one pool 0 (0.2 at 4 chromosomes a group) and takeovers 0. In the seven primates the alpha-satellite family's six pairs with siamang have 8 to 10 fixed positions and its 15 pairs of great apes none, though in the pairs of human, chimpanzee or bonobo with an orangutan 68 to 75% of the first group's monomers and 80 to 84% of the orangutan's are private: the great apes' alpha-satellite types differ in combinations of variants they share, not at fixed sites. White clover's 347 bp satellite has 0 or 1 fixed positions between subgenomes, against 5 to 61 `private_poly` positions in a group.

**Exchange.** Runs of monomers that pair one to one between arrays of two groups, in every analysed family (whatever `--min-unit` and `--max-unit` are), as `--hor-pairs` finds them (each pair differs at no more than `--exchange-div` of the positions, 0.03; at least `--exchange-min` pairs, 10), between groups only: stretches copied between groups too recently to have diverged. `--no-exchange` skips them.

**Where the nearest relatives are.** `compare_pairs.tsv` reads two groups at a time and pools each group's sequences. Two more tables say where each sampled monomer's nearest relative is, from the fewest differences found above (to each group, on another sequence, at positions known in both). [`compare_assign.tsv`](#prefixcompare_assigntsv) takes all groups at once: a monomer's nearest relative is in the group at the fewest differences (a tie splits the monomer equally among the groups), and `share` is the share of group X's sampled monomers whose nearest relative is in group Y, Y = X being at home on another sequence. `expected` is that share if all groups' monomers were one pool: Y's eligible monomers over all the family's eligible monomers but those of the monomer's own sequence, averaged over X's monomers (as for `mixing`). A group's shares, and its expected shares, sum to 1. With an outgroup the table says which lineage changed, where the pairs table sees only that two groups differ. On the simulations of `tests/compare.rs`: two groups of six chromosomes drawn from one pool put 0.475 of their monomers' nearest relatives at home against 0.455 expected (three seeds); two groups apart, 1.000 at home against 0.43. After a complete takeover, B (four chromosomes of A's type) is one pool with A and has nothing of its own type left: 0.50 of its monomers have their nearest relative in A and none in O, B's progenitor (four chromosomes of B's old type), against 0.36 expected for each, while O's are all at home. After a partial one (B keeps two of five chromosomes of its old type), B's go 0.485 to A, 0.383 home and 0.132 to O (0.333 expected each), and none of A's to O or of O's to A: A is the donor.

[`compare_sequences.tsv`](#prefixcompare_sequencestsv) takes the same down to sequences: for each sequence with sampled monomers and each group with relatives of them, the sequences of that group holding its monomers' nearest relatives there (a monomer whose nearest relative is on several sequences at the same distance counts a share to each), the three with the largest shares first, each with the median distance to it. A chromosome whose home rows name one other chromosome shares its satellite with it, as human chromosomes 13 and 21 share an alpha-satellite HOR; one whose nearest relatives in another species are on its orthologue has kept its satellite since they split. The shares rest on the sequence's sampled monomers (`sampled`): `--sample` monomers are spread over a group's sequences by their eligible monomers, so a small array gets few, and raising `--sample` gives more at the cost of the nearest-relative step. Nearest sequences are found as the replicates find them: in full for each monomer's nearest sequences of each group, where the sequences at the fewest differences always are; with `--replicates 0`, in one pass over each group's sequences. Both give the same rows.

In the seven primates' alpha satellite (the 168 bp family, 500 monomers sampled from each species), 0.994 of siamang's monomers have their nearest relative on another siamang chromosome (0.353 expected), at a median of no differences, and siamang is as far from each great ape (a median over its sequences of 0.179 differences per position to its nearest relatives in human and 0.185 in each of the others), as an outgroup to them all should be. Gorilla's monomers are 0.874 at home (0.113 expected) and human's 0.477 (0.080). Chimpanzee and bonobo, and the two orangutans, go to each other more than to their own species: 0.617 of chimpanzee's monomers to bonobo (0.061 expected) and 0.282 at home (0.066), 0.829 of bonobo's to chimpanzee, 0.788 of Bornean's to Sumatran (0.171) and 0.765 the other way. `compare_sequences.tsv` says why: their nearest relatives are on the orthologous chromosome (named by its human orthologue in the assemblies' sequence names) for 18 of 25 chimpanzee chromosomes in bonobo (chromosomes with 5 sampled monomers or more), 16 of 17 bonobo chromosomes in chimpanzee, and 18 of 24 and 18 of 23 between the orangutans: each centromere keeps its own array, shared by descent with the other species' orthologue. From human it is 9 of 23 chromosomes in chimpanzee and 5 of 23 in gorilla. Within human the home neighbours are the chromosomes known to share HORs: chromosome 13's nearest relatives are on 21 (0.94 of them) and 21's on 13 (0.83, of 6 sampled monomers), 14's on 22 (0.76) and 22's on 14 (0.89), 1's on 19 (0.70), 5's on 19 (0.74) and 19's on 1 and 5 (0.69 and 0.28); 2's are on 20, 18's on 20 and 20's on 18, HORs that CHM13's CenSat annotation also labels with each other's classes. For 21 of 24 human chromosomes the sequence with the largest share at home has a live HOR of the same suprachromosomal family (CenSat), the exceptions being 6, 17 and Y (2 sampled monomers). In white clover (four groups, subgenome by haplotype), the largest family, a 347 bp satellite of 23.3 Mb, has 0.996, 0.932, 0.986 and 1.000 of each group's nearest relatives in its own subgenome, nearly all on the other haplotype (0.934 of S1 hap1's on S1 hap2, 0.062 on another S1 hap1 chromosome); over the 207 families with 20 eligible monomers or more in each of the four groups, the median share in the own subgenome is 0.667 against 0.468 expected, and 716 of the 828 groups have half or more.

**Trees.** `--trees` adds `PREFIX.compare_trees.nwk`: for each analysed family with three or more sequences, a neighbour-joining tree of its sequences (Saitou & Nei 1987, Mol Biol Evol 4:406), one line per family. The distance between two sequences is d_xy between their monomers, from symbol counts at each position (all monomers, unknown positions left out; mean differences per position between a monomer of each, over positions where both have one), so it costs S² × consensus length for S sequences and no comparison of monomers. d_xy holds each sequence's own diversity, which goes to its leaf's branch; negative branch lengths are written as 0. A family of more than 1,000 sequences keeps the 1,000 with the most monomers. Leaves are `'INPUT:SEQ'` (quoted, since they hold a colon), the root is named after the family, and there is no provenance line, which Newick has no room for. `nwk -u PREFIX.compare_trees.nwk` draws every tree in the terminal, `rg 'X12;$'` picks one. In the primates' alpha-satellite tree (175 sequences), 20 of the 24 pairs of sister leaves from two species are orthologous chromosomes (8 of 9 chimpanzee–bonobo pairs, 11 of 12 Bornean–Sumatran), and human 1 and 19, 14 and 22, 4 and 9, and 2 and 18 are sister leaves, but 13 and 21 are not. The 19,705 trees of the primates took 1.0 s of a 19-minute run at 16 threads, and white clover's 6,511 0.4 s of an 11-minute run at 4 threads.

<a id="hor-units"></a>**HOR units (`--hors`).** Monomers tell which monomer types two groups share; units of higher-order repeats tell whether they also share the order the types come in, which is what makes a chromosome's HOR its own. `--hors` compares HOR units between groups as monomers are compared and writes `PREFIX.compare_hors.tsv`. An array's HOR period is `find`'s, in monomers of the shared consensus: `hor_mult` (`arrays.tsv`) for an array called at the monomer, k times that (k without one) for a member at `multiple` k, and `hor_mult` / k for one at 1/k when k divides it; an array without a period of 2 or more has no units. Its monomers on the shared consensus, in the consensus's orientation (from its last for an array on the other strand), are cut into units of that many consecutive monomers, from its first monomer with known bases at 90% of positions; a unit is eligible when it has known bases at 90% of its positions. Up to `--sample` eligible units of each group are taken, evenly spaced over the group's monomers in units, so that an array counts by its monomers and not by its number of units (an array of 2-monomer units would otherwise weigh six times as much per base as one of 12). Each is compared with every stretch of as many consecutive monomers, at every start, in every array of the family on another sequence, among stretches with known bases at 90% of positions: the fewest differences, summed over the unit's monomers at positions known in both, are its nearest relative at home (on another sequence of its group) and in each other group. Every start is tried whatever the other array's own period, or none, so the phase a unit was cut at does not matter, and units of different lengths are compared rather than left out: a unit of 12 monomers set against 12 consecutive monomers of an array of 11-monomer HORs differs where the stretch lacks one of the unit's monomers and runs into the next copy. A unit is private as a monomer is, with `--private-add` per monomer of the unit; it shares its type with the other group when its nearest stretch there differs at no more than `--hor-div` (0.03) of its positions. The call (with at least 20 eligible units in each group) and its support follow the monomer-level rules.

A unit's nearest relative at home is on another sequence, so for HORs it is usually another chromosome's HOR, unless chromosomes share one (in human, 13 and 21, 14 and 22, and 1, 5 and 19). `nn_within` therefore measures how far apart the HORs of different chromosomes are, and the call asks whether a unit's nearest HOR in the other group is nearer than that. Two groups that kept the same HORs since they split read `homogenised` with a high `shared`; groups whose HORs have changed read `separate` only when each group's HORs are nearer one another than either is to the other group's; where the other group's HORs are as far as the paralogues at home the call is `partial` or `takeover` with `shared` near 0. Read `shared` for whether two groups share HORs, and the call for whether each group's HORs form a pool of their own.

On simulations (`hor_units_tell_the_order_of_shared_monomer_types`: six monomer types 5% from one monomer, two groups of four chromosomes, each chromosome's HOR of six monomers 2% from its group's order), two groups that build their HORs from the same types in different orders read `separate` at the HOR level (private 1.000 and 1.000 of 116 and 117 units, support 0.98) and `partial` at the monomer level (private 0.494 and 0.458); one pool of both orders reads `homogenised` at both. In the seven T2T primates (16 threads), the alpha-satellite family's 21 pairs get the same calls at the HOR level as at the monomer level: 14 `separate`, the 5 pairs among human, chimpanzee, bonobo and gorilla `partial`, and chimpanzee–bonobo and the two orangutans `homogenised`. `shared` is what tells them apart: it is 0 for 15 pairs and 0.002 for 4 more, against 0.112 and 0.166 between chimpanzee and bonobo and 0.516 and 0.482 between the orangutans. Human and chimpanzee share no HOR type (`shared` 0.000 and 0.000 of 500 units each), but a human unit's nearest chimpanzee stretch (median 0.127 per position) is about as far as its nearest stretch on another human chromosome (0.124), so the call is `partial` (private 0.320 and 0.450, support 0.68, `alt_call` `takeover`), as at the monomer level (0.278 and 0.372). Between the orangutans units' nearest stretches in the other species are at 0.027 and 0.033, against 0.079 and 0.069 at home. Supports are lower than at the monomer level (0.685 to 1 for the 14 `separate` calls, against 0.935 to 1). On *A. thaliana* Kew-1 (chromosomes 1–2 against 3–5) all 10 rows are `few`: CEN178 has 9 eligible units on chromosomes 1–2 (7 arrays with a HOR period) and 227 on 3–5. On white clover 791 of 869 rows are `few`, 66 `homogenised`, 10 `takeover` and 2 `partial`, on 27 families; in 48 of the 66 `homogenised` calls the two groups' `nn_within` average 0.1 or more (degenerate units, whose nearest relatives at home and away are both distant, as for monomers above), and 42 have support under 0.7. On CHM13, `find`'s HOR periods on the largest alpha-satellite arrays agree with the HOR lengths of Kunyavskaya et al. (2022, Genome Res 32:1137): 12 monomers on X (DXZ1), 19 on 4 and 2 on 19.

The cost is the sampled units times the family's monomers, more for longer units: each stretch stops once over the fewest differences so far, and in an array of HORs a stretch summed in full bounds the stretches one period on, which are then skipped when they cannot be nearer (the same result; on the centromeres of eight chromosomes of six apes, 22.5 and 21.9 s against 27.3 and 26.4 s without the skip). In the seven primates the step took 335.5 s of a 27.7-minute run on 16 threads, with no more memory at peak (7.2 GB); on white clover (4 threads) 1.2 s and on Kew-1 (1 thread) 2.6 s. `--sample` sets the units sampled per group, and the cost with it. With `--hors` the run log gains a line `HOR units: N pairs (calls); seconds` before the summary, and with `MMSAT_TIMING=1` or `-vv` the step's time and memory.

<a id="hor-assign"></a>**HOR units by sequence (`--hor-assign`, with `--hors`).** `compare_hors.tsv` pools each group's units. `--hor-assign` says where each sampled unit's nearest relative is, as `compare_assign.tsv` and `compare_sequences.tsv` do for monomers, and writes [`PREFIX.compare_hor_assign.tsv`](#prefixcompare_hor_assigntsv-with---hor-assign) and [`PREFIX.compare_hor_sequences.tsv`](#prefixcompare_hor_sequencestsv-with---hor-assign). The units, the sample and the distances are those of `--hors` (above): a unit's fewest differences to a stretch of as many consecutive monomers, tried at every start of every array of the family whatever that array's period, so the phase a unit was cut at does not matter and units of different periods are compared (a unit of 12 monomers set against 12 consecutive monomers of an 11-monomer HOR differs where the two part). For each sampled unit, the sequences holding its nearest stretch in each group are found in full, ties kept. By group, `share` is the share of X's units whose nearest relative is in group Y (ties between groups split), against `expected`, Y's eligible monomers (where the stretches searched start) over all eligible monomers but those of the unit's own sequence, as in `compare_assign.tsv`. By sequence, the sequences of each group that hold the nearest relatives of a sequence's units, the three largest shares first.

A monomer can be nearest a monomer on another species' orthologous chromosome because the two share an old monomer type, whether or not the HOR built from it is shared; a HOR unit's nearest relative is a whole stretch of monomers in their order. `--orthologues TSV` labels sequences, one `sequence<TAB>label` or `input<TAB>sequence<TAB>label` per line (as for `--groups`, a sequence takes its own input's lines if there are any); sequences sharing a label are orthologues (in one group, homologues), and a sequence may have several labels, one per line (human chromosome 2 with chimpanzee 2A's and 2B's). Sequence names differ between assemblies, so the orthology is given, not inferred; the run log says how many lines name a sequence of the inputs. For X's units on sequences with an orthologue in Y holding eligible monomers, `compare_hor_assign.tsv` then gives `orth_share`, the share whose nearest relative in Y is on an orthologue (ties among Y's sequences split), against two expectations for a nearest stretch drawn at random: among all the stretches searched in Y (`orth_expected`: the orthologues' eligible monomers over Y's, leaving out the unit's own sequence) and among Y's HOR units (`orth_expected_units`, by eligible units); and `nn` and `orth_nn`, the median differences per position to the nearest stretch in Y and to the nearest on an orthologue, counted in full even when that is not the nearest, which say how much farther the orthologue is when it is not the nearest. Units of one array are near-copies of each other and not independent; sequences are. The test is therefore on sequences: of the `seqs` sequences of X with 5 or more such units, `seqs_orth` have an orthologue as the sequence holding the largest share of their units' nearest relatives in Y. `seqs_expected` is its expectation, and `p` its upper tail, when the label sets of Y's labelled sequences with eligible monomers are dealt out again at random among them: `p` = (deals giving `seqs_orth` or more + 1) / (deals + 1), over `--permutations` deals (999), seeded with `--seed`, the family and the pair (for Y = X, both ends dealt). A top sequence without a label matches under no deal. This null weighs every labelled chromosome alike, whatever its satellite; the unit-level expectations weigh them by it. Neither says when a HOR arose: a unit nearest its orthologue says that the orthologue holds the stretch most like it, as when the two descend from one ancestral array, however much each has changed since (`orth_nn` against `nn_within` in `compare_hors.tsv`, the distance to the nearest HOR at home, says how much).

On the seven apes (`--orthologues` giving each great ape chromosome its human number, siamang unlabelled), in alpha satellite (`X1`, 168 bp, 500 units sampled per species): of 22 human chromosomes tested against chimpanzee, 6 (3, 6, 11, 16, 17 and X) have their units nearest the chimpanzee orthologue more often than any other chimpanzee chromosome, against 0.92 expected (p = 0.001, the smallest 999 deals can give); 24.6% of human units are nearest an orthologue, against 4.5% expected by monomers searched. Their median distance to the nearest chimpanzee stretch is 0.127 differences per position, to the nearest on the orthologue 0.161, and to the nearest unit on another human chromosome 0.124. Chimpanzee against bonobo: 19 of 25 chromosomes (1.0 expected), 75.5% of units (4.4%), 0.066 against 0.072; Bornean against Sumatran orangutan: 19 of 23 (0.92), 75.9% (5.2%), 0.027 against 0.034. Human against gorilla 3 of 22 (p = 0.056), against the orangutans 0 and 1 of 22. With `--sample 2000`, 7 of 24 human chromosomes against chimpanzee (the same six and Y; 1.0 expected), 18 of 25 chimpanzee in bonobo and 20 of 24 Bornean in Sumatran. Monomers sampled from the same arrays (`compare_sequences.tsv`, chromosomes with 5 or more sampled monomers) are nearest the orthologue more often than any other sequence on 9 of 23 human chromosomes in chimpanzee, 18 of 24 chimpanzee in bonobo and 18 of 24 Bornean in Sumatran. In white clover (orthologues = the two haplotypes' chromosomes of one number) 213 of 320 tests of a sequence in a family have the allelic chromosome on top (expected 67), and between the two einkorn accessions 400 of 558 (107).

**Traces** (`--traces`). A family with arrays in some groups and none in another may still be in the other below `find`'s thresholds, as single copies or runs of two or three: the library hypothesis holds that related genomes share a library of satellites in very different abundances (Fry & Salser 1977, Cell 12:1069). After the six tables are written, every input with sequences in such a group is read again (so `--traces` needs the sequence files; a second, separate pass) and each group's sequences are searched for the families it has no arrays of: families of `--trace-min-unit` to `--max-unit` bp (20 to 5,000) with `--trace-min-bp` (10,000) bases in arrays over all groups. Families under `--min-unit` are included because short satellites are where the question often arises (the 32 bp subterminal satellite of the African apes, say); each family is set against a null of its own length and make-up, so a short consensus that chance matches often is no more convincing for it. The search covers every rotation of the consensus and both strands. Seeds are exact k-mers shared with the consensus read round the circle (12-mers for consensuses under 64 bp, 14-mers for longer ones; a k-mer that repeats with a period of 6 bp or less is not a seed). A seed whose diagonal matches at 40% or more of up to 32 bases on each side is extended both ways by gapped X-drop alignment along the consensus repeated, a match scoring 1 − t and a mismatch, insertion or deletion −t, t being `--trace-identity` (0.7), so that a stretch scores above 0 when more than t of its columns match; an extension stops ten edits' worth below its best. A **trace** is the best-scoring stretch through a seed when it covers at least 1 − `--match-len-diff` (0.85) of a consensus length at an identity (1 − edits / the longer of its length and the consensus bases it covers) of t or more. Its copies are its consensus bases in consensus lengths, rounded down after adding 0.15. Of overlapping traces of one family in one group the higher-scoring is kept. The **null** is each consensus shuffled with its circular dinucleotide counts kept (a random Euler circuit, as in Altschul & Erickson 1985, Mol Biol Evol 2:526), drawn again (up to 20 times) while it still matches the consensus at t, and seeded with `--seed` and the family's number. It is searched in the same sequences the same way: its traces are what chance and composition give a sequence of that length and make-up. Each trace is also placed against the arrays `find` reported in the group, of any family (overlapping arrays merged). A trace inside another family's array says that a related family is there, in arrays of its own, at a length or identity that the matching kept apart (families under 50 bp match only by identical unit); a trace outside arrays is a copy or short run below `find`'s thresholds. An extension keeps within four consensus lengths or 300 bp of its seed, whichever is more, on each side, so a trace covers at most about eight lengths or 600 bp (a longer run gives several) and reaches at most that far into an array. Inside an array, once a trace lies in it (by its seed or its middle), or four extensions have failed there, the rest of the array is passed over for that consensus and strand, so a related family's array counts once, as one trace, rather than being aligned along its whole length. Outside arrays, a seed of a consensus of 850 bp or more is extended only when an earlier seed of the same consensus and strand lies on about the same diagonal (within 32 bp, or an eighth of the distance between them if more) and between 0.85 lengths less twice 250 bp or a fifth of the length (whichever is more) and 1.25 lengths back; the extension then runs back over the earlier seeds. Interspersed repeats that share a few hundred bases with a long consensus, and so cannot make a trace, are then not aligned at each of their copies. The cost is traces whose outermost seeds lie closer together than that: if exact 14-mers fall at random along a trace (substitutions only), a trace spanning 0.85 lengths at identity 0.7 is missed about one time in seven at 1,000 bp and one in 35 at 2,000 bp, and at identity 0.8 almost never. When it was added, the gate cut the search on white clover (4 threads) from 215 to 116 seconds, with 4 of the 256 rows of consensuses of 850 bp or more that had traces left without, and 208 of their 13,406 traces (1.6%) gone, mostly of lower identity. On the seven apes, where some arrays run to megabases and many families resemble them or interspersed repeats, the first version of the search took 33 to 35 minutes a genome on 16 threads with the limits inside arrays alone, and 18 to 22 minutes a genome with all of them; the search now takes 12 to 17 minutes a genome (1 hour 39 minutes for the seven, on a node where the first version took 2 hours 44 minutes; peak memory 7.9 GB, against 7.5 GB without `--traces`); there the gate cost 4% of the traces of consensuses of 850 to 1,999 bp (37,037 of 980,609; 9 of 425 rows left without) and 3% of those of 2 to 5 kb (5,738 of 216,949; no row left without).

Planted single copies at any rotation and on either strand, and runs of two and three copies, are found and counted (`traces_count_planted_copies_and_short_arrays` in `tests/compare.rs`); in two arrays of a related 211 bp unit carrying the 171 bp one, one trace each is found and placed in that family's arrays. In 20 Mb of random sequence, 14 families of 20 to 171 bp gave 3 traces and their nulls 3, all single copies; at `--trace-identity 0.55`, 7 and 11.

On Kew-1, 17 families were looked for in 17 family-group pairs; 4 had traces, all more than their null (2 seconds on one thread). On white clover, with the two haplotypes of each subgenome as four groups, 549 families were looked for in 1,195 family-group pairs: 574 had traces and 562 more than their null; the search read 1.9 Gb again in 37 seconds on 4 threads, and the run's peak memory was 1.5 GB, against 1.2 GB without `--traces`. Of the 136 families with arrays in one subgenome only (71 in S1, 65 in S2), 31 have traces in both haplotypes of the other subgenome (14 and 17), 10 in one and 95 in neither; their nulls gave 0 traces for the S1 families and 8 for the S2 ones. Every trace of these families of 50 bp or more is a single copy: in the 49 rows with traces of the families of 1 to 5 kb (2,943 traces), at a median identity of 0.95 (median over rows; 0.83 to 1.00), as interspersed repeats would be; X765 (4,954 bp) has 463 and 479. Two 34 bp S2 families, X731 and X1354, have 2,094 to 2,244 traces in each S1 haplotype (nulls 0 to 5), runs of up to five copies at a median identity of 0.86 and 0.88, of which 776 to 934 lie in arrays of X110, a 34 bp family in all four groups that differs from them at a few bases: under 50 bp families match only by identical unit, and the traces join them up again.

On the seven apes, one group per species, 2,676 families were looked for in 12,189 family-group pairs: 11,288 had traces and 10,018 more than their null. Short consensuses draw many null traces (8.7 million against 15.1 million real ones for families under 50 bp; 86,000 against 56.6 million for longer ones), so a row is better read against its own null. Taking a row as clear when it has at least twice its null's traces plus three, one of them closer to the consensus than any of the null's, 1,520 of the 2,676 families have clear traces in some ape without arrays of them (670 of 1,210 under 50 bp, 850 of 1,466 longer), and 1,078 in every such ape; in 2,896 rows (919 families) the traces include runs of two copies or more where the null has none. The 32 bp subterminal satellite of the African apes (X2, `AAACATGGAAATATCTACACCGCTATCTGTAT`; 132, 134 and 261 Mb in arrays in chimpanzee, bonobo and gorilla) has 10, 12, 14 and 8 traces in human, the Bornean and Sumatran orangutans and siamang (581, 423, 486 and 255 bp, in 7 to 10 sequences, none near an end), against 3, 1, 1 and 1 traces of its null. The best in each is at identity 0.89 and the null's best at 0.83 to 0.84; 3 to 6 traces per genome are closer than any of the null's. Most are single copies. The longest, 8 copies, lies in human chr1 in a 593 bp array of a related 34 bp repeat; one or two per genome lie in arrays of other short satellites that share `AAACATG` with it; and one, a 44 bp stretch on chrX at identity 0.85, is the same but for one base in human, both orangutans and siamang. These genomes hold a few hundred bases of X2-like sequence, about a millionth of what the African apes carry.

The nine tables (and those of `--hors`, `--hor-assign` and `--traces`) follow the text format of `find`'s (above): the [provenance line](#provenance-line) first (left out with `--no-provenance` or `MM_NO_PROVENANCE=1`), then one header line starting with `#`. stderr is the same run log as `find`'s (`-q`, `-v`, `-vv`, `--log FILE`): a line per input once it is found, then a summary of families, calls and time per stage. With `--traces` the log adds a line for the families looked for, one per input read again, and a summary (rows with traces, rows with more than their null, bases searched, seeds extended, alignment cells and the longest piece's time: a sequence is searched in pieces of about 1 Mb on all threads, each ending outside arrays, and the next batch of sequences is read while one is searched).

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

### PREFIX.compare_tests.tsv

One row per row of `compare_pairs.tsv`, with the same keys in the same order: the permutation tests and site classes (above). `NA` where a test was not made.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2–3 | `group1`, `group2` | as in `compare_pairs.tsv` |
| 4–5 | `sequences1`, `sequences2` | sequences of each group with monomers of the family: the units dealt out |
| 6 | `relabellings` | ways to deal them out, C(n₁ + n₂, n₁) (from 10¹⁵ written as `1.234e15`) |
| 7 | `permutations` | relabellings worked out besides the data's own: every other one (`relabellings` − 1) when there are no more than `--permutations`, else `--permutations` drawn at random; 0 when no test was made |
| 8 | `min_p` | the smallest p the relabellings can give: 1/C, or 2/C for groups of one size, when every one is worked out, else 1/(`permutations` + 1) |
| 9 | `fst` | as in `compare_pairs.tsv` |
| 10 | `p_fst` | share of relabellings with F_ST at least `fst` |
| 11 | `private_mean` | mean of `private1` and `private2` |
| 12 | `p_private_mean` | share of relabellings with a mean private share at least `private_mean`; `NA` for `few` |
| 13–14 | `p_private1`, `p_private2` | the same for each group's share alone (the new group of `group1`'s size, of `group2`'s) |
| 15 | `positions` | positions of the shared consensus with a symbol in both groups |
| 16 | `monomorphic` | positions where both groups have the same single symbol present |
| 17 | `shared` | positions where they share two or more |
| 18–19 | `private_poly1`, `private_poly2` | positions polymorphic in that group only, the other's symbol at half its frequency or more |
| 20–21 | `partly_fixed1`, `partly_fixed2` | the same with the other's symbol under half |
| 22 | `private_poly_both` | positions where they share one symbol and each has another |
| 23 | `fixed` | positions where they share none |
| 24 | `diagnostic` | the fixed positions as `POS:S1/S2` (1-based on the shared consensus; the symbols present in each group, `-` a deletion), comma-separated; `-` when there are none |

With `--homologues` ten more columns give the tests made again within sets of homologues ([above](#within-sets-of-homologues)). When no set has sequences in both groups, `hom_sets` is 0, every sequence is fixed, there is one relabelling and `hom_min_p` and the p values are `NA`; the p values are also `NA` where the test of the same column without `hom_` is:

| # | Column | Meaning |
|---|---|---|
| 25 | `hom_sets` | sets of homologues with sequences in both groups: the sets dealt out |
| 26–27 | `hom_fixed1`, `hom_fixed2` | each group's sequences in no such set, which stay where they are |
| 28 | `hom_relabellings` | ways to deal out the sets, the product over sets of C(m, m₁) for a set of m sequences, m₁ of them in `group1` (from 10¹⁵ written as `1.234e15`) |
| 29 | `hom_permutations` | relabellings worked out besides the data's own, as `permutations` |
| 30 | `hom_min_p` | the smallest p they can give: 1/R for R relabellings, or 2/R when every set has as many sequences in each group and no sequence is fixed, when every one is worked out, else 1/(`hom_permutations` + 1) |
| 31 | `hom_p_fst` | share of relabellings with F_ST at least `fst` |
| 32 | `hom_p_private_mean` | the same for the mean private share; `NA` for `few` |
| 33–34 | `hom_p_private1`, `hom_p_private2` | the same for each group's share alone |

### PREFIX.compare_assign.tsv

One row per analysed family and ordered pair of groups that have it, X then Y, Y = X included ([above](#mmsat-compare)), by family, X and Y in order of first appearance:

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2–3 | `group`, `nearest_group` | X and Y |
| 4 | `sampled` | X's monomers whose nearest relatives were looked for (as `sampled1` in `compare_pairs.tsv`) |
| 5 | `assigned` | of which with a relative on another sequence in some group (nearly always all) |
| 6 | `share` | share of `assigned` whose nearest relative is in Y; a tie between groups splits the monomer equally |
| 7 | `expected` | the share if all groups' monomers were one pool: Y's eligible monomers over all eligible monomers, leaving out those of the monomer's own sequence, averaged over the `assigned` monomers |
| 8 | `ratio` | share / expected: about 1 for one pool |

### PREFIX.compare_sequences.tsv

One row per analysed family, sequence with sampled monomers, and group in which they have relatives on another sequence (their own group and the others), by family, the sequence's group, the sequence and the group looked in. A sequence elsewhere is written `INPUT:SEQ`, since two inputs may share sequence names.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2–4 | `group`, `input`, `seq` | the sequence |
| 5 | `eligible` | its eligible monomers |
| 6 | `sampled` | of which sampled |
| 7 | `assigned` | of which with a relative on another sequence in some group |
| 8 | `nearest_group` | the group looked in |
| 9 | `share` | share of `assigned` whose nearest relative in any group is in `nearest_group` (ties between groups split), as `share` in `compare_assign.tsv` |
| 10 | `expected` | `nearest_group`'s eligible monomers over all eligible monomers, leaving out the sequence's own |
| 11 | `found` | sampled monomers with a relative in `nearest_group` |
| 12 | `nn` | their median differences per consensus position (at positions known in both) to their nearest there |
| 13 | `sequences` | sequences of `nearest_group` holding those nearest relatives |
| 14–16 | `nearest1`, `share1`, `nn1` | the sequence holding the largest share of them: `INPUT:SEQ`; its share of `found`, a monomer tied between sequences counting a share to each; the median differences per position of those monomers to it |
| 17–19, 20–22 | `nearest2` … `nn3` | the next two (largest share first, then the lower `nn`, then table order); `-` and `NA` when there are fewer |

### PREFIX.compare_hors.tsv (with `--hors`)

One row per analysed family and pair of groups that both have it, when one group or both have eligible HOR units ([above](#hor-units)). Columns ending in 1 are for `group1`, in 2 for `group2`; `NA` where there was nothing to measure.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2 | `cons_len` | shared consensus length |
| 3–4 | `group1`, `group2` | in order of first appearance |
| 5–6 | `hor_arrays1`, `hor_arrays2` | arrays with a HOR period of 2 monomers or more |
| 7–8 | `hor_monomers1`, `hor_monomers2` | monomers in them |
| 9–10 | `period1`, `period2` | the period, in monomers, of most of the monomers in the group's eligible units (ties to the shorter); 0 without units |
| 11–12 | `units1`, `units2` | eligible units |
| 13–14 | `sampled1`, `sampled2` | units whose nearest relatives were looked for |
| 15–16 | `nn_within1`, `nn_within2` | median differences per position (summed over the unit's monomers, at positions known in both) to the nearest stretch of the same group on another sequence |
| 17–18 | `nn_between1`, `nn_between2` | the same to the nearest stretch of the other group |
| 19–20 | `shared1`, `shared2` | share of the sampled units with a stretch in the other group whose nearest there differs at no more than `--hor-div` of their positions |
| 21–22 | `private1`, `private2` | share of the sampled units with stretches at home and in the other group that are private to their group |
| 23 | `call` | `homogenised`, `separate`, `takeover`, `partial` or `few`, by the monomer-level rules on units (`few`: fewer than 20 eligible units in a group, or none with a relative at home) |
| 24 | `donor` | for `takeover`, the group with fewer private units; else `-` |
| 25 | `support` | share of the bootstrap replicates giving `call`; `NA` with `--replicates 0` |
| 26 | `alt_call` | as in `compare_pairs.tsv` |
| 27 | `alt_support` | as in `compare_pairs.tsv` |

### PREFIX.compare_hor_assign.tsv (with `--hor-assign`)

One row per analysed family with sampled HOR units, group X with sampled units and group Y that has the family, Y = X included ([above](#hor-assign)), by family, X and Y in order of first appearance. Columns 9 to 18 need `--orthologues`; without it they read 0 and `NA`.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2–3 | `group`, `nearest_group` | X and Y |
| 4 | `sampled` | X's sampled units (as in `compare_hors.tsv`) |
| 5 | `assigned` | of which with a relative on another sequence in some group |
| 6 | `share` | share of `assigned` whose nearest relative is in Y; a tie between groups splits the unit equally |
| 7 | `expected` | the share if all groups' stretches were one pool: Y's eligible monomers over all eligible monomers, leaving out those of the unit's own sequence, averaged over the `assigned` units |
| 8 | `ratio` | share / expected |
| 9 | `orth_units` | X's sampled units with a relative in Y, on sequences with an orthologue in Y that holds eligible monomers |
| 10 | `orth_share` | share of them whose nearest relative in Y is on an orthologue of their sequence (a tie among Y's sequences splits the unit) |
| 11 | `orth_expected` | the share if each unit's nearest stretch in Y were drawn at random among those searched: the orthologues' eligible monomers over Y's, leaving out the unit's own sequence, averaged over the units |
| 12 | `orth_expected_units` | the same by eligible HOR units (a HOR unit of Y drawn at random); `NA` when Y has none |
| 13 | `nn` | median differences per position of those units to their nearest stretch in Y |
| 14 | `orth_nn` | the same to their nearest stretch on an orthologue |
| 15 | `seqs` | X's sequences with an orthologue in Y and 5 or more of those units |
| 16 | `seqs_orth` | of which the sequence of Y holding the largest share of their units' nearest relatives (`nearest1` in `compare_hor_sequences.tsv`) is an orthologue |
| 17 | `seqs_expected` | its expectation with the label sets of Y's labelled sequences with eligible monomers dealt out again at random among them |
| 18 | `p` | share of `--permutations` such deals giving `seqs_orth` or more, the deal observed counted ((k + 1) / (deals + 1)); `NA` with `--permutations 0` or no sequence tested |

### PREFIX.compare_hor_sequences.tsv (with `--hor-assign`)

One row per analysed family, sequence with sampled HOR units, and group in which they have relatives on another sequence (their own group and the others), by family, the sequence's group, the sequence and the group looked in, as `compare_sequences.tsv` for monomers. A sequence elsewhere is written `INPUT:SEQ`.

| # | Column | Meaning |
|---|---|---|
| 1 | `family` | `X…` |
| 2–4 | `group`, `input`, `seq` | the sequence |
| 5 | `units` | its eligible HOR units |
| 6 | `sampled` | of which sampled |
| 7 | `assigned` | of which with a relative on another sequence in some group |
| 8 | `nearest_group` | the group looked in |
| 9 | `share` | share of `assigned` whose nearest relative in any group is in `nearest_group` (ties between groups split) |
| 10 | `expected` | `nearest_group`'s eligible monomers over all eligible monomers, leaving out the sequence's own |
| 11 | `found` | sampled units with a relative in `nearest_group` |
| 12 | `nn` | their median differences per position to their nearest there |
| 13 | `sequences` | sequences of `nearest_group` holding those nearest relatives |
| 14–22 | `nearest1` … `nn3` | as in `compare_sequences.tsv`: the three sequences with the largest shares of `found` (`INPUT:SEQ`), each with its share (ties split) and the median differences per position to it |
| 23 | `orthologues` | the sequence's orthologues in `nearest_group` that hold eligible monomers, comma-separated `INPUT:SEQ`; `-` for none |
| 24 | `orth_share` | share of `found` whose nearest relative there is on an orthologue (ties split); `NA` without orthologues |
| 25 | `orth_expected` | its expectation by eligible monomers, as in `compare_hor_assign.tsv` |
| 26 | `orth_expected_units` | the same by eligible HOR units |
| 27 | `orth_nn` | median differences per position of `found` to their nearest stretch on an orthologue |
| 28 | `orth_top` | `yes` when `nearest1` is an orthologue, `no` when not, `-` without orthologues |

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

One object on one line on stdout: `mmsat` (version), `command` (`"compare"`), `inputs` (per input: `name`, `path`, `sequences`, `bp`, `grouped_bp` in a group, `arrays` on sequences in a group, `families` of its own run, `seconds` for its `find`, or for loading its saved run), `groups` (names), `outputs` (the tables' paths, keys `families`, `members`, `groups`, `pairs`, `arrays`, `exchange`, `tests`, `assign`, `sequences`, and `trees` with `--trees`), `families` (rows of `compare_families.tsv`), `shared` (families in two groups or more), `analysed`, `pairs` (rows of `compare_pairs.tsv`), `calls` (pairs per call), `exchange` (rows of `compare_exchange.tsv`), `assign` and `sequences` (rows of those tables), `trees` (lines of `compare_trees.nwk`, 0 without `--trees`), `stage_seconds` (`find`, summed over inputs, saved runs counting their loading; `match`; `project`, the copies aligned to the shared consensuses; `stats`; `nearest`; `exchange`; `tests`, the permutation tests and site classes, with `--homologues` those within sets too; `assign`, where the nearest relatives are and the trees), `threads` and `seconds`. With `--hors` only: `outputs.hors` (the path of `compare_hors.tsv`), `hors` (its rows) and `hor_calls` (its rows per call), after `trees`, and `stage_seconds.hors`. An input given as a saved run has as `path` the sequence file it was made from (as the run records it, absolute) and three more keys: `saved_run` (the file read), `saved_by` (the mmsat version that wrote it) and `find_seconds` (the time `find` took on it then). With `--save-runs`, a sequence file's entry gains `saved_to`, the run written. With `--traces` only: `outputs.traces`, after the others; `traces`, an object of `families` looked for, `rows` of `compare_traces.tsv`, `with_traces` (rows with a trace), `more_than_null` (rows with more traces than their null) and `bp` searched, after `trees` and any `--hors` keys; and `stage_seconds.traces` (reading again and searching). With `--homologues` only: `homologues`, an object of `sets` (sets of homologues with a sequence in a group) and `tested` (rows of `compare_tests.tsv` tested within them), just before any `--hor-assign` keys and `stage_seconds`. With `--hor-assign` only: `outputs.hor_assign` and `outputs.hor_sequences` (the two tables' paths), last in `outputs`; and, just before `stage_seconds`, `hor_assign` and `hor_sequences` (their rows) and `hor_orthologues`, an object of `lines` of `--orthologues`, `matched` (lines naming a sequence of the inputs), `tested` (`seqs` summed over the rows of `compare_hor_assign.tsv` between two groups) and `nearest_orthologue` (`seqs_orth` summed over them). Their time is part of `stage_seconds.hors`.

### Saved runs (`--save-run`, `--save-runs`)

A genome's `find` gives the same arrays whatever it is compared with, and is most of a comparison's time: 20 of the 24 minutes of a comparison of the seven T2T primates (16 threads). A **saved run** holds what `compare` keeps of one input's `find`, so that `find` runs once per genome and any set of genomes is compared from the saved runs:

```sh
mmsat find chimp.fa.gz -o chimp -j 16 --save-run runs/chimp.mmrun   # once per genome
mmsat compare human.fa.gz gorilla.fa.gz -o hg -j 16 --save-runs runs  # or while comparing
mmsat compare runs/human.mmrun runs/chimp.mmrun runs/gorilla.mmrun -o apes -j 16
mmsat compare runs/chimp.mmrun bonobo.fa.gz -o pan -j 16             # mixed
```

`mmsat find --save-run FILE` writes it beside find's tables, which it leaves unchanged; `mmsat compare --save-runs DIR` writes `DIR/NAME.mmrun` for each sequence file it finds. `compare` takes saved runs and sequence files in any mix, telling them apart by their first bytes, not their names, and gives the tables the sequence files give, byte for byte, on any thread count. A saved run is named after its input (the file name without extensions, or the `--names` name it was saved under) and keeps the input's sequence names and lengths, so `--names` and `--groups` work on it as on the sequence file.

A run records the mmsat version that wrote it and every `find` setting that changes arrays or families (`--min-len`, `--min-copies`, `--max-period`, `--min-identity`, `--satellites-only`, and those not on the command line), and `compare` refuses one made with other settings, naming them (`saved run made with --min-len 1000 (this run: --min-len 500)`), or by another mmsat version, whose `find` may give other arrays (`--any-version` takes it anyway). It also records the consensus lengths of the arrays it keeps in full, which follow from `--min-unit`, `--max-unit` and `--match-len-diff`: `find --save-run` keeps those of compare's defaults, so a comparison with a wider `--min-unit` to `--max-unit` needs runs saved by `compare --save-runs` with its own settings; a narrower one takes any. Analyses (`--family-divergence` and the rest), `--monomers`, `--trf` and `--rm-out` change nothing in the run. A truncated or damaged file is refused with a message saying so, never read in part.

On the seven primates (16 threads), `find --save-run` took 156 to 199 s and 2.2 to 2.5 GB per genome and wrote runs of 66 to 142 MB (591 MB in all, CHM13's 80 MB). The seven saved runs compared in 3 min 22 s and 6.4 GB, against 23 min 50 s and 7.5 GB from the sequence files, each run loading in about a second; human, chimpanzee and gorilla alone in 46 s, against 8 min 38 s. The two haplotypes of white clover (runs of 33 and 38 MB) compared in 52 s and 0.8 GB, against 222 s and 2.2 GB; *A. thaliana* Kew-1's run is 6.5 MB. Saving added 11 s and 0.2 GB to CHM13's `find` (157 s and 2.41 GB against 146 s and 2.21 GB, on different nodes), which holds the bases of the arrays compare keeps until the end.

The file is binary: the magic number `\x89mmsat\r\n` (as PNG's, a byte above ASCII and a CR LF that a copy in text mode would change), the format version (4 bytes, little-endian; this mmsat writes and reads 1), then sections, each a 4-byte tag, its length (8 bytes) and a checksum (8 bytes) before its bytes: `HEAD`, text lines of `key<TAB>value` (the version, the command, the input's name, path, size, sequences and length, find's seconds, the settings as `setting.*` and the kept lengths as `kept.*`); `SEQS`, the sequences' names and lengths; `FAMS`, every family's consensus; `CNTS`, arrays, copies and bases per family and sequence; `ARRS`, the arrays kept in full, with every field `find` gives them, their copies and their bases, two bits a base; and an empty `END `. Integers are LEB128 varints and fractions their 64 bits. A reader refuses a section it does not know whose tag starts with a capital and skips one whose tag starts with a lower-case letter. Anything more the comparison comes to keep of an input goes in a new section, or a changed one with the format version raised; a run of another format version is refused, with the advice to run `find` again. A run holds no sequence beyond the bases of the arrays it keeps, so anything that reads the rest of a genome needs its sequence file: `--traces` refuses saved runs.
