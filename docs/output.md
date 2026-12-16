# mmsat output reference

`mmsat find GENOME -o PREFIX` writes three tables, and a fourth with `--monomers`:

| File | One row per | Sorted by |
|---|---|---|
| `PREFIX.tandem.bed` | array | input sequence order, then start |
| `PREFIX.arrays.tsv` | array | input sequence order, then start |
| `PREFIX.families.tsv` | family | total length, largest first |
| `PREFIX.monomers.tsv` (`--monomers`) | monomer copy | array, then start |

Three analyses run after the families are known, each only when asked for ([Analyses](#analyses)). They never change the four tables above, and each writes a table of its own:

| File | One row per | Sorted by |
|---|---|---|
| `PREFIX.divergence.tsv` (`--family-divergence`) | array | as `arrays.tsv` |
| `PREFIX.templates.tsv` (`--templates FASTA`) | family named after a template | as `families.tsv` |
| `PREFIX.hor_pairs.tsv` (`--hor-pairs`) | run of paired monomers | family, then first block, then second |
| `PREFIX.hor_summary.tsv` (`--hor-pairs`) | array pair, orientation and shift | family, first array, second array, orientation, shift |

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

  Where two detectors find the same repeat (a short array of the satellite's period, or a diverged array whose unit is a few short units), one array is kept. On human chr21, 2,439 of 12,825 arrays overlap another, mostly short arrays nested in satellite or diverged arrays. `bedtools merge` gives the bases covered.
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
chr21	0	3010	F64	923	+	6	499	0.9568	6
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
chr21	468927	516000	47073	A114	F3	+	68	65	692	0.7965	0.7941	28	1906	0.182	0.9253	0.469	ACTCTTGTCTAGGCTCTGCCTACAGGGGACATTGAGACATCTGCACTGATCACCCAGGTGATGTA	satellite
chr21	6588	6619	31	A4	F19	-	2	2	16	1.0000	1.0000	0	0	0.000	0.0000	0.484	AC	short
chr21	45326	45602	276	A9	F27	+	23	23	14	0.7224	0.6538	0	0	0.000	0.0000	0.123	TTAATATAACTTTAATATAAGTA	diverged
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

`--family-divergence`, `--templates` and `--hor-pairs` each add a table. They run once the families are known, on the arrays as they are, so the arrays, families and BED are byte for byte what a run without them writes. The idea of all three comes from TRASH_2 (MIT licence, © 2024 TRASH); the methods are mmsat's own.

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

On the 4,975 Kew-1 arrays that mmsat and TRF call at the same start, end and consensus size, the two agree on copies for 4,971, % matches 4,921, % indels 4,916, score 4,875, composition 4,975 and entropy 4,975; where the consensus is also the same (4,209 arrays), on copies, score, composition and entropy for all, and % matches for 4,203 and % indels for 4,198 (each within 3). `period` agrees for 4,860 (TRF estimates it from the distances between matches; mmsat takes its median copy length).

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

**The class line.** RepeatMasker's `Simple_repeat` units go up to 13 bp in human CHM13, but the bases of mmsat's arrays with longer units are often its `Simple_repeat` too. Against the RepeatMasker annotation of CHM13 that UCSC serves for hs1 (`hs1.repeatMasker.out.gz`), each mmsat array was labelled `Simple_repeat` or `Satellite` by which of RepeatMasker's two classes covers more of its bases (314,875 of 701,407 arrays are covered by either). The rule "`Simple_repeat` up to T bp of consensus" agrees with that label for most bases at T = 20: 264,503 of the 314,875 arrays (84.0%) and 225.9 of their 300.2 Mb (75.3%), against 245,971 (78.1%) and 223.3 Mb (74.4%) at T = 13 and 292,466 (92.9%) but 202.1 Mb (67.3%) at T = 50. Adding an array-length cap only lowered agreement. Most of the disagreeing bases are RepeatMasker `Simple_repeat` calls inside mmsat arrays of longer units (62.8 Mb); the rest are arrays of units up to 20 bp that RepeatMasker calls `Satellite` (11.5 Mb). RepeatMasker is not consistent there either: it calls `(GAATG)n`, the HSat3 unit, `Satellite` for 9.5 Mb and `Simple_repeat` for 15.2 Mb. `Low_complexity` (A-rich, GA-rich and polypurine stretches) is about composition rather than periodicity, and mmsat leaves it out; `mmft dust` finds such stretches.

## JSON summary (`--json`)

One object on one line on stdout, with no provenance line, so any JSON reader takes it as it is; the table files are written as usual. Paths are as given on the command line.

```json
{
  "mmsat": "0.3.1",
  "input": "chr21.fa",
  "outputs": {
    "tandem_bed": "v2.tandem.bed",
    "arrays": "v2.arrays.tsv",
    "families": "v2.families.tsv",
    "monomers": null
  },
  "sequences": 1,
  "bp": 45090682,
  "arrays": 12825,
  "array_bp": 7482089,
  "covered_bp": 6919618,
  "by_detector": {"satellite": 541, "short": 9771, "diverged": 2513},
  "with_hor": 48,
  "families": 4330,
  "satellites_only": false,
  "threads": 4,
  "seconds": 7.4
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

With `--trf`, `outputs` gains `trf` (the `.dat` file), and with `--rm-out`, `rm_out`. With `--mask-min`, `outputs` gains `mask` and, after `families` (and the analyses' keys), `mask_bp` gives the bases in `mask.bed`. The analyses add keys only when they run, so without them the line is exactly as above: `outputs` gains `divergence`, `templates`, `hor_pairs` and `hor_summary` (the tables' paths), and after `families` come `named_families` (rows of `templates.tsv`, with `--templates`) and `hor_pair_runs` (rows of `hor_pairs.tsv`, with `--hor-pairs`).

## Exit status and messages

| Status | Meaning |
|---|---|
| 0 | success |
| 1 | an error: the input cannot be read or parsed, a sequence is longer than 4,294,967,295 bp, or an output cannot be written. The message on stderr names the file. |
| 2 | bad command-line arguments |

stderr is the run log, in the form every mm\* tool writes. For `mmsat find chm13v2.0.fa.gz -o chm13 -j 16 --monomers` on a shared node:

```
mmsat 0.4.0 find · started 2026-12-16 12:41:06 UTC · 16 threads · chm13v2.0.fa.gz (981 MB)
mmsat [0:00:00] finding tandem arrays in chm13v2.0.fa.gz, 100 Mb at a time
mmsat [0:03:05] read 25 sequences, 3117292070 bp; grouping arrays into families
mmsat [0:04:13] writing tables to chm13.*
mmsat [0:04:21] 25 sequences, 3117292070 bp; 701407 arrays (377093890 bp), 200659 families; scan 16.7s, arrays 125.2s, HOR 70.2s, diverged 72.8s (194427 arrays), short 170.2s (560929 arrays), families 36.4s
mmsat done in 4m22s · CPU 33m26s (7.7 cores) · peak memory 2.4 GB
```

The second-last line holds what 0.3's one summary line held (sequences, arrays and their bases, families, time per stage); the last gives wall time, CPU time and peak memory. With `--mask-min`, a line before them gives the mask (`mask: 2125 intervals, 189321420 bp, from arrays of at least 10000 bp` on CHM13). An error ends the log with `mmsat failed after …` and `mmsat: error: …` naming the file. The level:

| Flag | Environment | Shows |
|---|---|---|
| `-q` | `MM_LOG=quiet` | warnings and errors only |
| (none) | `MM_LOG=normal` | the lines above |
| `-v` | `MM_LOG=verbose` | also each file written |
| `-vv` | `MM_LOG=debug` | also timing lines: per batch, per stage, per sequence for the slow ones, and every 2 s the cores in use |

`MMSAT_TIMING=1`, which printed the timing lines in 0.3, now sets `-vv`. `--log FILE` writes everything at the debug level, with clock times and the provenance line at the top, whatever stderr shows. Flags come before or after `find`: `mmsat -q find …` and `mmsat find … -q` are the same.
