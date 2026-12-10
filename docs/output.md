# mmsat output reference

`mmsat find GENOME -o PREFIX` writes three tables, and a fourth with `--monomers`:

| File | One row per | Sorted by |
|---|---|---|
| `PREFIX.tandem.bed` | array | input sequence order, then start |
| `PREFIX.arrays.tsv` | array | input sequence order, then start |
| `PREFIX.families.tsv` | family | total length, largest first |
| `PREFIX.monomers.tsv` (`--monomers`) | monomer copy | array, then start |

With `--json` it also prints a one-line JSON summary on stdout (below).

Conventions shared by every table:

- **Text format.** Tab-separated, with one header line starting with `#`. Sequence names are the FASTA IDs (the header up to the first space).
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

## JSON summary (`--json`)

One object on one line on stdout; the table files are written as usual. Paths are as given on the command line.

```json
{
  "mmsat": "0.2.0",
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

## Exit status and messages

| Status | Meaning |
|---|---|
| 0 | success |
| 1 | an error: the input cannot be read or parsed, a sequence is longer than 4,294,967,295 bp, or an output cannot be written. The message on stderr names the file. |
| 2 | bad command-line arguments |

On success, stderr carries one summary line (sequences, arrays, families, time per stage). With `MMSAT_TIMING=1` it also gets per-batch and per-stage timing lines.
