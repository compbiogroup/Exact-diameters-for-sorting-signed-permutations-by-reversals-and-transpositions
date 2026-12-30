# Reproducing the reversal-transposition diameter results, version 5

This archive accompanies *Exact diameters for sorting signed permutations by
reversals and transpositions*. The model uses signed linear permutations,
fixed sentinels, and cost one for each reversal and transposition. Cuts are
numbered from zero. In data files `R(i,j)` reverses the block between cuts i
and j and changes its signs. `T(i,j,k)` exchanges the two consecutive blocks.

## Main proofs

Run from the root of this archive using Python 3.11 or later and GCC with
C++20 and OpenMP. On macOS choose the installed version of GCC, for example
`--cxx g++-15`. A little-endian system is needed to compare the binary
reverse-class hashes with the recorded hashes. The scripts use the Python
standard library.

```sh
python3 reproduce.py baseline --jobs 6
python3 reproduce.py reverse --jobs 6
python3 reproduce.py matchings --jobs 6
python3 reproduce.py cut --jobs 6
```

Use `all` to run the four checks in order. The default output directory
is `build/`; select another with `--build`. The first check requiring
distance tables builds and hashes all tables at sizes one through nine.
The largest table is about 178 MiB. Each matching-enumeration worker
loads the tables, and each size-ten frontier worker loads the size-nine
table. Choose a worker count appropriate for the RAM.

| Check | What it establishes | Expected result |
| --- | --- | --- |
| baseline | Size-ten diameter layer from the exact tables through size nine, the size-eleven upper bound, and witness checks | 198 size-ten permutations; 29,874,647 reduced occurrences at size ten, including 539 uses of 33 replayed scenarios; 128,532 distinct size-eleven predecessors; horizon eight excluded for C4, seven for beta4, and nine for beta5 |
| reverse | Case A of the size-thirteen upper bound | 5,357,596 classes certified; the first pass includes 15,700 one-move and 5,333,011 two-move adjacency certificates; 7,314 receive the final prefix check |
| matchings | Case B of the size-thirteen upper bound | 338,264,899 leaves certified in all 421 final jobs, with no fallback |
| cut | The second size-thirteen upper proof, starting with the separately enumerated diameter layer at size twelve | 2,045,771 classes, with 3,058 cycle-bound certificates and 2,042,713 one-move certificates |

Version 2 replays on Linux with GCC 14.2, Python 3.12 and `--jobs 8`
took `baseline` 1 min 01 s; `reverse` 30 s; `matchings` 10 min 32 s; `cut` 10 s.
The timings use prebuilt, hash-verified distance tables. The six catalog
regeneration drivers below are separate computations.

The input file `core/data/size10_scenarios.tsv` gives ten signed
values, a tab, and a list of moves separated by semicolons on each line.
For example, `R0:1` reverses the first marker and `T0:1:3` exchanges
the first marker with the next two. The checker applies every listed
scenario and tests the identity before using it to cover a reduced
occurrence at size ten.

The witness exclusions in `baseline` compile with
`RT_DIAMETER_NO_COVER` and use the no-patterns mode. They require the
bounds and exact tables described in Appendix A. The `cut` check uses
the cycle bound or a literal move and catalog membership after
contraction. It also checks the signatures and sizes of all catalog
orbits, which contain 69,199 signed permutations. This check takes completeness
of the size-twelve catalog as established by the work below.

## Rebuilding the size-twelve catalog

The six computations in Appendix B are in `catalogue/rounds/12` through
`catalogue/rounds/17`. Each directory contains the enumeration and decision
sources, its frozen inputs and a reference summary. The later frozen inputs
include the earlier seeds used by that computation. The original run
drivers also reconstruct associated pilot checks. These runs can use several
GiB of disk for intermediate files. Pass an absolute path to the complete
size-one through size-nine tables produced above.

```sh
tables="$PWD/build/tables"
python3 catalogue/rounds/12/src/reproduce.py --tables "$tables" --jobs 6
python3 catalogue/rounds/13/src/run13.py --tables "$tables" --jobs 6
python3 catalogue/rounds/14/src/run14.py --tables "$tables" --jobs 6
python3 catalogue/rounds/15/src/run15.py --tables "$tables" --jobs 6
python3 catalogue/rounds/16/src/run16.py --tables "$tables" --jobs 6 --complete-single
python3 catalogue/rounds/17/src/run17.py --tables "$tables" --jobs 6
```

On a MacBook Air M2 with eight cores, Python 3.14 and GCC 16.2, `--jobs 7`
took 1 min 34 s, 13 min 32 s, 6 min 30 s, 29 min 28 s, 28 min 22 s and
3 min 02 s for runs 12 to 17. The intermediate files took 3.3 GB, of which
2.2 GB in run 16.

The reconstructed list from the last driver is in that run's output
directory, as `catalogo12_completo.tsv`. The canonical coverage table
is in Appendix B. Each file in `catalogue/` is plain text and each
listed class is represented by a single signed permutation. The
`--verify-records` instructions in the original per-run READMEs refer
to the full historical logs. This compact archive supplies code, frozen
inputs, archived summaries and the reconstructed catalog. To generate
new logs use the commands above.

The `reference_classes` column in `catalogue/catalogo12_censo.csv`
records the earlier size-twelve counts used for comparison in the
historical run-17 audit. The coverage proof uses the complete list of
representatives and the enumeration and decision checks for each
signature.

## Size fifteen and the inverse rules

These two checks are new in version 4. Their sources are in `size15/` and
share no code with `core/src` or with the catalog computations.

```sh
python3 check_inverse_rules.py
python3 check_size15.py --jobs 6
```

| Check | What it establishes | Expected result |
| --- | --- | --- |
| check_inverse_rules.py | For every reduced permutation of sizes one through five, rules Q1, Q3, Q4 and Q5 of Appendix B recover the same orbits from every member of its dihedral orbit | No differing orbit for the four rules. As a control, one block order is omitted at a time, and the test then fails at sizes three through five. The exception is the order X3 X2 X1 of Q3, which is an orbit by itself |
| check_size15.py | Proposition 10: no size-fifteen permutation at distance eleven has a 2-cycle | 58,378,320 permutations generated from 2,673 seeds, counted with repetition; 41,740,267 of these occurrences with a move that creates at least two adjacencies; the others form 11,171,373 classes, all certified by a prefix of at most four moves |

The second check uses the exact tables, the size-ten layer and the
size-twelve catalog, so it depends on the completeness of both lists.
With six processors of a virtual machine on a MacBook Air M2, two runs took
3 min 25 s and 5 min 55 s. The first check takes about ten seconds.
The recorded outputs are `verification/inverse_rules_v4.csv` and
`verification/size15_v4.csv`, and each script compares its output with them.

## Counts of Case A before the filters

`python3 check_case_a_counts.py --jobs 6` repeats the counts of
Section 4.3 that precede the filters of `reverse`: 268,900,632 pairs of
inverse moves, 253,652,924 reduced results and 69,097,032 classes under
inversion and reflection. The proof does not use the last count. The
source is in `size13/` and shares no code with `core/src`. The run takes
about ten seconds with six processors and 2.3 GB of memory. The recorded
output is `verification/case_a_counts_v5.csv`.

## Other checks of the symmetries, partitions and size-twelve layer

Run these commands at the root of the extracted archive. The first three
checks do not require the BFS tables. The final command builds them if
necessary. Use an unoptimized Python interpreter so that assertions in
the historical verification scripts remain active.

```sh
python3 check_symmetries.py
python3 check_partitions.py
python3 catalogue/verify_orbits.py
python3 check_layer.py --jobs 7
```

* The symmetry test compares predecessor orbits for every reduced seed
  through size five. Each output row gives the size, number of reduced
  permutations and number of dihedral orbits.
* The partition test regenerates the patterns, verifies the 421 partition
  keys and checks the archived leaf counts and stopping limits. To repeat
  the full enumeration, run the main `matchings` command above.
* The orbit test verifies the disjoint orbits and compares the signature
  counts to the census. The layer check exhausts horizon eight on the
  complete list of 1,420 representatives using the baseline solver with
  family filters disabled. It requires 364 first moves per representative
  before grouping. This verifies the lower bounds for listed entries.
  Exhaustiveness of the list also requires the Appendix B computations.
* All article checks use the elementary bounds in Appendix A for witness
  exclusions. The six historical drivers have been adapted to remove an
  extra pruning test from their decision code. They can also use projections
  onto the witnesses certified in the baseline run. Search workloads, pilot
  results and log digests may differ from the archived runs. If a work
  limit is reached, the affected decision must be retried with a larger
  budget. A stopped search cannot certify an exclusion. In run 16 the
  size-fifteen step `exact15_2-6-8` allows 500 million transitions per
  decision, since one decision needs about 391 million.
* The files in `verification/` distinguish the runs made for each version. The historical summaries are retained
  as provenance. Only the main proof commands are included in `all`.
  Neither `all` nor `check_layer.py` reruns the six generation drivers.

## File names and columns

The archived input paths are retained for compatibility with the drivers.

| Term | Meaning |
| --- | --- |
| catalogo12_completo.tsv | Complete size-12 catalog. Each whitespace-delimited line contains an identifier, a signature and twelve signed integers. |
| catalogo12_censo.csv | Counts by signature, including empty signatures. |
| assinatura | Cycle signature. File tags use increasing lengths separated by hyphens. The paper gives them in decreasing order. |
| rodada | Enumeration run number in the Appendix B coverage table. |
| classes | Number of symmetry orbits. |
| permutacoes | Total number of signed permutations in those orbits. |
| diametrais | Diametral permutations or their representatives. |
| precedentes | Source files shared with earlier computations. |
| reexecucao | Recorded rerun. |

To verify the extracted files on Linux, use `sha256sum -c SHA256SUMS`
before running the programs. The manifest excludes generated outputs.
