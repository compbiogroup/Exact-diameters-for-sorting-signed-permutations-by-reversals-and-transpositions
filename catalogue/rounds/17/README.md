# Size-twelve catalog, run 17

The driver covers the final three size-twelve signatures and
combines their results with the frozen lists in `data/prior12/`. The
output `catalogo12_completo.tsv` contains one representative per orbit.
The driver also reconstructs the associated size-fifteen pilot checks.
The historical hashes in `results/reexecucao.json` describe the
original replay. The summary digest is recorded separately because the
comparison fields were renamed for this distribution.

## Recompute

Run from this directory with Python 3.11 or later and a C++20
compiler. Set `--tables` to the absolute path of the exact binary
tables `dist_1.bin` through `dist_9.bin` produced by the main archive;
the driver checks their hashes. With GCC installed under a versioned
name, select it with `--cxx`.

```sh
python3 src/run17.py --tables /absolute/path/to/tables --jobs 6
```

Use `--build` to choose an output directory. The `data/` directory
contains the frozen seeds and other inputs. The expected counts are
recorded in `results/summary.json`. Intermediate search logs are
created by the run, and the recorded-certificate modes of the original
drivers require the corresponding full logs.

A word file lists an identifier, its cycle signature, and the signed
markers separated by spaces. A scenario uses cuts numbered from zero.
`R` denotes a reversal and `T` a transposition. A decision marked
`found` has an upper certificate, `deferred` passes to another search,
and `excluded` marks exhaustion of the stated horizon.
