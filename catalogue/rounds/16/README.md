# Size-twelve catalog, run 16

The driver covers four signatures with two cycles and the single-cycle
signature at size twelve. The single-cycle check combines the positive
branch with inverse generation from supersets of the necessary
size-eleven seeds. The `--complete-single` flag runs the remaining
single-cycle computation. The binary cycle patterns can take roughly
1 GiB of disk.

## Recompute

Run from this directory with Python 3.11 or later and a C++20
compiler. Set `--tables` to the absolute path of the exact binary
tables `dist_1.bin` through `dist_9.bin` produced by the main archive;
the driver checks their hashes. With GCC installed under a versioned
name, select it with `--cxx`.

```sh
python3 src/run16.py --tables /absolute/path/to/tables --jobs 6 --complete-single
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
