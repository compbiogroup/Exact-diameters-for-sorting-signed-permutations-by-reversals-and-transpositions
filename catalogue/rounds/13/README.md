# Size-twelve catalog, run 13

The local 3-cycle closures and the complementary matching
enumeration give 1,026 size-twelve classes of signature (7,3,3),
containing 51,441 words. The driver also replays the companion
size-fifteen predecessor check.

## Recompute

Run from this directory with Python 3.11 or later and a C++20
compiler. Set `--tables` to the absolute path of the exact binary
tables `dist_1.bin` through `dist_9.bin` produced by the main archive;
the driver checks their hashes. With GCC installed under a versioned
name, select it with `--cxx`.

```sh
python3 src/run13.py --tables /absolute/path/to/tables --jobs 6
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
