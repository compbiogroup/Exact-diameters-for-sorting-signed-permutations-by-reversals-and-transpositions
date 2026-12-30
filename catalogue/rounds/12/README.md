# Size-twelve catalog, run 12

The inverse 2-cycle reductions cover the eight signatures assigned
to run 12 in Appendix B. This run produces the six size-twelve classes of
signature (8,3,2). The driver also rebuilds the associated size-fifteen
checks, including a second implementation of the short prefixes.
It ends by replaying the recorded size-fifteen panels in
`results/signature15/` and `results/signature15_hard/`.
The main generated candidate file uses about 612 MB of disk.

## Recompute

Run from this directory with Python 3.11 or later and a C++20
compiler. Set `--tables` to the absolute path of the exact binary
tables `dist_1.bin` through `dist_9.bin` produced by the main archive;
the driver checks their hashes. With GCC installed under a versioned
name, select it with `--cxx`.

```sh
python3 src/reproduce.py --tables /absolute/path/to/tables --jobs 6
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
