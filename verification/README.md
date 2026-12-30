# Verification history

The files main_checks.json and archived_catalogue_round_17_audit.json are historical records supplied with v2. The v3 checks reran baseline, reverse (5,357,596 classes) and cut (2,045,771 classes). The v3 layer check used the baseline executable with seven round-robin partitions of the catalog and the audit in check_layer.py. The symmetry and partition outputs are in the corresponding v3 text files. The Case B patterns were regenerated and the archived partition records checked. The full Case B enumeration and the six catalog discovery runs were not repeated for v3. The six modified decision programs passed C++20 syntax checks. The layer test verifies all listed lower bounds, not catalog completeness.

After those notes were written, the full Case B enumeration and the six catalog computations were rerun with the v3 programs on 14 December 2026, on a MacBook Air M2 with eight cores. Case B certified 338,264,899 leaves in 421 jobs (25 min 18 s with `--jobs 7`). The six computations reproduced the archived summaries and the list of 1,420 classes. The programs of the main proofs and of the catalog are unchanged in v4 and v5.

The v4 files are `inverse_rules_v4.csv` and `size15_v4.csv`, the outputs of `check_inverse_rules.py` and `check_size15.py`. In the first, `recovered` adds the numbers of recovered orbits over the dihedral orbits of seeds, and `differing_orbits` counts the seed orbits whose members do not all recover the same set.

The v5 file is `case_a_counts_v5.csv`, the output of `check_case_a_counts.py`.
