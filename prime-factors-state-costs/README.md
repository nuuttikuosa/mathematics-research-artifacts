# Prime Factors, Optimal State Costs and a Tree-Diameter Classification for Explicit Permutation Division

Nuutti Kuosa · [hexagon:2612.02103v1](https://hexagonmath.org/2612.02103v1) · 14 December 2026 · [Reproduction package](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/050dc02c1a85605804622f007482683711e97b6e/prime-factors-state-costs)

This directory reproduces the finite checks in Section 10. For the one-way reduction
in Corollary 14, start with [restricted_counts.py](checks/restricted_counts.py).
It enumerates the quotient classes for the double stars and the star control.

## Run the checks

From the repository root, enter the article directory once.

```sh
cd prime-factors-state-costs
```

From this directory, choose a quick run or the full suite.

```sh
python -B run_checks.py --quick
python -B run_checks.py
```

Tested offline on Windows with CPython 3.12.16 using only the standard library.
Keep assertions enabled. Use `python -B run_checks.py --jobs 1` for a serial run.
The default is three workers. The full run took about 41 seconds on the test machine.

Both commands verify the 24 SHA-256 hashes in [SHA256SUMS](SHA256SUMS).
The runner then compares each program's standard output with the corresponding
file in [expected/](expected/), normalizing line endings. A failed check, a changed
file or an output mismatch gives a nonzero exit code. The scripts that sample
instances use fixed seeds. For exact comparisons use the tested Python version.

The quick run covers the two-line example, pruning and restricted counts. It ends
with `3/3 checks passed.` The complete run prints eleven PASS lines and ends with
`11/11 checks passed.` To see individual counts, run
`python -B checks/restricted_counts.py` from this directory. On systems with GNU
coreutils, `sha256sum -c SHA256SUMS` also verifies the files.

## What to compare

| Program | Selected reference results |
| --- | --- |
| [check_pair.py](checks/check_pair.py) | The two-line example has 30 matrix columns, rank 28 and two quotient classes. |
| [core_routes.py](checks/core_routes.py) | 96 permutation layouts and 102 formula layouts. The latter use 812,358 active lines. A weakened lane rule merges four signals. |
| [core_oracle.py](checks/core_oracle.py) | Each one-centre example checks 43,819 partitions. Six four-line examples give counts 16, 8, 14, 8, 0. Negative controls exhibit extra solutions when guard or bundle conditions are dropped. |
| [power_inverse.py](checks/power_inverse.py) | The three-root example with three primes per anchor gives 8, 4, 7 and 0 solutions. |
| [outside_blocks.py](checks/outside_blocks.py) | Direct quotient counts match the products of block counts for 17 choices of divisor and mass. |
| [pruning.py](checks/pruning.py) | 300 cases retain 7,350 leaves. Every retained leaf is necessary for its witness. |
| [check_numerical_U.py](checks/check_numerical_U.py) | 18,180 signed basis products agree with the free-index test. |
| [check.py](checks/check.py) | 10,516 targets checked against direct histogram enumeration. The ordinary and free-coordinate encodings each give 8,696 models in total. |
| [d3_kernel_check.py](checks/d3_kernel_check.py) | 5,760 local cells and 1,296 tag and cutoff cases with the central edge. The script also checks two disjoint stars and shared leaves. |
| [tree_checks.py](checks/tree_checks.py) | 32,767 nonempty edge sets on six labelled vertices, 2,213,362 cover pairs, 78 tagged combinations including 50 with count zero. Two repeated-tag controls. |
| [restricted_counts.py](checks/restricted_counts.py) | Counts 4, 8, 16 and 32 for 2–5 leaves, extended to 64 and 128 for 6 and 7 leaves. With both leaves 7 and 11 at centre 3 the count is 144. |

Keep [compile_blocks.py](checks/compile_blocks.py) beside `check.py` and
`check_numerical_U.py`. The two programs import it as a local module.

## How the restricted count is checked

For each number of leaves from 2 to 7, the program takes the first primes above
5 in increasing order. Each nonempty proper prefix attaches to centre 3, and
the remaining leaves attach to centre 5. This gives 21 splits in total, including
the ten reported for 2–5 leaves in the paper.

The test uses the anchor projection identity. At a leaf prime `t`, the projection
through the 15-cycle fixes a multiplicity of 30 at length `15t`. The script
enumerates all possible preimages at lengths `t`, `3t`, `5t` and `15t`. It checks
that different leaves have disjoint image rows for each fixed anchor, filters
the candidates using all projections, and multiplies every combined histogram
by the full divisor. It counts distinct histograms before comparing the answer
with the formula. This calculation is independent of the row and column
parameterization in Lemma 11.

## Scope and citation

The programs operate on cycle histograms. They do not expand the large successor
tables or implement the entire reduction from a prime-power input through a
Boolean formula to a double star. The finite examples test parts of the proofs.
They cannot establish asymptotic complexity bounds.

See [CITATION.cff](CITATION.cff) for citation details. The software and data in
this directory use the repository's [CC0 1.0 license](../LICENSE).
