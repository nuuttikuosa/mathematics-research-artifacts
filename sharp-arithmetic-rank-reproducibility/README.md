# Sharp Arithmetic Rank Bounds and Exact Quasipolynomial Counting for Explicit Permutation Division

Finite checks for Nuutti Kuosa’s paper [hexagon:2612.01496v1](https://hexagonmath.org/2612.01496v1).
The eight files under [anc/](anc/) are byte-for-byte copies of the Python
scripts included in the Hexagon source package. Their hashes are in
[anc-sha256.txt](anc-sha256.txt). The separate [equality check](checks/equality.py)
covers Section 3.3.

## Run the checks

From this directory, with assertions enabled, run

```sh
python -B verify.py
```

Tested on Windows with CPython 3.12.16. Only the standard library is needed.
Do not set `PYTHONOPTIMIZE` or use `-O`. Allow several minutes for exhaustive
enumeration. Before running any program, the driver checks the names and
SHA-256 hashes of all eight scripts against [anc-sha256.txt](anc-sha256.txt).
It stops on missing, unexpected or duplicate entries and on any hash mismatch.
It then compares the scripts' parsed JSON or JSON Lines output with
[expected/](expected/). For the additional check, it compares the output
with [checks/equality.txt](checks/equality.txt) line by line.
A successful run ends with

```text
All eight ancillary outputs and the separate equality check matched.
```

To inspect one result, run e.g. `python -B anc/interpolation.py`.
Keep the scripts together because some import one another. On a system with
`sha256sum`, verify the paper scripts with `sha256sum -c anc-sha256.txt`
from this directory.

## Expected results

| Script | What to look for |
| --- | --- |
| `check_count.py` | 9,520 input and threshold combinations including 4,760 negative controls. The 8,190-state example has six quotient classes. |
| `interpolation.py` | 1,720 comparisons with direct enumeration and four worked examples. The total is 32,760 grid points. |
| `audit_enum.py` | 13,909 distinct solvable pairs including 1,131 with multiple quotients. Five thresholds give 69,545 comparisons. |
| `test_rank.py` | 44 parameter choices for the extremal family, 14 expanded product checks and 1,000 abstract systems. |
| `test_fibres.py` | Aggregation and direct search agree on six three-heavy-row examples. |
| `check_controls.py` | The four-row obstruction and the cyclic family at k = 6, 8, 10, 12. |
| `local_weights.py` | All nonempty subsets of each Boolean cube for 1 ≤ s ≤ m ≤ 4. |
| `second_cells.py` | Five threshold grids of shapes (3,3), (4,3), (5,3), (4,4) and (3,3,2). |
| `checks/equality.py` | The additional check of minimum supports and alternating signs yields 28, 12, 1, 120, 100, 20, 1 for the seven recorded parameters. |

The tests overlap, so their counts should not be added. Some examples use
cycle histograms and report the mathematical number of states without
allocating an array of that length. The programs store small local lists
and do not implement the fixed-dimension integer solver. The finite checks
support the examples and identities. They do not establish the asymptotic
time or space bounds.

The software and data use the repository’s [CC0 1.0 license](../LICENSE).
