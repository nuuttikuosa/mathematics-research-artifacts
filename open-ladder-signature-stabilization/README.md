# Exact Stabilization of Tree-Decomposition Signatures in Open Ladders

These are the five Python scripts for the 10 December 2026 Hexagon submission
package of Nuutti Kuosa’s paper. They check finite witnesses, allocation
counts, and the two-track treewidth comparison. The paper gives proofs for
all track counts.

The files in [anc/](anc/) are byte-for-byte copies of the ancillary scripts
in `HEXAGON_UPLOAD.zip` (SHA-256
`1d127d3d35efca3a10e282c368fc4f61e54d2111ed8dab52975c639a90b8573a`).

## Run the checks

From this directory, run the following commands with Python 3.10 or later.
All five scripts use only the standard library. The results below were
reproduced on Windows with CPython 3.12.16 and assertions enabled (the default).

```sh
python anc/verify_small.py
python anc/verify_source_tree.py 7
python anc/verify_row_target.py 7
python anc/verify_chaplick_shift.py
python anc/reverse_check.py 5
python anc/reverse_check.py 6
```

## Expected results

| Command | Result |
| --- | --- |
| `verify_small.py` | For 2, 3, 4 and 5 tracks, the tuples (retained vertices, torso edges, witness bags, largest bag size) are `(6,8,5,3)`, `(10,23,6,5)`, `(16,47,7,7)` and `(23,79,12,9)`. The final line is `All pinned sweeps and rejection certificates verified.` |
| `verify_source_tree.py 7` | `tracks=7 cells=12 retained=91 edges=156 witness_bags=156 max_bag=13 request_positions=12 leaves=3` |
| `verify_row_target.py 7` | `p=7: verified the pinned sweep and all 128 target torsos.` |
| `verify_chaplick_shift.py` | For `t=3,4,5,6,7`, the respective treewidth pairs are `(3,4)`, `(4,5)`, `(5,6)`, `(6,7)` and `(7,8)`. The first width in each pair is for the three-cell host and the second for the four-cell host. |

The small checker also reconstructs all 50 cells of the five-track diagram
and compares them with the transcription of the diagram built into the script.

`reverse_check.py` prints one JSON record per left pivot. Add the
`histogram` arrays entry by entry. Entry `d`, starting at zero, counts
allocations whose smallest branch error is `d`. The `bad` field counts
allocations in which every branch exceeds the allowance of `p-3`.

| Tracks | Sum of histograms | Sum of `bad` |
| --- | --- | --- |
| 5 | `[15264, 7906, 466, 2, 0]` | 2, both at pivot 3 |
| 6 | `[267220, 137368, 8270, 276, 0, 0]` | 0 |

At five tracks the two exceptional allocations have minimum error 3 and
the allowance is 2. At six tracks every tested allocation has a branch
within the allowance of 3.

The scripts were developed with AI assistance under the contributor’s
direction and use the repository’s [CC0 1.0 license](../LICENSE).
