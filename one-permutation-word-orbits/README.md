# Counting Word Orbits of One Permutation

*Deterministic approximation, exact weights and bit-flip quotients*

Nuutti Kuosa · [hexagon:2612.01819v1](https://hexagonmath.org/2612.01819v1) · 13 December 2026

The [reproduction package cited in the paper](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/3b1cc81551078e82d8c3cf05a05865edf31d623e/one-permutation-word-orbits)
reproduces the finite checks in Section 9. The 14 Python files and the
three-case input file in [anc/](anc/) accompany the published paper and are unchanged from the
[earlier package](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/c435e56730bf4ed103367c9e019fc62730505006/one-permutation-word-orbits).
To see the algorithm
behind Theorem 7, start with `histogram(cycles, L)` in [audit_orbits.py](anc/audit_orbits.py).
Its table counts distinct powers by the pair (cycle loss, number of moved positions).

## Run the checks

From the repository root, enter this directory once.

```sh
cd one-permutation-word-orbits
```

From this directory, run the two short checks or the complete suite.

```sh
python -B verify.py --quick
python -B verify.py
```

Tested on Windows with CPython 3.12.16 using only the standard library.
Keep assertions enabled. Do not use `-O` or set `PYTHONOPTIMIZE`.
Allow several minutes for the complete run. The driver checks the 15 file hashes,
supplies the five `--large` flags listed below, and compares each program's output
line by line with [expected/](expected/). A successful full run ends with
`Matched 14 expected outputs.` The quick run checks `joint.py` and `movement.py`
and ends with `Matched 2 expected outputs.`

The ancillary scripts produce 13 outputs because `approx_checks.py` runs
`adversarial.py` as part of its check. The fourteenth output comes from
the supplementary check below.
Keep [moments.json](anc/moments.json) with the programs. It gives the three labelled
test graphs and precisions used by `ordered_moments.py`. The checks run offline.

To examine an individual calculation, run, for example,

```sh
python -B anc/audit_orbits.py
python -B anc/symmetric_dp.py --large
```

To verify the ancillary files separately on systems with GNU coreutils, run
`sha256sum -c anc-sha256.txt` from this directory. The manifest uses LF line endings.
The same manifest can be checked against the extracted manuscript package.

## Supplementary check

The full run includes [the supplementary check](checks/check_r6.py). This additional
script lives outside the article’s `anc/` directory. Run it separately with
`python -B checks/check_r6.py` and compare with [its reference output](expected/check_r6.txt).

For Lemma 3 the script checks the coordinate change and quotient circuit
for one representative of every odd cycle type on 1 to 11 bits, every
choice of flipped output and every word. It checks 428,570 cases there
and another 491,520 for a relabelled 15-cycle. It also checks 160 modular
examples and projection order for Lemma 4, and all 96 integers in the
initial matching interval of Theorem 9.

## Expected results for the ancillary scripts

| Paper | Program in `anc/` | Selected check |
| --- | --- | --- |
| Sections 2–3 | `symmetric_dp.py --large` | 1,600 comparisons against direct inversion and 1,551,801 histograms. |
| Lemma 4 | `ordered_moments.py` | 31 ordered moments on a triangle, path and star. Residues 177, 2,657 and 4,961. |
| Sections 4–5 | `degree.py --large` | 168 untruncated orbit inversions and 3,000 normalization checks. |
| Sections 4–5 | `structure.py --large` | 10,504 prime-labelled evaluations and 7,418,537 enumerated independent sets. |
| Section 5 | `marked.py --large` | Counts 13, 35 and 81 for each of the two subdivision lengths. |
| Corollary 6 | `joint.py` | 47,790 turns on 46 graphs. The opening triangle has 92 fixed-point-free powers out of 105. |
| Theorem 7 | `audit_orbits.py` | 13,478 budgets across 2,713 cycle types, plus 170 mixed and stress cases. |
| Theorem 7 | `independent_orbits.py` | Direct action on 497,042 words across 271 cycle types gives 120,217 orbits in total. |
| Section 6 | `approx_checks.py` and `adversarial.py` | 955 histogram comparisons, 2,000 relative error checks and 695 prime-power comparisons. |
| Section 6 | `verify_approx.py` | 9,295 cycle types and 412,353 turns. Also checks the simpler truncation by order. |
| Theorem 8 | `weight.py --large` | 56 independent-set threshold comparisons. |
| Theorem 9 | `hamming.py` | 12 split graphs. Both interval checks for the four-vertex complete graph give only k = 1. |
| Corollary 10 | `movement.py` | 2,139 powers, including 1,081 with only odd cycles. The opening example has movement 24. |

The checks overlap. Some programs represent long rings by their lengths and use
integer counts or path sums without allocating every wire or binary word. The
paper measures the explicit permutation size by the sum of the lengths. The
logarithms printed at the end of `approx_checks.py` are rounded illustrations.
The inequalities tested there use exact arithmetic. These finite computations
do not establish the asymptotic time, space or hardness results.

The software and data use the repository's
[CC0 1.0 license](../LICENSE). See [CITATION.cff](CITATION.cff) for citation details.
