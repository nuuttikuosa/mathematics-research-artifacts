# When Does Approximation Save Space in DNNFs for Affine Systems?

Nuutti Kuosa · [hexagon:2612.02143v1](https://hexagonmath.org/2612.02143v1) · [Reproduction package](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/affine-dnnf-v1.0.0/affine-dnnf-reproducibility) · 14 December 2026

These nine offline checks reproduce numerical bounds and test finite cases
of the paper's constructions. Start with [parameters.py](checks/parameters.py)
for the four separation exponents or [splits.py](checks/splits.py) for a
small example in which the number of coordinate splits exceeds the largest
number of accepting traces on any false positive.

## Run the checks

Use Python 3.10 or later. The programs use only the standard library.
The checks were tested on Windows with CPython 3.12.16. From the repository
root, enter this directory and run the complete suite.

```sh
cd affine-dnnf-reproducibility
python -B run_checks.py
```

The last line should read `9/9 checks passed.` The runner first checks
all 23 entries in [SHA256SUMS](SHA256SUMS), then compares each program's
standard output with the corresponding file in [expected/](expected/).
It normalizes line endings for output comparison. The hashes cover exact
file bytes with LF line endings. A mismatch or failed check gives a nonzero
exit status. No external data or random seed is needed.

- `python -B run_checks.py --quick` runs the parameters, trees and splits
  checks. The final line is `3/3 checks passed.`
- `python -B run_checks.py --jobs 1` runs the full suite serially. The default
  is three workers.
- `python -B checks/splits.py` prints the two incidence tables directly.
  Each of the other programs can also be run on its own.

## Reading the results

| Manuscript | Program | What the check compares |
| --- | --- | --- |
| Sections 2–3 and Appendix A | [trees.py](checks/trees.py) | Builds canonical truth tables on 2,845 trees for all 373 nonempty affine sets on zero to four bits. Checks the gate and wire counts and the boundary cases with zero or one essential bit. A separate enumeration checks the minimum AND count for 215 targets with at most three essential bits. Both parity cosets on five and six bits add 2,100 trees. |
| Section 3.2 | [traces.py](checks/traces.py) | Compares the trace dynamic program with explicit completion and pruning on 1,792 circuit and matrix combinations. There are 19,968 accepting word and proof pairs. The examples include unsatisfiable alternatives and gaps above the output. |
| Section 7.1–7.2 | [selected.py](checks/selected.py) | Two six-variable circuits share product gates and use repeated columns. For both choices of representative, the program tests the one-split bound and the weighted cost of selected trees. It checks 2,312 gate subsets and 128 proof selections in total. |
| Section 8 and Appendix B | [parameters.py](checks/parameters.py) | Uses rational bounds on logarithms to check both parameter choices for both constructions. Checks the leading coefficients in the size, error and split bounds and the arithmetic giving the recompilation exponent 168/65. |
| Section 8.4 and the CNF consequence | [sparse.py](checks/sparse.py) | Enumerates 266,432 extended assignments across 144 systems. Checks row and column weights at most three, unique lifts, the relaxed terminal checks, and CNF equivalence with at most three occurrences per polarity. |
| Sections 8.5–8.7 | [splits.py](checks/splits.py) | Enumerates the boxes and counts distinct words, traces, splits and candidates for reduced versions of I and II. Checks the per-split incidence identity and the candidate injection for each false word. |
| Section 4.1 and Appendix B | [entropy.py](checks/entropy.py) | Enumerates 10,015 pairs of a three-bit affine target and an accepted set meeting it. Checks 21,267 three-factor bounds and 1,373,318 weighted triple inequalities, including empty blocks and cutoffs 2 and 4. In an eight-bit example both cutoffs discard exactly the origin. |
| Appendix C | [deterministic.py](checks/deterministic.py) | For 43 choices of the dimensions with 3 ≤ k ≤ 6, compares direct enumeration with the disjoint coset union and verifies recall, precision and the number of terms. |
| Appendix D | [ambiguity.py](checks/ambiguity.py) | Checks 9,741 choices of the trace cap and error, all fibres of the statistic over three finite fields, and two reduced examples that enumerate binary cylinders before encoding. |

The counts in the table refer to different experiments and can overlap.

## Numerical bounds

The [parameter output](expected/parameters.txt) uses the 32-term logarithm
expansion and tail estimate in Section 8.1. All comparisons use fractions.
The last column is the excess of the lower coefficient for
$\log_2(J_*/B_{\max})$ over $(4+3\rho)/20$, with the concavity estimate
used in the final proof.

| $\gamma$ | I, general | II, two OR levels | Error at most | Split margin |
| --- | ---: | ---: | ---: | ---: |
| 0.056677 | 1.038512 | 1.028338 | $S^{-1/41000}$ | 0.00928599885 |
| 0.056727 | 1.038546 | 1.028363 | $S^{-1/5000000}$ | 0.00918599885 |

The middle columns give the rounded-down powers of the approximating
circuit size in the lower bound for exact size. Their derivation assumes
the asymptotic estimates in the paper. The program checks the numerical
implications, including the strict margins.

## A small example of overlapping boxes

Here $M$ counts target words, $F$ counts distinct false positives and
$F_*$ counts all accepting traces on false positives.
$J_*$ counts the chosen splits and $B_{\max}$ is the largest number of
accepting traces on one false positive. The [reference output](expected/splits.txt)
gives the following counts.

| Reduced construction | Boxes | $M$ | $F$ | $F_*$ | $J_*$ | $B_{\max}$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| I | 256 | 1,024 | 768 | 1,024 | 3 | 2 |
| II | 4,096 | 16,384 | 12,288 | 16,384 | 3 | 2 |

In each case every true word has one trace. The mean false multiplicity
is $4/3$, so $(F/M)\min\{J_*,F_*/F\}=1=2^t-1$ with $t=1$.
The program fixes $r=3$, $k=t=1$ and $\xi=0$. It keeps the cross-group
coordinates and the fourth block in II. It omits detectors, helper
extensions, copies and padding. It checks the incident cuts at the
chosen product directly. The experiment does not sample the large codes
of Theorem 2 or demonstrate an asymptotic size separation.

## Scope and source identity

These checks test finite instances and arithmetic. They do not prove the
entropy inequalities, the probabilistic existence statements or the
asymptotic circuit bounds. The sparse sampler in the manuscript requires
$r\ge 4\cdot10^{20}$ and sufficiently large admissible dimensions.
The programs do not implement a general DNNF compiler.

The paper cites the [tagged reproduction package](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/affine-dnnf-v1.0.0/affine-dnnf-reproducibility).
The first two rows below identify the original submission ZIP and its
`main.tex`. Hexagon repackaged the [published source](https://hexagonmath.org/src/2612.02143v1)
without changing `main.tex`. To verify that download and run the checks, use

```sh
python -B run_checks.py --source path/to/hexagon-2612.02143v1-source.zip
```

The runner also accepts two earlier drafts. One links directly to a Git
commit and the other predates the Reproducibility section.
All three share the same mathematical text, nine checks and expected outputs.

To verify the exact submission archive and run the checks, use

```sh
python -B run_checks.py --archive path/to/HEXAGON_UPLOAD.zip
```

The `--archive` option requires the SHA-256 of both the ZIP and its
root-level `main.tex` to match the same snapshot. To verify just the
source, use `--source path/to/main.tex` or `--source path/to/HEXAGON_UPLOAD.zip`.
With a repacked ZIP, `--source` reports a source-only match if the bytes
of `main.tex` are intact. Both modes require a unique root-level `main.tex`
in a ZIP. Neither option is needed to run the nine checks.

| Snapshot | File | SHA-256 |
| --- | --- | --- |
| Hexagon 2612.02143v1 | `HEXAGON_UPLOAD.zip` | `8be7a6bd956406bdf57201ed84f92378865037838a29342e0950c8943cbb1782` |
| Hexagon 2612.02143v1 | `main.tex` | `11057cf9d967754ad07c401cdd21e7c48dd5da782b19c0bdb251f9e300c458fb` |
| Draft with commit link | `HEXAGON_UPLOAD.zip` | `83be8658f74ca58d3360886ea86da7b4642a78b91d6079b68e1ce7ae47b37807` |
| Draft with commit link | `main.tex` | `fb4c55581114a34814bbefdecb5356d56429d7b3f11ce3a512b751e0a28925f0` |
| Earlier draft | ZIP archive | `17cc18b1471aa50496b495b70f25958fba668d4d8ac1aa12f53815b987ec9b8c` |
| Earlier draft | `main.tex` | `49bd7b33b885254fbcb9681a85e5eb4407a7d7beb5c6650f77a734ea0c2ad1bd` |

See [CITATION.cff](CITATION.cff) for citation details. The software and
data use the repository's [CC0 1.0 license](../LICENSE).
