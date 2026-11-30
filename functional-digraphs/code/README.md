# Reference programs and bounded checks

These files accompany *Generation and indexing near functional digraphs* and
its technical companion (r18, 30 November 2026). They are reference implementations
and finite comparison programs. `SOURCE_PROVENANCE.json` records their
delivered relative paths and source hashes. The dated directories under `archived/`
are retained because the isolated six-test suite resolves its dependencies
through that layout; they are not additional manuscript versions to publish.
The supported commands are the top-level runner and its listed tasks. Some
archived support modules retain separate standalone stress-test entry points
whose extra tools are not part of this dependency closure; importing the
functions used by the supported suite does not run those entry points.

## Run the checks

Python 3.11 or later and its standard library are sufficient; no packages or
network connection are needed. The included verification records identify the Python version and exact tested source hashes.
From the `functional-digraphs` package directory:

```sh
python -I -B -S code/run_checks.py
```

The runner copies the source tree to a temporary directory, runs twelve
bounded tasks in isolated interpreters, and saves `code/results/summary.json`,
captured output, and generated numerical records. It does not change the
checked source files. The archived task runs six separate checks internally.
Each task has a 300-second timeout; runtimes depend on the machine.
The measured durations in `verification/code-checks.json` describe this
bounded suite and are not algorithmic performance guarantees.

```sh
python -I -B -S code/run_checks.py --quick
python -I -B -S code/run_checks.py --only bracelet_sparse
python -I -B -S code/run_checks.py --timeout 600
```

`--quick` omits only the broader periodic-language sweep. Results generated
by a rerun are local outputs, not manuscript source files.

## Coverage and limits

| Directory | What it checks | What it does not establish |
|---|---|---|
| `archived/` | E1 compact-state finite models; E2 fixed-content and capped-LCP support; E3 mutable adjacency arrays; E5 exact extremal kernel class sets through k=6. | Packed-bit bounds, global amortization, or complexity of every imported historical support routine. |
| `e4/` | The two-path projection example, bounded labelled graph reductions and candidate sets, and heavy-order marked-spine normalization. | The optimized nearly linear generator is not implemented. Reference canonization uses explicit strings, permutations and full copies. |
| `e6/` | The complete small directed graph indexing example, and centroid-based free-tree count/rank/unrank with degree caps. | A general-parameter graph index is not implemented. Small exhaustive catalogues are reference oracles. |
| `bracelets/` | Sparse implicit weighted bracelet threshold evaluation, count/rank/unrank, and matrix-renewal evaluation; direct orbit checks and huge ordinal alphabets. | Finite tests do not prove the full asymptotic bit-time/bit-space bounds. Instrumented arithmetic counts are not machine-space measurements. |
| `residuals/` | Exact residual repair, both original finite-word state witnesses, and the exponential family of distinct completion columns. | The explicit residual trie enumerates exponentially many tails and does not retain the sparse E6 resource bounds. These checks are not a lower bound for every counting algorithm. |
| `periodic/` | Classical border structure, the numerical omission criterion, canonical images, and the prefix-compatible comparison variant. | This defined finite-word comparison interpretation is not by itself a correctness counterexample to every interpretation or execution of the older published recursion. |

`bracelets/explore_canonical_threshold.py` supplies the `ceiling` reference
helper used by the renewal test. Its larger exploratory sweep is not run by
the default suite; it is retained as the exact helper dependency. The main
renewal code works at the original arbitrary threshold and explicitly checks
that replacing a threshold is not valid for every trace coefficient.

PASS means only that the stated finite assertions completed. These programs
are not formal proof-assistant verification, peer review, or evidence of
historical priority. Correctness and complexity claims are those of the
manuscripts with their stated hypotheses and cost models.

The mathematical algorithms are documented in the accompanying manuscripts.
Use the supplied runner and its selected bounded configurations; not every
historical standalone stress driver of an imported support module is included.
The source inventory and dependency ledger identify the packaged programs.
