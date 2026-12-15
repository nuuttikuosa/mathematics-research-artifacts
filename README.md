# Mathematics research artifacts

The table lists reproduction instructions and materials for projects by Nuutti Kuosa. The paper links point to the versions listed below. For citation details, see the project’s `CITATION.cff`.

| Paper | Reproduction instructions |
| --- | --- |
| When Does Approximation Save Space in DNNFs for Affine Systems? ([hexagon:2612.02143v1](https://hexagonmath.org/2612.02143v1)) | [affine-dnnf-reproducibility](affine-dnnf-reproducibility/README.md) |
| Prime Factors, Optimal State Costs and a Tree-Diameter Classification for Explicit Permutation Division ([hexagon:2612.02103v1](https://hexagonmath.org/2612.02103v1)) | [prime-factors-state-costs](prime-factors-state-costs/README.md) |
| Counting Word Orbits of One Permutation. Deterministic approximation, exact weights and bit-flip quotients ([hexagon:2612.01819v1](https://hexagonmath.org/2612.01819v1)) | [one-permutation-word-orbits](one-permutation-word-orbits/README.md) |
| Sharp Arithmetic Rank Bounds and Exact Quasipolynomial Counting for Explicit Permutation Division ([hexagon:2612.01496v1](https://hexagonmath.org/2612.01496v1)) | [sharp-arithmetic-rank-reproducibility](sharp-arithmetic-rank-reproducibility/README.md) |
| Exact Stabilization of Tree-Decomposition Signatures in Open Ladders ([hexagon:2612.01073v1](https://hexagonmath.org/2612.01073v1)) | [open-ladder-signature-stabilization](open-ladder-signature-stabilization/README.md) |
| Quadratic Signature Chains in Planar Corridors and Radial-Geodesic Fans ([hexagon:2612.00822v1](https://hexagonmath.org/2612.00822v1)) | [planar-signature-chains-reproducibility](planar-signature-chains-reproducibility/README.md) |
| Generation and indexing near functional digraphs ([main: hexagon:2611.01515v1](https://hexagonmath.org/2611.01515v1), [technical companion: hexagon:2611.01504v1](https://hexagonmath.org/2611.01504v1)) | [functional-digraphs](functional-digraphs/README.md) |
| The Complexity of Factoring Sums of Cycles ([hexagon:2611.01191v1](https://hexagonmath.org/2611.01191v1)) | [factoring-sums-of-cycles](factoring-sums-of-cycles/README.md) |
| Division by Two Cycles in Binary and Explicit Representations ([hexagon:2611.01091v1](https://hexagonmath.org/2611.01091v1)) | [two-cycle-division](two-cycle-division/README.md) |
| How Many Cycle Lengths Can a Unique Quotient Require? ([hexagon:2611.00945v1](https://hexagonmath.org/2611.00945v1)) | [unique-quotient-cycle-lengths](unique-quotient-cycle-lengths/README.md) |
| Division of Explicit Finite Dynamical Systems Is NP-Complete ([hexagon:2611.00886v2](https://hexagonmath.org/2611.00886v2)) | [explicit-finite-dynamics-division](explicit-finite-dynamics-division/README.md) |
| Finding Two Connected Factors of a Finite Dynamical System in Quasipolynomial Time ([hexagon:2611.00849v1](https://hexagonmath.org/2611.00849v1)) | [finite-dynamics-factorisation](finite-dynamics-factorisation/README.md) |

For the two functional digraphs papers, the [package guide](functional-digraphs/README.md#published-papers) links each published version to the GitHub snapshot it cites and identifies the later manuscripts in this repository.

## Repository checks

[GitHub Actions](.github/workflows/repository-checks.yml) runs a short audit
on pushes to `main` and on pull requests. To run it locally, use Python 3.12
and an activated virtual environment at the repository root.

```sh
python -m pip install -r tools/requirements.txt
python -B tools/check_repository.py
python -B -m unittest discover -s tools -v
```

The [audit](tools/check_repository.py) compares versioned Hexagon links in
the table and package guides with each package's `CITATION.cff`. It also
checks links in Markdown files, pinned software URLs and file hashes in
the package manifests.
It runs offline after installation. Use each paper's instructions above to
reproduce the full calculations.

When adding a paper, list the primary paper first and any companion papers
in the same order in the table, package README and citation file. When adding
a manifest or changing the number of files it covers, update `MANIFESTS`
in the audit script and review the changed entries.

The scripts and data are available under [CC0 1.0](LICENSE).
