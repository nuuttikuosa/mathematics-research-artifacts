# Generation and indexing near functional digraphs

**Nuutti Kuosa.** Exact excess, implicit weighted alphabets, and complete backgrounds.

## Published papers

| Published version | GitHub snapshot cited in the paper |
| --- | --- |
| Main paper [hexagon:2611.01515v1](https://hexagonmath.org/2611.01515v1) | [Main paper files](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/functional-digraphs-r22/functional-digraphs) |
| Technical appendices [hexagon:2611.01504v1](https://hexagonmath.org/2611.01504v1) | [Technical appendix files](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/functional-digraphs-r21/functional-digraphs) |

## Later manuscripts in this directory

The [later reproduction package](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/functional-digraphs-r24/functional-digraphs)
includes editable sources, reference implementations and finite checks.
The bundled PDFs incorporate changes made after the two Hexagon deposits.

- The [main manuscript](pdf/main.pdf) clarifies how the linear-delay
  derivation uses an accelerated implementation of the original candidate scan.
- The [technical appendices](pdf/technical-appendices.pdf) add a reciprocal
  citation to the main paper. They give complete proofs, cost analyses and examples.
- [Reading and source guide](docs/READING_GUIDE.md): the relation between the
  main results, appendices and editable source files.

The main paper explains which questions about functional-digraph generation
are answered by earlier literature, which conclusions require a further
combination of known tools, and where graph-specific arguments enter. The
technical companion gives the full arguments and their precise limitations.
Historical priority of the combined results is not asserted.

## Reproduce the checks

Use Python 3.11 or later; the mathematical check suite uses only the standard
library. From this folder:

```console
python -I -B -S code/run_checks.py
```

See [the code guide](code/README.md) for the selected tests, output locations,
limits and command-line options. Results and generated numerical records are
provided under `verification/`. Each check is a finite semantic comparison;
passing it does not prove an asymptotic bound or historical novelty.

The optimized E4 generator and the general-parameter graph index have not
been implemented. The included bracelet and graph programs are bounded
reference implementations. They must not be described as benchmarks of the
full E4/E6 algorithms. The periodic-language checks concern the explicitly
defined finite-word interpretation; they do not establish an execution error
in every implementation of the older published bracelet recursion.

## Build or edit the papers

To compile the manuscripts included here, install Python and Tectonic or a
TeX distribution with XeLaTeX and latexmk. Then run the build script.

```console
python tools/build_papers.py
```

See [build instructions](docs/BUILD.md) for the alternative engine and
cross-document reference handling. The build writes to `build/`; it does not
overwrite the release PDFs. Original fragments are under `manuscript/`;
`assembled_main/` and `assembled_supplement/` are generated compilable inputs.

## Cite and reuse

[CITATION.cff](CITATION.cff) and [CITATION.bib](CITATION.bib) cite both
published Hexagon versions. For the software, cite the snapshot you used.

The original materials in this package, including the manuscripts, program
source and reference outputs, are released under **CC0 1.0 Universal**, matching
the license used by the repository's other packages. See [LICENSE](LICENSE).
Citations to earlier research do not transfer rights in those third-party works;
their PDFs and source repositories are not redistributed here.

