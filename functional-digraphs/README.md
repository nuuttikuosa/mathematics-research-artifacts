# Generation and indexing near functional digraphs

**Nuutti Kuosa.** Exact excess, implicit weighted alphabets, and complete backgrounds.

This r24 package clarifies that the main paper's linear-delay derivation
uses an accelerated implementation of the original candidate scan.
It retains the r23 technical companion with its reciprocal archive
reference, editable sources, and a
curated set of reference implementations and finite checks. It is the `functional-digraphs/` folder of
[mathematics-research-artifacts](https://github.com/nuuttikuosa/mathematics-research-artifacts).
The versioned reproduction snapshot is [functional-digraphs-r24](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/functional-digraphs-r24/functional-digraphs).
The main paper has been submitted to Hexagon as [hexagon:2611.01515](https://hexagonmath.org/2611.01515).
The technical companion is published as [hexagon:2611.01504](https://hexagonmath.org/2611.01504);
this package prepares its next version with a reciprocal main-paper citation.
Both citations use version-independent archive identifiers.

## Read the papers

- [Main paper](pdf/main.pdf): 33 pages, including 64 cited references;
  archive identifier [hexagon:2611.01515](https://hexagonmath.org/2611.01515).
- [Updated technical appendices](pdf/technical-appendices.pdf): 211 pages,
  including 120 cited references; complete proofs, cost analyses and examples.
  This update is prepared for the next version of [hexagon:2611.01504](https://hexagonmath.org/2611.01504).
  The existing [version 1](https://hexagonmath.org/2611.01504v1) has 209 pages
  in its server build and 119 references. Different TeX engines can produce
  different page breaks.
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

The supplied PDFs are the r24 main paper with its implementation
clarification and the unchanged r23 technical companion with its
reciprocal citation. To compile the editable
sources, install Python and Tectonic or a TeX distribution with XeLaTeX and
latexmk, then run:

```console
python tools/build_papers.py
```

See [build instructions](docs/BUILD.md) for the alternative engine and
cross-document reference handling. The build writes to `build/`; it does not
overwrite the release PDFs. Original fragments are under `manuscript/`;
`assembled_main/` and `assembled_supplement/` are generated compilable inputs.

## Cite and reuse

[CITATION.cff](CITATION.cff) and [CITATION.bib](CITATION.bib) give the current
author and manuscript citations using the version-independent identifiers
hexagon:2611.01515 (main paper) and hexagon:2611.01504 (technical companion).
The main paper links to the r24 reproduction snapshot; the unchanged
technical companion links to r23. The main-paper clarification changes
neither mathematical statements nor proofs. Earlier reproduction snapshots
remain available under their tags.

The original materials in this package, including the manuscripts, program
source and reference outputs, are released under **CC0 1.0 Universal**, matching
the license used by the repository's other packages. See [LICENSE](LICENSE).
Citations to earlier research do not transfer rights in those third-party works;
their PDFs and source repositories are not redistributed here.

