# Generation and indexing near functional digraphs

**Nuutti Kuosa.** Exact excess, implicit weighted alphabets, and complete backgrounds.

This folder contains the r20 manuscripts, their editable TeX sources and a
curated set of reference implementations and finite checks. It is the `functional-digraphs/` folder of
[mathematics-research-artifacts](https://github.com/nuuttikuosa/mathematics-research-artifacts).
The versioned reproduction snapshot is [functional-digraphs-r20](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/functional-digraphs-r20/functional-digraphs).
The manuscripts have not yet been deposited in a publication archive;
the citation files will be updated with permanent identifiers after deposit.

## Read the papers

- [Main paper](pdf/main.pdf): 33 pages, including 63 cited references.
- [Technical appendices](pdf/technical-appendices.pdf): 211 pages, including
  119 cited references; complete proofs, cost analyses and additional examples.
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

The supplied PDFs are the verified r20 release files. To compile the editable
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
author and manuscript citations. Permanent, version-specific archive references will be added to both
manuscripts and the citation files after deposit.

The original materials in this package, including the manuscripts, program
source and reference outputs, are released under **CC0 1.0 Universal**, matching
the license used by the repository's other packages. See [LICENSE](LICENSE).
Citations to earlier research do not transfer rights in those third-party works;
their PDFs and source repositories are not redistributed here.

