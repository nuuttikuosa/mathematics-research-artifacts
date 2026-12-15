# Building the two manuscripts

The build compiles the later manuscripts included in this package.
For the published versions and their original sources, see the main paper
[hexagon:2611.01515v1](https://hexagonmath.org/2611.01515v1) and the technical
appendices [hexagon:2611.01504v1](https://hexagonmath.org/2611.01504v1).

The [bundled main manuscript](../pdf/main.pdf) clarifies the accelerated
candidate scan. The [bundled appendices](../pdf/technical-appendices.pdf)
add a citation to the main paper. You can read both PDFs and run the
mathematical checks under `code/` without installing TeX.

## Requirements

- Python 3.11 or later (the build wrapper uses the standard library).
- Tectonic on `PATH`, or XeLaTeX and latexmk on `PATH`.
- TeX packages used in `manuscript/preamble.tex`: geometry, babel, fontenc, iftex,
  amsmath, amssymb, amsthm, mathtools, booktabs, longtable, array, TikZ,
  needspace, etoolbox, hyperref and xurl, with the Latin Modern and Computer
  Modern fonts. Tectonic obtains missing resources through its normal bundle.

The release PDFs use Tectonic (XeTeX). The italic font-shape adjustment is
limited to XeTeX; other engines use their standard font setup. Different
engines and font distributions may produce different page breaks.

## Commands

From the package directory:

```console
python tools/build_papers.py
python tools/build_papers.py --engine latexmk
```

For an installed Tectonic executable outside `PATH`:

```console
python tools/build_papers.py --tectonic /path/to/tectonic
```

An optional existing offline bundle can be supplied with `--bundle PATH`.
The repository does not redistribute a TeX installation or its caches.

Output files are `build/papers/hexagon_main.pdf` and
`build/papers/technical_appendices.pdf`. Build logs and the reference check
are stored alongside them. The wrapper copies the editable sources to a work
directory, assembles the documents, compiles both, and repeats until their
external reference numbers stabilize. Both documents also receive their own
local bibliography containing only the sources cited in that document.

## Which files to edit

Edit `main_*.tex`, `companion_reading_guide.tex`, `appendix_sources/*.tex`,
`references_input.tex` or `preamble.tex` under `manuscript/`. The build regenerates
the root documents and the two `assembled_*` directories in its work copy.
Changes made only to generated root or assembled files will be overwritten.

`reference_seeds/*.tex` contain only cross-reference bootstrap labels. They are
included to permit independent rebuilding; transient compilation files are not. They permit a
fresh build to start from the supplied numbering; the build then refreshes
the numbers from both newly compiled documents. External references are plain
numbers, avoiding links that point to unrelated locations in the other PDF.

To compile the frozen assembled snapshots independently, copy `manuscript/`
to a scratch directory and run Tectonic on each root `.tex` file. For any
mathematical or structural edit, use the paired build wrapper instead.

Do not automatically replace `pdf/` after a successful build. First inspect
the new PDF layout and check the references, then deliberately update the
release files and package manifest. Different TeX releases may alter page breaks;
PDF byte hashes also include nonsemantic metadata.
