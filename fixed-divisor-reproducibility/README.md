# Division by a Fixed Finite Dynamical System: Decision, Uniqueness and Exact Counting

Nuutti Kuosa · [Reproduction package fixed-divisor-v1.0.0](https://github.com/nuuttikuosa/mathematics-research-artifacts/tree/fixed-divisor-v1.0.0/fixed-divisor-reproducibility)

This package reproduces the manuscript's finite checks for the F10
submission. The two files in [anc/](anc/) are byte-for-byte copies
of the ancillary files in the submission archive.

## Run the checks

Use Python 3.9 or later with assertions enabled. The scripts use only
the standard library. The package was tested on Windows with CPython
3.12.16. From this directory, run:

```sh
python -B run_checks.py
```

The runner checks [SHA256SUMS](SHA256SUMS), runs the finite checks
and compares their output to [anc/expected.log](anc/expected.log),
normalizing line endings. A mismatch gives a nonzero exit status.

| Check | Expected result |
| --- | --- |
| Finite maps | 77 divisor types, 42,350 pairs, and 1,340 ambiguous divisor–target pairs. Of these, 71 attain the periodic bound and 21 attain the total state bound |
| Permutations | 255 divisor period sets, 691,815 pairs, and 19,218 restrictions, and 2,991 minima within the enumeration |
| Repeated minimum target for the two- and three-cycle divisor | 2, 3, 4 and 5 quotient classes for one to four copies |

## Verify the manuscript or the submission archive

```sh
python -B run_checks.py --source path/to/main.tex
python -B run_checks.py --source path/to/source-download.zip
python -B run_checks.py --archive path/to/HEXAGON_UPLOAD.zip
```

`--source` checks the exact LaTeX source bytes, either as a file or
at the root of a ZIP. It also works if Hexagon repackages the ZIP
with the same `main.tex`. `--archive` requires both the original
submission ZIP and its `main.tex` to match their recorded SHA-256
hashes. Each invocation also runs the finite checks.

The software and verification data are released under CC0 1.0.
