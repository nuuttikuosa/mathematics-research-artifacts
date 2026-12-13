# Quadratic Signature Chains — reproducibility

Nuutti Kuosa · [hexagon:2612.00822v1](https://hexagonmath.org/2612.00822v1)

The five Python files in [anc/](anc/) reproduce the finite checks in
*Quadratic Signature Chains in Planar Corridors and Radial-Geodesic Fans*.
They match the five scripts in the article’s source package. Their hashes
are in [anc-sha256.txt](anc-sha256.txt).

From this directory, check the script hashes in a shell with `sha256sum`:

```sh
sha256sum -c anc-sha256.txt
```

## Run the checks

The tests were run on Windows 11 with CPython **3.12.16** and
**NetworkX 3.7**. The corridor check uses the Python standard library.
The host and corner checks use NetworkX.

From this directory, create and activate a virtual environment.

```sh
python -m venv .venv
. .venv/bin/activate
```

In Windows PowerShell, create it with `python -m venv .venv`, then use
`.\.venv\Scripts\python.exe` in place of `python` below.

```sh
python -m pip install -r requirements.txt
python anc/verify.py
python anc/check_host.py 6 7 8 9
python anc/check_corner.py 6 7 8 9
```

## Expected results

| Command | Result | Reference output |
| --- | --- | --- |
| `verify.py` | 1,028 short-tail decompositions. The stage-count identity holds for all `p` from 5 through 250. The five buffered brambles have exact hitting numbers 3, 4, 5, 6 and 8. | [verify.txt](expected/verify.txt) |
| `check_host.py 6 7 8 9` | The hosts are planar and 3-connected. The radial path lengths are 12, 14, 16 and 18, and the fan piece counts are 5, 7, 10 and 13. The checks reconstruct the sectors and the prefix discs. | [check_host.txt](expected/check_host.txt) |
| `check_corner.py 6 7 8 9` | Both Rule 5.1 pieces are recovered in every grid cell, across 18 grid cells in total. | [check_corner.txt](expected/check_corner.txt) |

## License and scope

The software and data in this directory use the repository's
[CC0 1.0 license](../LICENSE). The checks provide computational evidence for
the finite instances tested. The paper gives the general proofs.
