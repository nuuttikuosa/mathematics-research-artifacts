"""Verify the affine DNNF package and compare fresh outputs to the reference files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from difflib import unified_diff
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import subprocess
import sys
import zipfile


HERE = Path(__file__).resolve().parent
TESTS = ("parameters", "trees", "traces", "selected", "sparse", "splits",
         "entropy", "deterministic", "ambiguity")
QUICK = ("parameters", "trees", "splits")
# Key each snapshot by the SHA-256 of main.tex and pair it with its ZIP digest.
SOURCES = {
    "49bd7b33b885254fbcb9681a85e5eb4407a7d7beb5c6650f77a734ea0c2ad1bd": (
        "earlier manuscript draft", "17cc18b1471aa50496b495b70f25958fba668d4d8ac1aa12f53815b987ec9b8c"),
    "fb4c55581114a34814bbefdecb5356d56429d7b3f11ce3a512b751e0a28925f0": (
        "draft with commit link", "83be8658f74ca58d3360886ea86da7b4642a78b91d6079b68e1ce7ae47b37807"),
    "11057cf9d967754ad07c401cdd21e7c48dd5da782b19c0bdb251f9e300c458fb": (
        "Hexagon 2612.02143v1", "8be7a6bd956406bdf57201ed84f92378865037838a29342e0950c8943cbb1782"),
}


def check_source(path, *, exact_zip=False):
    """Check the source and identify the enclosing archive from the same bytes."""
    data = path.read_bytes()
    zip_digest = None
    if exact_zip or path.suffix.lower() == ".zip":
        zip_digest = sha256(data).hexdigest()
        try:
            with zipfile.ZipFile(BytesIO(data)) as archive:
                if archive.namelist().count("main.tex") != 1:
                    raise SystemExit("Expected one main.tex at the archive root.")
                data = archive.read("main.tex")
        except zipfile.BadZipFile as exc:
            raise SystemExit(f"Invalid source ZIP: {exc}") from exc
    match = SOURCES.get(sha256(data).hexdigest())
    if match is None:
        raise SystemExit("The main.tex SHA-256 does not match any recorded source.")
    label, expected_zip = match
    print(f"Matched the {label} main.tex SHA-256.", flush=True)
    if zip_digest is None:
        return
    if zip_digest == expected_zip:
        print(f"Matched the {label} ZIP SHA-256: {zip_digest}", flush=True)
    elif exact_zip:
        raise SystemExit(f"ZIP SHA-256 mismatch for {label}: {zip_digest}")
    else:
        print(f"Only main.tex matched. The ZIP SHA-256 differs from the {label} archive.",
              file=sys.stderr)


def check_files():
    files = {"run_checks.py", "README.md", "CITATION.cff", ".gitignore", ".gitattributes"}
    for test in TESTS:
        files.update({f"checks/{test}.py", f"expected/{test}.txt"})
    lines = (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        if name not in files:
            raise SystemExit(f"Unexpected or duplicate entry in SHA256SUMS: {name}")
        files.remove(name)
        path = HERE / name
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Missing file or SHA-256 mismatch: {name}")
    if files:
        raise SystemExit(f"Incomplete manifest, missing {sorted(files)}")
    print(f"Verified {len(lines)} SHA-256 hashes.", flush=True)


def verify(name):
    result = subprocess.run(
        [sys.executable, "-I", "-B", "-X", "utf8", name + ".py"],
        cwd=HERE / "checks", capture_output=True, text=True, encoding="utf-8",
        check=False,
    )
    if result.returncode:
        return f"exit {result.returncode}\n{result.stdout}{result.stderr}"
    expected = (HERE / "expected" / (name + ".txt")).read_text(encoding="utf-8")
    if result.stdout != expected:
        return "".join(unified_diff(expected.splitlines(True),
                                    result.stdout.splitlines(True),
                                    fromfile="expected/" + name + ".txt", tofile="actual"))
    return ""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3, choices=range(1, len(TESTS) + 1))
    parser.add_argument("--quick", action="store_true", help="run parameters, trees and splits")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--source", type=Path, help="check main.tex directly or inside a ZIP")
    source.add_argument("--archive", type=Path, help="require both the ZIP and main.tex to match")
    args = parser.parse_args()
    if sys.version_info < (3, 10):
        parser.error("Use Python 3.10 or later.")
    check_files()
    if args.source or args.archive:
        check_source(args.source or args.archive, exact_zip=args.archive is not None)
    tests = QUICK if args.quick else TESTS
    failures = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for name, message in zip(tests, pool.map(verify, tests)):
            if message:
                print("FAIL", name, message, sep="\n", flush=True)
                failures += 1
            else:
                print("PASS", name, flush=True)
    print(f"{len(tests) - failures}/{len(tests)} checks passed.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
