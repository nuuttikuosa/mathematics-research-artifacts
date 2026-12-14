"""Verify the H1P6 package and compare fresh outputs to the reference files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from difflib import unified_diff
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import zipfile


HERE = Path(__file__).resolve().parent
TESTS = ("parameters", "trees", "traces", "selected", "sparse", "splits",
         "entropy", "deterministic", "ambiguity")
QUICK = ("parameters", "trees", "splits")
SOURCE = "49bd7b33b885254fbcb9681a85e5eb4407a7d7beb5c6650f77a734ea0c2ad1bd"


def check_source(path):
    """Check the exact TeX bytes locally. Never extract or execute the input."""
    if path.suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as archive:
            if archive.namelist().count("main.tex") != 1:
                raise SystemExit("Expected one main.tex at the archive root.")
            data = archive.read("main.tex")
    else:
        data = path.read_bytes()
    if sha256(data).hexdigest() != SOURCE:
        raise SystemExit("The source SHA-256 differs from the H1P6 snapshot.")
    print("Matched the H1P6 main.tex SHA-256.", flush=True)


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
    parser.add_argument("--source", type=Path, help="also check a local main.tex or source ZIP")
    args = parser.parse_args()
    if sys.version_info < (3, 10):
        parser.error("Use Python 3.10 or later.")
    check_files()
    if args.source:
        check_source(args.source)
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
