"""Verify the five Python scripts for the open-ladder paper and their six runs."""

from difflib import unified_diff
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
JOBS = (
    ("verify_small",),
    ("verify_source_tree", "7"),
    ("verify_row_target", "7"),
    ("verify_chaplick_shift",),
    ("reverse_check", "5"),
    ("reverse_check", "6"),
)


def check_files():
    files = {f"anc/{job[0]}.py" for job in JOBS}
    manifest = (ROOT / "anc-sha256.txt").read_text(encoding="utf-8").splitlines()
    for entry in manifest:
        digest, name = entry.split("  ", 1)
        if name not in files:
            raise SystemExit(f"Unexpected or duplicate entry: {name}")
        if sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Checksum mismatch: {name}")
        files.remove(name)
    if files:
        raise SystemExit(f"Missing hashes for {sorted(files)}")
    print(f"Verified {len(manifest)} ancillary file hashes.", flush=True)


def check_output(job):
    name, *args = job
    filename = "_".join(job) + ".txt"
    expected = (ROOT / "expected" / filename).read_text(encoding="utf-8")
    # Isolated mode keeps external Python paths and options out of the checks.
    child = subprocess.run(
        [sys.executable, "-I", "-B", f"anc/{name}.py", *args],
        cwd=ROOT, stdout=subprocess.PIPE, encoding="utf-8",
    )
    if child.returncode:
        raise SystemExit(f"Failed: {' '.join(job)} (exit code {child.returncode})")
    # Text mode normalizes line endings on both sides, preserving the final newline.
    if child.stdout != expected:
        sys.stderr.writelines(unified_diff(
            expected.splitlines(keepends=True), child.stdout.splitlines(keepends=True),
            fromfile=f"expected/{filename}", tofile="stdout",
        ))
        raise SystemExit(f"Unexpected output: {' '.join(job)}")
    print("OK", *job, flush=True)
    if name == "reverse_check":
        rows = [json.loads(line) for line in child.stdout.splitlines()]
        totals = [sum(column) for column in zip(*(row["histogram"] for row in rows))]
        bad = sum(row["bad"] for row in rows)
        print(f"  histogram={totals}, bad={bad}", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    if sys.argv[1:]:
        raise SystemExit("Usage: python -B verify.py")
    check_files()
    for job in JOBS:
        check_output(job)
    print(f"Matched {len(JOBS)} expected outputs.")


if __name__ == "__main__":
    main()
