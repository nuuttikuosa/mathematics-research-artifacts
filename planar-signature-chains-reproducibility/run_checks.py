"""Verify the five ancillary files and reproduce all three planar checks."""

from difflib import unified_diff
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
JOBS = (
    ("verify",),
    ("check_host", "6", "7", "8", "9"),
    ("check_corner", "6", "7", "8", "9"),
)


def check_files():
    required = {f"anc/{job[0]}.py" for job in JOBS} | {"anc/corr.py", "anc/host.py"}
    available = {f"anc/{p.name}" for p in (ROOT / "anc").glob("*.py")}
    if available != required:
        raise SystemExit(f"Unexpected or missing scripts: {sorted(available ^ required)}")

    manifest = (ROOT / "anc-sha256.txt").read_text(encoding="utf-8").splitlines()
    for line in manifest:
        digest, _, name = line.partition("  ")
        if name not in required:
            raise SystemExit(f"Unexpected, duplicate or invalid manifest entry: {line}")
        if sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"SHA-256 mismatch: {name}")
        required.remove(name)
    if required:
        raise SystemExit(f"Missing hashes for {sorted(required)}")
    print(f"Verified {len(manifest)} ancillary SHA-256 hashes.", flush=True)


def check_output(job):
    name, *args = job
    reference = f"expected/{name}.txt"
    expected = (ROOT / reference).read_text(encoding="utf-8")
    # Host and corner import the checked modules from the script directory.
    result = subprocess.run(
        [sys.executable, "-B", "-X", "utf8", f"anc/{name}.py", *args],
        cwd=ROOT, stdout=subprocess.PIPE, encoding="utf-8",
    )
    if result.returncode:
        raise SystemExit(f"{name}.py failed with exit code {result.returncode}")
    if result.stdout != expected:
        sys.stderr.writelines(unified_diff(
            expected.splitlines(keepends=True), result.stdout.splitlines(keepends=True),
            fromfile=reference, tofile="stdout",
        ))
        raise SystemExit(f"Output mismatch: {name}.py")
    print("PASS", *job, flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    if sys.argv[1:]:
        raise SystemExit("Usage: python -B run_checks.py")
    check_files()
    for job in JOBS:
        check_output(job)
    print(f"Matched {len(JOBS)} expected outputs.")


if __name__ == "__main__":
    main()
