"""Reproduce the finite checks for Counting Word Orbits of One Permutation."""
from hashlib import sha256
from pathlib import Path
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
JOBS = (
    "joint", "movement", "audit_orbits", "independent_orbits", "verify_approx",
    "approx_checks", "symmetric_dp", "structure", "marked", "weight", "degree",
    "ordered_moments", "hamming",
)
LARGE = {"symmetric_dp", "structure", "marked", "weight", "degree"}


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    if sys.argv[1:] not in ([], ["--quick"]):
        raise SystemExit("Usage: python -B verify.py [--quick]")
    manifest = (ROOT / "anc-sha256.txt").read_text(encoding="utf-8").splitlines()
    for entry in manifest:
        digest, name = entry.split("  ", 1)
        if sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Checksum mismatch: {name}")
    print(f"Verified {len(manifest)} ancillary file hashes.", flush=True)
    jobs = JOBS[:2] if sys.argv[1:] else JOBS
    paths = [ROOT / "anc" / (name + ".py") for name in jobs]
    if not sys.argv[1:]:
        paths.append(ROOT / "checks" / "check_r6.py")
    for path in paths:
        name = path.stem
        expected = (ROOT / "expected" / (name + ".txt")).read_text(encoding="utf-8")
        args = [sys.executable, "-B", str(path)]
        if name in LARGE:
            args.append("--large")
        child = subprocess.run(
            args, cwd=ROOT, capture_output=True, encoding="utf-8",
            env=dict(os.environ, PYTHONIOENCODING="utf8", PYTHONUTF8="1", PYTHONOPTIMIZE=""),
        )
        if child.returncode or child.stdout.splitlines() != expected.splitlines():
            sys.stdout.write(child.stdout)
            sys.stderr.write(child.stderr)
            raise SystemExit(f"Check failed for {name} (exit code {child.returncode}).")
        print("OK", name, flush=True)
    print(f"Matched {len(paths)} expected outputs.")


if __name__ == "__main__":
    main()
