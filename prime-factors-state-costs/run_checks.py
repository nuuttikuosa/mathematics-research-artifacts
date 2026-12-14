"""Verify the R4 file hashes and compare the finite checks with their expected output."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from difflib import unified_diff
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
TESTS = ("check_pair", "core_routes", "core_oracle", "outside_blocks",
         "power_inverse", "d3_kernel_check", "pruning", "check",
         "check_numerical_U", "tree_checks", "restricted_counts")
QUICK = ("check_pair", "pruning", "restricted_counts")


def check_files():
    files = set()
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = HERE / name
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit(f"Missing file or SHA-256 mismatch: {name}")
        files.add(name)
    required = {"checks/compile_blocks.py", "run_checks.py"}
    for test in TESTS:
        required.update({f"checks/{test}.py", f"expected/{test}.txt"})
    if files != required:
        raise SystemExit("Unexpected file list in SHA256SUMS")
    print(f"Verified {len(files)} SHA-256 hashes.", flush=True)


def verify(name):
    expected = (HERE / "expected" / (name + ".txt")).read_text(encoding="utf-8")
    # Two programs import compile_blocks.py from the checks directory.
    isolation = ["-E", "-s"] if name in ("check", "check_numerical_U") else ["-I"]
    result = subprocess.run(
        [sys.executable, *isolation, "-B", "-X", "utf8", name + ".py"],
        cwd=HERE / "checks", capture_output=True, text=True, encoding="utf-8",
        check=False,
    )
    if result.returncode:
        return f"exit {result.returncode}\n{result.stdout}{result.stderr}"
    if result.stdout != expected:
        return "".join(unified_diff(expected.splitlines(True),
                                    result.stdout.splitlines(True),
                                    fromfile="expected", tofile="actual"))
    return ""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3, choices=range(1, len(TESTS)+1))
    parser.add_argument("--quick", action="store_true", help="run three short checks")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use an interpreter with assertions enabled.")
    check_files()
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
