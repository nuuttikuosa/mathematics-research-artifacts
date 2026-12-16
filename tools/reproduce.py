"""Select affected packages and run the same full checks locally and in CI."""

import argparse
from difflib import unified_diff
import json
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
UNIQUE = "unique-quotient-cycle-lengths"
DRIVERS = {
    "affine-dnnf-reproducibility": ("run_checks.py",),
    "explicit-finite-dynamics-division": ("reproduce.py",),
    "factoring-sums-of-cycles": ("reproduce.py",),
    "finite-dynamics-factorisation": ("reproduce.py",),
    "fixed-divisor-reproducibility": ("run_checks.py",),
    "functional-digraphs": ("code/run_checks.py",),
    "one-permutation-word-orbits": ("verify.py",),
    "open-ladder-signature-stabilization": ("verify.py",),
    "planar-signature-chains-reproducibility": ("run_checks.py",),
    "prime-factors-state-costs": ("run_checks.py",),
    "sharp-arithmetic-rank-reproducibility": ("verify.py",),
    "two-cycle-division": ("reproduce.py",),
    UNIQUE: ("verify.py", "all_four.py"),
}
REQUIREMENTS = {
    "finite-dynamics-factorisation": "requirements.txt",
    "planar-signature-chains-reproducibility": "requirements.txt",
    UNIQUE: "requirements-all-four.txt",
}


def select_paths(paths):
    """Only allow known package names into the job matrix."""
    changed = set()
    for path in paths:
        if path.startswith(("tools/", ".github/")) or path in (".gitattributes", ".gitignore"):
            return sorted(DRIVERS)
        changed.add(path.partition("/")[0])
    return sorted(changed.intersection(DRIVERS))


def matrix(event, base, head):
    if event not in ("push", "pull_request"):
        return sorted(DRIVERS)
    if not all(re.fullmatch("[0-9a-f]{40}", sha) and sha != "0" * 40 for sha in (base, head)):
        return sorted(DRIVERS)
    # A PR uses its merge base. For a push, compare the two complete trees.
    revision = base + ("..." if event == "pull_request" else "..") + head
    try:
        # Count moves between packages as a deletion and an addition.
        paths = subprocess.check_output(
            ["git", "diff", "--no-renames", "--name-only", "-z", revision, "--"], cwd=ROOT
        )
    except (OSError, subprocess.CalledProcessError):
        print("Git comparison unavailable. Checking all packages.", file=sys.stderr)
        return sorted(DRIVERS)
    return select_paths(paths.decode("utf-8", errors="surrogateescape").split("\0"))


def install(package):
    if package in REQUIREMENTS:
        subprocess.run(
            [sys.executable, "-m", "pip", "install", "--only-binary=:all:",
             "-r", REQUIREMENTS[package]], cwd=ROOT / package, check=True
        )


def run(package):
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    directory = ROOT / package
    scripts = DRIVERS[package]
    python = [sys.executable, "-B", "-X", "utf8"]
    if package == "functional-digraphs":
        python.extend(["-I", "-S"])
    if package == UNIQUE:
        # These two scripts print their answers without comparing them.
        guide = (directory / "README.md").read_text(encoding="utf-8")
        expected = re.findall(r"^~~~text\n(.*?)^~~~$", guide, re.MULTILINE | re.DOTALL)
        if len(expected) != len(scripts):
            raise SystemExit("Expected one README output block per unique-quotient script.")
    for i, script in enumerate(scripts):
        print(f"Running {package}/{script}", flush=True)
        if package != UNIQUE:
            subprocess.run([*python, script], cwd=directory, check=True)
            continue
        actual = subprocess.check_output([*python, script], cwd=directory, encoding="utf-8")
        print(actual, end="", flush=True)
        if actual.splitlines() != expected[i].splitlines():
            sys.stderr.writelines(unified_diff(
                expected[i].splitlines(keepends=True), actual.splitlines(keepends=True),
                fromfile="README.md", tofile=script
            ))
            raise SystemExit(f"Unexpected result from {script}")
    print(f"PASS {package}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    select = commands.add_parser("matrix", help="Print all or changed package names as JSON")
    select.add_argument("--event", default="workflow_dispatch")
    select.add_argument("--base", default="")
    select.add_argument("--head", default="")
    for name in ("install", "run"):
        commands.add_parser(name).add_argument("package", choices=sorted(DRIVERS))
    args = parser.parse_args()
    if args.command == "matrix":
        print(json.dumps(matrix(args.event, args.base, args.head)))
    elif args.command == "install":
        install(args.package)
    else:
        run(args.package)


if __name__ == "__main__":
    main()
