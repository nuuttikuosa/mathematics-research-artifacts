"""Verify the fixed-divisor reproduction package and run the finite checks."""
import argparse
from difflib import unified_diff
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import subprocess
import sys
import zipfile


HERE = Path(__file__).resolve().parent
SCRIPT = "anc/verify_finite_checks.py"
EXPECTED = "anc/expected.log"
PACKAGE_FILES = {".gitattributes", "CITATION.cff", "README.md", "run_checks.py",
                 SCRIPT, EXPECTED}
# Pair each source SHA-256 with its version label and exact submission ZIP hash.
SOURCES = {
    "ed65f981aa7d2953b647cc1849bfca193ecf2e0faedf8be608dd53cf80f18de2": (
        "fixed-divisor-v1.0.0", "df856b48f78c7161b224306d3e07fd7a13fd8bd008de300564122300ecf3dd84"),
}


def check_files():
    remaining = PACKAGE_FILES.copy()
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if name not in remaining:
            raise SystemExit(f"Unexpected or duplicate entry in SHA256SUMS: {name}")
        path = HERE / name
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Missing file or SHA-256 mismatch: {name}")
        remaining.remove(name)
    if remaining:
        raise SystemExit(f"Incomplete manifest, missing {sorted(remaining)}")
    print(f"Verified {len(PACKAGE_FILES)} package hashes.", flush=True)


def check_source(path, exact_archive):
    data = path.read_bytes()
    zip_digest = None
    if exact_archive or path.suffix.lower() == ".zip":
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
    label, expected_archive = match
    if exact_archive and zip_digest != expected_archive:
        raise SystemExit(f"ZIP SHA-256 mismatch for {label}.")
    print(f"Matched the {label} main.tex SHA-256.", flush=True)
    if exact_archive:
        print(f"Matched the {label} ZIP SHA-256.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--source", type=Path, help="verify main.tex directly or in a ZIP")
    source.add_argument("--archive", type=Path, help="verify the exact submission ZIP and main.tex")
    args = parser.parse_args()
    check_files()
    if args.source or args.archive:
        check_source(args.source or args.archive, exact_archive=args.archive is not None)
    result = subprocess.run(
        [sys.executable, "-I", "-B", "-X", "utf8", SCRIPT],
        cwd=HERE, capture_output=True, text=True, encoding="utf-8",
    )
    if result.returncode:
        print(result.stdout + result.stderr, file=sys.stderr)
        return result.returncode
    expected = (HERE / EXPECTED).read_text(encoding="utf-8")
    if result.stdout != expected:
        diff = unified_diff(expected.splitlines(True), result.stdout.splitlines(True),
                            fromfile=EXPECTED, tofile="actual")
        sys.stderr.writelines(diff)
        return 1
    print("PASS: finite checks matched anc/expected.log.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
