"""Reproduce the eight paper checks and the separate Section 3.3 check."""
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PROGRAMS = (
    "audit_enum", "check_controls", "check_count", "interpolation",
    "local_weights", "second_cells", "test_fibres", "test_rank",
)


def run(script):
    return subprocess.check_output(
        [sys.executable, "-B", str(script)], cwd=ROOT
    ).decode("utf-8-sig")


def parse(data, json_lines):
    if json_lines:
        return [json.loads(row) for row in data.splitlines() if row.strip()]
    return json.loads(data)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions (no -O or PYTHONOPTIMIZE).")
    available = {p.stem for p in (ROOT / "anc").glob("*.py")}
    if available != set(PROGRAMS):
        raise RuntimeError(f"Unexpected or missing programs: {sorted(available ^ set(PROGRAMS))}")
    for name in PROGRAMS:
        json_lines = name == "second_cells"
        suffix = ".jsonl" if json_lines else ".json"
        reference = (ROOT / "expected" / (name + suffix)).read_text(encoding="utf-8-sig")
        actual = run(ROOT / "anc" / (name + ".py"))
        if parse(actual, json_lines) != parse(reference, json_lines):
            raise ValueError(f"{name}.py disagrees with {name}{suffix}")
        print("PASS", name + ".py", flush=True)
    reference = (ROOT / "checks" / "equality.txt").read_text(encoding="utf-8-sig")
    if run(ROOT / "checks" / "equality.py").splitlines() != reference.splitlines():
        raise ValueError("equality.py disagrees with equality.txt")
    print("PASS checks/equality.py")
    print("All eight ancillary outputs and the separate equality check matched.")


if __name__ == "__main__":
    main()
