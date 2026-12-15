"""Fast checks of package selection and the two README output comparisons."""

from contextlib import redirect_stderr, redirect_stdout
import io
import re
import subprocess
import unittest
from unittest.mock import patch

import reproduce


class ReproductionTests(unittest.TestCase):
    def test_inventory(self):
        packages = {p.parent.name for p in reproduce.ROOT.glob("*/CITATION.cff")}
        self.assertEqual(set(reproduce.DRIVERS), packages)
        for package, scripts in reproduce.DRIVERS.items():
            for script in scripts:
                self.assertTrue((reproduce.ROOT / package / script).is_file(), script)
        for package, requirements in reproduce.REQUIREMENTS.items():
            self.assertTrue((reproduce.ROOT / package / requirements).is_file())

    def test_changed_packages(self):
        paths = ["two-cycle-division/expected/input.json", "functional-digraphs/README.md",
                 "two-cycle-division/file\nwith newline", "other/README.md"]
        self.assertEqual(reproduce.select_paths(paths), ["functional-digraphs", "two-cycle-division"])
        self.assertEqual(reproduce.select_paths(["README.md"]), [])

    def test_full_runs(self):
        all_packages = sorted(reproduce.DRIVERS)
        for path in ["tools/reproduce.py", ".github/workflows/check.yml", ".gitattributes"]:
            self.assertEqual(reproduce.select_paths([path]), all_packages)
        for event in ["schedule", "workflow_dispatch", "push", "pull_request"]:
            self.assertEqual(reproduce.matrix(event, "0" * 40, "a" * 40), all_packages)
        with patch("subprocess.check_output", side_effect=subprocess.CalledProcessError(1, "git")):
            with redirect_stderr(io.StringIO()):
                self.assertEqual(reproduce.matrix("push", "a" * 40, "b" * 40), all_packages)

    def test_push_and_pr_ranges(self):
        base, head = "a" * 40, "b" * 40
        for event, separator in [("push", ".."), ("pull_request", "...")]:
            with patch("subprocess.check_output", return_value=b"two-cycle-division/file\0") as git:
                self.assertEqual(reproduce.matrix(event, base, head), ["two-cycle-division"])
                self.assertIn(base + separator + head, git.call_args.args[0])
                self.assertIn("--no-renames", git.call_args.args[0])

    def test_both_unique_outputs_are_checked(self):
        guide = reproduce.ROOT / reproduce.UNIQUE / "README.md"
        blocks = re.findall(r"^~~~text\n(.*?)^~~~$", guide.read_text(encoding="utf-8"), re.M | re.S)
        self.assertEqual(len(blocks), 2)
        for i in range(2):
            changed = blocks.copy()
            changed[i] += "extra line\n"
            with patch("subprocess.check_output", side_effect=changed):
                with self.assertRaisesRegex(SystemExit, "Unexpected result"):
                    with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                        reproduce.run(reproduce.UNIQUE)


if __name__ == "__main__":
    unittest.main()
