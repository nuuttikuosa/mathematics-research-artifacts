"""Small offline regression tests. All mutations happen in temporary copies."""

from hashlib import sha256
import json
from pathlib import Path
import runpy
import shutil
import tempfile
import unittest
from unittest.mock import patch

from check_repository import ROOT, check_index, check_local_links, check_manifest, paper_links


class RepositoryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()

    def test_two_publications_share_a_package(self):
        name = "functional-digraphs"
        row = next(line for line in (ROOT / "README.md").read_text(encoding="utf-8").splitlines()
                   if line.startswith("|") and f"({name}/README.md)" in line)
        (self.root / "README.md").write_text(row, encoding="utf-8")
        folder = self.root / name
        folder.mkdir()
        for filename in ("README.md", "CITATION.cff"):
            shutil.copyfile(ROOT / name / filename, folder / filename)
        self.assertEqual(check_index(self.root), (1, 2))
        companion = paper_links(row)[1]
        wrong_version = companion + "9"
        for path in (self.root / "README.md", folder / "README.md", folder / "CITATION.cff"):
            with self.subTest(path=path):
                original = path.read_text(encoding="utf-8")
                path.write_text(original.replace(companion, wrong_version), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "IDs differ"):
                    check_index(self.root)
                path.write_text(original, encoding="utf-8")

    def test_mislabeled_paper_link(self):
        with self.assertRaisesRegex(ValueError, "matching versioned"):
            paper_links("[hexagon:2611.00886v1](https://hexagonmath.org/2611.00886v2)")

    def test_missing_local_link(self):
        (self.root / "README.md").write_text("[Paper](missing/README.md)", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Broken local link"):
            check_local_links(self.root)

    def test_package_guide_links(self):
        docs = self.root / "example" / "docs"
        docs.mkdir(parents=True)
        guide = docs / "BUILD.md"
        guide.write_text("[Source](../missing.tex)", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Broken local link"):
            check_local_links(self.root)
        guide.write_text("[Paper](https://hexagonmath.org/2611.01515)", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Invalid Hexagon citation"):
            check_local_links(self.root)

    def test_software_revision_and_url(self):
        package = self.root / "functional-digraphs"
        package.mkdir()
        row = next(line for line in (ROOT / "README.md").read_text(encoding="utf-8").splitlines()
                   if line.startswith("|") and "(functional-digraphs/README.md)" in line)
        (self.root / "README.md").write_text(row, encoding="utf-8")
        for filename in ("README.md", "CITATION.cff", "MANIFEST.json"):
            shutil.copyfile(ROOT / package.name / filename, package / filename)
        path = package / "MANIFEST.json"
        info = json.loads(path.read_bytes())
        info["version"] = "wrong"
        path.write_text(json.dumps(info), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Software version"):
            check_index(self.root)
        cff = package / "CITATION.cff"
        cff.write_text(cff.read_text(encoding="utf-8").replace(info["base_tag"], "main"),
                       encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "pinned software URL"):
            check_index(self.root)

    def test_text_manifest(self):
        manifest = self.root / "SHA256SUMS"
        source = self.root / "sample"
        source.write_bytes(b"test")
        line = f"{sha256(b'test').hexdigest()}  sample\n"
        manifest.write_text(line, encoding="ascii")
        self.assertEqual(check_manifest(manifest, 1), 1)
        source.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            check_manifest(manifest, 1)
        manifest.write_text(line * 2, encoding="ascii")
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            check_manifest(manifest, 2)
        manifest.write_text("", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "expected 1"):
            check_manifest(manifest, 1)

    def test_json_manifest(self):
        manifest = self.root / "MANIFEST.json"
        (self.root / "sample").write_bytes(b"test")
        entry = {"sha256": sha256(b"test").hexdigest(), "bytes": 4}
        manifest.write_text(json.dumps({"files": {"sample": entry}}), encoding="utf-8")
        self.assertEqual(check_manifest(manifest, 1), 1)
        entry["bytes"] = 3
        manifest.write_text(json.dumps({"files": {"sample": entry}}), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "File size mismatch"):
            check_manifest(manifest, 1)

    def test_drivers_reject_changed_script_before_execution(self):
        for folder, driver in (("sharp-arithmetic-rank-reproducibility", "verify.py"),
                               ("planar-signature-chains-reproducibility", "run_checks.py")):
            with self.subTest(folder=folder):
                original, copy = ROOT / folder, self.root / folder
                shutil.copytree(original / "anc", copy / "anc")
                for name in (driver, "anc-sha256.txt"):
                    shutil.copyfile(original / name, copy / name)
                module = runpy.run_path(str(copy / driver))
                module["check_files"]()
                script = sorted((copy / "anc").glob("*.py"))[-1]
                with script.open("ab") as stream:
                    stream.write(b"\n# modified\n")
                with patch("sys.argv", [driver]), patch("subprocess.Popen") as process:
                    with self.assertRaisesRegex(SystemExit, "SHA-256 mismatch"):
                        module["main"]()
                    process.assert_not_called()


if __name__ == "__main__":
    unittest.main()
