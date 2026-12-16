"""Check published paper references, local Markdown links and package manifests."""

from hashlib import sha256
import json
import os
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urlsplit

import yaml


ROOT = Path(__file__).resolve().parents[1]
PAPER = re.compile(r"https://hexagonmath\.org/([0-9]{4}\.[0-9]{5}v[1-9][0-9]*)")
LINK = re.compile(r"\[([^\]\n]*)\]\(([^)\n]+)\)")
# Keep an independent inventory so dropping a manifest or line cannot silently pass.
MANIFESTS = {
    "affine-dnnf-reproducibility/SHA256SUMS": 23,
    "explicit-finite-dynamics-division/SHA256SUMS": 14,
    "factoring-sums-of-cycles/SHA256SUMS": 19,
    "fixed-divisor-reproducibility/SHA256SUMS": 6,
    "finite-dynamics-factorisation/SHA256SUMS": 23,
    "functional-digraphs/MANIFEST.json": 208,
    "one-permutation-word-orbits/anc-sha256.txt": 15,
    "open-ladder-signature-stabilization/anc-sha256.txt": 5,
    "planar-signature-chains-reproducibility/anc-sha256.txt": 5,
    "prime-factors-state-costs/SHA256SUMS": 24,
    "sharp-arithmetic-rank-reproducibility/anc-sha256.txt": 8,
    "two-cycle-division/SHA256SUMS": 47,
    "unique-quotient-cycle-lengths/SHA256SUMS": 12,
}


def paper_links(text):
    """Return publication IDs, excluding PDF and source downloads."""
    found = []
    for label, url in LINK.findall(text):
        if not url.startswith("https://hexagonmath.org/"):
            continue
        if url.startswith(("https://hexagonmath.org/src/", "https://hexagonmath.org/pdf/")):
            continue
        match = PAPER.fullmatch(url)
        if not match or not label.endswith("hexagon:" + match[1]):
            raise ValueError(f"Expected matching versioned Hexagon label and URL: {label} ({url})")
        found.append(match[1])
    return found


def check_paper(package, row):
    data = yaml.safe_load((package / "CITATION.cff").read_bytes())
    main = data["preferred-citation"]
    readme = (package / "README.md").read_text(encoding="utf-8-sig")
    index_ids = paper_links(row)
    package_ids = paper_links(readme)
    base_url = data["repository-code"].rstrip("/") + "/tree/"
    package_url = data["url"]
    ref = package_url.removeprefix(base_url).removesuffix("/" + package.name)
    if (package_url != base_url + ref + "/" + package.name
            or not re.fullmatch(r"[a-f0-9]{40}|[a-z0-9-]+-(?:v[0-9]+(?:[.][0-9]+)*|r[0-9]+)", ref)):
        raise ValueError("Expected a pinned software URL for this package in CITATION.cff")
    # A GitHub package can precede the first public Hexagon version.
    status = main.get("status")
    if (main.get("type") == "unpublished" and status in {"in-preparation", "submitted"}
            and status.replace("-", " ") in row.lower() and not index_ids and not package_ids):
        return []
    manifest = package / "MANIFEST.json"
    if manifest.exists():
        info = json.loads(manifest.read_bytes())
        if info.get("version") != data.get("version") or info.get("base_tag") != ref:
            raise ValueError("Software version or tag differs between CITATION.cff and MANIFEST.json")
    refs = [main] + [
        ref for ref in data.get("references", [])
        if ref.get("url", "").startswith("https://hexagonmath.org/")
    ]
    cited = []
    for ref in refs:
        match = PAPER.fullmatch(ref.get("url", ""))
        ids = [entry["value"] for entry in ref.get("identifiers", [])
               if entry["value"].startswith("hexagon:")]
        if not match or ids != ["hexagon:" + match[1]] or ref.get("status") != "preprint":
            raise ValueError(f"Invalid preprint URL, status or identifier in CITATION.cff: {ids}")
        cited.append(match[1])
    if len(set(cited)) != len(cited) or index_ids != cited or package_ids != cited:
        raise ValueError(f"IDs differ: index {index_ids}, README {package_ids}, CFF {cited}")
    if main["title"] not in row:
        raise ValueError("Primary paper title in CITATION.cff is missing from its index row")
    return cited


def check_index(root):
    packages = {p.parent.name for p in root.glob("*/CITATION.cff")}
    seen, publications = set(), set()
    for row in (root / "README.md").read_text(encoding="utf-8-sig").splitlines():
        if not row.startswith("|"):
            continue
        targets = re.findall(r"\]\(([\w.-]+)/README\.md\)", row)
        if not targets and "hexagon:" not in row:
            continue
        if len(targets) != 1 or targets[0] not in packages or targets[0] in seen:
            raise ValueError(f"Invalid or duplicate package row: {row}")
        name = targets[0]
        seen.add(name)
        try:
            publications.update(check_paper(root / name, row))
        except (ValueError, KeyError, TypeError, yaml.YAMLError) as exc:
            raise ValueError(f"{name}: {exc}") from exc
    if not seen or seen != packages:
        raise ValueError(f"Missing package rows: {sorted(packages - seen)}")
    return len(seen), len(publications)


def markdown_files(root):
    for directory, folders, names in os.walk(root):
        folders[:] = [d for d in folders if d not in
                      {".git", ".venv", "__pycache__", "build", "node_modules"}]
        for name in names:
            if name.lower().endswith(".md"):
                yield Path(directory) / name


def check_local_links(root):
    count = 0
    for path in markdown_files(root):
        if path.is_symlink():
            raise ValueError(f"Unexpected Markdown symlink: {path}")
        for label, link in LINK.findall(path.read_text(encoding="utf-8-sig")):
            url = urlsplit(link)
            if url.hostname == "hexagonmath.org" and re.match(r"/[0-9]{4}[.]", url.path):
                match = PAPER.fullmatch(link)
                if not match or ("hexagon:" in label and not label.endswith("hexagon:" + match[1])):
                    raise ValueError(f"Invalid Hexagon citation in {path.relative_to(root)}: {link}")
            if url.scheme or url.netloc or not url.path:
                continue
            target = (path.parent / unquote(url.path)).resolve()
            if not target.is_relative_to(root) or not target.exists():
                raise ValueError(f"Broken local link in {path.relative_to(root)}: {link}")
            count += 1
    return count


def unique_keys(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"Duplicate manifest entry: {key}")
        result[key] = value
    return result


def check_manifest(path, expected_count):
    text = path.read_text(encoding="utf-8-sig")
    if path.name == "MANIFEST.json":
        entries = json.loads(text, object_pairs_hook=unique_keys)["files"]
    else:
        pairs = (line.split("  ", 1) for line in text.splitlines())
        entries = unique_keys((name, {"sha256": digest}) for digest, name in pairs)
    if len(entries) != expected_count:
        raise ValueError(f"{path}: expected {expected_count} entries, found {len(entries)}")
    for name, metadata in entries.items():
        target = path.parent / name
        if (target.is_symlink() or not target.resolve().is_relative_to(path.parent)
                or not target.is_file() or target.relative_to(path.parent).as_posix() != name):
            raise ValueError(f"Missing or invalid file in {path}: {name}")
        content = target.read_bytes()
        if sha256(content).hexdigest() != metadata["sha256"]:
            raise ValueError(f"SHA-256 mismatch: {path.parent.name}/{name}")
        if path.name == "MANIFEST.json" and len(content) != metadata["bytes"]:
            raise ValueError(f"File size mismatch: {name}")
    return len(entries)


def main():
    packages, papers = check_index(ROOT)
    links = check_local_links(ROOT)
    actual = {p.relative_to(ROOT).as_posix()
              for pattern in ("*/SHA256SUMS", "*/anc-sha256.txt", "*/MANIFEST.json")
              for p in ROOT.glob(pattern)}
    if actual != MANIFESTS.keys():
        raise ValueError(f"Check the manifest inventory: {sorted(actual ^ MANIFESTS.keys())}")
    files = sum(check_manifest(ROOT / name, size) for name, size in MANIFESTS.items())
    print(f"PASS: {packages} packages, {papers} publications, {links} local Markdown links, "
          f"{files} hashes in {len(actual)} manifests.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, TypeError, KeyError, yaml.YAMLError) as error:
        sys.exit(f"FAIL: {error}")
