"""Verify the files listed in the public release manifest (standard library)."""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]

def main():
    manifest = json.loads((ROOT / 'MANIFEST.json').read_text(encoding='utf-8'))
    errors = []
    for relative, expected in manifest['files'].items():
        path = (ROOT / relative).resolve()
        if not path.is_relative_to(ROOT.resolve()):
            errors.append(relative + ': unsafe manifest path')
        elif not path.is_file():
            errors.append(relative + ': missing')
        elif hashlib.sha256(path.read_bytes()).hexdigest() != expected['sha256']:
            errors.append(relative + ': different bytes')
    print(json.dumps({'status': 'FAIL' if errors else 'PASS',
                      'listed_files': len(manifest['files']), 'errors': errors}, indent=2))
    return 1 if errors else 0

if __name__ == '__main__':
    raise SystemExit(main())
