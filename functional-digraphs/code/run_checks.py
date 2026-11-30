"""Run bounded mathematical checks in a temporary copy (Python >= 3.11).

All included algorithms are research references, not implementations of every
asymptotic theorem. Uses only the standard library, without network access.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
TASKS = [
    ('archived', 'archived/run_checks.py', []),
    ('e4_projection', 'e4/check_e4_family.py', []),
    ('e4_paths', 'e4/verify_path_batch.py', ['--output', 'path_checks.json', '--maxn', '4', '--kmax', '1']),
    ('e4_loopless', 'e4/verify_path_batch.py', ['--output', 'loopless_checks.json', '--maxn', '4', '--kmax', '1', '--loopless']),
    ('e4_heavy', 'e4/verify_heavy_marked_code.py', []),
    ('e6_graph_example', 'e6/check_complete_example.py', []),
    ('e6_free_trees', 'e6/check_free_tree_index.py', []),
    ('bracelet_sparse', 'bracelets/refined_bracelet.py', []),
    ('bracelet_renewal', 'bracelets/renewal_bracelet.py', []),
    ('residual_reference', 'residuals/exact_residual_trie_reference.py', []),
    ('residual_family', 'residuals/check_residual_lower_bound.py', []),
    ('periodic_language', 'periodic/independent_audit.py', []),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--quick', action='store_true', help='Skip the broader periodic-language sweep.')
    ap.add_argument('--only', choices=[name for name, _, _ in TASKS])
    ap.add_argument('--timeout', type=int, default=300, help='Seconds allowed for each task (default 300).')
    ap.add_argument('--output', type=Path, default=ROOT/'results')
    args = ap.parse_args()
    if args.timeout < 1:
        ap.error('--timeout must be positive')
    selected = [t for t in TASKS if (not args.only or t[0] == args.only)
                and (not args.quick or t[0] != 'periodic_language')]
    destination = args.output.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    results = []
    wrapper = ('import runpy,sys; from pathlib import Path; '
               'p=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(p.parent)); '
               'sys.argv=sys.argv[1:]; runpy.run_path(str(p),run_name="__main__")')
    with tempfile.TemporaryDirectory(prefix='functional-digraph-checks-') as td:
        work = Path(td)/'code'
        shutil.copytree(ROOT, work, ignore=shutil.ignore_patterns('results', '__pycache__', '*.pyc'))
        initial = {p.relative_to(work).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in work.rglob('*.json')}
        for name, relative, extra in selected:
            start = time.monotonic()
            script = work/relative
            command = [sys.executable, '-I', '-B', '-S', '-c', wrapper, str(script), *extra]
            try:
                run = subprocess.run(command, cwd=script.parent, capture_output=True,
                                     text=True, encoding='utf-8', errors='replace', timeout=args.timeout)
                status = 'PASS' if run.returncode == 0 else 'FAIL'
                output = run.stdout + run.stderr
                returncode = run.returncode
            except subprocess.TimeoutExpired as exc:
                status, returncode = 'TIMEOUT', None
                output = ''.join(x.decode('utf-8', errors='replace') if isinstance(x, bytes) else (x or '')
                                 for x in [exc.stdout, exc.stderr])
            output = output.replace(str(work), '<temporary-check-copy>').replace(work.as_posix(), '<temporary-check-copy>')
            (destination/(name+'.txt')).write_text(output, encoding='utf-8')
            row = {'name': name, 'script': relative, 'arguments': extra, 'status': status,
                   'returncode': returncode, 'seconds': round(time.monotonic()-start, 3),
                   'source_sha256': hashlib.sha256((ROOT/relative).read_bytes()).hexdigest()}
            results.append(row)
            print(f'{name}: {status} ({row["seconds"]} s)', flush=True)
        for p in work.rglob('*.json'):
            relative = p.relative_to(work).as_posix()
            if initial.get(relative) == hashlib.sha256(p.read_bytes()).hexdigest():
                continue
            out = destination/'generated'/relative
            out.parent.mkdir(parents=True, exist_ok=True)
            text = p.read_text(encoding='utf-8')
            text = text.replace(str(work), '<temporary-check-copy>').replace(work.as_posix(), '<temporary-check-copy>')
            out.write_text(text, encoding='utf-8')
    report = {'status': 'PASS' if results and all(r['status']=='PASS' for r in results) else 'FAIL',
              'python_version': sys.version.split()[0], 'tasks': results,
              'scope': 'Bounded finite semantic checks. Not formal proof verification, an asymptotic benchmark, or a priority certificate.',
              'source_tree_modified': False,
              'dependency_policy': 'Isolated interpreter, no site packages; only packaged local modules and Python standard library.'}
    (destination/'summary.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(report['status'], flush=True)
    return 0 if report['status']=='PASS' else 1


if __name__ == '__main__':
    raise SystemExit(main())
