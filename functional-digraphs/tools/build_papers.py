"""Build both manuscript PDFs in a local work copy and stabilize references.

Python standard library only. Requires Tectonic, or latexmk with XeLaTeX.
The checked-in release PDFs and editable sources are never overwritten.
"""
from pathlib import Path
import argparse
import json
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'manuscript'
OUT = ROOT / 'build' / 'papers'
WORK = OUT / 'work'
STEMS = ('hexagon_main', 'technical_appendices')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--engine', choices=('tectonic', 'latexmk'), default='tectonic')
    parser.add_argument('--tectonic', default='tectonic', help='Tectonic executable or path')
    parser.add_argument('--bundle', help='Optional existing Tectonic bundle path')
    args = parser.parse_args()
    binary = args.tectonic if args.engine == 'tectonic' else 'latexmk'
    executable = shutil.which(binary)
    if executable is None:
        parser.error(f'Cannot find {binary!r}; install the selected TeX engine or provide --tectonic PATH.')
    if args.bundle and args.engine != 'tectonic':
        parser.error('--bundle is available only with --engine tectonic')
    bundle = str(Path(args.bundle).resolve()) if args.bundle else None
    if bundle and not Path(bundle).is_file():
        parser.error('The supplied offline bundle does not exist.')
    if not WORK.resolve().is_relative_to(ROOT.resolve()):
        raise RuntimeError('Build directory must remain inside this package.')
    OUT.mkdir(parents=True, exist_ok=True)
    if bundle:
        # A Windows drive prefix is interpreted as a URL scheme by some
        # Tectonic versions. Supply a relative slash-separated bundle path.
        try:
            bundle_argument = os.path.relpath(bundle, WORK).replace('\\', '/')
        except ValueError:
            local_bundle = OUT / 'offline-tex-bundle.zip'
            shutil.copyfile(bundle, local_bundle)
            bundle_argument = '../offline-tex-bundle.zip'
    else:
        bundle_argument = None
    # Preserve failed-build logs for diagnosis; every current source is refreshed.
    shutil.copytree(SOURCE, WORK, dirs_exist_ok=True)

    def run(command, log):
        with log.open('w', encoding='utf-8') as stream:
            completed = subprocess.run(command, cwd=WORK, stdout=stream,
                                       stderr=subprocess.STDOUT, check=False)
        if completed.returncode:
            raise RuntimeError(f'Command failed with status {completed.returncode}; see {log.relative_to(ROOT)}')

    def assemble():
        run([sys.executable, '-B', 'build_split.py'], OUT / 'assembly.log')

    def external_numbers():
        return [(WORK / folder / 'external_labels.tex').read_bytes()
                for folder in ('assembled_main', 'assembled_supplement')]

    assemble()
    for round_number in range(1, 5):
        previous = external_numbers()
        for stem in STEMS:
            if args.engine == 'tectonic':
                command = [executable, '-X', 'compile', stem + '.tex',
                           '--keep-logs', '--keep-intermediates']
                if bundle_argument:
                    command += ['--bundle', bundle_argument]
            else:
                command = [executable, '-xelatex', '-interaction=nonstopmode',
                           '-halt-on-error', stem + '.tex']
            run(command, OUT / f'{stem}-round-{round_number}.log')
            print(f'Compiled {stem}, round {round_number}.', flush=True)
        assemble()
        if external_numbers() == previous:
            break
    else:
        raise RuntimeError('External reference numbers failed to stabilize after four rounds.')

    source_check = json.loads((WORK / 'split_source_check.json').read_text(encoding='utf-8'))
    for key in ('missing_labels', 'unresolved_external_numbers_main',
                'unresolved_external_numbers_supplement'):
        if source_check[key]:
            raise RuntimeError(f'Unresolved references: {key}: {source_check[key]}')
    warnings = {}
    for stem in STEMS:
        log_text = (WORK / (stem + '.log')).read_text(encoding='utf-8', errors='replace')
        warnings[stem] = [line for line in log_text.splitlines()
                          if any(token in line for token in
                                 ('Overfull', 'Missing character', 'undefined', 'multiply defined'))]
        shutil.copyfile(WORK / (stem + '.pdf'), OUT / (stem + '.pdf'))
    record = {'status': 'PASS' if not any(warnings.values()) else 'REVIEW_REQUIRED',
              'engine': args.engine, 'rounds': round_number,
              'cross_document_references_stable': True,
              'main_cited_references': source_check['main_bibliography_count'],
              'companion_cited_references': source_check['supplement_bibliography_count'],
              'technical_source_fragments': source_check['appendix_sources'],
              'layout_warnings': warnings,
              'scope': 'Compilation and reference checks; inspect the rendered PDFs before release.'}
    (OUT / 'build-report.json').write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(record, indent=2))
    return 0 if record['status'] == 'PASS' else 1


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except RuntimeError as error:
        print(str(error), file=sys.stderr)
        raise SystemExit(1)
