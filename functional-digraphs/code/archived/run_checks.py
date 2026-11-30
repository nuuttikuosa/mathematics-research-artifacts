"""Run the six bounded audit checks using only this package and Python's stdlib.

Usage: python -I -B -S run_checks.py
Results: portable_test_checks.json and smoke_checks/*.json/*.txt.
These checks do not establish asymptotic complexity or historical novelty.
"""
from pathlib import Path
import argparse
import contextlib
import hashlib
import importlib.abc
import importlib.machinery
import io
import json
import os
import runpy
import subprocess
import sys
import sysconfig
import time
import traceback

ROOT=Path(__file__).resolve().parent
AUDIT=Path('overnight_20261127/archived_candidates_audit_20261129')
TESTS=[AUDIT/'e1/check_e1.py',AUDIT/'e2/independent_checks.py',
       AUDIT/'e2/rytter_reduction_check.py',AUDIT/'e3/independent_e3_audit.py',
       AUDIT/'e5/check_e5.py',AUDIT/'e5/check_archival_e5.py']

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def inside(path,base):
    try:path.relative_to(base);return True
    except ValueError:return False

def stdlib(path):
    # -S suppresses site packages. Explicitly reject those directories even
    # when nested inside the interpreter's normal installation prefix.
    if any(p.lower() in ('site-packages','dist-packages') for p in path.parts):
        return False
    bases={Path(sys.base_prefix).resolve(),Path(sys.prefix).resolve(),
           Path(sysconfig.get_path('stdlib')).resolve(),
           Path(sysconfig.get_path('platstdlib')).resolve()}
    return any(inside(path,b) for b in bases)

class LocalOrStdlib(importlib.abc.MetaPathFinder):
    def find_spec(self,fullname,path=None,target=None):
        spec=importlib.machinery.PathFinder.find_spec(fullname,path,target)
        if spec is not None and spec.origin not in (None,'built-in','frozen'):
            origin=Path(spec.origin).resolve()
            if not inside(origin,ROOT) and not stdlib(origin):
                raise ImportError('External dependency rejected: '+str(origin))
        return spec

def one(rel,out):
    started=time.perf_counter()
    script=(ROOT/rel).resolve()
    assert inside(script,ROOT) and script.is_file()
    sys.dont_write_bytecode=True
    # Each test has its own fresh process: same module names cannot leak
    # between V4 and working-implementation test runs.
    sys.path.insert(0,str(script.parent))
    for i,finder in enumerate(sys.meta_path):
        if finder is importlib.machinery.PathFinder:
            sys.meta_path.insert(i,LocalOrStdlib());break
    capture=io.StringIO()
    result={'test':Path(rel).as_posix(),'script_sha256':sha(script),
            'status':'RUNNING','external_nonstdlib_modules':[]}
    try:
        with contextlib.redirect_stdout(capture),contextlib.redirect_stderr(capture):
            runpy.run_path(str(script),run_name='__main__')
        result['status']='PASS'
    except BaseException as exc:
        result['status']='FAIL'
        result['error']=repr(exc)
        capture.write(traceback.format_exc())
    loaded={}
    for name,module in sorted(sys.modules.items()):
        loc=getattr(module,'__file__',None)
        if not loc:continue
        p=Path(loc).resolve()
        if inside(p,ROOT):
            if p.is_file():loaded[p.relative_to(ROOT).as_posix()]=sha(p)
        elif not stdlib(p):
            result['external_nonstdlib_modules'].append({'name':name,'path':str(p)})
    if result['external_nonstdlib_modules']:result['status']='FAIL'
    result['loaded_package_modules']=loaded
    result['seconds']=round(time.perf_counter()-started,4)
    result['python']=sys.version
    result['isolated']=bool(sys.flags.isolated)
    result['no_site']=bool(sys.flags.no_site)
    target=ROOT/out
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    target.with_suffix('.txt').write_text(capture.getvalue(),encoding='utf8')
    print(json.dumps({'test':rel,'status':result['status'],'seconds':result['seconds']}))
    return 0 if result['status']=='PASS' else 1

def all_checks():
    all_results=[]
    for i,rel in enumerate(TESTS,1):
        out=Path('smoke_checks')/f'{i:02d}_{rel.parent.name}_{rel.stem}.json'
        cmd=[sys.executable,'-I','-B','-S',str(ROOT/'run_checks.py'),
             '--one',rel.as_posix(),'--output',out.as_posix()]
        proc=subprocess.run(cmd,cwd=ROOT,capture_output=True,text=True,encoding='utf8')
        print(proc.stdout.strip(),flush=True)
        if proc.stderr:print(proc.stderr,file=sys.stderr,flush=True)
        if not (ROOT/out).exists():
            all_results.append({'test':rel.as_posix(),'status':'FAIL',
                                'returncode':proc.returncode,'stderr':proc.stderr})
        else:all_results.append(json.loads((ROOT/out).read_text(encoding='utf8')))
    union={k:v for result in all_results for k,v in result.get('loaded_package_modules',{}).items()}
    ledger=json.loads((ROOT/'portable_dependency_ledger.json').read_text(encoding='utf8'))
    production={e['path']:e for e in ledger['entries'] if e['role'].startswith('production')}
    unused=sorted(set(production)-set(union))
    dependency_drift=[p for p,e in production.items() if not (ROOT/p).is_file() or sha(ROOT/p)!=e['sha256']]
    record={'status':'PASS' if all(x['status']=='PASS' for x in all_results) and not unused and not dependency_drift else 'FAIL',
            'checks':all_results,'loaded_package_module_union':union,
            'production_dependencies_not_imported':unused,'dependency_hash_mismatches':dependency_drift,
            'scope':'Finite bounded semantic checks. No asymptotic proof, historic-priority certificate, or machine-space benchmark.',
            'original_workspace_needed':False,'third_party_packages_needed':False,
            'runner_sha256':sha(ROOT/'run_checks.py')}
    (ROOT/'portable_test_checks.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
    print(json.dumps({'status':record['status'],'tests':len(all_results),
                      'loaded_package_files':len(union),'unused_production':unused},indent=2))
    return 0 if record['status']=='PASS' else 1

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--one');ap.add_argument('--output')
    args=ap.parse_args()
    raise SystemExit(one(args.one,args.output) if args.one else all_checks())
