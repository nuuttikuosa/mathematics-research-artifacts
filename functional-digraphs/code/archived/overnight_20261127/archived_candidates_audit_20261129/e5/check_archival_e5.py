"""Run the archived E5 generator against the independent finite oracle."""
from pathlib import Path
import hashlib,json,sys
from itertools import product
from collections import Counter
from check_e5 import function_key,extract,irreducible,components
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
sys.path.insert(0,str(BASE/'bounded_extra_arcs'))
from kernel_equality import maximal_kernels

results=[]
for k in range(1,7):
    expected={function_key(f) for f in product(range(k),repeat=k) if max(Counter(f).values())<=2}
    expected_connected={key for key in expected if len(key)==1}
    for connected in [False,True]:
        actual=[]
        for rows in maximal_kernels(k,connected=connected):
            assert len(rows)==4*k and irreducible(rows)
            key=function_key(extract(rows));actual.append(key)
            if connected:assert components(rows)==1
        target=expected_connected if connected else expected
        assert len(set(actual))==len(actual)
        assert set(actual)==target
        results.append({'k':k,'connected':connected,'classes':len(actual),'exact_set_match':True})
modules={}
for module in list(sys.modules.values()):
    p=getattr(module,'__file__',None)
    if p:
        path=Path(p).resolve()
        if path.is_relative_to(BASE) and path.is_file():
            modules[path.relative_to(BASE).as_posix()]=hashlib.sha256(path.read_bytes()).hexdigest()
record={'status':'PASS','scope':'Archived generator output correctness for k<=6, exact class sets. Does not establish full delay or packed-space complexity.','results':results,'loaded_local_modules':modules,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(HERE/'check_archival_e5.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
print(json.dumps(record,indent=2))
