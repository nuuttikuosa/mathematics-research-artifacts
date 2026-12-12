"""Auxiliary verification for Section 3.3. Run with Python 3 without -O."""
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'anc'))
from local_weights import rank
counts=[]
for m in range(1,5):
    verts=range(1<<m)
    for s in range(m+1):
        tests=[u for u in verts if u.bit_count()<s]
        cols={v:tuple(int((v&u)==u) for u in tests) for v in verts}
        found=0
        for support in combinations(verts,1<<s):
            d=len(support)-rank([cols[v] for v in support])
            if not d:continue
            assert d==1
            found+=1
            for chosen in (x for x in verts if x.bit_count()==s):
                if len({v&chosen for v in support})!=len(support):continue
                bits=[tuple((v>>i)&1 for v in support) for i in range(m)]
                allowed={tuple([a]*len(support)) for a in range(2)}
                for i in range(m):
                    if (chosen>>i)&1:
                        allowed.update([bits[i],tuple(1-a for a in bits[i])])
                assert set(bits)<=allowed
                assert all(sum((-1)**((v&chosen).bit_count()) for v in support if v&u==u)==0 for u in tests)
                break
            else:
                raise AssertionError((m,s,support))
        print(m,s,found)
        if m>=3 and s>0:
            counts.append(found)
assert counts==[28,12,1,120,100,20,1]
print("PASS: integer ranks, Boolean structure and alternating signs. All seven recorded values agree.")
