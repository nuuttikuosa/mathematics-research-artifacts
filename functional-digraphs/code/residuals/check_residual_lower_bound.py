"""Independent brute cyclic-minimum verification of the suffix-state family."""
from pathlib import Path
from itertools import product
import hashlib,json,time
start=time.perf_counter()
def can(w):
    return min(w[i:]+w[:i] for i in range(len(w)))
def accepting(w,v):
    return can(w)==w and w<v<=can(w[::-1])
def pref(w,v):
    j=0
    while j<min(len(w),len(v)) and w[j]==v[j]:j+=1
    return j
def suff(w,v):
    return max(j for j in range(min(len(w),len(v))+1) if not j or w[-j:]==v[:j])
families=[];pair_checks=0
for m in range(1,8):
    n=2*m+6;v='a'+'c'*(n-1);p='ab'
    assert can(v)==v and can(v[::-1])==v
    words=[''.join(x) for x in product('bc',repeat=m)]
    t=m+4
    sub=sorted(set((v+v)[i:i+t] for i in range(n)))
    assert sub[-1]=='c'*t
    columns=[];oldstates=set();entries=0
    for Y in words:
        u='dab'+Y+'d';assert len(u)==t
        assert accepting(p+Y+u,v)
        r=u[::-1]
        oldstates.add((pref(r,v),suff(r,v),max(s for s in sub if s<r),r in sub))
        column=[]
        for X in words:
            w=p+X+u
            value=accepting(w,v)
            assert value==(X<=Y),(m,X,Y,w,can(w),can(w[::-1]))
            assert w<v and can(w[::-1])>v
            column.append(int(value));pair_checks+=1;entries+=int(value)
        columns.append(tuple(column))
    assert len(set(columns))==2**m
    assert oldstates=={(0,0,'c'*t,False)}
    # The brute-computed matrix is triangular with unit diagonal.
    for row in range(len(words)):
        assert columns[row][row]==1
        assert all(columns[col][row]==0 for col in range(row))
    families.append({'m':m,'length':n,'tails':len(words),'distinct_completion_columns':len(set(columns)),
        'old_state':list(next(iter(oldstates))),'accepted_pairs':entries,'rank_certificate':'upper triangular with all diagonal entries1'})
witnesses=[]
for v,u1,u2 in [('acacacb','bbc','bcc'),('acacacc','bbc','cbc')]:
    n=len(v);p='ab';h='ca'
    assert accepting(p+h+u2,v) and not accepting(p+h+u1,v)
    r1=[''.join(x) for x in product('abc',repeat=n-len(p)-len(u1)) if accepting(p+''.join(x)+u1,v)]
    r2=[''.join(x) for x in product('abc',repeat=n-len(p)-len(u2)) if accepting(p+''.join(x)+u2,v)]
    assert h not in r1 and h in r2
    assert not [z for z in 'abc' if accepting(p+z+'a'+u1,v)]
    assert 'c' in [z for z in 'abc' if accepting(p+z+'a'+u2,v)]
    witnesses.append({'threshold':v,'tail1':u1,'tail2':u2,'distinguishing_left_completion':h,
        'residual1':r1,'residual2':r2})
out={'status':'PASS','pair_checks':pair_checks,'families':families,'original_witnesses':witnesses,
    'seconds':time.perf_counter()-start,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'scope':'Brute cyclic minima verify finite family instances and old-state collisions. General exponential and linear-rank results require the written proof. No lower bound for every counting algorithm or for space to encode one state.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2))
