"""Independent finite adversarial checks of the archived E5 classification.

Uses no manuscript generator, canonizer or reduction implementation.
The exhaustive coverage is stated in the JSON, not extrapolated to all k.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
import hashlib
import json
import random
import time

HERE=Path(__file__).resolve().parent

def degrees(rows):
    d=[0]*len(rows)
    incoming=[[] for _ in rows]
    for u,row in enumerate(rows):
        for v in row:d[v]+=1; incoming[v].append(u)
    return d,incoming

def irreducible(rows):
    d,inc=degrees(rows)
    for v,row in enumerate(rows):
        if not row and d[v]==0:return False
        if row==(v,) and d[v]==1:return False
        if d[v]==0 and len(row)==1:return False
        if not row and d[v]==1 and len(rows[inc[v][0]])==1:return False
        if d[v]==len(row)==1 and row[0]!=v:
            if row[0] not in rows[inc[v][0]]:return False
    return True

def components(rows):
    n=len(rows); adj=[set(row) for row in rows]
    for u,row in enumerate(rows):
        for v in row:adj[v].add(u)
    seen=set(); count=0
    for v in range(n):
        if v in seen:continue
        count+=1; seen.add(v); todo=[v]
        while todo:
            for w in adj[todo.pop()]:
                if w not in seen:seen.add(w);todo.append(w)
    return count

def expand(f):
    d=Counter(f); rows=[(v,) for v in f]
    for a in range(len(f)):
        for _ in range(2-d[a]):
            b=len(rows);p=b+1;v=b+2
            rows.extend([(a,),(b,v),(b,)])
    return tuple(rows)

def extract(rows):
    d,inc=degrees(rows)
    branches={v for v,row in enumerate(rows) if len(row)>1}
    anchors=[v for v in range(len(rows)) if d[v]>1 and not any(p in branches for p in inc[v])]
    pos={v:i for i,v in enumerate(anchors)}
    return tuple(pos[rows[v][0]] for v in anchors)

def function_key(f):
    """Independent leaf stripping, rooted unordered tuples and cycle rotations."""
    n=len(f); d=[0]*n; children=[[] for _ in f]
    for v in f:d[v]+=1
    q=deque(v for v in range(n) if d[v]==0)
    while q:
        v=q.popleft(); p=f[v]
        children[p].append(tuple(sorted(children[v])))
        d[p]-=1
        if d[p]==0:q.append(p)
    seen=set(); result=[]
    for start in range(n):
        if not d[start] or start in seen:continue
        cycle=[];v=start
        while v not in seen:
            seen.add(v);cycle.append(tuple(sorted(children[v])));v=f[v]
        result.append(min(tuple(cycle[i:]+cycle[:i]) for i in range(len(cycle))))
    return tuple(sorted(result))

def relabel(rows,p):
    result=[None]*len(rows)
    for u,row in enumerate(rows):result[p[u]]=tuple(sorted(p[v] for v in row))
    return tuple(result)

def aut_count(rows):
    """Generic exact backtracking on degree classes and adjacency matrices."""
    n=len(rows); d,inc=degrees(rows)
    adj=[set(row) for row in rows]
    sig=[(d[v],len(rows[v]),v in adj[v]) for v in range(n)]
    choices=[[w for w in range(n) if sig[w]==sig[v]] for v in range(n)]
    order=sorted(range(n),key=lambda v:(len(choices[v]),-(d[v]+len(rows[v]))))
    mapped={};used=set()
    def visit(t):
        if t==n:return 1
        v=order[t];total=0
        for w in choices[v]:
            if w in used:continue
            if any(((u in adj[v])!=(x in adj[w])) or ((v in adj[u])!=(w in adj[x])) for u,x in mapped.items()):continue
            mapped[v]=w;used.add(w);total+=visit(t+1);used.remove(w);del mapped[v]
        return total
    return visit(0)

def main():
    started=time.perf_counter(); result={}; tiny=[]
    for n in range(1,5):
        tested=0;roots=0;maximal=0
        row_options=[tuple(v for v in range(n) if mask>>v&1) for mask in range(1<<n)]
        for rows in product(row_options,repeat=n):
            tested+=1
            if not irreducible(rows):continue
            roots+=1;k=sum(max(len(row)-1,0) for row in rows)
            assert n<=4*k
            if n==4*k:
                maximal+=1;f=extract(rows)
                assert len(f)==k and max(Counter(f).values())<=2
                assert function_key(f)==function_key((0,))
                assert aut_count(rows)==1
        if n==4:assert maximal==24
        tiny.append({'n':n,'all_simple_loop_allowed_graphs':tested,'irreducible':roots,'equality_labelled':maximal})
        print('all graphs',tiny[-1],flush=True)
    result['all_graphs']=tiny

    # Every e_+=1 row family: exactly one row of size2, all others size0/1.
    excess_one=[]
    for n in [5,6]:
        tested=0;roots=0
        options=[()]+[(v,) for v in range(n)]
        for branch in range(n):
            for pair in combinations(range(n),2):
                for others in product(options,repeat=n-1):
                    rows=others[:branch]+(pair,)+others[branch:]
                    tested+=1
                    if irreducible(rows):roots+=1
        assert roots==0
        excess_one.append({'n':n,'all_excess_one_graphs':tested,'irreducible':roots})
        print('excess one',excess_one[-1],flush=True)
    result['above_bound_excess_one']=excess_one

    rng=random.Random(20261129); functional=[]
    for k in range(1,7):
        classes={};labelled=0;weight=Fraction();connected_weight=Fraction()
        for f in product(range(k),repeat=k):
            d=Counter(f)
            if max(d.values())>2:continue
            labelled+=1;rows=expand(f)
            assert len(rows)==4*k and irreducible(rows)
            assert sum(max(len(row)-1,0) for row in rows)==k
            assert extract(rows)==f
            assert components(rows)==components(tuple((v,) for v in f))
            den=1
            for a in range(k):den*=factorial(2-d[a])
            weight+=Fraction(1,den)
            if components(rows)==1:connected_weight+=Fraction(1,den)
            key=function_key(f)
            if key not in classes:classes[key]=f
        assert weight/factorial(k)==Fraction(comb(2*k,k),2**k)
        assert connected_weight/factorial(k)==Fraction(2**(k-1),k)
        aut_checks=0
        for key,f in classes.items():
            rows=expand(f)
            for _ in range(3):
                p=list(range(4*k));rng.shuffle(p)
                changed=relabel(rows,p)
                assert irreducible(changed)
                assert function_key(extract(changed))==key
            if k<=4:
                actual=aut_count(rows)
                d=Counter(f);factor=1
                for a in range(k):factor*=factorial(2-d[a])
                assert actual==aut_count(tuple((v,) for v in f))*factor
                aut_checks+=1
        functional.append({'k':k,'labelled_bounded_functions':labelled,'unlabelled_classes':len(classes),'connected_classes':sum(components(tuple((v,) for v in f))==1 for f in classes.values()),'automorphism_classes_checked':aut_checks,'random_relabellings':3*len(classes),'labelled_equality_count':factorial(4*k)*weight//factorial(k),'labelled_connected_equality_count':factorial(4*k)*connected_weight//factorial(k)})
        print('functions',functional[-1],flush=True)
    result['functional_expansion']=functional

    binary=[]
    for k in range(1,4):
        n=2*k;total=0;connected=0;keys=set()
        for f in product(range(n),repeat=n):
            d=Counter(f)
            if any(v!=2 for v in d.values()):continue
            total+=1
            if components(tuple((v,) for v in f))==1:connected+=1
            keep=sorted(d);pos={v:i for i,v in enumerate(keep)}
            reduced=tuple(pos[f[v]] for v in keep)
            assert len(reduced)==k and max(Counter(reduced).values())<=2
            keys.add(function_key(reduced))
        assert total==factorial(n)*Fraction(comb(2*k,k),2**k)
        assert connected==factorial(n)*Fraction(2**(k-1),k)
        binary.append({'k':k,'all_functions_examined':n**n,'binary_labelled':total,'connected_binary_labelled':connected,'reduced_isomorphism_classes':len(keys)})
    result.update({'strict_binary':binary,'status':'PASS','seed':20261129,'seconds':round(time.perf_counter()-started,3),'scope':'Finite independent model checks only, no proof of asymptotic generation bounds. General classification checked symbolically in companion report. No manuscript modules imported.','script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
    (HERE/'check_e5.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('PASS',result['seconds'],flush=True)

if __name__=='__main__':main()
