"""Exploratory canonical ceiling/equality structure; not production bounds.

Uses necklace comparisons directly as a reference. The verified bracelet
oracle is imported only for optional threshold invariance checks.
"""
from bisect import bisect_left
from itertools import product
from pathlib import Path
import hashlib
import json
import time

from refined_bracelet import Alphabet, Threshold, automaton_parameters


def necklace(word):
    return min(word[i:]+word[:i] for i in range(len(word)))


def ceiling(word, q):
    a=list(word)
    n=len(a)
    p=1
    for i in range(1,n):
        if a[i]<a[i-p]:
            for j in range(i,n):
                a[j]=a[j-p]
            break
        if a[i]>a[i-p]:
            p=i+1
    periods=[p]
    while n%p:
        j=n-1
        while a[j]==q-1:
            j-=1
        assert j>=p
        a[j]+=1
        p=j+1
        for i in range(p,n):
            a[i]=a[i-p]
        assert p>periods[-1]
        periods.append(p)
    return tuple(a),p,periods


def equality_sccs(word,e):
    """Tarjan SCCs in the same-letter equality-only tensor graph."""
    n=len(word)
    edges=[[] for _ in range(n*n)]
    for s in range(n):
        for t in range(n):
            if word[s]==word[t]:
                edges[s*n+e[t]].append(e[s]*n+t)
    index=0
    indices={}
    low={}
    active=set()
    stack=[]
    cyclic=[]
    def visit(v):
        nonlocal index
        indices[v]=low[v]=index
        index+=1
        stack.append(v)
        active.add(v)
        for w in edges[v]:
            if w not in indices:
                visit(w)
                low[v]=min(low[v],low[w])
            elif w in active:
                low[v]=min(low[v],indices[w])
        if low[v]==indices[v]:
            group=[]
            while True:
                w=stack.pop()
                active.remove(w)
                group.append(w)
                if w==v:
                    break
            if len(group)>1 or v in edges[v]:
                cyclic.append(group)
    for v in range(n*n):
        if v not in indices:
            visit(v)
    return cyclic


def run():
    started=time.time()
    ceilings=structures=invariance=0
    max_rounds=0
    worst=None
    cycles={0:0,1:0}
    for q,maxn in [(2,13),(3,8),(4,6)]:
        for n in range(1,maxn+1):
            necklaces=[w for w in product(range(q),repeat=n) if necklace(w)==w]
            for w in product(range(q),repeat=n):
                c,p,periods=ceiling(w,q)
                assert c==necklaces[bisect_left(necklaces,w)],(q,w,c)
                ceilings+=1
                if len(periods)>max_rounds:
                    max_rounds=len(periods)
                    worst=(q,w,c,periods)
            for c in necklaces:
                H,e=automaton_parameters(c)
                p=next(d for d in range(1,n+1) if n%d==0 and c==c[:d]*(n//d))
                assert H==list(c),(q,c,H)
                assert e==list(range(1,n))+[n-p],(q,c,e,p)
                cyclic=equality_sccs(c,e)
                achiral=necklace(c[::-1])==c
                assert len(cyclic)==int(achiral),(q,c,cyclic)
                if cyclic:
                    assert len(cyclic[0])==p,(q,c,p,cyclic)
                cycles[len(cyclic)]+=1
                structures+=1
    alphabet=Alphabet([(1,2),(2,1)],8)
    for n in range(1,5):
        for w in product(range(3),repeat=n):
            c,_,_=ceiling(w,3)
            # One threshold is replaced; not a relabelling of the letters.
            assert Threshold(alphabet,w).all_above()['above']==Threshold(alphabet,c).all_above()['above']
            invariance+=1
    return {'status':'PASS','elapsed_seconds':round(time.time()-started,3),
            'all_word_ceiling_comparisons':ceilings,'canonical_dfa_and_equality_scc_checks':structures,
            'equality_graph_cycle_counts':cycles,'maximum_successor_rounds_including_initial':max_rounds,
            'worst_case':worst,'mixed_weight_threshold_replacement_checks':invariance,
            'scope':'Canonical-ceiling and equality graph structure only. No stronger bracelet time bound follows from these finite tests.'}


if __name__=='__main__':
    result=run()
    result['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(__file__).with_name('explore_canonical_threshold_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
