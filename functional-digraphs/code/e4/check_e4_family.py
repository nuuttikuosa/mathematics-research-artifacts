"""Independent finite checks of the loopless E4 projection walkthrough.

No production canonizer or parent code is imported. Source priority suffices
on the tested family. All tied choices are checked, so the result is independent
of the canonical representative used to break those ties.
"""
from collections import Counter
from itertools import permutations
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parent

def family(long,short):
    assert long>=short>=0
    # b,b',r,r' = 0,1,2,3.
    edges={(0,1),(1,0),(0,2),(2,3),(3,2)}
    n=4
    for length in [long,short]:
        target=2
        for _ in range(length):
            edges.add((n,target))
            target=n
            n+=1
    return n,frozenset(edges)

def degrees(graph):
    n,edges=graph
    ins=[0]*n;outs=[0]*n
    for a,b in edges:
        outs[a]+=1;ins[b]+=1
    return ins,outs

def source_chains(graph):
    n,edges=graph
    ins,outs=degrees(graph)
    heads={a:b for a,b in edges if outs[a]==1}
    result=[]
    for tip in range(n):
        if (ins[tip],outs[tip])!=(0,1):continue
        chain=[tip]
        v=heads[tip]
        while (ins[v],outs[v])==(1,1):
            assert v not in chain
            chain.append(v);v=heads[v]
        result.append(tuple(chain))
    return result

def delete(graph,vertex):
    n,edges=graph
    remaining=[u for u in range(n) if u!=vertex]
    mapping={v:i for i,v in enumerate(remaining)}
    return n-1,frozenset((mapping[a],mapping[b]) for a,b in edges
                         if a!=vertex and b!=vertex)

def source_parents(graph):
    chains=source_chains(graph)
    if not chains:return []
    longest=max(map(len,chains))
    return [delete(graph,p[0]) for p in chains if len(p)==longest]

def extensions(graph):
    chains=source_chains(graph)
    assert chains
    longest=max(map(len,chains))
    n,edges=graph
    return [(n+1,edges|{(n,p[0])}) for p in chains if len(p)==longest]

def isomorphic(left,right):
    # Backtracking on a common equitable degree refinement; all candidates
    # are still verified against the full directed adjacency relation.
    if left[0]!=right[0]:return False
    n=left[0]
    ei,ej=left[1],right[1]
    colours=[]
    for graph in [left,right]:
        ins,outs=degrees(graph)
        colours.append([(ins[v],outs[v],(v,v) in graph[1]) for v in range(n)])
    def compress(pair):
        keys={x for row in pair for x in row}
        ids={x:i for i,x in enumerate(sorted(keys))}
        return [[ids[x] for x in row] for row in pair]
    colours=compress(colours)
    for _ in range(n):
        refined=[]
        for graph,row in zip([left,right],colours):
            edges=graph[1]
            refined.append([(row[v],tuple(sorted(row[b] for a,b in edges if a==v)),
                              tuple(sorted(row[a] for a,b in edges if b==v))) for v in range(n)])
        new=compress(refined)
        if len(set(new[0]+new[1]))==len(set(colours[0]+colours[1])):
            colours=new;break
        colours=new
    if Counter(colours[0])!=Counter(colours[1]):return False
    mapping={};used=set()
    def search():
        if len(mapping)==n:return True
        pending=[u for u in range(n) if u not in mapping]
        def options(u):
            return [v for v in range(n) if v not in used and colours[0][u]==colours[1][v]
                    and all(((u,a) in ei)==((v,b) in ej) and ((a,u) in ei)==((b,v) in ej)
                            for a,b in mapping.items())]
        choices=[(options(u),u) for u in pending]
        candidates,u=min(choices,key=lambda pair:len(pair[0]))
        for v in candidates:
            mapping[u]=v;used.add(v)
            if search():return True
            del mapping[u];used.remove(v)
        return False
    return search()

def base(graph):
    current=graph
    steps=0
    while True:
        parents=source_parents(current)
        if not parents:return current,steps
        candidate=parents[0]
        # The source-free case is irrelevant to stopping at B_s with s>=1.
        if not source_chains(candidate):return current,steps
        if not any(isomorphic(current,e) for e in extensions(candidate)):
            return current,steps
        current=candidate;steps+=1

def main():
    family_checks=parent_choices=extension_choices=base_checks=0
    for long in range(1,13):
        for short in range(1,long+1):
            graph=family(long,short)
            n,edges=graph
            ins,outs=degrees(graph)
            assert n==4+long+short
            assert all(a!=b for a,b in edges)
            assert max(ins)==4 and max(outs)==2
            assert sum(max(d-1,0) for d in outs)==1
            expected=family(long-1,short) if long>short else family(long,short-1)
            for p in source_parents(graph):
                assert isomorphic(p,expected)
                parent_choices+=1
            for enlarged in extensions(graph):
                assert isomorphic(enlarged,family(long+1,short))
                assert all(isomorphic(p,graph) for p in source_parents(enlarged))
                extension_choices+=1
            actual,steps=base(graph)
            assert isomorphic(actual,family(short,short))
            assert steps==long-short
            family_checks+=1;base_checks+=1
    q_checks=0
    for s in range(2,13):
        raw_parent=source_parents(family(s,s))[0]
        q,steps=base(raw_parent)
        assert isomorphic(q,family(s-1,s-1))
        assert steps==1
        q_checks+=1
    target_checks=0
    for n in range(6,31):
        outputs=[]
        for s in range(1,(n-4)//2+1):
            state=family(s,s)
            for _ in range(n-state[0]):state=extensions(state)[0]
            assert isomorphic(state,family(n-4-s,s))
            assert all(not isomorphic(state,earlier) for earlier in outputs)
            outputs.append(state);target_checks+=1
    # All labels of the smallest tied example; both selected tips are checked.
    relabellings=0
    graph=family(1,1)
    for p in permutations(range(graph[0])):
        relabelled=(graph[0],frozenset((p[a],p[b]) for a,b in graph[1]))
        assert all(isomorphic(par,family(1,0)) for par in source_parents(relabelled))
        assert all(isomorphic(ext,family(2,1)) for ext in extensions(relabelled))
        relabellings+=1
    record={'status':'PASS','family':'loopless two-two-cycle core with b->r and two in-paths to r',
            'family_checks':family_checks,'longest_chain_parent_choices':parent_choices,
            'preferred_extension_choices':extension_choices,'base_checks':base_checks,
            'projected_parent_checks':q_checks,'exact_target_checks':target_checks,
            'target_sizes':'6..30','all_relabellings_smallest_tied_graph':relabellings,
            'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'limits':'Finite illustration checks; not a proof of the general projected-child classification or asymptotic delay. Source priority is verified only where source chains exist; canonical ties are resolved by checking every tied choice.'}
    (ROOT/'e4_family_validation.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(record,indent=2))

if __name__=='__main__':main()
