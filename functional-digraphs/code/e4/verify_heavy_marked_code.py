"""Explicit finite oracle for the NEW heavy-order marked-spine graph code.

This tests intrinsic normalization, source metadata and stable marked anchors.
It materializes all strings and is NOT the polylogarithmic batch algorithm.
"""
from __future__ import annotations
import itertools as it
import json
from pathlib import Path
import time
from verify_path_batch import (graphs, excess, indegrees, components, relabel,
    chain_lengths, canon, sources, remove_vertices)


def positive(g):
    return all(sum(max(len(g[v])-1,0) for v in cc)>0 for cc in components(g))


def choices(g):
    for f in it.product(*(sorted(row) if row else [None] for row in g)):
        extras = [(v,w) for v,row in enumerate(g) for w in sorted(row) if w != f[v]]
        for e in it.permutations(extras):
            yield f,e


def marked(g,f,e):
    n=len(g); masks=[0]*n; children=[[] for _ in g]; di=[0]*n
    for i,(v,w) in enumerate(e):
        masks[v]|=1<<(2*i); masks[w]|=1<<(2*i+1)
    for v,w in enumerate(f):
        if w is not None: children[w].append(v); di[w]+=1
    todo=[v for v in range(n) if di[v]==0]
    for v in todo:
        w=f[v]
        if w is not None:
            di[w]-=1
            if di[w]==0: todo.append(w)
    cyc={v for v in range(n) if di[v]}
    for v in cyc: children[f[v]].remove(v)
    code={}; size={}; maskbelow={}; meta={}; orderbelow={}
    def rec(v):
        for w in children[v]: rec(w)
        children[v].sort(key=lambda w:(size[w],code[w]))
        size[v]=1+sum(size[w] for w in children[v])
        code[v]=(0,masks[v]+10)+sum((code[w] for w in children[v]),())+(1,)
        orderbelow[v]=[v]+sum((orderbelow[w] for w in children[v]),[])
        maskbelow[v]=masks[v]
        for w in children[v]: maskbelow[v]|=maskbelow[w]
        op=not masks[v] and (not children[v] or (len(children[v])==1 and meta[children[v][0]][0]))
        if op:
            meta[v]=(True,size[v],v if not children[v] else meta[children[v][0]][2])
        else:
            val=max((meta[w][1] for w in children[v]),default=0)
            leaf=next((meta[w][2] for w in children[v] if val and meta[w][1]==val),None)
            meta[v]=(False,val,leaf)
    comps=[]; anchors=[]
    for r,w in enumerate(f):
        if w is None:
            rec(r); assert maskbelow[r]
            low=maskbelow[r]&-maskbelow[r]
            comps.append((low,(2,)+code[r]+(4,),[r]))
            anchors.append((low,r))
    done=set()
    for v in sorted(cyc):
        if v in done: continue
        rr=[]; w=v
        while w not in done:
            done.add(w); rr.append(w); w=f[w]
        mm=0
        for r in rr: rec(r); mm|=maskbelow[r]
        assert mm
        low=mm&-mm; anchor=next(r for r in rr if maskbelow[r]&low)
        j=rr.index(anchor); rr=rr[j:]+rr[:j]
        comps.append((low,(3,)+sum((code[r] for r in rr),())+(4,),rr))
        anchors.append((low,anchor))
    comps.sort()
    flat=sum((x[1] for x in comps),())
    order=sum((sum((orderbelow[r] for r in rr),[]) for _,_,rr in comps),[])
    candidates=[meta[w] for _,_,rr in comps for r in rr for w in children[r]]
    val=max((z[1] for z in candidates),default=0)
    leaf=next((z[2] for z in candidates if val and z[1]==val),None)
    norm=relabel(g,order)
    ll=chain_lengths(norm)
    expected=min(ll,key=lambda v:(-ll[v],v)) if ll else None
    assert (order.index(leaf) if leaf is not None else None)==expected
    return (excess(g),flat),norm,tuple(sorted(anchors)),leaf


def heavy_canon(g):
    best=None; norm=None; nr=0
    for f,e in choices(g):
        kk,gg,_,_=marked(g,f,e); nr+=1
        if best is None or kk<best: best,norm=kk,gg
        elif kk==best: assert gg==norm
    return best,norm,nr


def run():
    start=time.monotonic(); stats={'positive_labelled_hosts':0,'marked_spines':0,
        'reference_isomorphism_crosschecks':0,'relabel_checks':0,
        'source_insertion_anchor_checks':0,'selected_deletion_anchor_checks':0}
    code_to_old={}; old_to_code={}
    for n in range(5):
        for g in graphs(n,2):
            if not positive(g): continue
            kk,gg,nr=heavy_canon(g)
            old=canon(g)[0]
            assert code_to_old.setdefault(kk,old)==old
            assert old_to_code.setdefault(old,kk)==kk
            stats['positive_labelled_hosts']+=1; stats['marked_spines']+=nr
            stats['reference_isomorphism_crosschecks']+=1
            if n and stats['positive_labelled_hosts']%13==0:
                assert heavy_canon(relabel(g,list(reversed(range(n)))))[0]==kk
                stats['relabel_checks']+=1
            # One representative per old type suffices for structural anchor
            # interfaces, and controls redundant explicit candidate copying.
            if gg!=g: continue
            for f,e in choices(g):
                _,_,anchors,_=marked(g,f,e)
                for target in range(n):
                    child=g+(frozenset({target}),)
                    fc=f+(target,)
                    _,_,newanchors,leaf=marked(child,fc,e)
                    assert newanchors==anchors
                    stats['source_insertion_anchor_checks']+=1
                    # Delete the ACTUAL longest/preorder-selected source. It
                    # may be old. Compare physical anchors after renumbering.
                    keep=[v for v in range(n+1) if v!=leaf]
                    mp={v:i for i,v in enumerate(keep)}
                    par=remove_vertices(child,{leaf})
                    fp=tuple(None if fc[v] is None else mp[fc[v]] for v in keep)
                    ep=tuple((mp[v],mp[w]) for v,w in e)
                    _,_,post,_=marked(par,fp,ep)
                    assert post==tuple((low,mp[r]) for low,r in anchors)
                    stats['selected_deletion_anchor_checks']+=1
    result={'status':'PASS','scope':{'all_labelled_positive_component_graphs_n_at_most':4,
        'branching_excess_at_most':2,'loops_and_sinks_allowed':True,
        'intrinsic_order':'plain coloured parentheses; children sorted by (size,code); endpoint-marked cycle anchors',
        'limitations':'Full explicit reference strings; not a heavy-path/dynamic-string complexity implementation.'},
        'checks':stats,'isomorphism_classes':len(old_to_code),
        'elapsed_seconds':round(time.monotonic()-start,3)}
    Path(__file__).with_name('heavy_marked_code_results.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__=='__main__': run()
