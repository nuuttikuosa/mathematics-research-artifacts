"""Independent arithmetic checks of the power-labelled construction.
Python 3.10+ standard library. The inverse sees no prescribed box support.
"""
from collections import Counter
from fractions import Fraction
from itertools import product, combinations, count
from math import gcd,lcm,isqrt,prod
from functools import lru_cache

def primes():
    for p in count(3,2):
        if all(p%i for i in range(2,isqrt(p)+1)):
            yield p

def split(s,bases):
    answer={}
    for p in bases:
        while s%p==0:
            s//=p
            answer[p]=answer.get(p,0)+1
    assert s==1
    return answer

def tuples(d,e):
    if d==1:
        yield (e,)
    else:
        for i in range(1,e-d+2):
            for x in tuples(d-1,e-i):
                yield (i,*x)

def tuple_test():
    pairs=witnesses=0
    for k in range(3,8):
        for b in range(1,8):
            E=list(tuples(k-1,b+k-2))
            for u in E:
                for v in E:
                    if u!=v:
                        assert any(f>=e+1 for e,f in zip(u,v))
                        pairs+=1
                for i,e in enumerate(u):
                    if e<b:
                        assert any(v[i]==e+1 and all(v[j]<=u[j] for j in range(len(u)) if j!=i) for v in E)
                        witnesses+=1
    print("different ordered tuples",pairs,"private coordinate checks",witnesses)

def key(x):
    return tuple(sorted((s,z) for s,z in x.items() if z))

def image(A,x):
    y=Counter()
    for a in A:
        for t,z in x.items():
            y[lcm(a,t)]+=gcd(a,t)*z
    return dict(key(y))

def solve(A,B,pr):
    """Expand every possible divisor even at missing prime-power levels.
    Eliminate from AX=B directly using exact rationals. A free-column trial
    outside its per-row upper bound is impossible by nonnegativity.
    """
    assert B and min(B.values())>0
    domain=set()
    for v in B:
        powers=split(v,pr)
        domain.update(prod(t) for t in product(*[[p**i for i in range(e+1)] for p,e in powers.items()]))
    caps={}
    mat={r:{0:Fraction(-z)} for r,z in B.items()}
    for t in domain:
        col=image(A,{t:1})
        cap=min(B.get(v,0)//z for v,z in col.items())
        if cap:
            caps[t]=cap
            for v,z in col.items():
                mat[v][t]=Fraction(z)
    rows=list(mat.values())
    pivots=[]
    tail=[]
    for t in sorted(caps,key=lambda t:(caps[t],t),reverse=True):
        sel=[r for r in rows if t in r]
        if not sel:
            tail.append(t)
            continue
        r=min(sel,key=len)
        rows.remove(r)
        alpha=r.pop(t)
        z={k:y/alpha for k,y in r.items()}
        pivots.append((t,z))
        for v in sel:
            if v is r:
                continue
            c=v.pop(t)
            for k,y in z.items():
                v[k]=v.get(k,0)-c*y
                if not v[k]:
                    del v[k]
    assert not any(rows)
    ways=prod(caps[t]+1 for t in tail)
    assert ways<=500000
    ans=set()
    for free in product(*(range(1+caps[t]) for t in tail)):
        x={0:1,**dict(zip(tail,free))}
        for t,y in reversed(pivots):
            z=-sum((x[k]*v for k,v in y.items()),Fraction(0))
            if z.denominator!=1 or not 0<=z<=caps[t]:
                break
            x[t]=int(z)
        else:
            del x[0]
            assert image(A,x)==B
            ans.add(key(x))
    return ans,(len(domain),len(caps),len(tail),ways)

def run(k,n,h,E,indices,conditions,decoration=False):
    """n roots, h children at each of k-2 further levels, E maximum exponent.
    Each chosen line fixes the empty subset elsewhere, or a common singleton
    at all other bundles. Every test uses distinct roots.
    """
    pool=primes()
    vertex={}
    for level in range(k-1):
        for prefix in product(range(n),*([range(h)]*level)):
            vertex[prefix]=next(pool)
    roots=[vertex[i,] for i in range(n)]
    bundles={}
    A=[]
    for path in [s for s in vertex if len(s)==k-1]:
        for e in tuples(k-1,E+k-2):
            prefix=prod(vertex[path[:j+1]]**a for j,a in enumerate(e))
            leaves=[next(pool),next(pool)]
            bundles[path,e]=leaves
            A.extend(prefix*p for p in leaves)
    guard=[next(pool) for _ in range(k)]
    G=prod(guard)
    universe=set(guard+list(vertex.values())+sum(bundles.values(),[]))
    M=lcm(*A,G)
    chosen=[list(bundles)[i] for i in indices]
    assert len({path[0] for path,e in chosen})==len(chosen)
    base={s:(leaves[0] if decoration and s in chosen else 1) for s,leaves in bundles.items()}
    vectors=[]
    for path,e in chosen:
        W=list(bundles[path,e])
        for i,t in enumerate(e):
            W.extend(p for key0,p in vertex.items() if len(key0)==i+1
                     and key0[:-1]==path[:i] and key0[-1]!=path[i])
            if t<E:
                W.append(vertex[path[:i+1]]**(t+1))
        U=prod(z for d,z in base.items() if d!=(path,e))
        top=U*prod(W)
        assert M%top==0
        z={}
        for mask in product([0,1],repeat=len(W)):
            s=U*prod(x for x,q in zip(W,mask) if q)
            hits=all(any(a%(p**v)==0 for p,v in split(s,universe).items()) for a in A)
            assert hits==(s==top)
            z[s]=(-1)**len(split(s,universe))*(top//s)
        assert not image(A,z)
        vectors.append(z)
    cells=set().union(*vectors)
    A.append(G)
    totals={s:sum(v.get(s,0) for v in vectors) for s in cells}
    answer=[]
    metrics=None
    for tests in conditions:
        intervals={s:sorted([0,v]) for s,v in totals.items()}
        for J in tests:
            rs={roots[chosen[i][0][0]] for i in J}
            s=prod(base.values())*prod(p for p in roots if p not in rs)
            assert {i for i,v in enumerate(vectors) if s in v}==set(J)
            w=[abs(vectors[i][s]) for i in J]
            assert len(set(w))==len(w)
            lo=min(w)
            hi=max(w) if len(J)==2 else sum(w)
            intervals[s]=[lo,hi] if totals[s]>0 else [-hi,-lo]
        def y(bits,m=1):
            X={}
            for s,(lo,hi) in intervals.items():
                v=sum(z.get(s,0)*b for z,b in zip(vectors,bits))
                X[G*s]=v-m*lo
                X[s]=G*(m*hi-v)
            return dict(key(X))
        B=image(A,y([0]*len(chosen)))
        assert min(B.values())>0 and all(M%v==0 for v in B)
        x2=y([1]*len(chosen),2)
        assert min(x2.values())>0 and image(A,x2)=={s:2*z for s,z in B.items()}
        expected=set()
        for bits in product([0,1],repeat=len(chosen)):
            ok=all((sum(bits[i] for i in J)==1 if len(J)==2 else any(bits[i] for i in J)) for J in tests)
            x=y(bits)
            assert image(A,x)==B and ok==(min(x.values())>0)
            if ok:
                expected.add(key(x))
        actual,metrics=solve(A,B,universe)
        assert actual==expected
        answer.append(len(actual))
    print("rank,roots,branch,maxpower",k,n,h,E,"decorated",decoration,"last inverse",metrics,"counts",answer,flush=True)

if __name__=="__main__":
    tuple_test()
    few=[[],[(0,1)]]
    many=[[],[(0,1)],[(0,1,2)],[(0,1),(1,2),(0,2)]]
    run(3,2,2,1,[0,3],few,True)
    run(3,2,2,2,[0,7],few)
    run(3,2,1,3,[1,5],few,True)
    run(3,3,1,2,[0,3,4],many)
    run(4,2,1,2,[0,4],few)
