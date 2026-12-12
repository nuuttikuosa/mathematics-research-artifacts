"""Independent finite audit. Python 3.11+, no third-party imports.
Input cycle types are partitions. Each quotient class is used exactly once.
No import from the algorithms being tested. All rank tests use integers.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd,lcm,prod,comb
import json

def parts(n,t=1):
    if n==0:
        yield ()
    for i in range(t,n+1):
        for p in parts(n-i,i):
            yield (i,)+p

def add(B,r):
    r=list(r)
    for i in sorted(B):
        if not r[i]:continue
        row=B[i]
        a,b=r[i],row[i]
        r=[x*b-y*a for x,y in zip(r,row)]
        g=gcd(*r)
        if g>1:r=[x//g for x in r]
    if not any(r):return False
    B[next(i for i,v in enumerate(r) if v)]=r
    return True

def rank(rows):
    B={}
    for r in rows:add(B,r)
    return len(B)

@lru_cache(None)
def power_tests(t):
    powers=[]
    for p in range(2,t+1):
        if t==1:break
        q=1
        while t%p==0:
            t//=p
            q*=p
            powers.append(q)
    return tuple(powers)

@lru_cache(None)
def lcm_cost(a,t):
    return lcm(a,t),gcd(a,t)

def images(A,X):
    result=[]
    B=Counter()
    for a in A:
        P=Counter()
        for t in X:
            r,w=lcm_cost(a,t)
            P[r]+=w
        result.append(tuple(sorted(P.items())))
        B.update(P)
    return tuple(sorted(B.items())),tuple(result)

def examine(A,n,imgs,c,expected=None):
    projections=[dict(P) for P in imgs]
    T=[t for t in range(1,n+1) if all(gcd(a,t)<=P.get(lcm(a,t),0) for a,P in zip(A,projections))]
    rows=[(a,r,w) for a,P in zip(A,projections) for r,w in P.items()]
    h=max(sum(w>c for w in P.values()) for P in projections)
    q=lcm(*range(1,c+1))
    groups=defaultdict(list)
    free=[]
    for t in T:
        if any(P[lcm(a,t)]<=c for a,P in zip(A,projections)):
            groups[t//gcd(q,t)].append(t)
        else:free.append(t)
    light=[(a,r,w) for a,r,w in rows if w<=c]
    # Sparse list of contribution vectors in mass units, indexed by t.
    factors=[]
    for G in groups.values():
        sub=[(a,r,w) for a,r,w in light if any(lcm(a,t)==r for t in G)]
        assert all(t in G for a,r,w in sub for t in T if lcm(a,t)==r)
        opts=[]
        for x in product(range(c+1),repeat=len(G)):
            y=dict(zip(G,(t*j for t,j in zip(G,x))))
            if sum(y.values())<=n and all(sum(v for t,v in y.items() if lcm(a,t)==r)==r//a*w for a,r,w in sub):
                opts.append(y)
        assert opts
        factors.append(opts)
    V=[{t:v-O[0][t] for t,v in y.items()} for O in factors for y in O[1:]]
    V+=[{t:t} for t in free]
    tests=[(a,r) for a,r,w in rows if w>c]+[(1,0)]
    def f(y,a,r):
        return sum(v for t,v in y.items() if r==0 or lcm(a,t)==r)
    M={}
    J=[(a,r) for a,r in tests if add(M,[f(y,a,r) for y in V])]
    rho=len(M)
    # Generate all witnessed products, including degrees above the claimed bound.
    coords=set(u for t in T for u in power_tests(t))
    deg=defaultdict(set)
    for t in T:
        U=power_tests(t)
        for j in range(len(U)+1):
            for S in combinations(U,j):
                if lcm(*S)!=prod(S):continue
                if any(all(a%u for u in S) for a in A):
                    deg[j].add(prod(S))
    ranks=[]
    B={}
    for j in range(1+max(deg)):
        for v in deg[j]:
            add(B,[sum(m for t,m in y.items() if t%v==0) for y in V])
        ranks.append(len(B))
    assert ranks[-1]==rho==ranks[min(len(ranks)-1,max(0,h.bit_length()-1))]
    if h<=1: assert rho<=h
    if h<=2 and rho>=2:
        primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47][:rho-1]
        assert len(primes)==rho-1
        C=c+1
        LB=sum(prod(primes)//p for p in primes)*(1+C*primes[-1]+max(C,primes[-2] if rho>=3 else 0))
        assert LB<=(1+n)*sum(A)
    if expected is not None:
        # Count on the actual independent rows, ignoring all the others.
        # Solvability is known here, so affine consistency is automatic.
        factors.extend([{t:t*j} for j in range(n//t+1)] for t in free)
        target=tuple(n if r==0 else r//a*projections[A.index(a)][r] for a,r in J)
        table=Counter({(0,)*rho:1})
        for O in factors:
            new=Counter()
            for y in O:
                u=tuple(f(y,a,r) for a,r in J)
                for v,m in table.items():
                    z=tuple(x+w for x,w in zip(u,v))
                    if all(i<=j for i,j in zip(z,target)):new[z]+=m
            table=new
        assert table[target]==expected,(A,n,c,target,expected,table)
    return h,ranks,rho

def check():
    stats=Counter()
    anchor_sets=[A for s in range(1,14) for A in parts(s)
                 if all(y%x!=0 for x,y in combinations(A,2))]
    stats['antichains']=len(anchor_sets)
    for A in anchor_sets:
        for n in range(1,15):
            types=defaultdict(list)
            for X in parts(n):
                b,P=images(A,X)
                types[b].append(P)
                stats['planted']+=1
            for Ps in types.values():
                assert len(set(Ps))==1
                stats['distinct_A_B']+=1
                stats['nonunique']+=int(len(Ps)>1)
                for c in (0,1,2,3,5):
                    h,ranks,rho=examine(A,n,Ps[0],c,len(Ps))
                    stats['ranks_and_counts']+=1
                    stats['rank_below_raw']+=int(rho<len(Ps[0][0]))
                    stats['nonlinear']+=int(len(ranks)>2 and ranks[-1]>ranks[1])
    examples=[]
    for c in (0,1,3):
        A=(2,3)
        X=tuple(2**i*3**j for i in range(3) for j in range(3) if (i,j)!=(2,2))*(c+1)
        _,P=images(A,X)
        h,ranks,rho=examine(A,sum(X),P,c)
        assert h==5 and rho==7 and ranks[:3]==[1,5,7]
        examples.append(dict(cap=c,h=h,ranks=ranks,N=sum(A)*(sum(X)+1)))
    return dict(counts=stats,five_rows=examples)

if __name__=='__main__':
    print(json.dumps(check(),indent=2,sort_keys=True))
