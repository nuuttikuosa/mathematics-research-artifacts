"""Independent exact-weight arithmetic checks for Theorem 8.
Position lengths and powers are handled by integers, not by allocating wires.
The blockers need not be materialized once their strict lower bound is checked.
"""
from functools import lru_cache
from math import gcd,isqrt,prod
from itertools import combinations
from collections import Counter
import argparse
from degree import sieve
from marked import prism


@lru_cache(None)
def primes_to(t):
    flags=sieve(t)
    return [p for p,v in enumerate(flags) if v]


def pick(start,length,count):
    divs=primes_to(isqrt(2*start)+1)
    for left in range(start,2*start-length,length+1):
        block=bytearray(b'\1')*(length+1)
        for p in divs:
            shift=(-left)%p
            if shift<=length:
                block[shift::p]=b'\0'*(1+(length-shift)//p)
        good=[left+i for i,v in enumerate(block) if v]
        if len(good)>=count:return good[:count]
    raise ValueError('no prime interval')


def independent_number(V,E):
    return max(s.bit_count() for s in range(1<<V)
               if not any((s>>u)&(s>>v)&1 for u,v in E))


def path_weights(values):
    out={}
    for left in range(2):
        for right in range(2):
            reachable=set()
            for S in range(1<<len(values)):
                if S&(S<<1) or (S&left) or (S>>(len(values)-1)&right):continue
                reachable.add(sum(2*w for i,w in enumerate(values) if S>>i&1))
            out[left,right]=reachable
    return out


def check(n,E,L):
    known=independent_number(n,E)
    u,v=E[0]
    D=E[1:]+[(u,n),(n,n+1),(n+1,v)]
    a=n+2
    b=len(D)*(L-1)
    s=a+b
    X=1000*s**3
    d=X//(100*s)
    old=[p-1 for p in pick(s*s*X,d,a)]
    inner=[p-1 for p in pick(X,d,b)]
    U,V=max(old),max(inner)
    T=[3*(k+1)*U+b*V for k in range(1,n+1)]
    assert max(T)<(X-1)**2
    # Bit i represents the exact even increment 2*i obtained on slack leaves.
    leaf=1
    R=0
    count=0
    for p in primes_to(200000):
        if p==2:continue
        leaf|=leaf<<((p-1)//2)
        R+=p-1
        count+=1
        if R>=3*s*d:break
    assert 3*s*d<=R<X//10 and leaf==(1<<(1+R//2))-1
    possible=[path_weights(inner[i*(L-1):(i+1)*(L-1)]) for i in range(len(D))]
    target=set()
    # Enumerate old choices, irrespective of adjacency in the pre-subdivision graph.
    # Combine internal independent sets by their literal increments, with only
    # min/max pruning. Nothing enforces the claimed quotas in the test.
    for S in range(1<<a):
        base=sum(3*w for i,w in enumerate(old) if S>>i&1)
        choices=[W[S>>u&1,S>>v&1] for W,(u,v) in zip(possible,D)]
        upper=R+sum(max(y) for y in choices)
        for k,t in enumerate(T,1):
            if k in target or base>t or base+upper<t:continue
            rem=upper
            vals={base}
            for offsets in choices:
                rem-=max(offsets)
                vals={z+e for z in vals for e in offsets if t-rem<=z+e<=t}
                if not vals:break
            if any(not (t-z)%2 and leaf>>((t-z)//2)&1 for z in vals):target.add(k)
    assert target==set(range(1,known+1))
    print('order',n,'edges',len(E),'L',L,'old masks',1<<a,'slack primes',count,
          'max even slack',R,'achievable k',sorted(target))
    return len(T)


def powers():
    # Directly enumerate every power for a small triangle, a path and a star.
    histograms=[]
    for p,E in [([3,5,7],[(0,1),(1,2),(2,0)]),
                ([3,5,7,11],[(0,1),(1,2),(2,3)]),
                ([3,5,7,11],[(0,1),(0,2),(0,3)])]:
        M=prod(p)
        lengths=[p[u]*p[v] for u,v in E]
        perm=[]
        for a in lengths:
            start=len(perm)
            perm+=list(range(start+1,start+a))+[start]
        power=list(range(len(perm)))
        exact=Counter()
        for i in range(M):
            seen=set()
            cycles=0
            for v in range(len(power)):
                if v not in seen:
                    cycles+=1
                    while v not in seen:
                        seen.add(v)
                        v=power[v]
            exact[cycles]+=1
            power=[perm[v] for v in power]
        prediction=Counter()
        for S in range(1<<len(p)):
            D=sum((p[u] if S>>u&1 else 1)*(p[v] if S>>v&1 else 1) for u,v in E)
            prediction[D]+=prod(a-1 for i,a in enumerate(p) if not S>>i&1)
        assert prediction==exact
        histograms.append((sum(exact.values()),len(exact)))
    print('all powers (order, occupied coefficients)',histograms)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--large',action='store_true')
    big=ap.parse_args().large
    powers()
    total=0
    for n,E in [(4,list(combinations(range(4),2))),prism(3)]+([prism(4),prism(5)] if big else []):
        for L in ([3,5] if big else [3]):
            total+=check(n,E,L)
    print('independent-set threshold comparisons',total)
