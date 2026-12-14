"""Independent test of marked supports and block decomposition. Standard library only, run without -O.
Does not read a target from the reduction. Exhaustive partitions in the listed
mass slices are mapped by the direct product. Compare *entire* fibres with
counts obtained from the prescribed z-rows using independent outside blocks.
"""
from collections import Counter
import itertools as it
import math
from functools import lru_cache
import random

@lru_cache(None)
def fac(n):
    assert n > 0
    f = {}
    i = 2
    while i*i <= n:
        while n % i == 0:
            f[i] = f.get(i,0)+1
            n //= i
        i += 1
    if n > 1:
        f[n] = 1
    return f

def free(s,A):
    return all(any(i <= a.get(p,0) for p,i in fac(s).items()) for a in A)

def part(s,U):
    return math.prod(p**i for p,i in fac(s).items() if p in U)

def reduce_union(A,K):
    """Recursively compute a sufficient prime set. The rank-two base case uses private neighbours."""
    if not A or any(not e for e in A):
        return set()
    k = max(map(len,A))
    D = set()
    count = 0
    for e in A:
        if D.isdisjoint(e):
            D.update(e)
            count += 1
    if count > K:
        return set()
    if k == 1:
        return D
    U = D.copy()
    for p in D:
        best = set()
        for i in [*range(1,K+1),0]:
            link = [{q:f for q,f in e.items() if q!=p}
                    for e in A if p in e and (i == 0 or i>e[p])]
            if k == 2:
                endpoints = {q for e in link for q in e}
                if all(link) and len(endpoints)<=K:
                    assert best <= endpoints
                    best = endpoints
            else:
                U.update(reduce_union(link,K))
        U.update(best)
    if k==2:
        assert len(U)<=2*K*(1+K)
    if k==3:
        assert len(U)<=3*K*(1+2*K*(K+1)**2)
    return U

def reduced_tests():
    rr = random.Random(261100886)
    V = (2,3,5,7,11,13,17,19,23,29,31,37,41)
    small = tuple(range(1,151)) + tuple(rr.randrange(1,15000) for _ in range(50))
    for k in (2,3):
        kept = 0
        lost = 0
        for j in range(640):
            E = tuple({v:rr.randint(1,5) for v in rr.sample(V,rr.randint(1,k) if j%3==0 else k)}
                      for _ in range(rr.randint(1,9)))
            K = rr.choice([1,2,3,4,5,6,9,14])
            U = reduce_union(E,K)
            for s in small:
                if s >= 2**(K+1):
                    continue
                f = free(s,E)
                assert f == free(part(s,U),E)
                kept += f
                lost += not f
        print("labelled edges", k, "free", kept, "fixed", lost)
    E = (fac(9),fac(15))
    assert free(45,E) and not free(9,E)
    print("control 9,15, s=45: keeping only prime 3 loses a free coordinate")

def partitions(n,lo=1):
    if n==0:
        yield ()
    for i in range(lo,n+1):
        for rest in partitions(n-i,i):
            yield (i,*rest)

def check(A0,n):
    A = tuple(map(fac,A0))
    K = n.bit_length()-1
    U = reduce_union(A,K)
    blocks = {}
    by_t = {}
    images = {}
    for t in range(1,n+1):
        d = part(t,U)
        r = t//d
        assert free(t,A)==free(d,A)
        blocks.setdefault(r,[]).append(d)
        by_t[t]=(r,d)
        images[t]=tuple((math.lcm(a,t), math.gcd(a,t)) for a in A0)
    fixed = {r:tuple(d for d in ds if not free(d,A)) for r,ds in blocks.items()}
    row = {(r,d):tuple(d//j if d%j==0 else 0 for j in fixed[r])
           for r,ds in blocks.items() for d in ds}
    @lru_cache(None)
    def local(r,ds):
        return (r,tuple(map(sum,zip(*(row[r,d] for d in ds)))))
    @lru_cache(None)
    def trials(r,m):
        # Exhaustive integer partitions of the local mass, only using eligible inside fields.
        assert fixed[r][0]==1
        return Counter(local(r,ds)[1] for ds in partitions(m) if all((r,d) in row for d in ds))
    table = {}
    seen = 0
    for X in partitions(n):
        seen += 1
        Y = Counter()
        V = {}
        for t in X:
            for a,x in images[t]:
                Y[a]+=x
            r,d = by_t[t]
            V.setdefault(r,[]).append(d)
        y = tuple(sorted(Y.items()))
        z = tuple(local(r,tuple(V[r])) for r in sorted(V))
        if y not in table:
            table[y]=[z,0]
        record = table[y]
        assert record[0]==z
        record[1]+=1
    maxf=0
    for z,actual in table.values():
        predicted=math.prod(trials(r,x[0])[x] for r,x in z)
        assert predicted==actual
        maxf=max(actual,maxf)
    return seen,len(table),sum(c>1 for z,c in table.values()),maxf

if __name__=="__main__":
    reduced_tests()
    print("A, mass, histograms, targets, nonunique targets, largest fibre")
    for anchors,mass in [((15,21,55),32),((15,21,55),40),((15,21,55,33),32),
                         ((15,21,55,35),30),((9,15),30),((9,9,15),30),
                         ((12,18,35),32),((15,21,35),30),((6,12,35),32),
                         ((8,27,45),32),((27,45,75,125),32),((3,5,7),24),
                         ((6,9,15,35,49),30),((30,70,105),32),((12,45,175),32),
                         ((45,75,105,385),32),((1,21,55),30)]:
        print(anchors,mass,*check(anchors,mass),flush=True)
