"""State threshold. Compare actual products of arbitrary maps and partitions."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations
from math import gcd,lcm,prod,inf

def subsets(L):
    L=sorted(L)
    for k in range(len(L)+1):
        yield from combinations(L,k)

def primes(t):
    return {p for p in range(2,t+1) if t%p==0 and all(p%d for d in range(2,p))}

def predicted(I,J):
    opts=[]
    for S in subsets(set().union(*(primes(a) for a in I))):
        R=prod(S)
        if all(gcd(a,R)>1 and lcm(a,R) in J for a in I):
            opts.append((R*2**(len(S)-1),S))
    if not opts:
        return inf,()
    opts.sort()
    assert len(opts)==1 or opts[0][0]!=opts[1][0]
    return opts[0]

def pair(S):
    x,y=[],[]
    for U in subsets(S):
        d=prod(U)
        group=x if (len(S)-len(U))%2==0 else y
        group.extend([d]*(prod(S)//d))
    return {tuple(sorted(x)),tuple(sorted(y))}

def cycles(I):
    a=[]
    for t in I:
        start=len(a)
        a.extend(range(start+1,start+t))
        a.append(start)
    return tuple(a)

def canon(A):
    """Prune leaves. Canonicalize attached trees, directed cycles and components."""
    deg=[0]*len(A)
    for v in A:
        deg[v]+=1
    queue=[v for v in range(len(A)) if not deg[v]]
    below=[[] for _ in A]
    for v in queue:
        y=A[v]
        below[y].append(tuple(sorted(below[v])))
        deg[y]-=1
        if deg[y]==0:
            queue.append(y)
    result=[]
    for v in range(len(A)):
        if not deg[v]:
            continue
        w=[]
        while deg[v]:
            deg[v]=0
            w.append(tuple(sorted(below[v])))
            v=A[v]
        result.append(min(tuple(w[j:]+w[:j]) for j in range(len(w))))
    return tuple(sorted(result))

@cache
def reps(n):
    # Every finite map has a leaf or is a disjoint union of cycles.
    if not n:
        return ((),)
    maps={}
    for F in reps(n-1):
        for v in range(n-1):
            G=F+(v,)
            maps[canon(G)]=G
    for k in range(1,n+1):
        for F in reps(n-k):
            G=F+tuple(range(n-k+1,n))+(n-k,)
            maps[canon(G)]=G
    return tuple(maps.values())

def actual(A,X):
    return canon(tuple(y*len(X)+z for y in A for z in X))

def periods(code):
    return tuple(sorted(len(w) for w in code))

def maps():
    assert [len(reps(n)) for n in range(1,8)]==[1,3,7,19,47,130,343]
    c=Counter()
    for k in range(1,6):
        for A in reps(k):
            I=periods(canon(A))
            c["divisors"]+=1
            r=sum(I)
            for n in range(1,8):
                fibres=defaultdict(list)
                for X in reps(n):
                    fibres[actual(A,X)].append(X)
                    c["pairs"]+=1
                for B,xs in fibres.items():
                    if len(xs)<=1:
                        continue
                    c["ambiguous"]+=1
                    P=periods(B)
                    J={d for a in P for d in range(1,a+1) if a%d==0}
                    m,S=predicted(I,J)
                    assert sum(P)%r==0 and n>=sum(P)//r>=m
                    if sum(P)==r*m:
                        assert len(xs)==2 and {periods(canon(X)) for X in xs}==pair(S)
                        assert len({t for X in xs for w in canon(X) for t in w})==1
                        c["periodic_equality"]+=1
                    if n==m:
                        assert sum(P)==r*m
                        assert all(len(X)==sum(periods(canon(X))) for X in xs)
                        assert all(actual(A,cycles(Y))==B for Y in pair(S))
                        c["total_equality"]+=1
                m,S=predicted(I,set(range(1,k*n+1)))
                if n==m:
                    bs=[b for b,x in fibres.items() if len(x)>1]
                    assert len(bs)==1 and all(actual(A,cycles(Y))==bs[0] for Y in pair(S))
                    c["minimum_seen"]+=1
    assert c["periodic_equality"]==71 and c["total_equality"]==21
    print("Explicit maps",dict(c))

def partitions(n,lo=1):
    if n==0:
        yield ()
    for k in range(lo,n+1):
        for rest in partitions(n-k,k):
            yield (k,)+rest

def multiply(I,X):
    c=Counter()
    for a in I:
        for t in X:
            c[lcm(a,t)]+=gcd(a,t)
    return tuple(sorted(c.items()))

def perm():
    count=Counter()
    restrictions=[set(range(1,a+1)) for a in range(1,65)]
    restrictions += [set(J) for J in subsets(range(1,11)) if J and
                     all(d in J for t in J for d in range(1,t+1) if t%d==0)
                     and len(J)<max(J)]
    ps={n:list(partitions(n)) for n in range(1,21)}
    for I in subsets(range(1,9)):
        if not I:
            continue
        count["period_sets"]+=1
        cols=[]
        for n in ps:
            fib={}
            for X in ps[n]:
                B=multiply(I,X)
                count["pairs"]+=1
                if B in fib:
                    cols.append((n,frozenset(t for t,j in B),fib[B],X))
                else:
                    fib[B]=X
        for J in restrictions:
            if not set(I)<=J:
                continue
            count["restrictions"]+=1
            m,S=predicted(I,J)
            matches=[(n,X,Y) for n,T,X,Y in cols if n<=m and T<=J]
            if m>20:
                assert not matches
            else:
                assert len(matches)==1
                n,X,Y=matches[0]
                assert n==m and {X,Y}==pair(S)
                count["minimum_seen"]+=1
    print("Permutations",dict(count))

def examples():
    # Equality of fibre sizes at height one does not suffice.
    A=(0,0)
    B=(0,0,0,0,1,1,2,2)
    B2=(0,0,1,0,0,1,2,2)
    assert Counter(B)==Counter(B2)
    assert [sum(actual(A,X)==canon(H) for X in reps(4)) for H in (B,B2)]==[0,1]
    assert actual(A,(0,0,1,2))==canon(B2)
    for s in range(1,5):
        target=((2,6*s),(3,6*s),(6,5*s))
        data=list(partitions(12*s))
        xs={X for X in data if multiply((2,3),X)==target}
        assert xs=={tuple(sorted([6]*(s-j)+[1]*(6*(s-j))+[2]*(3*j)+[3]*(2*j))) for j in range(s+1)}
        print("C2+C3: copies, candidates, solutions",s,len(data),len(xs))
    for s in range(1,6):
        target=((2,2*s),)
        assert [sum(multiply(I,X)==target for X in partitions(2*s)) for I in [(1,1),(2,)]]==[1,s+1]
    for cap,m in ((39,13),(77,13),(78,12)):
        assert predicted((26,39),set(range(1,cap+1)))[0]==m
    print("Examples passed")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    examples()
    maps()
    perm()
    print("PASS")
