"""Tiny two-line example for two stars and a guard edge. Python 3.10+, standard library.
The generic solver sees only A and B. It uses no guards or line basis.
It works on cycle histograms. It does not allocate billions of states.
"""
from collections import defaultdict
from functools import reduce
from itertools import product
from math import gcd, lcm, prod
from fractions import Fraction as Q


def mul(a,b):
    answer=defaultdict(int)
    for i,ci in a.items():
        for j,cj in b.items():
            answer[lcm(i,j)]+=gcd(i,j)*ci*cj
    return {i:v for i,v in answer.items() if v}


def add(a,b):
    return {i:a.get(i,0)+b.get(i,0) for i in a.keys()|b.keys() if a.get(i,0)+b.get(i,0)}


def delta(*primes):
    return reduce(mul,({p:1,1:-p} for p in primes))


def scale(a,k):
    return {d:k*m for d,m in a.items() if k*m}


def mass(a):
    return sum(i*m for i,m in a.items())


def divisors(n):
    ds=[1]
    d=2
    while d*d<=n:
        old=ds[:]
        q=1
        while n%d==0:
            n//=d
            q*=d
            ds.extend(q*x for x in old)
        d+=1
    if n>1:
        ds+= [n*x for x in ds]
    return sorted(ds)


def solve(a,b):
    # Every candidate length divides some product period, hence the target LCM.
    # No positive column can introduce an unsupported output or exceed a row.
    columns={}
    bound={}
    for t in divisors(lcm(*b)):
        c=mul(a,{t:1})
        u=min(b.get(j,0)//v for j,v in c.items())
        if u>0:
            columns[t]=c
            bound[t]=u
    # Prefer leaving low-bound coordinates free. Row operations over Q.
    ks=sorted(bound,key=lambda t:(-bound[t],t))
    mat=[[Q(columns[t].get(j,0)) for t in ks]+[Q(b[j])] for j in sorted(b)]
    piv=[]
    for i in range(len(ks)):
        r=len(piv)
        h=next((k for k in range(r,len(mat)) if mat[k][i]),None)
        if h is None:
            continue
        mat[h],mat[r]=mat[r],mat[h]
        mat[r]=[v/mat[r][i] for v in mat[r]]
        for k,row in enumerate(mat):
            if k!=r and row[i]:
                mat[k]=[u-row[i]*v for u,v in zip(row,mat[r])]
        piv.append(i)
    for row in mat[len(piv):]:
        assert not any(row[:-1])
        if row[-1]:
            return []
    free=[j for j in range(len(ks)) if j not in piv]
    ranges=[range(1+bound[ks[j]]) for j in free]
    combinations=prod(map(len,ranges))
    print("columns",len(ks),"rank",len(piv),"free",[(ks[j],bound[ks[j]]) for j in free],"combinations",combinations)
    assert combinations<=1000000
    out=[]
    for values in product(*ranges):
        point=dict(zip(free,values))
        for r,i in enumerate(piv):
            x=mat[r][-1]-sum(mat[r][j]*point[j] for j in free)
            if x.denominator!=1 or not 0<=x<=bound[ks[i]]:
                break
            point[i]=int(x)
        else:
            ans={ks[j]:v for j,v in point.items() if v}
            assert mul(a,ans)==b
            out.append(ans)
    return out


if __name__=="__main__":
    G=19*23
    A={d:1 for d in (3*7,3*11,5*13,5*17,G)}
    K1=scale(delta(5,7,11),-1)
    K2=scale(delta(3,13,17),-1)
    full=add(K1,K2)
    lo={t:min(0,v) for t,v in full.items()}
    hi={t:max(0,v) for t,v in full.items()}
    lo[1],hi[1]=sorted((K1[1],K2[1]))
    def Y(x):
        return add({G*t:x.get(t,0)-lo[t] for t in full},{t:G*(hi[t]-x.get(t,0)) for t in full})
    B=mul(A,Y({}))
    assert all(v>0 for v in B.values())
    assert mul(A,Y(K1))==mul(A,Y(K2))==B and Y(K1)!=Y(K2)
    extra=mul(delta(3,5),{G:1,1:-G})
    assert not mul(A,extra) and extra[15] and 15 not in full
    print("A",sorted(A),"weights",lo[1],hi[1],"width",sum(t*(hi[t]-lo[t]) for t in full))
    print("|A|",mass(A),"|B|",mass(B),"|X|",mass(B)//mass(A),"target rows",len(B))
    assert mass(B)==2132810838
    sol=solve(A,B)
    assert len(sol)==2 and Y(K1) in sol and Y(K2) in sol
    print("quotient classes",len(sol),"PASS")
