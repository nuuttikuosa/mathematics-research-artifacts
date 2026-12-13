"""Lemma 4. Independent ordered-copy sums and the direct orbit decoder.

The transfer at one edge is the j-fold tensor product of [[1,1],[1,z]].
No histogram aggregation and no symmetry factors are used in this program.
"""
from math import gcd,prod,isqrt
from itertools import product
from pathlib import Path
import json
from symmetric_dp import low_bits

def direct(P,E):
    m=len(E)
    lengths=[P[x]*P[y] for x,y in E]
    assert set(range(len(P)))==set(sum((list(e) for e in E),[]))
    M=prod(P)
    divs=[1]
    for p in P:divs.extend([p*d for d in divs])
    c={}
    for d in sorted(divs):
        v=1<<sum(gcd(d,a) for a in lengths)
        v-=sum(k*x for k,x in c.items() if not d%k)
        c[d],rem=divmod(v,d)
        assert not rem and c[d]>=0 and not c[d]%(1<<m)
    return lengths,M,c


def transform(vec,j,z):
    a=vec[:]
    for k in range(j):
        step=1<<k
        for base in range(0,len(a),2*step):
            for i in range(base,base+step):
                x,y=a[i],a[i+step]
                a[i],a[i+step]=x+y,x+z*y
    return a


def power(P,E,j):
    # Clear the denominator M^j, charge linear parts of edge exponents at endpoints.
    w=[p-1 for p in P]
    A=[]
    for i,p in enumerate(P):
        deg=sum(i in e for e in E)
        A.append([((p**j if x==0 else 0)+(-1)**(j-x.bit_count()))<<(w[i]*deg*x.bit_count())
                  for x in range(1<<j)])
    G=[set() for _ in P]
    for u,v in E:
        G[u].add(v)
        G[v].add(u)
    def tree(v,parent,excluded,extra):
        here=A[v][:]
        for u in G[v]-{parent,excluded}:
            child=tree(u,v,excluded,extra)
            tr=transform(child,j,1<<(w[u]*w[v]))
            here=[x*y for x,y in zip(here,tr)]
        if excluded in G[v]:
            here=[b<<(w[v]*w[excluded]*(x&extra).bit_count()) for x,b in enumerate(here)]
        return here
    if len(E)==len(P)-1: val=sum(tree(0,None,None,0))
    else:
        assert len(P)==len(E)==3
        val=sum(a*sum(tree(1,None,0,x)) for x,a in enumerate(A[0]))
    out,rem=divmod(val,prod(P)**j)
    assert rem==0
    return out


def moments():
    path=Path(__file__).with_name("moments.json")
    data=json.loads(path.read_text(encoding='utf-8'))
    for case in data['lemma4']:
        E=case['edges']
        P=[3,5,7,11][:1+max(max(e) for e in E)]
        L,M,c=direct(P,E)
        m=len(E)
        q=case['q']
        J=case['J']
        assert J==(q-1)//(m-2)
        direct_product=prod(1+(v//4) for v in c.values())
        e=[1]
        S=[0]
        for j in range(1,J+1):
            t=power(P,E,j)
            assert t==sum((v>>m)**j for v in c.values())
            S.append(t)
            v,r=divmod(sum((-1)**(i-1)*e[j-i]*S[i] for i in range(1,j+1)),j)
            assert not r
            e.append(v)
        ans=sum(v<<((m-2)*j) for j,v in enumerate(e))%(1<<q)
        assert ans==direct_product%(1<<q)==low_bits(L,q,oracle=True)[0]
        print('ordered-copy sums',P,E,'q',q,'J',J,'residue',ans)


def initial_bits():
    for P,E in [([733,739,743],[(0,1),(1,2),(2,0)]),
                ([4099,4111,4127,4129],[(0,1),(1,2),(2,3),(3,0)])]:
        L,M,c=direct(P,E)
        A=len(P)
        b=10*A*(A**6)
        assert all(A**6<=p<=2*A**6 for p in P)
        assert all(all(p%i for i in range(2,1+isqrt(p))) for p in P)
        C=sum(c.values())
        Y=0
        for X in product((0,1),repeat=A):
            if any(X[x]*X[y] for x,y in E):continue
            R=sum((p-1)*sum(i in edge for edge in E) for i,p in enumerate(P) if X[i])
            Y+=prod(p-1 for i,p in enumerate(P) if not X[i])<<R
        assert (M*C>>len(E))%(1<<b)==Y
        print('direct C, no ladder, vertices',len(P),'wires',sum(L),'bits(C)',C.bit_length(),
              'b',b,'bits(Y)',Y.bit_length())


def histogram_demo():
    seen=0
    for v in product((0,1),repeat=4):
        pairs=list(zip((0,0,0,1),v))
        if tuple(pairs.count(x) for x in product((0,1),repeat=2))==(2,1,0,1):
            seen+=1
    assert seen==3
    print('one fixed parent ordering, compatible extensions',seen)


if __name__=='__main__':
    moments()
    histogram_demo()
    initial_bits()
