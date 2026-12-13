"""Independent interpolation tests for Sections 4 and 5 with actual prime labels.

No query on an exponential truth table is used. We check the weighted sum Y
*after* recovering it from the padding construction. See degree.py and the
separate padding tests for the modular normalization before this point.
"""
from collections import Counter,defaultdict
from itertools import product,combinations
from random import Random
from math import prod
from functools import lru_cache
import argparse
from degree import sieve


def mul(X,Y):
    return tuple(tuple(X[i][0]*Y[0][j]+X[i][1]*Y[1][j] for j in range(2)) for i in range(2))


def path_checks():
    T=((1,1),(1,0))
    K=mul(T,((1,0),(0,-1)))
    A=T
    success=0
    for d in range(101):
        assert A==tuple(tuple(((-1)**d)*a for a in b) for b in T)
        A=mul(K,mul(K,mul(K,A)))
        success+=1
    print('signed path matrices',success)


def product_interpolation(points,mod):
    coeff=[]
    for i,x in enumerate(points):
        b=[1]
        den=1
        for j,y in enumerate(points):
            if i==j:continue
            u=[0]*(len(b)+1)
            for k,v in enumerate(b):
                u[k]-=v*y
                u[k+1]+=v
            b=[v%mod for v in u]
            den=den*(x-y)%mod
        coeff.append([v*pow(den,-1,mod)%mod for v in b])
    return coeff


def interpolate(values,points,mod):
    for axis,x in enumerate(points):
        basis=product_interpolation(x,mod)
        nxt=defaultdict(int)
        for key,w in values.items():
            for e,c in enumerate(basis[key[axis]]):
                idx=key[:axis]+(e,)+key[axis+1:]
                nxt[idx]=(nxt[idx]+c*w)%mod
        values=nxt
    return Counter({k:v for k,v in values.items() if v%mod})


def powerset_polynomial(v,E,types):
    neighbors=[0]*v
    for a,b in E:
        neighbors[a]|=1<<b
        neighbors[b]|=1<<a
    out=Counter()
    def f(mask,expo):
        if not mask:
            out[tuple(expo)]+=1
            return
        i=(mask&-mask).bit_length()-1
        mask^=1<<i
        f(mask,expo)
        expo[types[i]]+=1
        f(mask&~neighbors[i],expo)
        expo[types[i]]-=1
    f((1<<v)-1,[0]*3)
    return out


def evaluate(old,E,L,p,deg,r):
    # Computes Y directly by conditioning on old vertex subsets. Each internal
    # position is unweighted when absent only after removing its literal w.
    not_used=[(q-1)%r for q in p]
    chosen=[pow(2,d*(q-1),r) for q,d in zip(p,deg)]
    kernels=[]
    for j in range(len(E)):
        offset=old+j*(L-1)
        table=[]
        for start in range(2):
            z,o=1-start,start
            for i in range(offset,offset+L-1):
                z,o=(z+o)*not_used[i]%r,z*chosen[i]%r
            table.append(((z+o)%r,z))
        kernels.append(table)
    Y=0
    for pat in product((0,1),repeat=old):
        w=prod((chosen if x else not_used)[i] for i,x in enumerate(pat))
        for (u,v),kernel in zip(E,kernels):
            w=w*kernel[pat[u]][pat[v]]%r
        Y+=w
    return Y*pow(prod(not_used),-1,r)%r


@lru_cache(None)
def label_supply(P):
    S=sieve(2*P)
    return [p for p in range(P,2*P+1) if S[p]]


def test_graph(D,E,mod):
    F=[]
    # Distinguish vertex 0, of degree two, as the bridge endpoint.
    assert sum(0 in t for t in E)==2
    L=4
    a=D+(L-1)*len(E)
    for i,(u,v) in enumerate(E):
        first=D+(L-1)*i
        seq=[u]+list(range(first,first+L-1))+[v]
        F.extend(zip(seq,seq[1:]))
    deg=[sum(i in t for t in F)+int(i==0) for i in range(a)]
    assert set(deg)<={2,3}
    types=[d-2 if i<D else 2 for i,d in enumerate(deg)]
    size=[types.count(i) for i in range(3)]
    # Compressed laboratory scale. We test supply instead of assuming it.
    P=65536
    used=set()
    points=[]
    grid=[]
    for d,t in zip((2,3,2),size):
        if not t:
            grid.append([[]])
            points.append([1])
            continue
        buckets=defaultdict(list)
        for p in label_supply(P):
            if p not in used and (p-1)%mod:
                act=pow(2,d*(p-1),mod)*pow(p-1,-1,mod)%mod
                buckets[act].append(p)
        axis=[]
        shown=[]
        for z,C in sorted(buckets.items()):
            if len(C)<t:continue
            axis.append(z)
            shown.append(C[:t])
            used.update(C[:t])
            if len(axis)==t+1:break
        assert len(axis)==t+1
        points.append(axis)
        grid.append(shown)
    data={}
    for key in product(*(range(t+1) for t in size)):
        streams=[iter(c[i]) for i,c in zip(key,grid)]
        labels=[next(streams[t]) for t in types]
        assert len(set(labels))==a
        data[key]=evaluate(D,E,L,labels,deg,mod)
    poly=interpolate(data,points,mod)
    exact=powerset_polynomial(a,F,types)
    assert poly==Counter({k:v%mod for k,v in exact.items() if v%mod})
    sign=Counter()
    for (a0,a1,a2),v in poly.items():
        sign[a0+a1]+=(-1)**(a2+len(E))*v
    result=Counter({k:v%mod for k,v in sign.items() if v%mod})
    target=powerset_polynomial(D,E,[0]*D)
    assert result==Counter({k[0]:v%mod for k,v in target.items() if v%mod})
    return len(data),sum(exact.values()),a


def phase_counts(big):
    # Independent simulation of the alternating cycle replacement.
    cnt=0
    largest=0
    for a,b in [(2,2),(2,3),(3,3)]+([(3,4)] if big else []):
        edges=[(u,a+v) for u in range(a) for v in range(b)]
        for mask in range(1<<len(edges)):
            E=[edge for j,edge in enumerate(edges) if mask>>j&1]
            G=a+b
            A=sum(all(not (S>>u&1 and S>>v&1) for u,v in E) for S in range(1<<G))
            # Count maximum choices per even cycle by a separate local recursion.
            ports=[[] for _ in range(G)]
            for j,(u,v) in enumerate(E):
                ports[u].append(j)
                ports[v].append(j)
            choices=[]
            for port in ports:
                n=2*max(2,len(port))
                x=[]
                for S in range(1<<n):
                    if S.bit_count()!=n//2:continue
                    if S&((S<<1)|(S>>(n-1))):continue
                    x.append(sum(1<<j for i,j in enumerate(port) if S>>(2*i)&1))
                assert len(x)==2
                choices.append(x)
            left=[sum(m) for m in product(*choices[:a])]
            right=[sum(m) for m in product(*choices[a:])]
            B=sum(not (u&v) for u in left for v in right)
            assert A==B
            cnt+=1
            largest=max(largest,len(E))
    print('alternating port checks',cnt,'max source edges',largest)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--large',action='store_true')
    big=p.parse_args().large
    path_checks()
    phase_counts(big)
    rng=Random(261201073)
    tests=queries=sets=largest=0
    for mod in ([37,41,53,79,101,113] if big else [37]):
        for n in range(3,7 if big else 5):
            for e in range(0,(n-1)//2+1 if big else 1):
                base=[(i,(i+1)%n) for i in range(n)]
                options=list(range(1,n))
                rng.shuffle(options)
                while len(options)>1 and e:
                    x=options.pop()
                    y=options.pop()
                    if abs(x-y)>1:
                        base.append((x,y))
                        e-=1
                q,t,v=test_graph(n,base,mod)
                tests+=1
                queries+=q
                sets+=t
                largest=max(largest,v)
    print('interpolation graphs',tests,'prime-labelled evaluations',queries)
    print('enumerated independent sets',sets,'largest core order',largest)
