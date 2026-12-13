"""Verify the marked 4L construction in Section 5 by arithmetic interpolation.

Evaluate the normalized independent-set sum on the subdivided core from
actual prime labels, without assuming the signed-path formula. Compare the
result after interpolation with direct independent-set enumeration on the
original cubic graph.
"""
import argparse
from itertools import product
from math import prod
from collections import defaultdict
from structure import label_supply,product_interpolation


def prism(k):
    E=[(i,i+k) for i in range(k)]
    for j in (0,k):
        E.extend((i+j,j+(i+1)%k) for i in range(k))
    return 2*k,E


def axes(mod,count,deg,goal,P,taken):
    buckets=defaultdict(list)
    for p in label_supply(P):
        if p in taken or (p-1)%mod==0:continue
        z=pow(2,deg*(p-1),mod)*pow(p-1,-1,mod)%mod
        if z!=goal%mod:buckets[z].append(p)
    points=[]
    grid=[]
    for z,bucket in sorted(buckets.items()):
        if len(bucket)<count:continue
        points.append(z)
        labels=bucket[:count]
        taken.update(labels)
        grid.append(labels)
        if len(points)==count+1:break
    assert len(points)==count+1,(deg,P,mod,count,len(points))
    # Evaluate all Lagrange basis polynomials at the desired activity.
    weights=[]
    for x in points:
        numer=prod(goal-y for y in points if y!=x)
        denom=prod(x-y for y in points if y!=x)
        weights.append(numer*pow(denom,-1,mod)%mod)
    assert sum(weights)%mod==1
    assert sum(w*x for w,x in zip(weights,points))%mod==goal%mod
    return list(zip(weights,grid))


def kernel(labels,mark,r):
    K=[]
    for start in range(2):
        a,b=1-start,start
        for i,p in enumerate(labels):
            d=3 if i==mark else 2
            z=pow(2,d*(p-1),r)*pow(p-1,-1,r)%r
            a,b=(a+b)%r,a*z%r
        K.append(((a+b)%r,a))
    return K


def case(n,E,L,r,P):
    assert (L-1)%3==0 and L%2==0 and len(E)*2==3*n
    internal=(len(E)+3)*L-len(E)-1
    used=set()
    a=axes(r,n,3,1,P,used)
    b=axes(r,1,3,-1,P,used)
    c=axes(r,internal,2,-1,P,used)
    assert len(used)==n*(n+1)+2+internal*(internal+1)
    # Integrate over old vertices once, without imposing their old conflict edges.
    bits=list(product((0,1),repeat=n))
    known=sum(all(not (t[u] and t[v]) for u,v in E) for t in bits)
    vertex=[]
    for t in bits:
        vertex.append(sum(weight*prod(pow(2,3*(p-1),r)*pow(p-1,-1,r)%r
                        for p,flag in zip(labels,t) if flag)
                        for weight,labels in a)%r)
    assert all(v==1 for v in vertex)
    answer=0
    for (wb,marker),(wc,other) in product(b,c):
        it=iter(other)
        K=[]
        for i,edge in enumerate(E):
            size=4*L if i==0 else L
            mark=L-1 if i==0 else -1
            path=[marker[0] if j==mark else next(it) for j in range(size-1)]
            K.append(kernel(path,mark,r))
        assert next(it,None) is None
        val=0
        for vx,t in zip(vertex,bits):
            val+=vx*prod(k[t[u]][t[v]] for k,(u,v) in zip(K,E))
        answer=(answer+wb*wc*val)%r
    assert (answer*(-1)**len(E))%r==known%r
    print('cubic vertices',n,'edges',len(E),'L',L,'4L',4*L,
          'core order',n+1+internal,'modulus',r,'grid',len(a)*len(b)*len(c),
          'kernel sets',len(b)*len(c),'independent sets',known)
    return len(a)*len(b)*len(c)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--large',action='store_true')
    big=ap.parse_args().large
    total=0
    # The odd prism checks the negative correction. Q3 is cubic planar bipartite.
    for n,E in [prism(3),prism(4)]+([prism(5)] if big else []):
        total+=case(n,E,4,103,1<<18)
        if big:
            total+=case(n,E,10,211,1<<20)
    print('total grid points represented by factoring the old-vertex sum',total)
