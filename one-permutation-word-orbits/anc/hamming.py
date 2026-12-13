"""Checks for Theorem 9, using only Python integers. Run without -O.

The full arithmetic test uses K4 with d=2 and real prime labels. No graph of
individual wires is allocated. Two interval relaxations of the matching, one
inner and one outer, must agree for every threshold. Neither assumes that the
selected endpoints form an independent set or that the pair quota holds.
"""
from itertools import product, combinations
from math import isqrt, prod
from collections import deque
from functools import lru_cache
from degree import sieve
from marked import prism

B = 571706
choices = [(223,269,239,251),(227,389,233,379),(257,349,271,331),
           (283,397,313,359),(281,307,211,409),(293,461,337,401)]
extra = [(3,11),(7,13),(5,37),(17,19),(23,29),(31,41)]


def matching(limit):
    flags = sieve(600)
    pairs = [p for a,b,c,d in choices for p in ((a,b),(c,d))] + extra
    primes = [p for p in range(43,198) if flags[p]]
    assert len(primes) == 32
    pairs += list(zip(primes[::2],primes[1::2]))
    labels = [x for e in pairs for x in e]
    assert len(set(labels)) == len(labels) and all(flags[p] and p%2 for p in labels)
    assert [c*d-a*b for a,b,c,d in choices] == [2,4,8,16,32,64]
    assert sum(a*b for a,b,_,_ in choices) == 571674
    # Bit j records whether some subset sums to j.
    possible, R = 1, 0
    for i,(a,b) in enumerate(pairs,1):
        z = a*b
        if i>13:
            assert z <= R-2*B+1
        possible |= possible << z
        R += z
        if i>=13:
            width = R-2*B+1
            mask = (1<<width)-1
            assert ((possible>>B) & mask) == mask
            if i in (13,18,26,34):
                print("matching prefix",i,"covered width",width)
    assert R-2*B+1 == 261803
    # Independently check the no-gap inequality until the stopping point.
    top = 1 << 20
    while True:
        flags = sieve(top)
        prev, count, total = None, len(pairs), R
        for p in range(463,top+1,2):
            if not flags[p]:
                continue
            if prev is None:
                prev = p
                continue
            z = prev*p
            assert z <= total-2*B+1
            count += 1
            total += z
            if total >= 2*B+limit:
                assert total-z < 2*B+limit
                print("matching edges",count,"last prime",p,"sum",total)
                return total,p
            prev = None
        top *= 2


def geometry(n,E,d):
    # Find any legal two-colouring. The proof gives an efficient Euler tour.
    red = next(vals for vals in product((0,1), repeat=len(E))
               if all({vals[i] for i,e in enumerate(E) if v in e} == {0,1} for v in range(n)))
    size = n+2*d*len(E)
    edges = [(2*i,2*i+1) for i in range(size)]
    paths = []
    for i,(u,v) in enumerate(E):
        first = n+2*d*i
        path = [u] + list(range(first,first+2*d)) + [v]
        paths.append((path,red[i]))
        for j,(a,b) in enumerate(zip(path,path[1:])):
            color = (red[i]+j)%2
            edges.append((2*a+color,2*b+color))
    # A prefix with two matching edges. Extending its tail creates no branch.
    start = 2*size
    edges += [(2*(n+d-1),start)] + [(i,i+1) for i in range(start,start+5)]
    adj = [set() for _ in range(start+6)]
    for x,y in edges:
        assert x!=y and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    assert max(map(len,adj)) == 3
    branches = [x for x,xs in enumerate(adj) if len(xs)==3]
    assert len(branches)==n+1
    girth,dist = len(adj),len(adj)
    for x in range(len(adj)):
        D = {x:0}
        parent = {x:None}
        todo = deque([x])
        while todo:
            u = todo.popleft()
            for v in adj[u]:
                if v not in D:
                    D[v],parent[v] = D[u]+1,u
                    todo.append(v)
                elif parent[u]!=v and parent[v]!=u:
                    girth = min(girth,D[u]+D[v]+1)
        assert len(D)==len(adj)
        if x in branches:
            dist = min(dist,min(D[y] for y in branches if y!=x))
    assert dist >= d and girth >= 3*(2*d+1)
    return paths


def labels(lo,s):
    # Sieve a narrow window of actual labels. All divisors up to sqrt(hi)
    # are considered, with no probabilistic primality test.
    width = s*s
    for left in range(lo,2*lo-40*width,40*width):
        length = 40*width
        flags = sieve(isqrt(left+length))
        good = bytearray(b'\1')*length
        p = flags.find(1)
        while p!=-1:
            offset = (-left)%p
            if offset<length:
                good[offset::p] = b'\0'*(1+(length-1-offset)//p)
            p = flags.find(1,p+1)
        ps = [i+left for i,x in enumerate(good) if x]
        for j in range(len(ps)-s+1):
            if ps[j+s-1]-ps[j] <= width:
                return ps[j:j+s]
    raise ValueError("need a larger scale")


def merge(intervals):
    out = []
    for lo,hi in sorted(intervals):
        if not out or lo>out[-1][1]+1:
            out.append((lo,hi))
        else:
            out[-1] = (out[-1][0],max(out[-1][1],hi))
    return out


def experiment():
    n,E,d = 4,list(combinations(range(4),2)),2
    paths = geometry(n,E,d)
    s = n+2*d*len(E)
    P = s**8
    # Endpoint 0 carries the high label, endpoint 1 the low label.
    high,low = labels(s*s*P,s),labels(P,s)
    U,V = max(high),max(low)
    print("core",s,"pairs, label ranges",(min(high),U),(min(low),V))
    gap = s**3*(U+V)
    R,x = matching(gap)
    assert x<P and R+gap+B<P*P and R>=2*B+gap
    T = {k:(k+d*len(E))*U*V+B for k in range(1,n+1)}
    cap = max(T.values())
    weights = list(zip(high,low))
    # A mask in {0,1,2,3} gives an arbitrary subset of each split pair.
    @lru_cache(None)
    def spectrum(idx,left,right):
        path,c = paths[idx]
        costs = set()
        for middle in product(range(4),repeat=len(path)-2):
            masks = (left,)+middle+(right,)
            z = sum(prod(weights[v]) for v,m in zip(path,masks) if v>=n and m==3)
            for i,(u,v) in enumerate(zip(path,path[1:])):
                b = (c+i)%2
                if masks[i]&masks[i+1]&(1<<b):
                    z += weights[u][b]*weights[v][b]
            if z<=cap:
                costs.add(z)
        return sorted(costs)
    def targets(lo,hi):
        found = set()
        for old in product(range(4),repeat=n):
            base = sum(prod(weights[v]) for v,m in enumerate(old) if m==3)
            vals = [(lo+base,hi+base)]
            for j,(a,b) in enumerate(E):
                costs = spectrum(j,old[a],old[b])
                vals = merge((l+z,h+z) for l,h in vals for z in costs if l+z<=cap)
                if not vals:
                    break
            found.update(k for k,t in T.items() if any(l<=t<=h for l,h in vals))
        return sorted(found)
    inner,outer = targets(B,R-B),targets(0,R)
    expected = [k for k in T if any(all(not(u in I and v in I) for u,v in E)
                                      for I in combinations(range(n),k))]
    assert inner==outer==expected
    print("K4, d=2, all",4**s,"core endpoint assignments covered by path sums")
    print("feasible k, inner",inner,"outer",outer,"independent sets",expected)


if __name__=="__main__":
    assert __debug__
    for n,E in [(4,list(combinations(range(4),2))),prism(3),prism(4),prism(5)]:
        for d in (2,3,4):
            geometry(n,E,d)
    print("12 split graphs passed degree, girth, connectivity and separation checks")
    experiment()
