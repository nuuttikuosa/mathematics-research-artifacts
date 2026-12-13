"""Low bits by symmetric powers on prime elimination trees.

Integers and Python standard library only. Input lengths are a list of odd
ring lengths as in Section 2. To realize any such list by signed wires,
negate one edge of one odd position cycle. The code need only see the list.
"""
from functools import lru_cache
from collections import Counter,defaultdict
from itertools import product,combinations,permutations
from math import gcd,lcm,comb,factorial,prod
import argparse
from random import Random


@lru_cache(None)
def prime_terms(n):
    assert n>0
    f=[]
    b=2
    while b*b<=n:
        e=0
        while n%b==0:
            n//=b
            e+=1
        if e: f.append((b,e))
        b+=1
    if n>1:f.append((n,1))
    return tuple(f)


def odd_factors(d):
    return [p for p,e in prime_terms(d)]


def all_divisors(n):
    ans=[1]
    for p,e in prime_terms(n):
        ans=[a*p**j for a in ans for j in range(e+1)]
    return sorted(ans)


def direct(rho,q):
    """Use divisor-by-divisor orbit inversion, with no moment expansion."""
    M=lcm(*rho)
    counts={}
    for d in all_divisors(M):
        states=1<<sum(gcd(d,a) for a in rho)
        states-=sum(f*v for f,v in counts.items() if not d%f)
        counts[d],rem=divmod(states,d)
        assert not rem and states>=0
    mod=1<<q
    total=1
    for v in counts.values():total=total*(1+v//4)%mod
    return total,counts


def elimination(rho,order=None):
    """Greedy fill if no ordering is specified. Any ordering is valid."""
    factors=Counter(rho)
    terms={a:dict(prime_terms(a)) for a in factors}
    exponents=dict(prime_terms(lcm(*rho)))
    # Computing prime_terms(lcm(*rho)) by trial division here is safe:
    # every prime divides at least one listed position cycle.
    graph={p:set() for p in exponents}
    for scope in terms.values():
        for u,w in combinations(scope,2):
            graph[u].add(w)
            graph[w].add(u)
    if order is not None:assert sorted(order)==sorted(graph)
    plan=[]
    while graph:
        def score(p):
            nbrs=graph[p]
            return (sum(b not in graph[a] for a,b in combinations(nbrs,2)),len(nbrs),p)
        u=min(graph,key=score) if order is None else order[len(plan)]
        bag=(u,)+tuple(sorted(graph[u]))
        for a,b in combinations(bag[1:],2):
            graph[a].add(b);graph[b].add(a)
        for a in bag[1:]:graph[a].remove(u)
        del graph[u]
        assigned=[]
        for a in list(terms):
            if u in terms[a]:
                assert set(terms[a])<=set(bag)
                assigned.append((factors[a],tuple((bag.index(p),p,e) for p,e in terms[a].items())))
                del terms[a]
        plan.append((bag,assigned))
    # Unit positions contribute zero after normalizing the fixed counts.
    assert not(set(terms)-{1})
    return exponents,plan


def histograms(j,width):
    # Sparse vector of (pattern, multiplicity) pairs, indices increasing.
    # This iterates combinations with replacement, avoiding depth 2^width.
    from itertools import combinations_with_replacement
    for x in combinations_with_replacement(range(1<<width),j):
        yield tuple(Counter(x).items())


def project(h,ids):
    a=Counter()
    for pat,times in h:
        b=0
        for k,pos in enumerate(ids):
            b+=((pat>>pos)&1)<<k
        a[b]+=times
    return tuple(sorted(a.items()))


def moment(j,q,ex,plan,stats):
    mod=1<<q
    rank={row[0][0]:i for i,row in enumerate(plan)}
    pending=defaultdict(list)
    result=1
    fac=[factorial(i) for i in range(j+1)]
    for bag,terms in plan:
        u=bag[0]
        sep=bag[1:]
        messages=[(tuple(bag.index(p) for p in scope),table)
                  for scope,table in pending.pop(u,[])]
        table=defaultdict(int)
        for a in product(*(range(ex[p]+1) for p in bag)):
            # Active coordinates where a one-step drop is allowed.
            active=[i for i,v in enumerate(a) if v]
            patterns=[sum(((b>>k)&1)<<i for k,i in enumerate(active))
                      for b in range(1<<len(active))]
            val=[]
            for pat in patterns:
                loss=0
                for times,L in terms:
                    loss+=times*(prod(p**min(b,a[i]-((pat>>i)&1)) for i,p,b in L)-1)
                val.append(loss)
            coeff0=pow(u,(ex[u]-a[0])*j,mod)
            for small in histograms(j,len(active)):
                stats['states']+=1
                loss=sum(val[p]*w for p,w in small)
                if loss>=q:continue
                h=tuple((patterns[p],v) for p,v in small)
                val0=(-coeff0 if sum(t for p,t in h if p&1)%2 else coeff0)
                c=(val0<<loss)%mod
                for ids,child in messages:
                    c=c*child.get((tuple(a[i] for i in ids),project(h,ids)),0)%mod
                    if not c:break
                if not c:continue
                parent=project(h,range(1,len(bag)))
                extensions=prod(fac[t] for p,t in parent)//prod(fac[t] for p,t in h)
                key=(a[1:],parent)
                table[key]=(table[key]+extensions*c)%mod
        stats['tables']+=len(table)
        if sep:
            pending[min(sep,key=rank.get)].append((sep,table))
        else:
            result=result*table.get(((),((0,j),)),0)%mod
    assert not pending
    M=prod(p**e for p,e in ex.items())
    return result*pow(M,-j,mod)%mod


def low_bits(rho,q,order=None,oracle=False):
    assert q>=1 and all(a>0 and a%2 for a in rho)
    if len(rho)<3:return direct(rho,q)[0],Counter()
    h=len(rho)-2
    ex,plan=elimination(rho,order)
    J=(q-1)//h
    mod=1<<q
    stats=Counter(width=max([len(b)-1 for b,_ in plan],default=0),powers=J)
    if oracle:expected,hist=direct(rho,q)
    s=[0]
    # F_j=j! e_j as integers modulo 2^q. No inverse of an even number.
    F=[1]
    answer=1
    for j in range(1,J+1):
        a=moment(j,q,ex,plan,stats)
        if oracle:
            assert all(x%(1<<len(rho))==0 for x in hist.values())
            assert a==sum(pow(x>>len(rho),j,mod) for x in hist.values())%mod,(rho,j,a,hist)
        s.append(a)
        value=0
        falling=1
        for i in range(1,j+1):
            value=(value+falling*F[j-i]*s[i])%mod
            falling=-falling*(j-i)%mod
        F.append(value)
        # v2(j!) = j - popcount(j)
        two=j-j.bit_count()
        assert not value%(1<<two)
        inverse=pow(factorial(j)>>two,-1,mod)
        answer=(answer+((value*inverse)<<(h*j-two)))%mod
    if oracle:assert answer==expected,(rho,q,answer,expected)
    return answer,stats


def primes(n):
    d=3
    while n:
        if len(prime_terms(d))==1 and prime_terms(d)[0][1]==1:
            yield d
            n-=1
        d+=2


def check(large):
    r=Random(261200712)
    tests=0
    total=Counter()
    count=1600 if large else 140
    # Bound j and the largest test bag so plain Python can finish quickly.
    for i in range(count):
        W=list(primes(r.randrange(1,7)))
        rho=[]
        for j in range(r.randrange(3,10)):
            a=r.randrange(len(W))
            b=r.randrange(1,min(3,len(W))+1)
            word=prod(W[(a+k)%len(W)]**r.choice((1,1,1,2)) for k in range(b))
            if word>1500 or not r.randrange(7):word=r.choice([1,3,5,7])
            rho.append(word)
        if i%20==0:rho=[1]*(3+i%6)
        order=odd_factors(lcm(*rho))
        r.shuffle(order)
        _,plan=elimination(rho,order)
        size=max([len(t[0]) for t in plan],default=0)
        if size>4:order=None
        _,plan=elimination(rho,order)
        size=max([len(t[0]) for t in plan],default=0)
        q=(len(rho)-2)*r.randint(1,{0:12,1:11,2:7,3:5,4:3}.get(size,2))+1
        if i%17==0:q=1
        answer,stat=low_bits(rho,q,order,oracle=True)
        tests+=1
        total.update(stat)
        if tests%200==0:print('tests',tests,'histograms',total['states'])
    print('differential checks',tests,'histograms',total['states'],'messages',total['tables'])


def stress(large):
    for n,J in ([(36,6),(72,9),(120,16),(256,16)] if large else [(18,4)]):
        p=list(primes(n))
        rho=[a*b for a,b in zip(p,p[1:])]
        q=(n-3)*J+1
        a,stats=low_bits(rho,q,p)
        # The reverse elimination order performs a separate suffix DP.
        b,stats2=low_bits(rho,q,p[::-1])
        assert a==b
        print('path',n,'primes','positions',sum(rho),'period slots 2^'+str(n),'width',stats['width'],
              'precision',q,'moments',stats['powers'],'states',stats['states'],'v2(diff)',((a-1)&-(a-1)).bit_length()-1)
        import hashlib
        print('residue sha256',hashlib.sha256(a.to_bytes((q+7)//8,'little')).hexdigest())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--large',action='store_true')
    big=p.parse_args().large
    check(big)
    stress(big)
