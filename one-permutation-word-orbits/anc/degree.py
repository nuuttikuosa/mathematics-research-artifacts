"""Check the degree construction and low-bit normalization. Run with assertions."""
from collections import defaultdict, Counter
from itertools import product,combinations
from random import Random
from math import gcd,isqrt,prod
import argparse

def sieve(n):
    a=bytearray(b'\1')*(n+1)
    a[0]=a[1]=0
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p::p]=b'\0'*(1+(n-p*p)//p)
    return a


def find_rectangles(P,needs,balanced):
    """Search a subset of row pairs. Failure at a particular scale is harmless."""
    end=P+P//16
    prime=sieve(end+1)
    taken=set()
    out=[]
    for need,bonus in [(n,True) for n in needs]+[(2,False)]*balanced:
        groups=defaultdict(list)
        found=False
        for a in range(17,601):
            for c in range(a+1,a+a//16+1):
                both=[b for b in range((P-1+a)//a,(end-1)//c+1)
                      if prime[a*b+1] and prime[c*b+1] and
                      a*b+1 not in taken and c*b+1 not in taken]
                for b,d in combinations(both,2):
                    u=(a*b+1,c*d+1,a*d+1,c*b+1)
                    if len(set(u))<4:continue
                    gain=3*(u[0]+u[1]-2)-2*(u[2]+u[3]-2) if bonus else (c-a)*(d-b)
                    block=groups[gain]
                    if any(set(box)&set(u) for box in block):continue
                    block.append(u)
                    if len(block)==need:
                        out.append((gain,block))
                        taken.update(p for old in block for p in old)
                        found=True
                        break
                if found:break
            if found:break
        if not found:raise ValueError((P,need,bonus,max(map(len,groups.values()),default=0)))
    assert all(P<=v<=end and prime[v] for v in taken) and len(taken)==4*(sum(needs)+2*balanced)
    return out[:len(needs)],out[len(needs):]


def balance(box):
    g,(r,s)=box
    assert sum(r[:2])-sum(r[2:])==g==sum(s[:2])-sum(s[2:])
    A=r[:2]+s[2:]
    B=r[2:]+s[:2]
    assert sum(A)==sum(B) and prod(p-1 for p in A)==prod(p-1 for p in B)
    return list(zip(A,B))

def ordered(box):
    from itertools import permutations
    for pairs in permutations(balance(box)):
        sums=[sum(x-y for x,y in pairs[:i]) for i in range(5)]
        if min(sums)>=0 and max(sums)<=scale//16:return list(pairs)
    raise AssertionError('no small-prefix ordering')


def local_table(pairs,bonus,ports,r):
    """For every set of forbidden A ports, maximize over all other choices."""
    count=0
    special=2*bonus
    B=sum((2 if i<special else 3)*(v-1) for i,(u,v) in enumerate(pairs))
    A=sum(3*(u-1) for u,v in pairs)
    K=prod(u-1 for u,v in pairs)
    assert K==prod(v-1 for u,v in pairs)
    assert A==B if not bonus else A-B>=2*(scale-1)
    alternatives=[]
    def visit(prefix,mask,W,V):
        nonlocal count
        i=len(prefix)
        if i==len(pairs):
            if prefix[0]=='A' and prefix[-1]=='B':return
            count+=1
            if 'E' in prefix:assert 8*(B-W)>=scale,(B,W,prefix)
            else:
                assert len(set(prefix))==1 and V==K
                assert W==(A if prefix[0]=='A' else B)
            alternatives.append((mask,W,V))
            return
        u,v=pairs[i]
        if not prefix or prefix[-1]!='B':
            visit(prefix+'A',mask|1<<i,W+3*(u-1),V*(v-1))
        visit(prefix+'B',mask,W+(2 if i<special else 3)*(v-1),V*(u-1))
        visit(prefix+'E',mask,W,V*(u-1)*(v-1))
    visit('',0,0,1)
    # Verify a second implementation by maximizing directly over allowed subsets.
    for mask in [0]+[r.randrange(1<<len(pairs)) for _ in range(ports)]:
        best=max(W for m,W,V in alternatives if not m&mask)
        assert best==(A if not mask else B)
        expected=K*(2 if not bonus and not mask else 1)
        assert sum(V for m,W,V in alternatives if W==best and not m&mask)==expected
    return A,B,K,count


def single_clause(large,r):
    global scale
    scale=1<<20
    # Clause x or not y or z with individual occurrences.
    clause=[x for x in product((0,1),repeat=3) if x!=(0,1,0)]
    groups=[clause]+[[0,1] for _ in range(3)]
    nr=sum(map(len,groups))
    raw,neutral=find_rectangles(scale,[len(g) for g in groups],2*nr+4)
    gains=[]
    tables=[]
    tests=0
    for k,(g,boxes) in enumerate(raw):
        gains.append(g)
        for option,box in zip(groups[k],boxes):
            pairs=list(zip(box[:2],box[2:]))+ordered(neutral.pop())
            if large:pairs+=ordered(neutral.pop())
            A,B,K,count=local_table(pairs,True,8,r)
            assert A-B==g
            tables.append((k,option,A,B,K))
            tests+=count
    for i in range(4):
        pairs=ordered(neutral.pop())
        _,_,_,count=local_table(pairs,False,16,r)
        tests+=count
    E=sum(x[3] for x in tables)+sum(gains)
    co=prod(x[4] for x in tables)
    hits=valid=0
    for S in range(1<<nr):
        options={}
        for i,(group,val,a,b,k) in enumerate(tables):
            if S>>i&1:
                if group in options:break
                options[group]=val
        else:
            if 0 in options and any(options[j]!=options[0][j-1] for j in options if j):continue
            val=sum((row[2] if S>>i&1 else row[3]) for i,row in enumerate(tables))
            assert val==E or 8*(E-val)>=scale
            valid+=1
            if val==E:hits+=co
    correct=sum(bool(x or not y or z) for x,y,z in product((0,1),repeat=3))
    assert hits==correct*co
    print('prime scale',scale,'gains',gains,'local independent sets',tests)
    print('tested global phase assignments',1<<nr,'compatible',valid,'top exponent',E,'#assignments',correct)


def inversion(primes,edges):
    """Unsigned state-period counts and the signed quotient product at high precision."""
    k=len(primes)
    m=len(edges)
    M=prod(primes)
    q=2*m-4
    ds=[1<<0]
    for p in primes:ds.extend([d*p for d in ds])
    lengths=[primes[i]*primes[j] for i,j in edges]
    word=[1<<sum(gcd(d,l) for l in lengths) for d in ds]
    for i in range(k):
        for mask in range(1<<k):
            if mask>>i&1:word[mask]-=word[mask^(1<<i)]
    assert sum(word)==1<<sum(lengths)
    N=1
    C=0
    # No working low-bit truncation in this loop except after each N multiplication.
    for states,d in zip(word,ds):
        v,e=divmod(states,d)
        assert not e and v>=0 and not v%(1<<m)
        N=N*(1+v//4)%(1<<(q+16))
        C+=v
    # Independent formula via orbit averaging, all subsets.
    deg=Counter(p for edge in edges for p in edge)
    w=[p-1 for p in primes]
    Y=0
    for mask in range(1<<k):
        power=sum(deg[i]*w[i] for i in range(k) if mask>>i&1)
        power+=sum(w[i]*w[j] for i,j in edges if mask>>i&1 and mask>>j&1)
        Y+=prod(w[i] for i in range(k) if not mask>>i&1)<<power
    assert (Y<<m)==M*C
    assert (N-1-C//4)%(1<<q)==0
    assert 4*((N-1)%(1<<q))*M%(1<<(2*m-2))//(1<<m)==Y%(1<<(m-2))
    return N%(1<<q)!=1,N%(1<<(q+1))!=(1+C//4)%(1<<(q+1))


def random_cubic(r,n):
    assert n%2==0 and n>=6
    edges={(v,(v+1)%n) for v in range(n)}
    edges={tuple(sorted(edge)) for edge in edges}
    while True:
        rest=list(range(n))
        r.shuffle(rest)
        choices={tuple(sorted((u,v))) for u,v in zip(rest[::2],rest[1::2])}
        if not edges&choices:return sorted(edges|choices)


def other_checks(large,r):
    total=nontrivial=next_bit=0
    p=[3,7,11,19,23,31,43,47,59,67,71,79]
    # The first word-cycles in this family are small enough to use exact integers.
    for n,count in ([(6,60),(8,60),(10,32),(12,16)] if large else [(6,4),(8,3)]):
        for i in range(count):
            primes=p[:n]
            r.shuffle(primes)
            a,b=inversion(primes,random_cubic(r,n))
            total+=1
            nontrivial+=a
            next_bit+=b
    print('untruncated orbit inversions',total,'nontrivial residues',nontrivial,'linearization fails at next bit',next_bit)
    # Exact stripping of padding factors including selected padding vertices.
    trials=0
    for i in range(3000 if large else 128):
        b=r.randrange(1,80)
        outer=[r.randrange(2*b+5,4*b+28)//4*4+2 for _ in range(r.randrange(1,10))]
        x=r.randrange(1<<b)
        full=prod(outer)*x
        for _ in range(7):
            S=r.randrange(1,1<<len(outer))
            base=prod(w for j,w in enumerate(outer) if not S>>j&1)
            exponent=sum(w for j,w in enumerate(outer) if S>>j&1)
            full+=base*(1<<exponent)
        y=full%(1<<(b+len(outer)))
        assert (y>>len(outer))*pow(prod(outer)>>len(outer),-1,1<<b)%(1<<b)==x
        trials+=1
    print('outside power-of-two normalization checks',trials)


if __name__=='__main__':
    random=Random(261200886)
    p=argparse.ArgumentParser()
    p.add_argument('--large',action='store_true')
    big=p.parse_args().large
    single_clause(big,random)
    other_checks(big,random)
