"""Independent finite semantic checks for E1. NOT a succinct-space implementation.

No production generator is imported. Trees are enumerated as multisets of children;
all canonical weighted cycles are formed independently. Python lists/catalogues
are deliberately used as finite oracles and cannot establish RAM space bounds.
"""
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import hashlib, json, time

OUT=Path(__file__).resolve().parent
MAXN=10
trees=[]
lookup={}
by_size={}

def make_tree(children):
    size=1+sum(trees[t]['size'] for t in children)
    code=(size,)+sum((trees[t]['code'] for t in children),())
    bp='('+''.join(trees[t]['bp'] for t in children)+')'
    return dict(children=children,size=size,code=code,bp=bp)

def multisets_of_mass(mass,minimum=0):
    if mass==0:
        yield ()
        return
    for t in range(minimum,len(trees)):
        s=trees[t]['size']
        if s>mass:break
        for tail in multisets_of_mass(mass-s,t):yield (t,)+tail

for n in range(1,MAXN+1):
    batch=sorted((make_tree(c) for c in multisets_of_mass(n-1)),key=lambda t:t['code'])
    by_size[n]=[]
    for t in batch:
        idx=len(trees);lookup[t['children']]=idx;by_size[n].append(idx);trees.append(t)
assert [t['code'] for t in trees]==sorted(t['code'] for t in trees)

@lru_cache(None)
def words(mass):
    if mass==0:return ((),)
    return tuple((t,)+tail for t in range(len(trees)) if trees[t]['size']<=mass
                 for tail in words(mass-trees[t]['size']))

def canonical(c):return c==min(c[i:]+c[:i] for i in range(len(c)))
def norm(c):return min(c[i:]+c[:i] for i in range(len(c)))
def parent(c):
    if all(t==0 for t in c):return None
    i=next(i for i,t in enumerate(c) if t!=0)
    ch=trees[c[i]]['children']
    b=ch[-1];a=lookup[ch[:-1]]
    return c[:i]+tuple(sorted((a,b)))+c[i+1:]
def merge(c,i,orientation):
    a,b=c[i:i+2]
    if orientation:a,b=b,a
    ch=trees[a]['children']
    if ch and ch[-1]>b:return None
    return c[:i]+(lookup[ch+(b,)],)+c[i+2:]

def children(c):
    if len(c)==1:return []
    if all(t==0 for t in c):return [(0,)*(len(c)-2)+(lookup[(0,)],)]
    r=next(i for i,t in enumerate(c) if t!=0)
    keys=[(i,0) for i in range(r-1)]
    keys +=[(i,o) for i in (r-1,r) if 0<=i<len(c)-1 for o in (0,1)]
    out=[]
    for i,o in keys:
        d=merge(c,i,o)
        if d is not None and canonical(d) and parent(d)==c and d not in out:out.append(d)
    return out

class BPOracle:
    def __init__(self,bp):
        self.bp=bp;self.stack=[];self.opens=[];self.closes=[];self.match={};self.parent={}
        self.prefix_open=[];self.prefix_close=[]
        for p,c in enumerate(bp):
            if c=='(':
                self.parent[p]=self.stack[-1] if self.stack else None
                self.stack.append(p);self.opens.append(p)
            else:
                q=self.stack.pop();self.match[p]=q;self.match[q]=p;self.closes.append(p)
            self.prefix_open.append(len(self.opens));self.prefix_close.append(len(self.closes))
        assert not self.stack
    def size(self,p):return (self.match[p]-p+1)//2

counts={};boundary_tests=0;bp_vertices=0;partition_tests=0;product_states=0
max_mass_ratio=0;constraint_tests=0;checks=[]
catalogues={};orders={}
start=time.time()
for n in range(1,MAXN+1):
    cat=sorted(c for c in words(n) if canonical(c));catalogues[n]=cat;counts[n]=len(cat)
    expected={c:[] for c in cat}
    for c in cat:
        p=parent(c)
        if p is not None:
            assert p in expected and canonical(p),(n,c,p)
            expected[p].append(c)
    kids={c:children(c) for c in cat}
    for c in cat:
        assert set(kids[c])==set(expected[c]),(n,c,'child completeness')
        assert len(kids[c])==len(set(kids[c]))
        if any(t!=0 for t in c):
            r=next(i for i,t in enumerate(c) if t!=0)
            suffix=c[r+1:];run=M=0
            for t in suffix:
                run=run+1 if t==0 else 0;M=max(M,run)
            q=max((r+1)//2,M+1)
            flags=[]
            for pos in range(1,r):
                d=merge(c,pos-1,0);ok=canonical(d);boundary_tests+=1;flags.append(ok)
                if pos<q:assert not ok
                if pos>q:assert ok
            assert flags==sorted(flags)
        # Independently reconstruct scalar subtree-size code and output arcs.
        forest=''.join(trees[t]['bp'] for t in c);ix=BPOracle('('+forest+')')
        expected_scalar=sum((trees[t]['code'] for t in c),())
        assert tuple(ix.size(p) for p in ix.opens[1:])==expected_scalar
        roots=[];p=1
        while p<len(ix.bp)-1:
            roots.append(p);p=ix.match[p]+1
        assert len(roots)==len(c)
        targets=[]
        for p in ix.opens[1:]:
            par=ix.parent[p]
            if par==0:par=roots[(roots.index(p)+1)%len(roots)]
            targets.append(ix.prefix_open[par]-1)
        assert all(1<=t<=n for t in targets)
        indeg=[0]*n
        for t in targets:indeg[t-1]+=1
        q=[i for i,d in enumerate(indeg) if d==0]
        while q:
            u=q.pop();v=targets[u]-1;indeg[v]-=1
            if indeg[v]==0:q.append(v)
        assert sum(d>0 for d in indeg)==len(c)
        bp_vertices+=n
        # Delimiter bridge, with all four explicit bitmap rank/select formulas.
        D=[];flat=[]
        for t in c:
            D+=[1]+[0]*trees[t]['size'];flat+=[0]+list(trees[t]['code'])
        m=len(D);r=sum(D);Q=BPOracle('('*(m+1)+''.join('(' if b else ')' for b in D)+')'*(2*r+1))
        for j,bit in enumerate(D):
            r1=Q.prefix_open[m+1+j]-(m+1);r0=Q.prefix_close[m+1+j]
            assert r1==sum(D[:j+1]) and r0==j+1-r1
            value=0 if bit else ix.size(ix.opens[r0])
            assert value==flat[j]
        for k,p in enumerate(i for i,b in enumerate(D) if b):assert Q.opens[m+1+k]-(m+1)==p
        for k,p in enumerate(i for i,b in enumerate(D) if not b):assert Q.closes[k]-(m+1)==p
    root=(0,)*n
    order=[]
    def dfs(c,depth=0):
        if depth%2==0:order.append(c)
        for child in kids[c]:dfs(child,depth+1)
        if depth%2:order.append(c)
    dfs(root);assert len(order)==len(cat) and len(set(order))==len(cat);orders[n]=order
    def F(v):return kids[v][0] if v is not None and kids[v] else None
    def P(v):return parent(v) if v is not None else None
    def S(v):
        p=P(v)
        if p is None:return None
        k=kids[p];i=k.index(v);return k[i+1] if i+1<len(k) else None
    def succ(v):
        if (n-len(v))%2==0:
            u=F(v)
            if u is not None:return F(u) or u
            return S(v) or P(v)
        u=S(v)
        if u is not None:return F(u) or u
        p=P(v);return S(p) or P(p)
    for i,c in enumerate(order):assert succ(c)==(order[i+1] if i+1<len(order) else None)

def partitions(n,a=1):
    if n==0:yield ();return
    for k in range(a,n+1):
        for rest in partitions(n-k,k):yield (k,)+rest
def part_next(p):
    if len(p)<2:return None
    a,b=p[-2:];R=a+b;ell=a+1;out=list(p[:-2])
    while R>=2*ell:out.append(ell);R-=ell
    out.append(R);return tuple(out)
for n in range(1,24):
    for low in range(1,n+1):
        ps=list(partitions(n,low))
        for j,p in enumerate(ps):
            assert part_next(p)==(ps[j+1] if j+1<len(ps) else None),(p,low)
            partition_tests+=1

all_counts={}
for n in range(1,MAXN+1):
    seen=set()
    for p in partitions(n):
        state=[0]*len(p);boundaries=[sum(2*s for s in p[:i]) for i in range(len(p))]
        while True:
            key=tuple((s,r) for s,r in zip(p,state));assert key not in seen;seen.add(key)
            product_states+=1
            queried=0;copied=0;new=state.copy();i=len(p)-1
            while i>=0:
                s=p[i];queried+=s
                if new[i]+1<counts[s]:
                    val=new[i]+1;j=i
                    while j<len(p) and p[j]==s:new[j]=val;copied+=s;j+=1
                    break
                # An exhausted rightmost suffix is left intact until all its block fails.
                if i==0 or p[i-1]!=s:
                    j=i
                    while j<len(p) and p[j]==s:new[j]=0;copied+=s;j+=1
                i-=1
            assert queried<=n and copied<=n,(p,state,queried,copied)
            max_mass_ratio=max(max_mass_ratio,(queried+copied)/n)
            if i<0:break
            state=new
    predicted=0
    for p in partitions(n):
        term=1
        for s in set(p):term*=comb(counts[s]+p.count(s)-1,p.count(s))
        predicted+=term
    assert len(seen)==predicted;all_counts[n]=len(seen)

weighted_lcp_checks=0
weighted_lcp_max_cost_ratio=0
for n,cat in catalogues.items():
    for c in cat:
        K=len(c)
        d=next((i for i in range(K-1) if c[i]>c[i+1]),K-1)
        if d==K-1:continue
        cost=0
        def compare(a,b):
            global cost
            aa=trees[a]['code'];bb=trees[b]['code']
            for x,y in zip(aa,bb):
                cost+=1
                if x!=y:return False
            return len(aa)==len(bb)
        j=d+1;best=0
        while j<K:
            ell=0
            while ell<d and j+ell<K and compare(c[ell],c[j+ell]):ell+=1
            best=max(best,ell)
            if ell==d:break
            j+=max(1,ell)
        expected=0
        for j in range(d+1,K):
            ell=0
            while ell<d and c[ell]==c[(j+ell)%K]:ell+=1
            expected=max(expected,ell)
        assert best==expected
        assert cost<=2*n,(c,cost,n)
        weighted_lcp_checks+=1
        weighted_lcp_max_cost_ratio=max(weighted_lcp_max_cost_ratio,cost/n)

@lru_cache(None)
def stats(t):
    ch=trees[t]['children'];ss=[stats(c) for c in ch]
    return (0 if not ch else 1+max(s[0] for s in ss),
            max([len(ch)]+[s[1] for s in ss]),
            int(len(ch)>=2)+sum(s[2] for s in ss))
for n in range(1,8):
    for lam,H,S,D,B in product(range(1,n+2),range(3),range(1,min(n,3)+1),range(3),range(3)):
        def allowed(c):
            return len(c)>=lam and all(stats(t)[0]<=H and trees[t]['size']<=S and stats(t)[1]<=D for t in c) and sum(stats(t)[2] for t in c)<=B
        for c in catalogues[n]:
            if allowed(c) and parent(c) is not None:assert allowed(parent(c))
            constraint_tests+=1
        assert any(allowed(c) for c in catalogues[n])==(n>=lam)

result={'status':'PASS','max_n_connected':MAXN,'connected_counts':counts,'all_counts':all_counts,
        'rooted_tree_counts':{n:len(v) for n,v in by_size.items()},
        'trivial_boundary_instances':boundary_tests,'bp_vertex_checks':bp_vertices,
        'partition_successor_checks':partition_tests,'disconnected_product_states':product_states,
        'max_queried_plus_copied_mass_over_n':max_mass_ratio,'restriction_instance_component_checks':constraint_tests,
        'weighted_tree_letter_capped_lcp_checks':weighted_lcp_checks,
        'weighted_capped_lcp_max_scalar_comparison_cost_over_n':weighted_lcp_max_cost_ratio,
        'elapsed_seconds':time.time()-start,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'scope':'Finite semantic reference only. No production module imported; Python catalogues and naive navigation are not an implementation or measurement of O(n)-bit RAM space. Does not establish historical priority.'}
(OUT/'check_e1_results.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
print(json.dumps(result,indent=2))
