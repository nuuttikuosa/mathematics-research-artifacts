"""Independent finite oracle checks for archived E2; not an asymptotic proof.

Production imports are read-only. Reference tests use all rotations, all adjacent
swaps, naive inversions, and an explicit ordered-tree traversal. Deliberately no
production helper is used to decide reference canonicity or parenthood.
"""
from pathlib import Path
import sys, itertools, json, hashlib, collections
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = ROOT / 'revision_v4_20261128' / 'experiments'
sys.dont_write_bytecode = True
sys.path.insert(0, str(SRC))
from inplace_fixed_content import InplaceNecklaces, child_index
from truncated_lcp import truncated_lcp
from functional_digraphs import least_rotation_index

def rotations(w):
    return [w[i:]+w[:i] for i in range(len(w))] or [w]

def canonical(w):
    return w == min(rotations(w))

def descent(w):
    return next((i for i in range(len(w)-1) if w[i]>w[i+1]),len(w)-1)

def swapped(w,i):
    a=list(w); a[i],a[i+1]=a[i+1],a[i]; return tuple(a)

def parity(w):
    return sum(w[i]>w[j] for i in range(len(w)) for j in range(i+1,len(w)))%2

def children(w):
    return [(i,v) for i in range(len(w)-1)
            if w[i]<w[i+1] and canonical(v:=swapped(w,i))
            and descent(v)==i]

def reference_order(root):
    out=[]
    def visit(w,depth):
        if depth%2==0: out.append(w)
        for _,v in children(w): visit(v,depth+1)
        if depth%2: out.append(w)
    visit(root,0)
    return out

report={'scope': {'all_words': [[2,14],[3,10],[4,8]],
                  'includes_empty': True}, 'source_sha256':{},
        'raw_words':0,'canonical_words':0,'child_queries':0,
        'contents':0,'linear_steps':0,'cursor_steps':0,'cyclic_steps':0,
        'max_swaps':0,'max_canonical_tests':0,'max_lcp_comparisons':0,
        'equality_examples':{}, 'status':'RUNNING'}
for f in ['inplace_fixed_content.py','truncated_lcp.py','fixed_content_linear.py','functional_digraphs.py']:
    report['source_sha256'][f]=hashlib.sha256((SRC/f).read_bytes()).hexdigest()

# Count canonicality tests independently by temporarily wrapping only that primitive.
import inplace_fixed_content as prod
real_rotation=prod.least_rotation_index
count=[0]
def counted_rotation(w):
    count[0]+=1
    return real_rotation(w)
prod.least_rotation_index=counted_rotation

all_can={()}
for q,max_n in report['scope']['all_words']:
    for n in range(1,max_n+1):
        for w in itertools.product(range(q), repeat=n):
            report['raw_words']+=1
            rr=rotations(w); mn=min(rr)
            assert least_rotation_index(w)==rr.index(mn), ('minimum_tie',w)
            if w==mn: all_can.add(w)
groups=collections.defaultdict(set)
for w in sorted(all_can,key=lambda a:(len(a),a)):
    # Dense rank content; missing symbols are dropped only in the test grouping.
    if w and set(w)!=set(range(max(w)+1)): continue
    report['canonical_words']+=1
    n=len(w); d=descent(w)
    rr=rotations(w)
    L=max((next((a for a,(x,y) in enumerate(zip(w,rr[j])) if x!=y),n)
           for j in range(d+1,n)),default=0)
    cc=[0]; got=truncated_lcp(w,d,cc)
    assert got==min(d,L) if n else got==0
    assert cc[0]<=2*n
    report['max_lcp_comparisons']=max(report['max_lcp_comparisons'],cc[0])
    if d<n-1: assert canonical(swapped(w,d)), ('parent_closure',w)
    ch=children(w); ids=[i for i,_ in ch]
    for rev in [False,True]:
        for after in [None]+list(range(-1,n+1)):
            cand=[i for i in ids if after is None or (i<after if rev else i>after)]
            expected=(max(cand) if rev else min(cand)) if cand else None
            count[0]=0
            assert child_index(w,after,rev)==expected, ('child',w,after,rev)
            assert count[0]<=3
            report['max_canonical_tests']=max(report['max_canonical_tests'],count[0])
            report['child_queries']+=1
    content=tuple(w.count(a) for a in range(max(w)+1)) if w else ()
    groups[content].add(w)
    r=next((i for i,a in enumerate(w) if a!=w[0]),n) if n else 0
    if r<=L<d and w[L]<w[L+1]:
        valid=canonical(swapped(w,L))
        report['equality_examples'].setdefault(str(valid),{'word':w,'L':L,'child':swapped(w,L)})

# Only content classes completely covered by the all-word bounds can be traversed.
for content,expected in groups.items():
    n=sum(content); q=len(content)
    if content and not any(q<=aq and n<=an for aq,an in report['scope']['all_words']): continue
    report['contents']+=1
    root=tuple(a for a,c in enumerate(content) for _ in range(c))
    order=reference_order(root)
    assert len(order)==len(set(order)) and set(order)==expected, ('bijection',content)
    it=InplaceNecklaces(content); buffer=id(it.word); actual=[tuple(it.word)]
    while it.advance():
        assert id(it.word)==buffer and it.last_swaps<=3
        assert it.parity==parity(it.word)
        report['max_swaps']=max(report['max_swaps'],it.last_swaps)
        actual.append(tuple(it.word));report['linear_steps']+=1
        assert len(actual)<=len(order)
    assert actual==order
    assert it.ended and not it.advance()
    for pos,w in enumerate(order):
        for rev in [False,True]:
            it=InplaceNecklaces.from_state(list(w),parity(w))
            nxt=pos+(-1 if rev else 1)
            ok=it.advance(rev)
            assert ok==(0<=nxt<len(order))
            if ok: assert tuple(it.word)==order[nxt]
            assert it.last_swaps<=3 and it.parity==parity(it.word)
            report['cursor_steps']+=1
            it=InplaceNecklaces.from_state(list(w),parity(w))
            wrap=it.advance_cyclic(rev)
            assert wrap==(nxt<0 or nxt>=len(order))
            assert tuple(it.word)==order[nxt%len(order)]
            assert it.parity==parity(it.word) and it.last_swaps<=(1 if wrap else 3)
            report['cyclic_steps']+=1
    # Complete backwards listing from true last state.
    it=InplaceNecklaces.from_state(list(order[-1]),parity(order[-1]));actual=[order[-1]]
    while it.advance(True): actual.append(tuple(it.word))
    assert actual==order[::-1]

# Verify the tagged parity *reduction*, substituting reference sort for FMP.
# This tests stability/tag/restoration mathematics, NOT the space/time of FMP.
report['tagged_parity_words']=0
for n in range(2,9):
    B=1<<(n-1).bit_length()
    for w in itertools.product(range(3),repeat=n):
        if max(w)>=n: continue
        a=sorted(B*x+i for i,x in enumerate(w)); toggles=0
        for i in range(n):
            while (j:=a[i]&(B-1))!=i:
                a[i],a[j]=a[j],a[i]; toggles^=1
        assert tuple(x//B for x in a)==w and toggles==parity(w)
        assert max(a)<(1<<(2*(n).bit_length()))
        report['tagged_parity_words']+=1
report['status']='PASS'
report['limitations']=[
 'Finite tests supplement the separately documented proof audit; they prove no asymptotic bound or novelty.',
 'No FMP implementation is tested; Python sorted is used only to test the mathematical tag reduction.',
 'No invalid canonical-word or incorrect-parity API inputs are promised by the theorem.',
 'Source hashes bind the imported archived implementation; current manuscript is not changed.'
]
(HERE/'independent_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
print(json.dumps(report,indent=2))
