"""Independent test of a derived maximum-prefix adaptation of Rytter 2003.

Not copied from E2. Scalar maximal-suffix / cached approximate-period matching
follows Rytter §§5--6. Add one max register and virtual sentinel padding.
This is a derived comparison, not a theorem attributed verbatim to Rytter.
"""
from pathlib import Path
import itertools,json
OUT=Path(__file__).resolve().parent

def approx_period(P,m):
    if not m:return 0
    start=0
    while True:
        period=1; i=1
        while start+i<m:
            a,b=P[start+i],P[start+i-period]
            if a<b:period=i+1
            elif a>b:break
            i+=1
        if start+i==m:break
        start+=i-i%period
    if period<=m//2 and all(P[i]==P[i-period] for i in range(period,m)):
        return period
    return None

def longest_prefix_factor(P,T,start_count=None):
    m=len(P); length=len(T)
    if not m or not length:return 0
    # Search in T followed by m-1 virtual sentinel symbols; no padding allocation.
    # Every real start now has room for a full-length search. Sentinel != any P.
    if start_count is None:start_count=length
    i=j=best=0; period=length+m; R=0
    while i<start_count:
        while j<m and i+j<length and P[j]==T[i+j]:j+=1
        best=max(best,j)
        if best==m:return m
        if period is None or not 2*period<=j<=R:
            period=approx_period(P,j);R=j
        if period is None:i+=(j+1)//2;j=0
        else:i+=max(1,period);j-=period
    return best

def brute(P,T):
    return max((next((k for k,(x,y) in enumerate(zip(P,T[i:])) if x!=y),
                     min(len(P),len(T)-i)) for i in range(len(T))),default=0)

report={'status':'RUNNING','period_words':0,'binary_pattern_text_pairs':0,
        'ternary_pattern_text_pairs':0,'necklace_thresholds':0,
        'full_cyclic_maxima_noncanonical_included':0}
for n in range(1,10):
    for P in itertools.product(range(3),repeat=n):
        p=next(p for p in range(1,n+1) if all(P[i]==P[i-p] for i in range(p,n)))
        expected=p if p<=n//2 else None
        assert approx_period(P,n)==expected,(P,expected,approx_period(P,n))
        report['period_words']+=1
for q,mp,mt,key in [(2,6,7,'binary_pattern_text_pairs'),(3,4,5,'ternary_pattern_text_pairs')]:
    for np in range(mp+1):
        for nt in range(mt+1):
            for P in itertools.product(range(q),repeat=np):
                for T in itertools.product(range(q),repeat=nt):
                    assert longest_prefix_factor(P,T)==brute(P,T),(P,T)
                    report[key]+=1
for n in range(1,11):
    for w in itertools.product(range(3),repeat=n):
        d=next((i for i in range(n-1) if w[i]>w[i+1]),n-1)
        if d==n-1:continue
        virtual_materialized=(w+w)[d+1:2*n-1]
        full=longest_prefix_factor(w,virtual_materialized,n-d-1)
        full_expected=max((next((k for k,(x,y) in enumerate(zip(w,w[j:]+w[:j])) if x!=y),n)
                           for j in range(d+1,n)),default=0)
        assert full==full_expected,(w,full,full_expected)
        report['full_cyclic_maxima_noncanonical_included']+=1
        if w!=min(w[i:]+w[:i] for i in range(n)):continue
        got=longest_prefix_factor(w[:d],w[d+1:])
        expected=max((next((k for k,(x,y) in enumerate(zip(w[:d],w[j:]+w[:j])) if x!=y),d)
                      for j in range(d+1,n)),default=0)
        assert got==expected,(w,got,expected)
        report['necklace_thresholds']+=1
report['status']='PASS'
report['limitations']=[
 'The asymptotic guarantee uses Rytter Theorem 3 and Lemma 5, not these tests.',
 'The general maximum-prefix adaptation and sentinel reduction are described in the technical companion.',
 'Test harness constructs tuples/slices; algorithmic views need scalar offsets only.',
 'Only the maximum over starts is returned; no full Z or prefix-match array is constructed.'
]
(OUT/'rytter_reduction_check.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
print(json.dumps(report,indent=2))
