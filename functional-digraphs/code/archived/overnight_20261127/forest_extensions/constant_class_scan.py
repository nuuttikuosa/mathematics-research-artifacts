"""Constant-number-of-arithmetic-operations next forest class.

Verified against the original two-loop selector. Does not implement the
complete explicit-state forest iterator or claim machine benchmark bounds.
"""
from pathlib import Path
import sys, json, random, time

# Pure feasibility predicates used by the selector. Keeping them local makes
# construction of the iterator independent of the comparison test fixtures.
def _phi(R,j,s,eta,h):
    if j==0:return R==0 and not eta
    if h==0:return s==1 and R==j
    return j*s<=R and (not eta or s>=h+1 or R-(j-1)*s>=max(s+1,h+1))


def _phistar(R,s,eta,h):
    if R==0:return not eta
    if R<0:return False
    if h==0:return s==1
    return R>=s and (not eta or R>=h+1)


def remaining(R,j,b,m,g,eta):
    need=eta and g<b
    return _phistar(R-m,m,need,b) if j is None else _phi(R-m,j-1,m,need,b)


def feasible_intervals(R,j,b,need):
    """Possible next sizes, without checking availability of height g."""
    if j==1:
        return [] if need else [(R,R)]
    if j is None:
        if need:
            return [(1,min(R//2,R-b-1))]
        return [(1,R//2),(R,R)]
    if need:
        return [(1,min(b,(R-b-1)//(j-1))), (b+1,R//j)]
    return [(1,R//j)]


def nextclass(R,j,b,eta,lower=(1,0),after=None):
    if R<=0 or j==0 or b<0:return None
    if b==0:
        if (1,0)<lower or (after is not None and (1,0)<=after):return None
        return (1,0) if (j is None or j==R) else None
    M=max(1,lower[0],after[0] if after else 1)
    if M>R:return None

    # Only this initial size can be cut by the two height lower bounds.
    lo=0 if M==1 else 1
    hi=min(b,M-1)
    if M==lower[0]:lo=max(lo,lower[1])
    if after and M==after[0]:lo=max(lo,after[1]+1)
    if lo<=min(hi,b-1) and remaining(R,j,b,M,lo,eta):return M,lo
    if lo<=b<=hi and remaining(R,j,b,M,b,eta):return M,b

    result=None
    # For later sizes, lower/after impose no further height restrictions.
    # submax g<b exists at m=1 always; at m>=2 iff b>=2.
    sub_upper=1 if b==1 else R
    for a,z in feasible_intervals(R,j,b,eta):
        m=max(M+1,a,1)
        if m<=min(z,sub_upper):
            c=(m,0 if m==1 else 1)
            result=c if result is None else min(result,c)
    # g=b exists precisely when m>=b+1 (as b>0 here).
    for a,z in feasible_intervals(R,j,b,False):
        m=max(M+1,a,b+1)
        if m<=z:
            c=(m,b)
            result=c if result is None else min(result,c)
    return result


def main():
    # The slower comparison oracle belongs only to this optional audit command.
    ROOT=Path(__file__).resolve().parents[2]
    sys.path.insert(0,str(ROOT/'functional_note_review_20261127/forest_audit'))
    from fast_class_scan import refnext
    started=time.monotonic();tests=0
    # All valid lower classes, including every successor/end point.
    for R in range(19):
        for b in range(11):
            for j in [None]+list(range(11)):
                for eta in (False,True):
                    for s in range(1,11):
                        for g in range(min(s-1,b)+1):
                            if (s==1)!=(g==0):continue
                            after=None
                            while True:
                                actual=nextclass(R,j,b,eta,(s,g),after)
                                expected=refnext(R,j,b,eta,(s,g),after)
                                assert actual==expected,(R,j,b,eta,(s,g),after,actual,expected)
                                tests+=1
                                if actual is None:break
                                after=actual
    exhaustive=tests
    random.seed(20261128)
    for _ in range(100000):
        R=random.randrange(150);b=random.randrange(80)
        j=random.choice([None]+list(range(50)))
        s=random.randrange(1,100);g=random.randrange(100)
        after=None if random.randrange(4)==0 else (random.randrange(1,150),random.randrange(100))
        eta=bool(random.randrange(2))
        actual=nextclass(R,j,b,eta,(s,g),after)
        expected=refnext(R,j,b,eta,(s,g),after)
        assert actual==expected,(R,j,b,eta,(s,g),after,actual,expected)
        tests+=1
    out={'cases':tests,'exhaustive_cases':exhaustive,'random_cases':tests-exhaustive,
         'status':'all assertions passed','seconds':time.monotonic()-started,
         'bound':'constant number of arithmetic tests per next class'}
    Path(__file__).with_name('constant_class_results.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(out)

if __name__=='__main__':main()
