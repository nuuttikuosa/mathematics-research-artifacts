"""Independent finite checks of the periodic-word comparison language.

Uses explicit tuple rotations, ordinary tuple order, direct suffix tests,
and exhaustive threshold grids without importing the reference algorithm.
"""
from itertools import product
from pathlib import Path
import hashlib
import json
import time

OUT = Path(__file__).resolve().parent

def rotations(w):
    return [w[j:] + w[:j] for j in range(len(w))] if w else [()]

def canonical(w):
    return min(rotations(w))

def period(w):
    assert w
    return next(d for d in range(1, len(w) + 1)
                if len(w) % d == 0 and w[:d] * (len(w) // d) == w)

def lyndon(w):
    return bool(w) and all(w < r for r in rotations(w)[1:])

def lower_bound(w, i):
    ell = max(j for j in range(1, i + 1) if lyndon(w[:j]))
    return w[i % ell]

def suffix_ok(w, t, prefix_compatible=False):
    p = w[:t]
    for j in range(t, len(w)):
        s = w[j:]
        if prefix_compatible:
            m = min(len(s), len(p))
            if s[:m] < p[:m]:
                return False
        elif s < p:
            return False
    return True

def listed_filters(w, v, prefix_compatible=False):
    assert w < v
    i = next(j for j, (x, y) in enumerate(zip(w, v)) if x != y)
    if i == 0:
        return False
    if w[i] < lower_bound(w, i):
        return False
    if w[:i+1][::-1] < v[:i+1]:
        return False
    return suffix_ok(w, i+1, prefix_compatible)

def general_border_checks(q, max_n):
    rows = []
    for n in range(1, max_n + 1):
        cnt = anchors = failures = 0
        for w in product(range(q), repeat=n):
            if canonical(w) != w:
                continue
            cnt += 1
            d = period(w)
            root = w[:d]
            assert lyndon(root)
            assert not any(root[:j] == root[-j:] for j in range(1, d))
            actual_borders = [j for j in range(1, n) if w[:j] == w[-j:]]
            assert actual_borders == list(range(d, n, d)), (w, d, actual_borders)
            for t in range(1, n + 1):
                anchors += 1
                omit = not suffix_ok(w, t)
                assert omit == (d < t <= n-d), (w, t, d)
                assert suffix_ok(w, t, True), (w, t)
                failures += omit
        rows.append(dict(n=n, necklaces=cnt, anchor_cases=anchors,
                         failing_finite_suffix_tests=failures))
    return dict(alphabet=q, rows=rows)

def all_thresholds(q, n):
    words = list(product(range(q), repeat=n))
    index = {w: i for i, w in enumerate(words)}
    cans = [index[canonical(w)] for w in words]
    revs = [index[canonical(w[::-1])] for w in words]
    rows = []
    for weak in [False, True]:
        true = [set() for _ in words]
        filtered_canonical = [set() for _ in words]
        image = [set() for _ in words]
        fixed_image = [set() for _ in words]
        accepted = [0] * len(words)
        fixed_accepted = [0] * len(words)
        for wi, w in enumerate(words):
            end = revs[wi] + int(weak)
            if cans[wi] == wi:
                d = period(w)
                for vi in range(wi + 1, end):
                    v = words[vi]
                    true[vi].add(wi)
                    t = next(j + 1 for j, (x, y) in enumerate(zip(w, v)) if x != y)
                    accepted_true = listed_filters(w, v)
                    assert accepted_true == (not (d < t <= n-d)), (q,n,weak,w,v)
                    assert listed_filters(w, v, True), (q,n,weak,w,v)
                    if accepted_true:
                        filtered_canonical[vi].add(wi)
            for vi in range(wi + 1, end):
                v = words[vi]
                if listed_filters(w, v):
                    accepted[vi] += 1
                    image[vi].add(cans[wi])
                if listed_filters(w, v, True):
                    fixed_accepted[vi] += 1
                    fixed_image[vi].add(cans[wi])
        assert image == filtered_canonical, (q,n,weak,'PL1 image')
        assert fixed_image == true, (q,n,weak,'PL2 image')
        # Positive nonconstant additive weights restrict both sides identically.
        weights = [1, 2, 5, 7][:q]
        word_weights = [sum(weights[c] for c in w) for w in words]
        for vi in range(len(words)):
            for total in set(word_weights[w] for w in true[vi]):
                assert {w for w in image[vi] if word_weights[w] == total} == {
                    w for w in filtered_canonical[vi] if word_weights[w] == total}
                assert {w for w in fixed_image[vi] if word_weights[w] == total} == {
                    w for w in true[vi] if word_weights[w] == total}
        rows.append(dict(weak_right=weak, thresholds=len(words),
                         true_pairs=sum(map(len,true)),
                         omitted_pairs=sum(len(a-b) for a,b in zip(true,image)),
                         accepted_words_over_thresholds=sum(accepted),
                         prefix_compatible_words_over_thresholds=sum(fixed_accepted),
                         additive_weights=weights))
    return dict(alphabet=q, length=n, rows=rows)

def focused(w, v):
    assert len(w) == len(v) and canonical(w) == w
    rev = canonical(w[::-1])
    assert w < v < rev
    t = next(j+1 for j,(x,y) in enumerate(zip(w,v)) if x!=y)
    d = period(w)
    assert not listed_filters(w,v)
    assert listed_filters(w,v,True)
    return dict(word=w, threshold=v, reversed_representative=rev,
                n=len(w), d=d, t=t, threshold_bracelet=(canonical(v)==v and v<=canonical(v[::-1])))

def main():
    started = time.monotonic()
    result = dict(status='RUNNING', method=__doc__)
    result['general_border'] = []
    for q,n in [(1,24),(2,18),(3,11),(4,8)]:
        row = general_border_checks(q,n)
        result['general_border'].append(row)
        print('General border PASS',q,n,flush=True)
        (OUT/'independent_audit.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    result['all_thresholds'] = []
    for q,n in [(2,9),(2,10),(3,8),(3,9),(4,6)]:
        row=all_thresholds(q,n)
        result['all_thresholds'].append(row)
        print('Full threshold PASS',q,n,flush=True)
        (OUT/'independent_audit.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    result['focused'] = [focused(tuple('abc'*3),tuple('abcbccccc')),
                         focused(tuple('aababb'*3),tuple('aababb'+'b'*12)),
                         focused(tuple('abc'*4),tuple('abcabc'+'b'+'c'*5))]
    # Empty words, one-letter words and empty alphabets have no enclosure.
    assert not (() < ())
    result['vacuous_cases'] = 'n=0: unique empty word cannot lie strictly below threshold; q=0,n>0: no words; q=1 or n=1: all words reversal-fixed and E,B,B* empty.'
    result['status']='PASS'
    result['elapsed_seconds']=round(time.monotonic()-started,3)
    result['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (OUT/'independent_audit.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ['general_border','all_thresholds']},indent=2))

if __name__=='__main__':main()
