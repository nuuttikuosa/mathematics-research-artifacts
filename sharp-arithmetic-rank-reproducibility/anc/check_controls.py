"""Explicit four-row obstruction and histogram tests for the three-row cycle.

Use Python 3.10+ without -O. This file imports check_count from this folder.
"""
from collections import Counter
from itertools import combinations
from math import gcd, lcm, prod
import json

from check_count import direct, expand, hist, independent


def four():
    z = Counter([15, 30, 105, 210])
    x = z+Counter([2, 14, 3, 3, 5, 5])
    y = z+Counter([1, 1, 6, 10, 7, 7])
    def masses(v):
        return [sum(t*m for t,m in (v-z).items() if gcd(t,2) == d) for d in (1,2)]
    def proj(a, v):
        return hist(direct(expand({a:1}), expand(v)))
    assert masses(x) == masses(y) == [16, 16]
    assert proj(2,x) == proj(2,y) == {2:2, 6:2, 10:2, 14:2, 30:3, 210:3}
    assert proj(15,x) == {15:31, 30:16, 105:15, 210:16}
    assert proj(15,y) == {15:17, 30:23, 105:17, 210:15}
    a = expand({2:1,15:1})
    b = direct(a, expand(x))
    assert hist(b) != hist(direct(a, expand(y)))
    return {"N":len(a)+len(b),"low_masses":masses(x),"P15_X":proj(15,x),"P15_Y":proj(15,y)}


def cyclic(k):
    ps = [2,3,5,7,11,13,17,19,23,29,31,37][:k]
    M = prod(ps)
    anchors = [M//(ps[i]*ps[(i+1)%k]) for i in range(k)]
    n = M*(1+sum(ps))
    assert lcm(*anchors) == M
    target = Counter()
    projections = {}
    for a in anchors:
        p = Counter()
        for t in [1]+ps:
            p[lcm(a,t)] += M*gcd(a,t)
        assert len(p) == 3 and min(p.values()) >= M
        projections[a] = p
        target.update(p)
    assert sum(r*c for r,c in target.items()) == sum(anchors)*n
    assert all(M % r == 0 for r in target)
    even = ps[1::2]
    support = [prod(j) for size in range(len(even)+1) for j in combinations(even,size)]
    assert sum(support) <= M <= n
    assert all(t not in target and all(lcm(a,t) in target for a in anchors) for t in support)
    assert all(lcm(anchors[0],t) % ps[0] != 0 for t in support)
    assert any(r % ps[0] == 0 for r in projections[anchors[0]])
    cols = [1]+ps
    assert len(independent([[t*int(lcm(a,t)==r) for t in cols]
                            for a,p in projections.items() for r in p])) == k+1
    return {"k":k, "N":sum(anchors)*(1+n), "minimum_third_row":min(min(p.values()) for p in projections.values()),
            "rank":k+1, "failed_subset_size":2**(len(support)-1)}


if __name__ == "__main__":
    print(json.dumps({"four":four(), "cyclic":[cyclic(k) for k in (6,8,10,12)]},indent=2))
