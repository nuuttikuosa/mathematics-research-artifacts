"""Minimum joint support of j independent rational moment cancellations.
Enumerate subsets of the m-cube, m<=4, without using the support formula
in the search. Check only at the end. Python 3, no dependencies.
"""
import json
from itertools import combinations
from math import gcd


def rank(cols):
    pivots = {}
    for col in cols:
        vec = list(col)
        for i in range(len(vec)):
            a = vec[i]
            if not a:
                continue
            if i not in pivots:
                pivots[i] = vec
                break
            u = pivots[i]
            b = u[i]
            vec = [b*x - a*y for x,y in zip(vec,u)]
            g = gcd(*vec)
            if g > 1:
                vec = [x//g for x in vec]
    return len(pivots)


def search(m,s):
    vertices = range(1<<m)
    moments = [v for v in vertices if v.bit_count() < s]
    matrix = [[int(v & u == u) for u in moments] for v in vertices]
    minimum = []
    subsets = 0
    for n in range(1,len(vertices)+1):
        for chosen in combinations(matrix,n):
            subsets += 1
            r = n - rank(chosen)
            if r > len(minimum):
                minimum.extend([n]*(r-len(minimum)))
    assert subsets == (1<<(1<<m))-1
    expect = [1+x for x in vertices if x.bit_count() >= s]
    assert minimum == expect, (m,s,minimum,expect)
    for j in range(1,min(len(minimum),s+1)+1):
        assert minimum[j-1] == (1<<(s+1)) - (1<<(s+1-j))
    return dict(m=m,s=s,subsets=subsets,minimum=minimum)


if __name__ == "__main__":
    print(json.dumps([search(m,s) for m in range(1,5) for s in range(1,m+1)], indent=2))
