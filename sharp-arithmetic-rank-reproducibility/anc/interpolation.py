"""Exact finite checks of coefficient extraction. Run without -O from anc/.
The small-test harness shares projection and factor construction with check_count.
It materializes the factors, but computes one integer grid point at a time.
"""
from collections import Counter
from itertools import product
from math import factorial, comb, prod
import json
from check_count import solve, expand, hist, direct, partitions

stats = Counter()

def numerator(n, i, b):
    # Coefficient in product (v-j), j != i
    a = [1] + [0]*b
    for j in range(n+1):
        if j != i:
            a = [-j*a[t]+(a[t-1] if t else 0) for t in range(b+1)]
    return (-1)**(n-i)*comb(n,i)*a[b]

def coefficient(coords,target,selected):
    n = target[0]
    J = [j for j in selected if j]
    weights = [[numerator(n,i,target[j]) for i in range(n+1)] for j in J]
    ans = 0
    stats["coefficient_calls"] += 1
    stats["dimension_"+str(len(J))] += 1
    for z in product(range(n+1),repeat=len(J)):
        stats["grid_points"] += 1
        val = [1] + [0]*n
        for choices in coords:
            new = [0]*(n+1)
            for x in choices:
                u = x[0]
                assert all(0 <= x[j] <= u for j in J)
                w = prod(i**x[j] for i,j in zip(z,J))
                for t in range(n+1-u):
                    new[t+u] += val[t]*w
            val = new
        ans += val[n]*prod(row[i] for row,i in zip(weights,z))
    q, rem = divmod(ans,factorial(n)**len(J))
    assert not rem and q >= 0
    return q

def run():
    for A in [(2,),(2,3),(3,4),(2,4,9),(6,10,15)]:
        at = expand(Counter(A))
        for n in range(1,10):
            truth = Counter(tuple(sorted(hist(direct(at,expand(Counter(X)))).items()))
                            for X in partitions(n))
            for B,q in truth.items():
                bt = expand(dict(B))
                for c in [0,1,2,3]:
                    value = solve(at,bt,c,Counter(),coefficient)
                    assert value == q, (A,B,c,q,value)
                    stats["oracle_comparisons"] += 1
    for a,x,c,answer in [([2],{1:2,3:2,5:2},2,8),
                         ([2,45],{1:2,3:2,5:2,18:1},2,2),
                         ([2,3],{2:3,3:2,5:4},3,2),
                         ([2],{1:1,3:1,5:1,15:1},0,1)]:
        at = expand(Counter(a))
        bt = direct(at,expand(x))
        assert solve(at,bt,c,Counter(),coefficient) == answer
        stats["worked_examples"] += 1
    print(json.dumps(stats,indent=2,sort_keys=True))

if __name__ == "__main__":
    run()
