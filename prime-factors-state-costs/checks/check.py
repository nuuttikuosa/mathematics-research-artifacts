"""Independent small tests of both block-CNF encodings. Run python check.py."""
from collections import Counter, defaultdict
from itertools import product as combine
from math import gcd, prod
import random

from compile_blocks import compile_product, mass, inside, split_basis

assert __debug__, "run without -O"


def partitions(n, lo=1):
    if n == 0:
        yield ()
    for i in range(lo, n+1):
        for rest in partitions(n-i, i):
            yield (i, *rest)


def key(d):
    return tuple(sorted(d.items()))


def image(A, x):
    # Independent cycle rule, one pair of cycles at a time.
    h = Counter()
    for a in A:
        for i in x:
            g = gcd(i, a)
            h[(i//g)*a] += g
    return key(h)


def dpll_models(cnf):
    """Split and unit propagate on clauses only, no circuit semantics."""
    n = cnf.n
    occ = [set() for _ in range(2*n+1)]
    for i, c in enumerate(cnf.clauses):
        for s in c:
            occ[s].add(i)
    order = [x for variables in reversed(cnf.fields.values()) for x in variables]
    known = set(order)
    order += [i for i in range(1, n+1) if i not in known]

    def rec(assignment, pending):
        while pending:
            x = pending.pop()
            if x in assignment:
                continue
            if -x in assignment:
                return
            assignment.add(x)
            for i in occ[-x]:
                c = cnf.clauses[i]
                if any(u in assignment for u in c):
                    continue
                choices = [u for u in c if -u not in assignment]
                if not choices:
                    return
                if len(choices) == 1:
                    pending.append(choices[0])
        v = next((v for v in order if v not in assignment and -v not in assignment), None)
        if v is None:
            yield assignment
        else:
            for t in (v, -v):
                yield from rec(assignment.copy(), [t])

    for model in rec(set(), [c[0] for c in cnf.clauses if len(c) == 1]):
        assert len(model) == n
        assert all(any(k in model for k in c) for c in cnf.clauses)
        values = {t: sum(1 << j for j, v in enumerate(wires) if v in model)
                  for t, wires in cnf.fields.items()}
        assert cnf.models(values)
        expected = cnf.models(values, check=False)
        assert all(expected[abs(s)] == (s > 0) for s in model)
        yield values


def solve(A, B, mode, stats, anchor):
    cnfs = compile_product(dict(Counter(A)), dict(B), mode=mode, anchor=anchor)
    if cnfs is None:
        stats['reject'] += 1
        return set()
    solutions = []
    stats['compiled'] += 1
    stats['blocks'] += len(cnfs)
    stats['nontrivial_blocks'] += sum(bool(f.fields) for f in cnfs)
    for f in cnfs:
        assert all(1 <= len(c) <= 3 for c in f.clauses)
        stats['clauses'] += len(f.clauses)
        data = [key(f.decode(values)) for values in dpll_models(f)]
        assert len(data) == len(set(data)), 'duplicate model extension'
        solutions.append(data)
        stats['models'] += len(data)
    if sum(len(x) > 1 for x in solutions) >= 2:
        stats['two_independent_choices'] += 1
    out = set()
    for v in combine(*solutions):
        all_terms = tuple(sorted(d for group in v for d in group))
        assert len(dict(all_terms)) == len(all_terms)
        out.add(all_terms)
    assert len(out) == prod(map(len, solutions))
    if not out:
        stats['compiled_unsat'] += 1
    return out


def exhaustive():
    stats = {mode: Counter() for mode in ('ordinary', 'free')}
    examples = 0
    no = 0
    largest = 0
    rng = random.Random(261214)
    def test(A, target, classes, anchor=None):
        nonlocal examples, no, largest
        examples += 1
        no += not classes
        largest = max(largest, len(classes))
        for mode, cnt in stats.items():
            got = solve(A, target, mode, cnt, anchor)
            assert got == classes, (mode, A, target, got, classes)

    # All pairs of nonempty unlabelled permutations in the indicated mass boxes.
    for j in range(1, 6):
        for A in partitions(j):
            cache = {}
            for n in range(1, 14):
                b, r = divmod(n, j)
                if not r:
                    cache[b] = defaultdict(set)
                    for x in partitions(b):
                        cache[b][image(A, x)].add(key(Counter(x)))
                for t in partitions(n):
                    B = key(Counter(t))
                    test(A, B, set() if r else cache[b].get(B, set()))

    for A in [(2,), (3,), (2, 2), (2, 3), (2, 4), (6,), (4, 6), (6, 10),
              (6, 10, 15), (9, 15), (12, 20, 45), (30,), (30, 42, 70),
              (18, 30, 70, 105), (60, 84), (4, 9), (8, 24), (1, 4, 20)]:
        for n in [5, 8, 10, 12, 15]:
            fibres = defaultdict(set)
            for x in partitions(n):
                fibres[image(A, x)].add(key(Counter(x)))
            for i, (B, classes) in enumerate(sorted(fibres.items())):
                test(A, B, classes, A[i % len(A)])
            # Same-mass damaged targets, including projections with bad signs.
            for i in range(8):
                B = rng.choice(list(fibres))
                j, count = rng.choice(B)
                if count >= 2 and rng.choice([True, False]):
                    C = Counter(dict(B))
                    C[j] -= 2
                    C[2*j] += 1
                elif j >= 2:
                    C = Counter(dict(B))
                    p = rng.randrange(1, j)
                    C[j] -= 1
                    C[p] += 1
                    C[j-p] += 1
                else:
                    continue
                B = key(+C)
                assert mass(dict(B)) == n*sum(A)
                test(A, B, fibres.get(B, set()))
    print('target_tests', examples, 'empty_fibres', no, 'max_count', largest)
    for mode, cnt in stats.items():
        print(mode, dict(sorted(cnt.items())))
        assert cnt['compiled_unsat'] and cnt['two_independent_choices']


def extra():
    A = {6: 1, 10: 1}
    U, _ = split_basis(A, 8)
    assert U == {2}
    assert [inside(a, U) for a in A] == [2, 2]
    print('restricted_anchor', sorted(A), 'U', sorted(U))

    for a in (2, 6, 30):
        rs = [r for r in range(1, 30) if gcd(r, a) == 1]
        A, B = {a: 1}, {a*r: a for r in rs}
        for mode in ['free', 'ordinary']:
            fs = compile_product(A, B, mode)
            assert fs and len(fs) == len(rs)
            if a <= 6:
                answers = [sum(1 for _ in dpll_models(f)) for f in fs]
                assert len(set(answers)) == 1 and answers[0] >= 2
                print('split', mode, 'anchor', a, 'blocks', len(fs),
                      'per_block', answers[0], 'product', prod(answers))
            else:
                print('sizing_only', mode, 'anchor', a, 'blocks', len(fs),
                      'max_cnf_variables', max(f.n for f in fs))
    for mode in ['ordinary', 'free']:
        fs = compile_product({2: 1}, {2: 2, 6: 2}, mode)
        assert len(fs) == 2 and prod(sum(1 for _ in dpll_models(f)) for f in fs) == 4
    print('two_block_example N=18 count=4')


if __name__ == '__main__':
    exhaustive()
    extra()
    print('PASS')
