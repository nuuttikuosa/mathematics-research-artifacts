"""Rebuild active lines, reread every incidence, then solve parity components."""
from collections import defaultdict
from itertools import permutations, product
from random import Random


def network(pi, u):
    """Construct stage-by-stage trajectories from a bijection on words."""
    g = len(next(iter(pi)))
    if g == 1:
        return {x: [x, y] for x, y in pi.items()}
    left = defaultdict(list)
    for x in pi:
        left[x[1:]].append(x)
    result = {}
    for tag in range(u):
        matching = {}

        def place(source, visited):
            for x in left[source]:
                dest = pi[x][1:]
                if dest in visited:
                    continue
                visited.add(dest)
                if dest not in matching or place(matching[dest][1:], visited):
                    matching[dest] = x
                    return True
            return False

        assert all(place(a, set()) for a in left)
        sub = network({x[1:]: y for y, x in matching.items()}, u)
        for x in matching.values():
            left[x[1:]].remove(x)
            result[x] = [x] + [(tag,) + p for p in sub[x[1:]]] + [pi[x]]
    for i in range(2*g):
        assert {path[i] for path in result.values()} == pi.keys()
    return result


class Collision(Exception):
    pass


class Layout:
    # Auxiliary values are names of distinct proper subsets. Data use
    # literal sets of leaf names with a spare leaf per bundle.
    def __init__(self, g, h, branches, bad_lane=False):
        self.g, self.h, self.branches, self.bad_lane = g, h, branches, bad_lane
        self.r = (g+h-1)//h
        self.roots = [i for i in range(self.r) for _ in range(branches)]
        self.f = len(self.roots)
        self.roots.extend(range(self.r, self.r+7))
        self.lane, self.t1, self.t2, self.H = range(self.f+3, self.f+7)
        self.lines, self.tests = set(), []

    def pack(self, word):
        bundles = [set() for _ in range(self.f)]
        for i, d in enumerate(word):
            if d is not None:
                bundles[(i//self.h)*self.branches + d % self.branches].add((i, d))
        return tuple(map(frozenset, bundles))

    def key(self, point, i):
        return i, point[:i]+point[i+1:]

    def put(self, point, directions):
        self.lines.update(self.key(point, d) for d in directions)
        self.tests.append((point, tuple(directions)))

    def check(self):
        # Reread ALL active lines geometrically, without consulting the path.
        constraints = set()
        for point, directions in self.tests:
            roots = {self.roots[d] for d in directions}
            actual = {self.key(point, d) for d, r in enumerate(self.roots)
                      if r in roots and self.key(point, d) in self.lines}
            expected = {self.key(point, d) for d in directions}
            if len(roots) != len(directions) or actual != expected:
                raise Collision("extra line in a selected tree")
            constraints.add(frozenset(actual))
        return constraints

    def route(self, paths, plane):
        seq = list(range(self.g)) + list(reversed(range(self.g-1)))
        last = 4*len(seq)-1
        flags = tuple(int(plane == d) for d in range(3))

        def visit(word, lane, t, t2=None):
            return self.pack(word) + flags + (lane, t, t if t2 is None else t2, 0)

        for x, trail in paths.items():
            self.put(visit(x, 0, 0), (self.H, self.f+plane))
            for stage, i in enumerate(seq):
                a, b = trail[stage:stage+2]
                assert a[:i]+a[i+1:] == b[:i]+b[i+1:]
                start = (i//self.h)*self.h
                lane = (a[i],) if self.bad_lane else a[start:start+self.h]
                blank = a[:i]+(None,)+a[i+1:]
                states = [(a, 0), (a, lane), (blank, lane), (b, lane), (b, 0)]
                for j, ((w, ln), (z, lk)) in enumerate(zip(states, states[1:])):
                    t = 4*stage+j
                    tnext = 0 if t == last else t+1
                    path = (visit(w, ln, t), visit(z, lk, t),
                            visit(z, lk, t, tnext), visit(z, lk, tnext))
                    for v, endpoint in zip(path, path[1:]):
                        d, = [idx for idx in range(len(v)) if v[idx] != endpoint[idx]]
                        self.put(v, (self.H, d))
                        self.put(endpoint, (self.H, d))


def components(lines, constraints):
    adj = defaultdict(set)
    for test in constraints:
        if len(test) == 2:
            a, b = test
            adj[a].add(b)
            adj[b].add(a)
    parity, number = {}, 0
    for line in lines:
        if line in parity:
            continue
        stack = [(line, 0)]
        while stack:
            p, value = stack.pop()
            if p in parity:
                if parity[p] != (number, value):
                    raise Collision("inconsistent parity")
                continue
            parity[p] = (number, value)
            stack.extend((v, 1-value) for v in adj[p])
        number += 1
    return number, parity


def all_small():
    total = 0
    words = list(product(range(2), repeat=2))
    for perm in permutations(words):
        pi = dict(zip(words, perm))
        for h, branches in product((1, 2), (1, 2)):
            layout = Layout(2, h, branches)
            layout.route(network(pi, 2), 0)
            number, parity = components(layout.lines, layout.check())
            expected = {}
            for word in words:
                if word not in expected:
                    y = word
                    while y not in expected:
                        expected[y] = word
                        y = pi[y]
            assert number == len(set(expected.values()))
            labels = {w: parity[layout.key(layout.pack(w)+(0,)*7, layout.f)] for w in words}
            assert all((labels[x] == labels[y]) == (expected[x] == expected[y])
                       for x in words for y in words)
            total += 1
    print("full two-bit permutations, layouts", total)
    layout = Layout(2, 2, 1, bad_lane=True)
    layout.route(network({x: x for x in words}, 2), 0)
    n, _ = components(layout.lines, layout.check())
    assert n < 4
    print("negative control: identity with digit-only lanes merges 4 signals into", n)


def formula(n, clauses, u, g, h, branches):
    words = list(product(range(u), repeat=g))
    layout = Layout(g, h, branches)
    jobs = [dict(enumerate((c + c + c)[:3])) for c in clauses]
    jobs += [{a: i, b: -i} for i in range(1, n+1) for a, b in permutations(range(3), 2)]
    assert len(jobs) <= len(words)
    for x, job in zip(words, jobs):
        layout.put(layout.pack(x) + (0,)*7, [layout.f+a for a in job])
    for plane in range(3):
        tasks = defaultdict(list)
        pi = {x: x for x in words}
        for x, job in zip(words, jobs):
            if plane in job:
                tasks[job[plane]].append(x)
        for group in tasks.values():
            for a, b in zip(group, group[1:]+group[:1]):
                pi[a] = b
        routes = network(pi, u)
        layout.route({x: routes[x] for group in tasks.values() for x in group}, plane)
    cons = layout.check()
    number, parity = components(layout.lines, cons)
    assert number == n
    indicators = {}
    for w, job in zip(words, jobs):
        for plane, literal in job.items():
            i, sign = parity[layout.key(layout.pack(w)+(0,)*7, layout.f+plane)]
            tag = (i, sign ^ int(literal < 0))
            assert indicators.setdefault(abs(literal), tag) == tag
    assert len({i for i, sign in indicators.values()}) == n
    triples = [c for c in cons if len(c) == 3]
    assert len(triples) == len(clauses)
    for assignment in product((0, 1), repeat=n):
        bits = {i: sign ^ assignment[x-1] for x, (i, sign) in indicators.items()}
        encoded = all(any(bits[parity[l][0]] ^ parity[l][1] for l in t) for t in triples)
        direct = all(any(assignment[abs(x)-1] ^ int(x < 0) for x in c) for c in clauses)
        assert direct == encoded
    return len(layout.lines), len(layout.tests)


if __name__ == "__main__":
    all_small()
    rng = Random(52347)
    total = [[1, [(1,), (-1,)], 8, 1], [1, [], 6, 1], [2, [], 2, 4],
             [2, [(1, 1, 1), (-1, 1)], 2, 4], [3, [(2,), (-2, -2)], 3, 3]]
    for _ in range(12):
        n = rng.randint(1, 4)
        clauses = [tuple(rng.choice((-1, 1))*rng.randint(1, n)
                         for _ in range(rng.randint(1, 3))) for _ in range(rng.randint(0, 8))]
        total.append([n, clauses, 2, 5])
    run = [formula(*instance, h, b) for instance in total for h, b in product((1, 2, 3), (1, 2))]
    print("formula layouts", len(run), "active lines", sum(a for a, t in run),
          "test incidences", sum(t for a, t in run))
