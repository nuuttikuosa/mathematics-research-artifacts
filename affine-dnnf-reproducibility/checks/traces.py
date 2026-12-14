"""Section 3.2. Compare the minimum-trace dynamic program with explicit trees.

Gates are tuples. A literal specifies a coordinate and its required value.
The symbol None denotes an empty tree. A trace through true can therefore
be a single empty tree, whereas false has no trace. Integer masks name
coordinate sets. The examples include dead OR choices and virtual gaps.
"""

from collections import Counter
from functools import cache, reduce
from itertools import product
from math import inf
from operator import or_


def require(condition, message):
    if not condition:
        raise AssertionError(message)


@cache
def scope(gate):
    kind, *args = gate
    if kind == "lit":
        return 1 << args[0]
    masks = [scope(g) for g in args]
    if kind == "and":
        require(not masks[0] & masks[1], "overlapping scopes")
    return reduce(or_, masks, 0)


def join(left, right):
    if left is None or right is None:
        return right if left is None else left
    return left, right


def check(columns, gate):
    full = (1 << len(columns)) - 1
    active = sum(1 << i for i, c in enumerate(columns) if c)
    require(scope(gate) & ~full == 0, "unknown input bit")
    syndrome = [0]
    for c in columns:
        syndrome += [y ^ c for y in syndrome]
    # The number of live pairs is independent of the attainable right side.
    rhs = syndrome[full // 3]
    target = [x for x in range(full + 1) if syndrome[x] == rhs]

    @cache
    def image(mask):
        return len({syndrome[x & mask] for x in range(full + 1)})

    def cost(left, right):
        if not (left & active and right & active):
            return 0
        outside = full ^ (left | right)
        return image(left) * image(right) * image(outside) // image(full)

    @cache
    def gap(mask):
        # Left-associate first within equal nonzero columns, then across groups.
        tree, total, used = None, 0, 0
        for c in sorted(set(columns) - {0}):
            group, group_mask = None, 0
            for i, v in enumerate(columns):
                bit = 1 << i
                if v == c and mask & bit:
                    total += cost(group_mask, bit)
                    group, group_mask = join(group, bit), group_mask | bit
            total += cost(used, group_mask)
            tree, used = join(tree, group), used | group_mask
        require(used == mask & active, "pruned gap")
        require(total <= 4 * used.bit_count() + 2 * image(mask)**2, "gap bound")
        return tree, total

    def wire(parent, child):
        missing = parent ^ scope(child)
        return dp(child) + gap(missing)[1] + cost(scope(child), missing)

    @cache
    def dp(node):
        kind, *args = node
        if kind == "or":
            return min(wire(scope(node), child) for child in args)
        if kind == "and":
            a, b = args
            return dp(a) + dp(b) + cost(scope(a), scope(b))
        return inf if kind == "false" else 0

    # Independent route: unfold only proofs accepting a given assignment.
    # Preserve the syntactic scope even if one of the alternatives is dead.
    def proofs(node, x):
        kind, *args = node
        if kind == "lit":
            i, sign = args
            if (x >> i) & 1 == sign:
                yield (1 << i) if columns[i] else None
        elif kind == "true":
            yield None
        elif kind == "and":
            for a, b in product(*(proofs(child, x) for child in args)):
                yield join(a, b)
        elif kind == "or":
            for child in args:
                missing = scope(node) ^ scope(child)
                for t in proofs(child, x):
                    yield join(t, gap(missing)[0])

    @cache
    def price(tree):
        if tree is None or isinstance(tree, int):
            return tree or 0, 0
        left, a = price(tree[0])
        right, b = price(tree[1])
        require(not left & right, "repeated coordinate")
        pairs = {(syndrome[x & left], syndrome[x & right]) for x in target}
        return left | right, a + b + len(pairs)

    costs = Counter()
    virtual = gap(full ^ scope(gate))[0]
    for x in range(full + 1):
        for tree in proofs(gate, x):
            used, value = price(join(tree, virtual))
            require(used == active, "incomplete tree")
            costs[value] += 1
    require(wire(full, gate) == min(costs, default=inf), "trace optimum")
    return sum(costs.values()), len(costs)


def main():
    a, b, c, d = (("lit", i, i % 2) for i in range(4))
    shared = ("or", a, ("lit", 0, 1))
    dead = ("and", ("false",), ("and", c, d))
    left = ("and", shared, ("or", b, c))
    right = ("and", ("and", shared, d), b)
    examples = (dead, ("true",), ("or", ("true",), dead),
                ("or", a, dead), left, ("or", left, right, dead),
                ("or", ("and", ("and", a, b), ("and", c, d)),
                 ("and", ("and", a, c), ("and", b, d))))
    cases = traces = varying = empty = 0
    for cols in product(range(4), repeat=4):
        for gate in examples:
            n, prices = check(cols, gate)
            cases += 1
            traces += n
            varying += prices > 1
            empty += prices == 0
    require(empty == 256 and varying > 0, "missing controls")
    print(f"Trace minima: {cases} cases, {traces} accepting (word, proof) pairs")
    print(f"Distinct costs within a case: {varying} cases, unsatisfiable roots: {empty}")


if __name__ == "__main__":
    main()
