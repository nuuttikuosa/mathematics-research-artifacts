"""Finite checks for the tree cost, synthesis, exact product count and Appendix A.

Run with Python 3.10+ and no arguments. Integer masks encode sets of coordinates
and also truth tables (bit x means that the full assignment x is accepted).
These checks use exhaustive enumeration, not the polynomial-time algorithms.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def systems(n):
    """One full-row-rank system for every nonempty affine set in n bits."""
    for rank in range(n + 1):
        for pivots in combinations(range(n), rank):
            # Enumerate reduced row echelon matrices, stored as columns.
            entries = [(i, j) for i, p in enumerate(pivots)
                       for j in range(p + 1, n) if j not in pivots]
            for bits in product(range(2), repeat=len(entries)):
                columns = [0] * n
                for i, p in enumerate(pivots):
                    columns[p] = 1 << i
                for (i, j), bit in zip(entries, bits):
                    columns[j] |= bit << i
                for rhs in range(1 << rank):
                    yield columns, rhs


def binary_rank(columns):
    pivots = {}
    for v in columns:
        while v:
            p = v.bit_length()
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return len(pivots)


@cache
def trees(mask):
    """Postorder sequences of splits. Pin the lowest bit to the left child."""
    if mask.bit_count() <= 1:
        return ((),)
    result = []
    left = (mask - 1) & mask
    while left:
        if left & (mask & -mask):
            right = mask ^ left
            for a, b in product(trees(left), trees(right)):
                result.append(a + b + ((left, right),))
        left = (left - 1) & mask
    return tuple(result)


def small_product_minimum(active, solutions):
    """Count products directly without using ranks or the tree cost.

    With three essential bits each word must use a final product splitting
    off one bit, and a product for its remaining two bits. No one-bit flip
    preserves membership. Thus the singleton at the final product is fixed,
    and the two-bit product fixes both bits. For a chosen split per word,
    all final products with the same singleton literal can be merged by
    OR-ing their two-bit children. Identical two-bit products can be shared.
    Enumerate all choices, allowing different trees for different words.
    """
    bits = [1 << i for i in range(active.bit_length()) if active >> i & 1]
    words = sorted({x & active for x in solutions})
    if len(bits) <= 1:
        return 0
    if len(bits) == 2:
        return len(words)
    require(len(bits) == 3, "direct enumeration requires at most three active bits")
    best = 2 * len(words)
    for choices in product(bits, repeat=len(words)):
        roots = {(i, x & i) for x, i in zip(words, choices)}
        pairs = {(i, x & ~i) for x, i in zip(words, choices)}
        best = min(best, len(roots) + len(pairs))
    return best


def check(columns, rhs):
    n = len(columns)
    masks = range(1 << n)
    full = (1 << n) - 1
    active = sum(1 << i for i, c in enumerate(columns) if c)
    leaves = [1 << i for i, c in enumerate(columns) if c]
    # Compute Hx for every x, including assignments to free coordinates.
    syndrome = [0]
    for c in columns:
        syndrome += [s ^ c for s in syndrome]
    solutions = [x for x in masks if syndrome[x] == rhs]
    target = sum(1 << x for x in solutions)
    rank = [binary_rank(c for i, c in enumerate(columns) if d >> i & 1)
            for d in masks]
    require(len(solutions) == 1 << (n - rank[full]), "nullity")
    images = [{syndrome[x & d] for x in masks} for d in masks]
    z = [1 << (rank[d] + rank[full ^ d] - rank[full]) for d in masks]
    for d in masks:
        require(len(images[d]) == 1 << rank[d], "image size")
        require(len({syndrome[x & d] for x in solutions}) == z[d], "live states")

    # Each live leaf sign is one literal. A state stores its truth table.
    literals = {}
    for bit in leaves:
        literals[bit] = {
            s: sum(1 << x for x in masks if syndrome[x & bit] == s)
            for s in images[bit] if (rhs ^ s) in images[full ^ bit]
        }
    if not leaves:
        literals[0] = {0: (1 << len(masks)) - 1}  # Constant true.
    initial = sum(map(len, literals.values()))
    best_cost, best_width_factor = None, None
    for tree in trees(active):
        states = literals.copy()
        ands = binary_ors = wires = 0
        gates = initial
        predicted = [0, 0, initial, 0]
        width_factor = 1  # Track 2^w instead of w.
        for left, right in tree:
            parent = left | right
            outside = full ^ parent
            h = 1 << (rank[left] + rank[right] + rank[outside] - rank[full])
            width_factor = max(width_factor, z[left], z[right])
            require(max(z[left], z[right]) <= h <= z[left] * z[right], "local cuts")
            delta = int(h > z[parent])
            predicted[0] += h
            predicted[1] += h - z[parent]
            predicted[2] += h + delta * z[parent]
            predicted[3] += (2 + delta) * h

            # Build the ANDs from live child states and exterior feasibility.
            groups = defaultdict(list)
            for s, a in states[left].items():
                for t, b in states[right].items():
                    if (rhs ^ s ^ t) in images[outside]:
                        groups[s ^ t].append(a & b)
                        ands += 1
                        gates += 1
                        wires += 2
            pairs = Counter((syndrome[x & left], syndrome[x & right]) for x in solutions)
            require(len(pairs) == h and set(pairs.values()) == {len(solutions) // h},
                    "child-pair fibres")
            require(len(groups) == z[parent], "parent state count")
            states[parent] = {}
            for label, inputs in groups.items():
                require(len(inputs) * z[parent] == h, "parent fan-in")
                output = 0
                for table in inputs:
                    require(table and not (table & output), "nonempty deterministic OR")
                    output |= table
                states[parent][label] = output
                if len(inputs) > 1:
                    gates += 1
                    binary_ors += len(inputs) - 1
                    wires += len(inputs)
        require(states[active] == {rhs: target}, "root truth table")
        require([ands, binary_ors, gates, wires] == predicted, "P, B, G, E")
        require(gates + wires <= 1 + 2 * len(leaves) + 5 * ands, "size bound")
        if n >= 2 and columns == [1] * n:
            require(ands == 4 * (n - 2) + 2, "single parity check")
        best_cost = ands if best_cost is None else min(best_cost, ands)
        if best_width_factor is None or width_factor < best_width_factor:
            best_width_factor = width_factor

    if len(leaves) <= 1:
        require((best_cost, best_width_factor) == (0, 1), "constant or literal")
    else:
        require(best_width_factor <= best_cost <= (len(leaves) - 1) * best_width_factor**2,
                "branchwidth sandwich")
    if len(leaves) <= 3:
        require(best_cost == small_product_minimum(active, solutions), "direct AND minimum")
    return target, len(trees(active))


def main():
    total = trials = small = 0
    for n, expected in enumerate((1, 3, 11, 51, 307)):
        seen = set()
        for columns, rhs in systems(n):
            target, count = check(columns, rhs)
            require(target not in seen, "duplicate affine target")
            seen.add(target)
            total += 1
            trials += count
            small += sum(c != 0 for c in columns) <= 3
        require(len(seen) == expected, "distinct affine targets")
    print(f"Affine sets, 0 to 4 bits: {total} targets, {trials} tree evaluations")
    print(f"Direct minimum AND count, at most 3 essential bits: {small} targets")
    extra = 0
    for n, count in ((5, 105), (6, 945)):
        for rhs in (0, 1):
            _, observed = check([1] * n, rhs)
            require(observed == count, "number of labelled trees")
            extra += observed
    print(f"Parity, 5 and 6 bits, both right-hand sides: {extra} tree evaluations")
    print("PASS: live states, pair fibres, synthesis, P/B/G/E, width and boundary cases")


if __name__ == "__main__":
    main()
