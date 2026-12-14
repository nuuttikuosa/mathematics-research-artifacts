"""Exhaust 'One split' and 'Selected trees' on small explicit DNNFs.

The six binary columns below have rank three. Columns 0 and 5 coincide.
For each choice of their representative, try every nonempty subset of
AND gates of a common projected split and every selection of one proof
per true positive. Use exact fractions throughout. This tests examples,
not the general lower bound or the extraction algorithm.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product


H = (1, 2, 4, 7, 3, 1)
UNIVERSE = range(1 << len(H))
FULL = len(UNIVERSE) - 1


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def syndrome(word):
    result = 0
    for i, column in enumerate(H):
        if word >> i & 1:
            result ^= column
    return result


TARGET = {w for w in UNIVERSE if syndrome(w) == 0}
M = len(TARGET)


@lru_cache(None)
def image_size(mask):
    return len({syndrome(w & mask) for w in UNIVERSE})


def price(split, reps):
    left, right = split
    exterior = reps ^ left ^ right
    return Fraction(image_size(left) * image_size(right) * image_size(exterior),
                    image_size(FULL))


def weight(count, errors):
    # w_f(count / M), where f = errors / M.
    return Fraction(count ** 3, M * (count + errors) ** 2) if count else Fraction()


def circuit(approximate):
    # Structural equality identifies a single shared gate in the DAG.
    def branch(word, shape):
        if isinstance(shape, int):
            return ("lit", shape, (word >> shape) & 1)
        return ("and", *(branch(word, side) for side in shape))

    basic = (((0, 5), (1, 2)), (3, 4))
    other = ((0, 5), ((1, 2), (3, 4)))
    words = sorted(TARGET)
    if approximate:
        words.pop()  # One false negative.
    choices = [branch(w, basic) for w in words]
    choices.extend(branch(w, other) for w in words[:4])
    if approximate:
        # Both incomplete proofs accept the same false word 1. They drop
        # different copies of the repeated column, one per true word.
        choices.extend([branch(0, ((5, (1, 2)), (3, 4))),
                        branch(33, ((0, (1, 2)), (3, 4)))])
    return ("or", *choices)


def evaluate(root):
    """Enumerate (tested mask, visited AND gates) for each accepting trace."""
    scopes = {}
    models = {}
    for branch in root[1:]:
        require(branch[0] == "and", "unexpected root child")

    def visit(gate):
        if gate in models:
            return models[gate]
        kind, *args = gate
        traces = defaultdict(list)
        if kind == "lit":
            i, value = args
            scopes[gate] = 1 << i
            for w in UNIVERSE:
                if (w >> i) & 1 == value:
                    traces[w].append((1 << i, frozenset()))
        elif kind == "or":
            scopes[gate] = 0
            for child in args:
                for w, proofs in visit(child).items():
                    traces[w].extend(proofs)
                scopes[gate] |= scopes[child]
        else:
            a, b = args
            left, right = visit(a), visit(b)
            require(scopes[a] & scopes[b] == 0, "nondecomposable AND")
            scopes[gate] = scopes[a] | scopes[b]
            for w in left.keys() & right.keys():
                for (i, p), (j, q) in product(left[w], right[w]):
                    traces[w].append((i | j, p | q | {gate}))
        models[gate] = traces
        return traces

    accepted = visit(root)
    return accepted, scopes


def verify(approximate, reps):
    accepted, scopes = evaluate(circuit(approximate))
    true = sorted(TARGET & accepted.keys())
    false = accepted.keys() - TARGET
    require(len(true) > len(false), "strong error is not below one")
    costs = {}
    by_split = defaultdict(set)
    projected = {}
    for gate in scopes:
        if gate[0] == "and":
            split = tuple(sorted(scopes[g] & reps for g in gate[1:]))
            if split[0]:
                by_split[split].add(gate)
                projected[gate] = split
                costs[split] = price(split, reps)
    budget = sum(g[0] == "and" for g in scopes)
    visits = defaultdict(set)
    for w, proofs in accepted.items():
        for _, gates in proofs:
            for gate in gates:
                visits[gate].add(w)
    require(any(len(ws) > 1 for ws in visits.values()), "example has no sharing")

    # Use distinct reached words even when gates share accepting contexts.
    # All reached true positives are the strongest test by monotonicity.
    subsets = 0
    for split, gates in by_split.items():
        for q in range(1, len(gates) + 1):
            for subset in combinations(gates, q):
                reached = set().union(*(visits[g] for g in subset))
                local = weight(len(reached & TARGET), len(reached & false))
                require(costs[split] * local <= q, "one-split bound")
                subsets += 1

    selections = discarded = 0
    largest_list = 0
    for proofs in product(*(accepted[w] for w in true)):
        trees = Counter()
        witnesses = defaultdict(set)
        flipped = set()
        for w, (tested, gates) in zip(true, proofs):
            missing = reps & ~tested
            if missing:
                discarded += 1
                while missing:
                    bit = missing & -missing
                    missing ^= bit
                    require(w ^ bit in false and w ^ bit not in flipped, "flip injection")
                    flipped.add(w ^ bit)
                continue
            tree = frozenset(projected[g] for g in gates if g in projected)
            require(len(tree) == reps.bit_count() - 1, "incomplete projection")
            trees[tree] += 1
            for gate in gates:
                if gate in projected:
                    witnesses[projected[gate]].add(gate)
        p = sum(trees.values())
        require(p >= len(true) - len(false), "retained mass")
        require(sum(map(len, witnesses.values())) <= budget, "duplicate gate charge")
        total = Fraction()
        for split, gates in witnesses.items():
            count = sum(n for tree, n in trees.items() if split in tree)
            charge = costs[split] * weight(count, len(false))
            require(charge <= len(gates), "selected local charge")
            total += charge
        weighted = sum(weight(n, len(false)) * sum(costs[v] for v in tree)
                       for tree, n in trees.items())
        require(weighted <= total <= budget, "selected-tree inequality")
        require(sum(weight(n, len(false)) for n in trees.values()) >=
                weight(p, len(trees) * len(false)), "aggregate weight")
        largest_list = max(largest_list, len(trees))
        selections += 1
    require(largest_list > 1 and bool(discarded) == approximate, "missing test case")
    kind = "approximate" if approximate else "exact"
    print(f"{kind} reps={reps:06b}: AND={budget} L={len(true)} F={len(false)} "
          f"subsets={subsets} selections={selections} max_K={largest_list}")


if __name__ == "__main__":
    for approx, drop in product((False, True), (0, 5)):
        verify(approx, FULL ^ (1 << drop))
