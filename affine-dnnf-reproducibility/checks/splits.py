"""Finite checks for 'How many splits can one false positive use?'.

These are reduced examples, not draws from the asymptotic sparse sampler.
Take r=3, k=t=1, xi=0, P the parity row, W(1)=111 and G=I+cyclic shift.
Keep the raw, cross-group and (in II) fourth-block coordinates. Omit
detectors, local extensions, copies and padding. We check the incident
cuts of the chosen products directly, without assuming the global rank
or disjoint-support bounds. We do not test an asymptotic size separation.

Run with Python 3.10 or later. Each integer encodes a binary vector with
slot zero in the low bit. All vector additions are XOR.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product


R = 3
MASK = (1 << R) - 1
SLOTS = (1 << (2 * R)) - 1
T = 1
# Retained selector v -> original singleton J. Its shift is z = v XOR J.
# Two shifts reuse J=001. The layers v=000 and v=011 share false words.
LAYERS = {0b000: 0b001, 0b011: 0b010, 0b101: 0b001, 0b110: 0b100}
# Three blocks of Lambda, each with six rows on the four bits of B.
ROWS = ((1, 2, 4, 1, 2, 4), (8, 1, 2, 8, 1, 2), (4, 8, 1, 4, 8, 1))


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def g(x):
    return x ^ ((x << 1) & MASK) ^ (x >> (R - 1))


def mate(a):
    return ((a & MASK) << R) | (a >> R)


def transversal(j):
    return j | ((MASK ^ j) << R)


def raw(x, w):
    return x | ((g(x) ^ (MASK * w)) << R)


def fields(a, b, c):
    total = a ^ b ^ c
    v = total & MASK
    syndrome = (total >> R) ^ g(v)
    require(syndrome in (0, MASK), "group sum outside D")
    return v, syndrome // MASK


def fourth(block):
    return [sum(((row & block).bit_count() % 2) << i
                for i, row in enumerate(rows)) for rows in ROWS]


def encode(groups, block):
    """Pack three raw groups, three cross vectors, then optional extra bits."""
    vectors = list(groups)
    vectors.extend(groups[i] ^ mate(groups[j]) for i, j in combinations(range(3), 2))
    if block is not None:
        vectors.extend(a ^ y for a, y in zip(groups, fourth(block)))
        vectors.append(block)
    return sum(v << (2 * R * i) for i, v in enumerate(vectors))


def split(j, with_fourth):
    """Return bit masks for blocks 1, 2, 3 and the optional fourth block."""
    inside = transversal(j)
    masks = [SLOTS << (2 * R * i) for i in range(3)]
    for pos, (i, h) in enumerate(combinations(range(3), 2), start=3):
        masks[i] |= inside << (2 * R * pos)
        masks[h] |= (SLOTS ^ inside) << (2 * R * pos)
    if with_fourth:
        masks.append(((1 << (R + 1)) - 1) << (18 * R))
        for i in range(3):
            masks[i] |= inside << (2 * R * (6 + i))
            masks[3] |= (SLOTS ^ inside) << (2 * R * (6 + i))
    width = 18 * R + (R + 1) if with_fourth else 12 * R
    require(sum(masks) == (1 << width) - 1 and
            all(a & b == 0 for a, b in combinations(masks, 2)), "invalid partition")
    # The crossing vector for groups 1 and 2 identifies the original J.
    require((masks[0] >> (6 * R)) & MASK == j, "lost selector")
    return tuple(masks)


def candidates(y):
    """All x satisfying the transversal test when Ws=y and s=1."""
    return {x for x in range(1 << R) if not (x & (g(x) ^ y))}


def check(with_fourth):
    name = "II" if with_fourth else "I"
    blocks = range(1 << (R + 1)) if with_fourth else (None,)
    space = [raw(x, w) for x in range(1 << R) for w in (0, 1)]
    selectors = set(LAYERS.values())
    masks = {j: split(j, with_fourth) for j in selectors}
    cuts = {j: (m[0], m[1], sum(m[2:])) for j, m in masks.items()}
    require(len(set(cuts.values())) == len(selectors), "split collision")
    lifts = {}
    for j in selectors:
        choices = [raw(x, 1) for x in range(1 << R)
                   if not raw(x, 1) & ~transversal(j)]
        require(len(choices) == 1, "expected a unique lift")
        lifts[j] = choices[0]

    # Enumerate the target independently of the layer assignments.
    target = set()
    boxes = set()
    for triple in product(space, repeat=3):
        v, s = fields(*triple)
        if s or v.bit_count() % 2:
            continue
        h = lifts[LAYERS[v]]
        representatives = tuple(min(a, a ^ h) for a in triple)
        for block in blocks:
            target.add(encode(triple, block))
            boxes.add((v, representatives, block))
    size = 1 << (3 * R + 2 - 1)
    require(len(target) == size * len(blocks), "target size")
    require(len(boxes) * 2 ** (2 * T) == len(target), "box count")
    for cut in cuts.values():
        for side in cut:
            # At threshold zero all incident edges point to the joining gate.
            require(not any(w and not (w & ~side) for w in target), "large side")
            require(any(w and not (w & side) for w in target), "small complement")

    traces = defaultdict(list)
    true_by_cut, false_by_cut = Counter(), Counter()
    for v, representatives, block in boxes:
        j = LAYERS[v]
        h = lifts[j]
        words = {encode(triple, block) for triple in
                 product(*[(a, a ^ h) for a in representatives])}
        require(len(words) == 2 ** (3 * T), "box cardinality")
        factor_sizes = [len({w & side for w in words}) for side in masks[j]]
        require(factor_sizes == [2 ** T] * 3 + ([1] if with_fourth else []),
                "box is not a Cartesian product in the proposed blocks")
        require(len(words & target) == 2 ** (2 * T), "true incidences per box")
        for w in words:
            traces[w].append(v)
            counts = true_by_cut if w in target else false_by_cut
            counts[cuts[j]] += 1

    require(all(len(traces.get(w, ())) == 1 for w in target), "true multiplicity")
    allowed = candidates(MASK)
    false = Counter()
    for word, layers in traces.items():
        if word in target:
            continue
        observed, slack = fields(*[(word >> (2 * R * i)) & SLOTS for i in range(3)])
        require(slack == 1, "false word has zero slack")
        xs = set()
        used = set()
        for v in layers:
            j = LAYERS[v]
            x = observed ^ v
            require(x == lifts[j] & MASK and x in allowed, "invalid candidate")
            xs.add(x)
            used.add(cuts[j])
        require(len(xs) == len(used) == len(layers), "false-trace collision")
        false[len(layers)] += 1

    m = len(target)
    f = sum(false.values())
    incidences = sum(n * count for n, count in false.items())
    j_star = len(true_by_cut)
    b_max = max(false)
    b_mean = Fraction(incidences, f)
    require(j_star == len(selectors), "unused split")
    require(1 < b_max < j_star and b_max <= len(allowed), "multiplicity bound")
    require(false_by_cut == Counter({a: (2 ** T - 1) * n for a, n in true_by_cut.items()}),
            "per-split incidence ratio")
    require(incidences == (2 ** T - 1) * m and
            Fraction(f, m) * min(j_star, b_mean) == 2 ** T - 1, "incidence identity")
    print(f"{name}: boxes={len(boxes)} M={m} F={f} F_star={incidences} "
          f"J_star={j_star} B_mean={b_mean} B_max={b_max} Q={len(allowed)}")


def main():
    check(False)
    check(True)
    # Unconditioned uniform y includes zero. This is the unbiased comparison
    # for the expectation, not the distribution of the fixed injective W above.
    expectation = Fraction(sum(len(candidates(y)) for y in range(1 << R)), 1 << R)
    require(expectation == Fraction(3, 2) ** R, "uniform candidate expectation")
    print(f"Uniform Ws: E[Q]={expectation}")


if __name__ == "__main__":
    main()
