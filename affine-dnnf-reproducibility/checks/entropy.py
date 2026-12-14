"""Section 4 and Appendix B. Check both triple estimates with integers.

All affine targets and all accepted sets meeting them on three bits are
small enough to enumerate. An extra example on eight bits forces the
exceptional-set filter to discard a true positive at both cutoffs.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import lcm, prod


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def good_sets(accepted, target, syndrome):
    """Accumulate the triple weights in units of 1/(a * lcm(f))."""
    a = len(accepted)
    hits = target.intersection(accepted)
    f = Counter(syndrome[y] for y in accepted)
    scale = lcm(*f.values())
    weights = Counter()
    for z in accepted:
        weight = scale // f[syndrome[z]]
        for x, y in product(accepted, repeat=2):
            key = x ^ y ^ z
            if key in target:
                weights[key] += weight
    require(sum(weights.values()) <= scale * a**2, "total weighted mass")
    sets = {}
    for cutoff in (2, 4):
        bound = cutoff * scale * a**2
        good = {w for w in hits if weights[w] * len(hits) <= bound}
        require(cutoff * len(good) >= (cutoff - 1) * len(hits), "exceptional set")
        sets[cutoff] = sum(1 << x for x in good)
    return sets, Fraction(weights[0], a * scale)


@cache
def triple_bound(t, a, hits, kernel_product, cutoff):
    # Raise (t/a) <= (cutoff*a/L)^(9/56) * (a/K)^(-65/168)
    # to the 168th power and clear all denominators.
    return t**168 * hits**27 <= cutoff**27 * a**130 * kernel_product**65


def exhaustive():
    # Bit x of the mask denotes word x of the 3-bit cube.
    words = [tuple(x for x in range(8) if mask >> x & 1) for mask in range(256)]
    # One representative per partition up to permutation of the blocks.
    partitions = [(7, 0, 0), (1, 6, 0), (2, 5, 0), (4, 3, 0), (1, 2, 4)]
    boxes = []
    for parts in partitions:
        for box, points in enumerate(words[1:], 1):
            # A set is a box iff it fills its product of projections.
            if prod(len({w & block for w in points}) for block in parts) == len(points):
                boxes.append((box, parts))
    contained = [[(box, parts) for box, parts in boxes if box & a == box]
                 for a in range(256)]
    targets = pairs = tests = empty_block = basic = 0
    for kernel in words:
        if 0 not in kernel or any(x ^ y not in kernel for x in kernel for y in kernel):
            continue
        # The smallest member of each coset serves as a syndrome label.
        syndrome = [min(x ^ y for y in kernel) for x in range(8)]
        local = [sum(w & ~mask == 0 for w in kernel) for mask in range(8)]
        for label in sorted(set(syndrome)):
            targets += 1
            target = {w for w in range(8) if syndrome[w] == label}
            for box, parts in boxes:
                k = prod(local[block] for block in parts)
                t = len(target.intersection(words[box]))
                require(t**3 <= k * box.bit_count()**2, "three factors")
                basic += 1
            for mask, a in enumerate(words):
                hits = len(target.intersection(a))
                if not hits:
                    continue
                pairs += 1
                good, _ = good_sets(a, target, syndrome)
                for box, parts in contained[mask]:
                    k = prod(local[block] for block in parts)
                    for cutoff, b in good.items():
                        t = (b & box).bit_count()
                        require(triple_bound(t, len(a), hits, k, cutoff),
                                (kernel, target, a, parts, box, cutoff))
                        tests += 1
                        empty_block += 0 in parts
    require(targets == 51 and 0 < empty_block < tests, "coverage")
    print(f"3 bits: {targets} affine targets, {pairs} pairs (C,A), {len(partitions)} partitions")
    print(f"Three-factor inequalities: {basic}")
    print(f"Weighted triple inequalities: {tests} including {empty_block} with empty blocks")


def crossing_subspaces():
    # C = low nibble, D = high nibble, A = C union D.
    target = set(range(16))
    accepted = sorted(target | {i << 4 for i in range(16)})
    syndrome = [w >> 4 for w in range(256)]
    good, origin = good_sets(accepted, target, syndrome)
    a = len(accepted)
    require(origin == (16 + Fraction(15, 16) + 15 * 16) / a, "weight at zero")
    for cutoff, kept in good.items():
        require(kept == (1 << 16) - 2, "only the origin should be discarded")
        # For partition into the two nibbles and an empty block, C is a box.
        require(triple_bound(kept.bit_count(), a, 16, 16, cutoff), "crossing subspaces")
    print(f"8 bits: |A|={a}, V(0)={origin}, both cutoffs retain 15 of 16 true positives")


if __name__ == "__main__":
    exhaustive()
    crossing_subspaces()
