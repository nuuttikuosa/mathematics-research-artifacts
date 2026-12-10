"""Verify the allocation count using reverse flooding, integer bitboards and subset DP.

Run: python reverse_check.py 6
No external packages are required. The right end is open.
"""
import json
import sys


def check(p):
    h = 2 * p - 2
    left = (1 << p) - 1
    shift = p * (h + 1)
    right = left << shift
    ends = left | right
    universe = (1 << (shift + p)) - 1
    top = sum(1 << (p * c) for c in range(h + 1))
    bottom = top << (p - 1)
    down = universe ^ (bottom | right)
    up = universe ^ (top | right)

    def neighbours(s):
        return ((s >> p) | (s << p) | ((s & down) << 1) | ((s & up) >> 1)) & universe

    # Sum all partitions that have NO block below a fixed error threshold.
    # Fix the least component in each next block to remove ordering duplicates.
    def covers(labels, adj_to_bag, bag):
        cc = len(labels)
        total = (1 << cc) - 1
        group_labels = [0] * (total + 1)
        group_adj = [0] * (total + 1)
        min_allowed = [-1] * (total + 1)
        for s in range(1, total):
            low = s & -s
            i = low.bit_length() - 1
            group_labels[s] = bits = group_labels[s ^ low] | labels[i]
            group_adj[s] = group_adj[s ^ low] | adj_to_bag[i]
            if group_adj[s] != bag:
                mistakes = (bits & right).bit_count() + p - 1 - (bits & left).bit_count()
                min_allowed[s] = min(mistakes, 2 * p - 1 - mistakes)
        out = []
        for threshold in range(p):
            ways = [1] + [0] * total
            for s in range(1, total + 1):
                low = s & -s
                block_rest = s ^ low
                while True:
                    block = block_rest | low
                    if min_allowed[block] >= threshold:
                        ways[s] += ways[s ^ block]
                    if not block_rest:
                        break
                    block_rest = (block_rest - 1) & (s ^ low)
            out.append(ways[total])
        return out

    for row in range(p):
        pivot = 1 << row
        counts = [0] * p
        exact_profiles = viable = 0

        def exact(bag):
            nonlocal exact_profiles, viable
            exact_profiles += 1
            todo = ends ^ pivot
            free = universe ^ bag
            labels, touches = [], []
            while todo:
                c = todo & -todo
                while True:
                    new = c | (neighbours(c) & free)
                    if new == c:
                        break
                    c = new
                near = neighbours(c) & bag
                if near == bag:
                    return
                labels.append(c & ends)
                touches.append(near)
                todo &= ~c
            if len(labels) >= 2:
                viable += 1
                for i, n in enumerate(covers(labels, touches, bag)):
                    counts[i] += n

        def reverse(c, accessible, bag):
            # At column zero it suffices to reach a nonpivot row to disqualify
            # a profile. There are c internal marks and one pivot still ahead.
            if accessible.bit_count() > c + 1:
                return
            if c == 0:
                if not accessible & ~pivot:
                    exact(bag)
                return
            for r in range(p):
                upper = (1 << r) - 1
                lower = left ^ ((2 << r) - 1)
                after = (upper if upper & accessible else 0) | (lower if lower & accessible else 0)
                reverse(c - 1, after, bag | (1 << (p * c + r)))

        reverse(h, left, pivot)
        histogram = [a - b for a, b in zip(counts, counts[1:] + [0])]
        print(json.dumps(dict(tracks=p, pivot=row + 1, profiles=exact_profiles,
                              splittable=viable, allocations=counts[0],
                              histogram=histogram, bad=counts[p - 2])), flush=True)


if __name__ == '__main__':
    check(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
