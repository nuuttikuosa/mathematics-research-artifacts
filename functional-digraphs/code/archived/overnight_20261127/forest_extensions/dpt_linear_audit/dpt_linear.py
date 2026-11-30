"""Audited linear conversion to DPT rooted-tree and connected-component codes.

This is an independent audit module, not yet wired into production iterators.
The alphabet and layer bookkeeping use word-RAM integers in [0,n].
"""
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / 'bounded_extra_arcs'))
sys.path.insert(0, str(BASE / 'forest_extensions'))
from linear_sparse_canon import lexicographic_order
from restricted_graphs import least_rotation


def _count_order(items, key, alphabet):
    buckets = [[] for _ in range(alphabet)]
    for item in items:
        buckets[key(item)].append(item)
    return [item for bucket in buckets for item in bucket]


def canonical_forest(sizes):
    """Return root codes and comparable root ranks in the INPUT root order.

Input: valid preorder subtree-size tokens of any ordered forest. Output tree
codes are exactly the lexicographic, size-preorder codes used by DPT.
All child/root lists, signatures, ranks and output together occupy O(n).
"""
    n = len(sizes)
    if not n:
        return (), (), {'nodes': 0, 'layers': 0, 'signature_letters': 0,
                         'layer_alphabet_sum': 0, 'child_bucket_sum': 0}
    children = [[] for _ in sizes]
    parent = [-1] * n
    for v in range(n):
        at, end = v + 1, v + sizes[v]
        while at < end:
            children[v].append(at)
            parent[at] = v
            at += sizes[at]
    roots = []
    at = 0
    while at < n:
        roots.append(at)
        at += sizes[at]
    layers = [roots]
    depth = [0] * n
    while True:
        following = [u for v in layers[-1] for u in children[v]]
        if not following:
            break
        for u in following:
            depth[u] = len(layers)
        layers.append(following)

    # ONE global radix sort compresses subtree sizes separately at each depth.
    ordered = _count_order(range(n), lambda v: sizes[v], n + 1)
    ordered = _count_order(ordered, lambda v: depth[v], len(layers))
    size_rank = [0] * n
    previous_depth = previous_size = -1
    size_classes = [0] * len(layers)
    for v in ordered:
        d = depth[v]
        if d != previous_depth:
            r = 0
        elif sizes[v] != previous_size:
            r += 1
        size_rank[v] = r
        size_classes[d] = r + 1
        previous_depth, previous_size = d, sizes[v]

    rank = [0] * n
    next_count = 0
    stats = {'nodes': n, 'layers': len(layers), 'signature_letters': 0,
             'layer_alphabet_sum': 0, 'child_bucket_sum': 0}
    for d in range(len(layers) - 1, -1, -1):
        nodes = layers[d]
        if d + 1 < len(layers):
            by_rank = _count_order(layers[d + 1], lambda u: rank[u], next_count)
            stats['child_bucket_sum'] += next_count
            for v in nodes:
                children[v] = []
            for u in by_rank:
                children[parent[u]].append(u)
        signatures = [(size_rank[v],) + tuple(rank[u] for u in children[v])
                      for v in nodes]
        alphabet = max(size_classes[d], next_count)
        stats['signature_letters'] += sum(map(len, signatures))
        stats['layer_alphabet_sum'] += alphabet
        order = lexicographic_order(signatures, alphabet)
        previous = None
        classes = 0
        for local in order:
            key = signatures[local]
            if previous is None or key != previous:
                classes += 1
            rank[nodes[local]] = classes - 1
            previous = key
        next_count = classes

    codes = []
    for root in roots:
        code = []
        stack = [root]
        while stack:
            v = stack.pop()
            code.append(sizes[v])
            stack.extend(reversed(children[v]))
        codes.append(tuple(code))
    return tuple(codes), tuple(rank[v] for v in roots), stats


def forest_alphabet(sizes):
    codes, ranks, stats = canonical_forest(sizes)
    if not codes:
        return (), ()
    order = _count_order(range(len(codes)), lambda i: ranks[i], max(ranks) + 1)
    alphabet, content = [], []
    last = -1
    for i in order:
        if ranks[i] == last:
            content[-1] += 1
        else:
            alphabet.append(codes[i])
            content.append(1)
        last = ranks[i]
    return tuple(alphabet), tuple(content)


def component(sizes):
    codes, ranks, stats = canonical_forest(sizes)
    cut = least_rotation(ranks)
    return codes[cut:] + codes[:cut]


def graph(recursive_components):
    """DPT component codes in OUR (component size,code-lex) global order.

This is deliberately not claimed to be DPT Definition 14 generation order.
Each input component is a cyclic sequence of recursive token tree codes.
"""
    sizes = [size for comp in recursive_components for tree in comp for size, _ in tree]
    codes, ranks, stats = canonical_forest(sizes)
    at = 0
    components, keys = [], []
    for comp in recursive_components:
        k = len(comp)
        local_codes, local_ranks = codes[at:at + k], ranks[at:at + k]
        cut = least_rotation(local_ranks)
        rotated = local_codes[cut:] + local_codes[:cut]
        components.append(rotated)
        keys.append((sum(map(len, rotated)),) + local_ranks[cut:] + local_ranks[:cut])
        at += k
    order = lexicographic_order(keys, len(sizes) + 1)
    return tuple(components[i] for i in order)
