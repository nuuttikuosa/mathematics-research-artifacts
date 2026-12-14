"""Exhaustive small tests for 'Linear length with at most three occurrences'.

Rows are tuples of zero-based variable indices. The two optional terminal
families consist of ternary checks. The experiment concerns the incidence
reduction alone, independently of the probabilistic code construction.
"""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def reduce_checks(n, rows, terminals):
    """Shorten rows, then split every occupied column into a path of copies."""
    shortened = []
    next_bit = n
    for row in rows:
        terms = sorted(i for i, count in Counter(row).items() if count % 2)
        if not terms:
            continue
        prefix = terms[0]
        for i in terms[1:-2]:
            shortened.append((prefix, i, next_bit))
            prefix = next_bit
            next_bit += 1
        shortened.append((prefix, *terms[1:][-2:]))

    ordinary = [shortened, *terminals]
    degree = Counter(i for group in ordinary for row in group for i in row)
    require(all(degree[i] == 2 for i in range(n, next_bit)), "prefix degree")
    isolated = sum(degree[i] == 0 for i in range(n))
    occurrences = sum(degree.values())
    weight = sum(map(len, rows)) + sum(len(row) for group in terminals for row in group)
    require(occurrences <= 3 * weight, "incidence bound")

    previous = {}
    links = []
    copied = [[], [], []]
    for out, group in zip(copied, ordinary):
        for row in group:
            new_row = []
            for i in row:
                if i not in previous:
                    previous[i] = i
                else:
                    links.append((previous[i], next_bit))
                    previous[i] = next_bit
                    next_bit += 1
                new_row.append(previous[i])
            out.append(tuple(new_row))
    require(next_bit == occurrences + isolated <= 3 * weight + n, "length")
    new_rows = links + [row for group in copied for row in group]
    require(all(1 <= len(set(row)) == len(row) <= 3 for row in new_rows), "row weight")
    counts = Counter(i for row in new_rows for i in row)
    require(all(counts[i] <= 3 for i in range(next_bit)), "column weight")
    require(sum(counts[i] == 0 for i in range(next_bit)) == isolated, "isolation")
    check_cnf(next_bit, links, copied, new_rows)
    # Keep every link, including those incident to a relaxed terminal row.
    return next_bit, links + copied[0], copied[1:]


def check_cnf(width, links, copied, rows):
    """Test the bounded-occurrence CNF consequence on the same variables.

    Represent a clause by (mask, forbidden assignment). The first term
    of a directed implication is negative and the second is positive.
    """
    clauses = []
    for group in copied:
        for row in group:
            mask = sum(1 << i for i in row)
            for odd in range(1 << len(row)):
                if odd.bit_count() % 2:
                    forbidden = sum(1 << i for j, i in enumerate(row) if odd >> j & 1)
                    clauses.append((mask, forbidden))
    parent = {}
    paths = defaultdict(list)
    for source, dest in links:
        first = parent.get(source, source)
        paths[first].append(dest)
        parent[dest] = first
    for first, copies in paths.items():
        for i, j in zip([first] + copies, copies + [first]):
            clauses.append(((1 << i) | (1 << j), 1 << i))
    require(all(1 <= m.bit_count() <= 3 for m, _ in clauses), "clause width")
    for i in range(width):
        bit = 1 << i
        signs = Counter(bool(bad & bit) for m, bad in clauses if m & bit)
        require(signs[True] <= 3 and signs[False] <= 3, "polarity bound")
    masks = [sum(1 << i for i in row) for row in rows]
    for x in range(1 << width):
        parity = all((x & m).bit_count() % 2 == 0 for m in masks)
        require(parity == all(x & m != bad for m, bad in clauses), "CNF models")


def fibres(n, width, rows, terminals):
    """Enumerate the kernel directly and record the full terminal syndrome.

    The original indices are retained. Comparing the projected multisets for
    every syndrome tests both the all-zero case and all terminal relaxations.
    """
    def mask(row):
        value = 0
        for i in row:
            value ^= 1 << i
        return value

    permanent = list(map(mask, rows))
    terminal_masks = [[mask(row) for row in group] for group in terminals]
    result = Counter()
    for x in range(1 << width):
        if any((x & m).bit_count() % 2 for m in permanent):
            continue
        syndrome = tuple(tuple((x & m).bit_count() % 2 for m in group)
                         for group in terminal_masks)
        result[x & ((1 << n) - 1), syndrome] += 1
    return result


def examples():
    empty = ((), ())
    # All unordered pairs of rows on four coordinates, plus an isolated fifth.
    subsets = [tuple(i for i in range(4) if mask >> i & 1) for mask in range(16)]
    for rows in combinations_with_replacement(subsets, 2):
        yield 5, rows, empty
    for d in (5, 6, 7):
        yield d + 1, (tuple(range(d)),), empty
    yield 6, ((0, 0), (), (1, 2, 1, 3, 4, 1), (2, 2, 2)), empty
    yield 5, ((0,), (0, 1), (0, 2), (0, 3), (0, 1, 2)), empty
    # Both families have copies attached to ordinary checks. Some coordinates
    # also occur exclusively at terminals and must become free on relaxation.
    terminals = (((0, 1, 2),), ((3, 4, 5),))
    yield 7, ((0, 3), (1, 4), (0, 1, 3, 4)), terminals
    yield 7, ((0,), (0, 3), (0, 4), (1, 3, 4)), terminals
    yield 6, (), terminals


def main():
    systems = assignments = terminal_cases = 0
    for n, rows, terminals in examples():
        width, permanent, copied = reduce_checks(n, rows, terminals)
        original = fibres(n, n, rows, terminals)
        lifted = fibres(n, width, permanent, copied)
        require(original == lifted, f"projected kernel or unique lift in case {systems}")
        if any(terminals):
            terminal_cases += 1
            require(len({s for _, s in original}) == 4, "all terminal syndromes")
        systems += 1
        assignments += 1 << width
    print(f"Incidence reduction: {systems} systems, {assignments} extended assignments")
    print(f"Two terminal families: {terminal_cases} systems, all four slack syndromes each")
    print("PASS: row and column weights, length, projection and unique lift")
    print("PASS: CNF equivalence, width <= 3, at most 3 occurrences of each polarity")


if __name__ == "__main__":
    main()
