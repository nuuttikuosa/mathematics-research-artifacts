"""Stateless O(K log(K+1))-delay fixed-content necklaces, O(K) space.

This accelerates the Sawada--Williams cool-lex successor (Algorithmica 85,
2023, Section 4.2) by binary-searching its contiguous valid-shift interval.
The underlying successor rule and its bubble property are prior results.
"""
from dataclasses import dataclass
from typing import Iterator, Sequence
from functional_digraphs import least_rotation_index


@dataclass(slots=True)
class Cost:
    canonical_tests: int = 0
    tested_symbols: int = 0
    copied_symbols: int = 0


def is_necklace(word: Sequence[int], cost: Cost | None = None) -> bool:
    if cost is not None:
        cost.canonical_tests += 1
        cost.tested_symbols += len(word)
    return not word or least_rotation_index(word) == 0


def shift(word: tuple[int,...], source: int, target: int,
          cost: Cost | None = None) -> tuple[int,...]:
    if cost is not None:
        cost.copied_symbols += len(word)
    return word[:target]+(word[source],)+word[target:source]+word[source+1:]


def successor(word: tuple[int,...], cost: Cost | None = None) -> tuple[int,...]:
    """Cyclic next fixed-content necklace in cool-lex order.

    Input must be a necklace. Integer symbols have their ordinary order.
    Each call uses O(K log(K+1)) word operations and O(K) temporary words.
    """
    K = len(word)
    if K <= 1:
        return word
    descent = None
    for i in range(K-1):
        if word[i] > word[i+1]:
            descent = i
            break
    if descent is None:
        source = K-1
    elif descent == K-2 or word[descent] > word[descent+2]:
        source = descent+1
    else:
        source = descent+2
        candidate = shift(word,source,source-1,cost)
        if not is_necklace(candidate,cost):
            source -= 1

    # Sawada--Williams Lemma 10: valid targets form [s,source].
    # The endpoint source is the unchanged input and is therefore valid.
    low,high = 0,source
    while low < high:
        middle = (low+high)//2
        candidate = shift(word,source,middle,cost)
        if is_necklace(candidate,cost):
            high = middle
        else:
            low = middle+1
    return shift(word,source,low,cost)


def necklaces(content: tuple[int,...], cost: Cost | None = None
              ) -> Iterator[tuple[int,...]]:
    """Necklaces for strictly positive multiplicities, each exactly once.

    Empty content has the empty necklace. Initialization and final exhaustion
    satisfy the same delay bound. The input has at most K multiplicities.
    """
    if any(m <= 0 for m in content):
        raise ValueError('Content multiplicities must be positive')
    root = tuple(a for a,m in enumerate(content) for _ in range(m))
    word = root
    while True:
        yield word
        word = successor(word,cost)
        if word == root:
            return
