"""Linear worst-case delay fixed-content necklaces by first-inversion search.

This elementary implementation uses the predescent-child lemma in
NECKLACE_LINEAR_PROOF.txt and the constant-workspace capped LCP scan.
The old full Z maximum is retained only as an independent audit helper.
Symbols must be integers in [0,K-1]. No sorting,
hashing, recursive traversal, saved ancestor path, or subtree list is used.
"""
from typing import Iterator
from dataclasses import dataclass
from functional_digraphs import least_rotation_index

Word=tuple[int,...]


@dataclass(slots=True)
class Work:
    child_queries:int=0
    canonical_tests:int=0
    candidate_copies:int=0
    z_symbols:int=0
    lcp_comparisons:int=0


def first_descent(word:Word)->int:
    """Return K-1 for a nondecreasing word (also -1 for the empty word)."""
    for i in range(len(word)-1):
        if word[i]>word[i+1]:return i
    return len(word)-1


def swap(word:Word,i:int,work:Work|None=None)->Word:
    if work is not None:work.candidate_copies+=len(word)
    return word[:i]+(word[i+1],word[i])+word[i+2:]


def canonical(word:Word,work:Work|None=None)->bool:
    if work is not None:work.canonical_tests+=1
    return not word or least_rotation_index(word)==0


def z_array(word:Word)->list[int]:
    """Usual linear Z algorithm, including equality at periodic boundaries."""
    N=len(word);z=[0]*N
    if N:z[0]=N
    left=right=0
    for i in range(1,N):
        if i<right:z[i]=min(right-i,z[i-left])
        while i+z[i]<N and word[z[i]]==word[i+z[i]]:z[i]+=1
        if i+z[i]>right:left,right=i,i+z[i]
    return z


def maximum_lcp(word:Word,descent:int,work:Work|None=None)->int:
    """Uncapped reference maximum; production child queries use capped scan."""
    K=len(word)
    if descent==K-1:return 0
    doubled=word+word
    if work is not None:work.z_symbols+=len(doubled)
    z=z_array(doubled)
    maximum=0
    for j in range(descent+1,K):
        if z[j]>maximum:maximum=min(K,z[j])
    return maximum


def capped_maximum_lcp(word:Word,descent:int,work:Work|None=None)->int:
    """min(descent, maximum_lcp) in O(K) time and O(1) auxiliary words.

    On a canonical necklace the prefix before its first descent is
    nondecreasing. After matching length ell, starts skipped inside its
    initial minimum run have a shorter minimum run; later matched symbols
    exceed the global minimum. Thus none of these starts can improve ell.
    The canonical word's final symbol exceeds its minimum, so a positive
    match with this nondecreasing prefix never needs to wrap around.
    """
    K=len(word)
    if descent==K-1:return 0
    best=0;start=descent+1
    while start<K:
        length=0
        while length<descent and start+length<K:
            if work is not None:work.lcp_comparisons+=1
            if word[length]!=word[start+length]:break
            length+=1
        if length>best:best=length
        if best==descent:return best
        start+=max(1,length)
    return best


def parent(word:Word,work:Work|None=None)->Word|None:
    d=first_descent(word)
    return None if d==len(word)-1 else swap(word,d,work)


def child(word:Word,after:Word|None=None,*,reverse:bool=False,
          work:Work|None=None)->Word|None:
    """First/next child, or last/previous, in O(K) worst-case time/space."""
    if work is not None:work.child_queries+=1
    K=len(word)
    if K<=1:return None
    d=first_descent(word)
    index=first_descent(after) if after is not None else None
    r=1
    while r<K and word[r]==word[0]:r+=1

    def allowed(i):
        return index is None or (i<index if reverse else i>index)

    def checked(i):
        candidate=swap(word,i,work)
        return candidate if canonical(candidate,work) else None

    # Unique possible inverse beyond the first descent: it must repair it.
    exceptional=d+1
    has_exception=(exceptional+1<K and word[d]<=word[exceptional+1]
                   and word[exceptional]<word[exceptional+1])
    if reverse and has_exception and allowed(exceptional):
        candidate=checked(exceptional)
        if candidate is not None:return candidate

    # The sole ascent whose left symbol is the minimum is kept separate.
    minimum_boundary=r-1
    has_minimum_boundary=minimum_boundary<d and r<K
    if not reverse and has_minimum_boundary and allowed(minimum_boundary):
        candidate=checked(minimum_boundary)
        if candidate is not None:return candidate

    # Every other predescent ascent is rejected below L, accepted above L,
    # and possibly accepted at the unique boundary L.
    L=capped_maximum_lcp(word,d,work)
    first=max(r,L)
    last=d-1
    if index is not None:
        if reverse:last=min(last,index-1)
        else:first=max(first,index+1)
    indices=range(last,first-1,-1) if reverse else range(first,last+1)
    for i in indices:
        if word[i]>=word[i+1]:continue
        if i==L:
            candidate=checked(i)
            if candidate is None:continue
            return candidate
        return swap(word,i,work)

    if reverse and has_minimum_boundary and allowed(minimum_boundary):
        candidate=checked(minimum_boundary)
        if candidate is not None:return candidate
    if not reverse and has_exception and allowed(exceptional):
        return checked(exceptional)
    return None


def sibling(word:Word,*,reverse:bool=False,work:Work|None=None)->Word|None:
    p=parent(word,work)
    return None if p is None else child(p,word,reverse=reverse,work=work)


def depth_parity(word:Word)->int:
    """Inversion parity in O(K), by stable sorting permutation cycle parity.

    Symbols are required to lie in [0,K-1]. Duplicate occurrences retain
    their original relative order and introduce no inversions.
    """
    K=len(word)
    if K<=1:return 0
    counts=[0]*K
    for a in word:counts[a]+=1
    running=0
    for a in range(K):
        count=counts[a];counts[a]=running;running+=count
    permutation=[0]*K
    for i,a in enumerate(word):
        permutation[i]=counts[a];counts[a]+=1
    seen=[False]*K;cycles=0
    for i in range(K):
        if seen[i]:continue
        cycles+=1
        while not seen[i]:seen[i]=True;i=permutation[i]
    return (K-cycles)%2


def successor(word:Word,work:Work|None=None)->Word|None:
    """Stateless successor in alternating first-inversion-tree order, O(K)."""
    if depth_parity(word)==0:
        first=child(word,work=work)
        if first is not None:
            second=child(first,work=work)
            return first if second is None else second
        following=sibling(word,work=work)
        return parent(word,work) if following is None else following
    following=sibling(word,work=work)
    if following is not None:
        first=child(following,work=work)
        return following if first is None else first
    p=parent(word,work)
    if p is None:return None
    following=sibling(p,work=work)
    return parent(p,work) if following is None else following


def predecessor(word:Word,work:Work|None=None)->Word|None:
    """Stateless predecessor in the same ordering, O(K)."""
    if depth_parity(word)==1:
        last=child(word,reverse=True,work=work)
        if last is not None:
            second=child(last,reverse=True,work=work)
            return last if second is None else second
        preceding=sibling(word,reverse=True,work=work)
        return parent(word,work) if preceding is None else preceding
    preceding=sibling(word,reverse=True,work=work)
    if preceding is not None:
        last=child(preceding,reverse=True,work=work)
        return preceding if last is None else last
    p=parent(word,work)
    if p is None:return None
    preceding=sibling(p,reverse=True,work=work)
    return parent(p,work) if preceding is None else preceding


def necklaces(content:tuple[int,...],work:Work|None=None)->Iterator[Word]:
    """Strictly positive multiplicities; empty content yields empty word."""
    if any(count<=0 for count in content):
        raise ValueError('Content multiplicities must be positive')
    word=tuple(a for a,count in enumerate(content) for _ in range(count))
    while word is not None:
        yield word
        word=successor(word,work)
