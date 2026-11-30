"""The sharp 4k kernel equality class and its functional-graph bijection.

Maximum-size kernels at excess k>0 correspond exactly to functional graphs
on k vertices with indegree at most two. Construction/extraction cost O(k).
The iterator emits one representative per class with O(k) full delay and
O(k) words, using nonempty bounded-indegree component blocks. It does NOT
normalize outputs through the parameter-dependent sparse canonizer.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'forest_extensions'))
from bounded_resource_graphs import BoundedCycleBoundIterator
from bounded_degree import IntervalPartIndex
from restricted_graphs import GraphIterator
from vertex_reductions import reduction,excess


def expand(successor):
    """Functional graph -> its unique isomorphism class of equality kernels."""
    k=len(successor);indegree=[0]*k
    for target in successor:
        if not 0<=target<k:raise ValueError('Invalid functional target')
        indegree[target]+=1
    if any(d>2 for d in indegree):raise ValueError('Maximum indegree exceeds two')
    rows=[(target,) for target in successor]
    for a,d in enumerate(indegree):
        for _ in range(2-d):
            b=len(rows);p=b+1;v=b+2
            rows.extend(((a,),(b,v),(b,)))
    assert len(rows)==4*k
    return tuple(rows)


def extract(rows):
    """Equality kernel -> its intrinsic induced functional graph.

    Input is a simple loop-permitting digraph represented by neighbour rows.
    The extracted labels are the increasing order of its intrinsic A-set.
    """
    rows=tuple(tuple(row) for row in rows)
    n=len(rows);k=excess(rows)
    if k<1 or n!=4*k or reduction(rows) is not None:
        raise ValueError('Not an irreducible equality kernel at positive excess')
    indegree=[0]*n
    for row in rows:
        for target in row:indegree[target]+=1
    is_b=[False]*n
    for row in rows:
        if len(row)>=2:
            for target in row:
                if indegree[target]>=2:is_b[target]=True
    A=[a for a in range(n) if indegree[a]>=2 and not is_b[a]]
    position=[-1]*n
    for i,a in enumerate(A):position[a]=i
    answer=tuple(position[rows[a][0]] for a in A)
    assert len(A)==k and all(target>=0 for target in answer)
    return answer


def decode_components(components):
    """DPT connected-component tuples -> function targets, O(total size)."""
    n=sum(len(tree) for component in components for tree in component)
    answer=[-1]*n;offset=0
    for component in components:
        roots=[]
        for tree in component:
            roots.append(offset)
            for v,size in enumerate(tree):
                child=v+1;end=v+size
                while child<end:
                    answer[offset+child]=offset+v
                    child+=tree[child]
            offset+=len(tree)
        for i,root in enumerate(roots):answer[root]=roots[(i+1)%len(roots)]
    assert all(target>=0 for target in answer)
    return tuple(answer)


class AllBoundedConnected:
    """All connected size-n functions of indegree<=2, O(n) full delay.

    Every cycle-length block c=1,...,n is nonempty: a path can be attached
    to one cycle root. No quadratic arbitrary-predicate preprocessing.
    """
    def __init__(self,n):
        self.n,self.cycle,self.active,self.value=n,1,None,None
        self.done=n<1

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy()
        result.active=None if self.active is None else self.active.clone()
        return result

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        while self.cycle<=self.n:
            if self.active is None:
                self.active=BoundedCycleBoundIterator(self.n,self.cycle,self.n-self.cycle,2)
            value=next(self.active,None)
            if value is not None:
                self.value=value;return value
            self.active=None;self.cycle+=1
        self.done=True;raise StopIteration


class AllBoundedGraphs(GraphIterator):
    """All size-n functions of indegree<=2, linear full delay and words."""
    def __init__(self,n):
        if n<0:raise ValueError('Nonnegative size required')
        self.n=n;self.partition=None;self.groups=[]
        self.started,self.done,self.value=False,False,None
        self.index=IntervalPartIndex(n,1,n)

    def _new_connected(self,i):return AllBoundedConnected(i)
    def _first_partition(self):return self.index.first(self.n)
    def _next_partition(self):return self.index.successor(self.partition)


def maximal_kernels(k,connected=False):
    """Exactly the irreducible n=4k, excess-k classes; uniform O(k) delay."""
    if k<1:raise ValueError('Equality classification assumes positive excess')
    catalogue=AllBoundedConnected(k) if connected else AllBoundedGraphs(k)
    for value in catalogue:
        components=(value,) if connected else value
        yield expand(decode_components(components))
