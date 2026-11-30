"""O(n)-delay fixed-(cycle length,depth) functional digraphs.

Outputs use recursive-order (subtree-size,height) token codes, not DPT codes.
Both connected and arbitrary graphs are supported; in an arbitrary graph
EVERY component must have the prescribed same cycle length and depth.
Working memory is O(n), and all iterator states are explicitly copyable.

Also supplies RecursiveConnectedIterator for arbitrary common membership P;
its pair scanning still has O(n^2) worst-case gaps, even though each nonempty
fixed-pair catalogue has O(n) delay.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'linear_implementation'))
from fixed_content import successor as coollex_successor
from fixed_content_linear import successor as linear_successor
from restricted_graphs import ConnectedIterator,GraphIterator
from snapshot_forest import SnapshotForest
from indexed_partitions import MinimumPartIndex


class CoollexIterator:
    def __init__(self,content):
        self.root=tuple(a for a,m in enumerate(content) for _ in range(m))
        self.word=self.root;self.first=True;self.done=False

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy();return result

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        if self.first:self.first=False;return self.word
        self.word=coollex_successor(self.word)
        if self.word==self.root:self.done=True;raise StopIteration
        return self.word


class LinearNecklaceIterator:
    """Explicit copyable wrapper for the elementary stateless O(K) successor."""
    def __init__(self,content):
        self.word=tuple(a for a,m in enumerate(content) for _ in range(m))
        self.first=True;self.done=False

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy();return result

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        if self.first:self.first=False;return self.word
        self.word=linear_successor(self.word)
        if self.word is None:self.done=True;raise StopIteration
        return self.word


def recursive_alphabet(output):
    """O(n) token copying and adjacent equality comparisons; no sorting."""
    sizes,heights=output;alphabet=[];content=[];at=0
    while at<len(sizes):
        end=at+sizes[at]
        code=tuple((sizes[i],heights[i]) for i in range(at,end))
        if alphabet and alphabet[-1]==code:content[-1]+=1
        else:alphabet.append(code);content.append(1)
        at=end
    return tuple(alphabet),tuple(content)


class RecursiveConnectedIterator(ConnectedIterator):
    def _alphabet(self,output):return recursive_alphabet(output)
    def _necklaces(self,content):return LinearNecklaceIterator(content)


class FixedConnectedIterator(RecursiveConnectedIterator):
    def __init__(self,n,k,h):
        super().__init__(n)
        self.pair=n*n
        self.done=not (n>=1 and k>=1 and h>=0 and
                       ((h==0 and n==k) or (h>0 and n>=k+h)))
        self.forest=None if self.done else SnapshotForest(n,k,h)


class PairIndex:
    """O(N^2) preprocessing, O(N) shared read-only metadata for arbitrary P.

One index supports ALL component sizes i<=N. Positive row minima do not
depend on component size, and h=0 is feasible only at i=k.
"""
    def __init__(self,N,P):
        self.N=N;self.P=P
        first=[None]*(N+1);zero=[False]*(N+1);threshold=N+1
        for k in range(1,N+1):
            zero[k]=bool(P(k,0))
            for h in range(1,N-k+1):
                if P(k,h):
                    first[k]=h;threshold=min(threshold,k+h);break
        self.first=tuple(first);self.zero=tuple(zero);self.threshold=threshold
        allowed=(i for i in range(1,N+1) if zero[i] or i>=threshold)
        self.partitions=MinimumPartIndex(N,allowed)


class IndexedConnectedIterator(RecursiveConnectedIterator):
    """O(i) delay after the shared PairIndex preprocessing."""
    def __init__(self,i,index):
        if not 0<=i<=index.N:raise ValueError('Component size exceeds PairIndex')
        super().__init__(i,index.P)
        self.index=index;self.row=1;self.height=None

    def _next_forest(self):
        while self.row<=self.n:
            k=self.row
            if self.height is None:
                if k==self.n and self.index.zero[k]:
                    self.row+=1;return SnapshotForest(self.n,k,0)
                h=self.index.first[k]
                if h is None or h>self.n-k:self.row+=1;continue
                self.height=h+1;return SnapshotForest(self.n,k,h)
            while self.height<=self.n-k:
                h=self.height;self.height+=1
                if self.P(k,h):return SnapshotForest(self.n,k,h)
            self.row+=1;self.height=None
        return None


class IndexedGraphIterator(GraphIterator):
    """Arbitrary-P graphs: O(n) delay after the O(N^2) shared preprocessing."""
    def __init__(self,n,index):
        if not 0<=n<=index.N:raise ValueError('Graph size exceeds PairIndex')
        self.n=n;self.P=index.P;self.index=index;self.partition=None;self.groups=[]
        self.started=False;self.done=False;self.value=None
        self.S=tuple(i for i in range(1,n+1) if index.zero[i] or i>=index.threshold)

    def _new_connected(self,i):return IndexedConnectedIterator(i,self.index)

    def _first_partition(self):return self.index.partitions.first(self.n)

    def _next_partition(self):return self.index.partitions.successor(self.partition)


class IndexedGlobalHeightIterator:
    """Common arbitrary P plus exact global H.

Two O(n^2) index constructions precede O(n) output delay; O(n) workspace.
The graph is required to be nonempty. Output uses recursive-order codes.
"""
    def __init__(self,n,H,P=lambda k,h:True):
        self.n=n;self.H=H;self.a=-1;self.started=False;self.value=None
        self.low=None;self.high=None;self.low_index=None;self.high_index=None
        self.done=not (n>=1 and 0<=H<n)
        if not self.done:
            self.high_index=PairIndex(n,lambda k,h:P(k,h) and h==H)
            if H>0:self.low_index=PairIndex(n,lambda k,h:P(k,h) and h<H)

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy()
        result.low=None if self.low is None else self.low.clone()
        result.high=None if self.high is None else self.high.clone()
        return result

    def _next_split(self):
        for a in range(self.a+1,self.n):
            if (self.low_index.partitions.maximum_minimum[a]>0 and
                    self.high_index.partitions.maximum_minimum[self.n-a]>0):
                self.a=a
                self.low=IndexedGraphIterator(a,self.low_index)
                self.high=IndexedGraphIterator(self.n-a,self.high_index)
                next(self.low);next(self.high)
                return True
        return False

    def _output(self):
        self.value=(self.low.value if self.low is not None else ())+self.high.value
        return self.value

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        if not self.started:
            self.started=True
            if self.H==0:
                self.high=IndexedGraphIterator(self.n,self.high_index)
                if next(self.high,None) is None:self.done=True;raise StopIteration
            elif not self._next_split():self.done=True;raise StopIteration
            return self._output()
        if next(self.high,None) is not None:return self._output()
        if self.H==0:self.done=True;raise StopIteration
        if next(self.low,None) is not None:
            self.high=IndexedGraphIterator(self.n-self.a,self.high_index);next(self.high)
            return self._output()
        if not self._next_split():self.done=True;raise StopIteration
        return self._output()


def first_min_partition(n,minimum):
    if n==0:return ()
    if n<minimum:return None
    q,r=divmod(n,minimum)
    return (minimum,)*(q-1)+(minimum+r,)


def next_min_partition(partition):
    R=0
    for i in range(len(partition)-1,-1,-1):
        R+=partition[i];a=partition[i]+1
        if a>R:continue
        if 2*a<=R:return partition[:i]+(a,)+first_min_partition(R-a,a)
        return partition[:i]+(R,)
    return None


class FixedGraphIterator(GraphIterator):
    def __init__(self,n,k,h):
        if n<0 or k<1 or h<0:raise ValueError('Require n>=0, k>=1, h>=0')
        self.n=n;self.k=k;self.h=h;self.partition=None;self.groups=[]
        self.started=False;self.done=False;self.value=None

    def _new_connected(self,i):return FixedConnectedIterator(i,self.k,self.h)

    def _first_partition(self):
        if self.h==0:
            return (self.k,)*(self.n//self.k) if self.n%self.k==0 else None
        return first_min_partition(self.n,self.k+self.h)

    def _next_partition(self):
        return None if self.h==0 else next_min_partition(self.partition)
