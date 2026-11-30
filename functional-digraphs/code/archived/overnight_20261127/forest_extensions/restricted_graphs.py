"""O(n^2)-delay/O(n)-workspace restricted functional-digraph iterators.

P(k,h) is a stable read-only O(1) membership oracle. Its input storage is
excluded from working space. All iterator snapshots contain explicit data,
never Python generators. Returned codes are immutable and may be retained
as output storage. The production iterator retains only the current code.
"""
from snapshot_forest import SnapshotForest
from restricted_partitions import first_partition,next_partition


def least_rotation(word):
    """Booth two-candidate elimination; O(K) integer comparisons."""
    n=len(word)
    if n<2:return 0
    i,j,k=0,1,0
    while i<n and j<n and k<n:
        a=word[(i+k)%n];b=word[(j+k)%n]
        if a==b:k+=1
        elif a>b:
            i+=k+1
            if i<=j:i=j+1
            k=0
        else:
            j+=k+1
            if j<=i:j=i+1
            k=0
    return min(i,j)


def first_descent(word):
    for i in range(len(word)-1):
        if word[i]>word[i+1]:return i
    return None


def next_necklace_child(word,after=-1):
    """Next child under first-descent-swap parent, O(K^2) time/O(K) space."""
    for i in range(after+1,len(word)-1):
        if word[i]>=word[i+1]:continue
        candidate=list(word);candidate[i],candidate[i+1]=candidate[i+1],candidate[i]
        if first_descent(candidate)!=i:continue
        r=least_rotation(candidate)
        if all(candidate[j]==candidate[(r+j)%len(candidate)] for j in range(len(candidate))):
            return tuple(candidate)
    return None


class NecklaceIterator:
    """Alternating DFS with parent and next-child queries; no ancestor stack.

First-descent parent lowers ordinary inversion count by one and needs no
rotation (Sawada--Williams Lemma 1). Even-depth vertices output on entry,
odd-depth vertices on exit: <=3 tree edges between consecutive outputs.
The current parity is explicit state, so inversion counting is unnecessary.
"""
    def __init__(self,content):
        self.word=tuple(i for i,count in enumerate(content) for _ in range(count))
        self.parity=0;self.first=True;self.done=False

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy()
        return result  # word is immutable, and all other fields are scalars.

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        if self.first:self.first=False;return self.word
        w=self.word;parity=self.parity
        phase='after_entry' if parity==0 else 'after_exit'
        while True:
            if phase=='after_entry':
                child=next_necklace_child(w)
                if child is None:phase='exit'
                else:w=child;parity^=1;phase='entry'
            elif phase=='after_exit':
                i=first_descent(w)
                if i is None:self.done=True;raise StopIteration
                parent=list(w);parent[i],parent[i+1]=parent[i+1],parent[i]
                parent=tuple(parent)
                sibling=next_necklace_child(parent,i)
                if sibling is None:w=parent;parity^=1;phase='exit'
                else:w=sibling;phase='entry'
            elif phase=='entry':
                if parity==0:break
                phase='after_entry'
            else:
                if parity==1:break
                phase='after_exit'
        self.word=w;self.parity=parity
        return w


def forest_alphabet(sizes):
    """Canonical DPT alphabet/content from recursive-order preorder tokens.

Only child indices are sorted bottom-up. Subtree codes are STREAMED during
comparisons; full codes are retained only for roots, whose total length is
n. Insertion sorting compares each sibling pair at most once, for total
cost sum_v O(deg(v)*|T_v|)<=O(n^2), and O(n) working/output space.
"""
    n=len(sizes);children=[[] for _ in range(n)]
    for v in range(n):
        at=v+1;end=v+sizes[v]
        while at<end:
            children[v].append(at);at+=sizes[at]

    def stream(root):
        stack=[root]
        while stack:
            v=stack.pop();yield sizes[v]
            stack.extend(reversed(children[v]))

    def less(a,b):
        for x,y in zip(stream(a),stream(b)):
            if x!=y:return x<y
        return False  # equal first token implies equal code lengths.

    def insertion(nodes,key_less):
        for j in range(1,len(nodes)):
            x=nodes[j];i=j-1
            while i>=0 and key_less(x,nodes[i]):
                nodes[i+1]=nodes[i];i-=1
            nodes[i+1]=x

    for v in range(n-1,-1,-1):insertion(children[v],less)
    roots=[];at=0
    while at<n:roots.append(at);at+=sizes[at]
    codes=[tuple(stream(v)) for v in roots]
    insertion(codes,lambda x,y:x<y)
    alphabet=[];content=[]
    for code in codes:
        if alphabet and alphabet[-1]==code:content[-1]+=1
        else:alphabet.append(code);content.append(1)
    return tuple(alphabet),tuple(content)


class ConnectedIterator:
    """Connected size-n classes with (cycle length,depth) satisfying P."""
    def __init__(self,n,P=lambda k,h:True):
        self.n=n;self.P=P;self.pair=0;self.forest=None;self.necklace=None
        self.alphabet=();self.value=None;self.done=n<1

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy()
        result.forest=None if self.forest is None else self.forest.clone()
        result.necklace=None if self.necklace is None else self.necklace.clone()
        # alphabet and current output are immutable tuples with O(n) entries.
        return result

    def __iter__(self):return self

    def _alphabet(self,output):return forest_alphabet(output[0])

    def _necklaces(self,content):return NecklaceIterator(content)

    def _next_forest(self):
        while self.pair<self.n*self.n:
            k,h=divmod(self.pair,self.n);k+=1;self.pair+=1
            feasible=(h==0 and k==self.n) or (h>0 and k+h<=self.n)
            if feasible and self.P(k,h):return SnapshotForest(self.n,k,h)
        return None

    def __next__(self):
        if self.done:raise StopIteration
        while True:
            if self.necklace is not None:
                word=next(self.necklace,None)
                if word is not None:
                    self.value=tuple(self.alphabet[i] for i in word)
                    return self.value
                self.necklace=None
            if self.forest is not None:
                output=next(self.forest,None)
                if output is not None:
                    self.alphabet,content=self._alphabet(output)
                    self.necklace=self._necklaces(content)
                    continue
                self.forest=None
            self.forest=self._next_forest()
            if self.forest is None:self.done=True;raise StopIteration


class GraphIterator:
    """All size-n graph classes with every component satisfying common P.

Graph components are output in partition/counter order, not necessarily
lexicographic DPT order; each component is individually canonical. Sorting
the O(n)-size component output, if desired, also fits O(n^2) time/O(n) space.
"""
    def __init__(self,n,P=lambda k,h:True):
        self.n=n;self.P=P;self.partition=None;self.groups=[]
        self.started=False;self.done=False;self.value=None
        singles=[False]*(n+1);threshold=n+1
        for k in range(1,n+1):
            if P(k,0):singles[k]=True
            for h in range(1,n-k+1):
                if P(k,h):threshold=min(threshold,k+h)
        self.S=tuple(i for i in range(1,n+1) if singles[i] or i>=threshold)

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy()
        result.groups=[(i,[state.clone() for state in group]) for i,group in self.groups]
        return result

    def _new_group(self,i,multiplicity):
        first=self._new_connected(i);next(first)
        return [first]+[first.clone() for _ in range(multiplicity-1)]

    def _new_connected(self,i):return ConnectedIterator(i,self.P)

    def _first_partition(self):return first_partition(self.n,self.S)

    def _next_partition(self):return next_partition(self.partition,self.S)

    def _initialize_partition(self):
        self.groups=[]
        at=0
        while at<len(self.partition):
            i=self.partition[at];end=at+1
            while end<len(self.partition) and self.partition[end]==i:end+=1
            self.groups.append((i,self._new_group(i,end-at)));at=end

    def _output(self):
        self.value=tuple(state.value for _,group in self.groups for state in group)
        return self.value

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        if not self.started:
            self.started=True;self.partition=self._first_partition()
            if self.partition is None:self.done=True;raise StopIteration
            self._initialize_partition();return self._output()
        for g in range(len(self.groups)-1,-1,-1):
            _,group=self.groups[g]
            for at in range(len(group)-1,-1,-1):
                if next(group[at],None) is not None:
                    for later in range(at+1,len(group)):group[later]=group[at].clone()
                    for later in range(g+1,len(self.groups)):
                        i,old=self.groups[later]
                        self.groups[later]=(i,self._new_group(i,len(old)))
                    return self._output()
        self.partition=self._next_partition()
        if self.partition is None:self.done=True;raise StopIteration
        self._initialize_partition();return self._output()
