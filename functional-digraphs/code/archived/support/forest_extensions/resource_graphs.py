"""Joint n,K,m,H generation with O(n) delay and O(n) workspace.

K counts ALL cyclic vertices, m counts components. GlobalHeightIterator
imposes the global maximum depth H; ResourceIterator is its bound/exact
per-component auxiliary class. Outputs use recursive-order tree tokens.
No arbitrary additional common P restriction is claimed by this module.
"""
from fast_restricted_graphs import RecursiveConnectedIterator,FixedConnectedIterator
from snapshot_forest import SnapshotForest


class CycleBoundIterator(RecursiveConnectedIterator):
    """Connected n,k with depth <=h; no scan of empty (k,h) pairs."""
    def __init__(self,n,k,h):
        super().__init__(n)
        self.k=k;self.max_h=min(h,n-k)
        self.next_h=0 if n==k else 1
        self.done=not (n>=k>=1 and h>=0)

    def _next_forest(self):
        if self.next_h>self.max_h:return None
        h=self.next_h;self.next_h+=1
        return SnapshotForest(self.n,self.k,h)


def first_fixed_partition(total,count):
    if count==0:return () if total==0 else None
    return (1,)*(count-1)+(total-count+1,) if total>=count else None


def next_fixed_partition(p):
    R=0
    for i in range(len(p)-1,-1,-1):
        R+=p[i];s=p[i]+1;q=len(p)-i
        if q*s<=R:return p[:i]+(s,)*(q-1)+(R-(q-1)*s,)
    return None


class ResourceIterator:
    """Prescribed n vertices, K cyclic vertices, m components.

exact=False: every component has depth <=h.
exact=True: every component has depth exactly h.
"""
    def __init__(self,n,K,m,h,exact=False):
        self.n=n;self.K=K;self.m=m;self.h=h;self.exact=exact
        self.baseline=h if exact else 0
        self.remainder=n-K-m*self.baseline
        self.started=False;self.value=None;self.groups=[]
        self.p=None;self.weights=[];self.delta=[]
        self.done=not ((n==K==m==0 and h>=0) or
                       (1<=m<=K<=n and h>=0 and self.remainder>=0 and
                        (h>0 or n==K)))

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy()
        result.weights=self.weights.copy();result.delta=self.delta.copy()
        result.groups=[(i,k,[state.clone() for state in group]) for i,k,group in self.groups]
        return result

    def _weights(self):
        self.weights=[];at=0
        while at<len(self.p):
            end=at+1
            while end<len(self.p) and self.p[end]==self.p[at]:end+=1
            self.weights.extend(range(end-at,0,-1));at=end
        self.delta=[0]*len(self.weights)
        if self.delta:self.delta[-1]=self.remainder

    def _next_delta(self):
        remaining=self.delta[-1] if self.delta else 0
        for i in range(len(self.delta)-2,-1,-1):
            if remaining>=self.weights[i]:
                self.delta[i]+=1
                for j in range(i+1,len(self.delta)-1):self.delta[j]=0
                self.delta[-1]=remaining-self.weights[i]
                return True
            remaining+=self.weights[i]*self.delta[i]
        return False

    def _new_group(self,i,k,multiplicity):
        first=FixedConnectedIterator(i,k,self.h) if self.exact else CycleBoundIterator(i,k,self.h)
        next(first)
        return [first]+[first.clone() for _ in range(multiplicity-1)]

    def _initialize_structure(self):
        types=[];at=0
        while at<len(self.p):
            k=self.p[at];end=at+1
            while end<len(self.p) and self.p[end]==k:end+=1
            t=self.baseline
            for j in range(at,end):
                t+=self.delta[j];i=k+t
                if types and types[-1][:2]==(i,k):
                    old=types[-1];types[-1]=(i,k,old[2]+1)
                else:types.append((i,k,1))
            at=end
        self.groups=[(i,k,self._new_group(i,k,mult)) for i,k,mult in types]

    def _output(self):
        self.value=tuple(state.value for _,_,group in self.groups for state in group)
        return self.value

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        if not self.started:
            self.started=True;self.p=first_fixed_partition(self.K,self.m)
            self._weights();self._initialize_structure();return self._output()
        for g in range(len(self.groups)-1,-1,-1):
            _,_,group=self.groups[g]
            for at in range(len(group)-1,-1,-1):
                if next(group[at],None) is not None:
                    for later in range(at+1,len(group)):group[later]=group[at].clone()
                    for later in range(g+1,len(self.groups)):
                        i,k,old=self.groups[later]
                        self.groups[later]=(i,k,self._new_group(i,k,len(old)))
                    return self._output()
        if not self._next_delta():
            self.p=next_fixed_partition(self.p)
            if self.p is None:self.done=True;raise StopIteration
            self._weights()
        self._initialize_structure();return self._output()


class GlobalHeightIterator:
    """Prescribed n,K,m and exact GLOBAL depth H (nonempty graphs)."""
    def __init__(self,n,K,m,H):
        self.n=n;self.K=K;self.m=m;self.H=H;self.T=n-K
        self.started=False;self.value=None;self.low=None;self.high=None;self.split=None
        self.done=not (1<=m<=K<=n and H>=0 and
                       ((H==0 and n==K) or (H>0 and n-K>=H)))
        self.qmax=min(m,self.T//H) if H>0 else 0

    def clone(self):
        result=object.__new__(type(self));result.__dict__=self.__dict__.copy()
        result.low=None if self.low is None else self.low.clone()
        result.high=None if self.high is None else self.high.clone()
        return result

    def _first_for_q(self,q):
        if q>self.qmax:return None
        if q==self.m:return q,self.K,self.n
        r=q;s=r+self.T if self.H==1 else r+self.H*q
        return q,r,s

    def _next_split(self):
        q,r,s=self.split
        if q==self.m:return None
        if self.H>1 and s<r+self.T:return q,r,s+1
        if r<self.K-(self.m-q):
            r+=1;s=r+self.T if self.H==1 else r+self.H*q
            return q,r,s
        return self._first_for_q(q+1)

    def _initialize_split(self):
        q,r,s=self.split
        self.low=ResourceIterator(self.n-s,self.K-r,self.m-q,self.H-1,False)
        self.high=ResourceIterator(s,r,q,self.H,True)
        next(self.low);next(self.high)

    def _output(self):
        self.value=(self.low.value if self.low is not None else ())+self.high.value
        return self.value

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        if not self.started:
            self.started=True
            if self.H==0:
                self.high=ResourceIterator(self.n,self.K,self.m,0,True)
                next(self.high)
            else:
                self.split=self._first_for_q(1);self._initialize_split()
            return self._output()
        if next(self.high,None) is not None:return self._output()
        if self.H==0:self.done=True;raise StopIteration
        if next(self.low,None) is not None:
            q,r,s=self.split;self.high=ResourceIterator(s,r,q,self.H,True);next(self.high)
            return self._output()
        self.split=self._next_split()
        if self.split is None:self.done=True;raise StopIteration
        self._initialize_split();return self._output()
