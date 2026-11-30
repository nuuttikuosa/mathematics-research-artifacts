"""Post-freeze partial-function CAT via sink forests times functional graphs.

Every output is the same ordinary mutable n-entry list; -1 denotes an undefined
target. No concatenation facade or per-visit full graph copy is used. The proof
depends on the separately audited actual-adjacency functional CAT iterator.
"""
from cfl_adjacency_cat import AdjacencyState
from cfl_all_functional_cat import _work
from weighted_word_dfs import TrackedTree


class PartialAdjacencyState:
    def __init__(self,n,stats=None):
        if n<0:raise ValueError('vertex count must be nonnegative')
        self.n=n
        self.targets=[-1]*n
        self.stats=stats
        self.forest_stats=None if stats is None else stats.setdefault('forest',{})
        self.function_stats=None if stats is None else stats.setdefault('functional',{})
        self.book=None if stats is None else stats.setdefault('bookkeeping',{})
        self.ended=False
        self._build_block(0)

    def _write_forest(self,changed):
        for vertex in range(max(2,changed),self.sink_vertices+2):
            parent=self.forest.parent[vertex]
            self.targets[vertex-2]=-1 if parent==1 else parent-2
            _work(self.book,'forest_target_writes')

    def _reset_function(self):
        self.functional=AdjacencyState(self.n-self.sink_vertices,self.function_stats,
                                       targets=self.targets,offset=self.sink_vertices)
        _work(self.book,'functional_resets')

    def _build_block(self,k):
        self.sink_vertices=k
        self.forest=TrackedTree(k+1,self.forest_stats)
        self._write_forest(1)
        self._reset_function()
        _work(self.book,'outer_blocks')
        _work(self.book,'outer_setup_cells',self.n+1)

    def advance(self):
        if self.ended:return False
        if self.functional.advance():return True
        if self.forest.advance():
            self._write_forest(self.forest.changed_start)
            self._reset_function()
            return True
        if self.sink_vertices==self.n:
            self.ended=True
            return False
        self._build_block(self.sink_vertices+1)
        return True


def generate(n,visit,stats=None):
    state=PartialAdjacencyState(n,stats)
    while True:
        _work(state.book,'outputs')
        visit(state.targets)
        if not state.advance():return stats
