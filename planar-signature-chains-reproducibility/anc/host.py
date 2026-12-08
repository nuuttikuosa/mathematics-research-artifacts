"""Host graph J for the fan realisation.
Cells: 'Q' = thin cell with tracks and its LEFT column path only (the right column edges belong to the
next cell's crossbar); ('E',q) = grid cell with left crossbar, plus two corner diagonals (optional).
J = cyclic concatenation of Y and a closing run Z = Q^z, so the top track cycle and the bottom
track cycle bound two faces x and y."""
import networkx as nx
from corr import E
def g(s,x,y): return ("g",s,x,y)
def add_cell(G,p,c,s,diag):
    if c=='Q':
        for i in range(1,p+1): G.add_edge(E(s,i),E(s+1,i))
        for i in range(1,p): G.add_edge(E(s,i),E(s,i+1))
        return
    q=c[1]
    for x in range(1,2*q+1):
        for y in range(1,2*q+1):
            if x<2*q: G.add_edge(g(s,x,y),g(s,x+1,y))
            if y<2*q: G.add_edge(g(s,x,y),g(s,x,y+1))
    for i in range(1,q+1): G.add_edge(E(s,i),g(s,1,2*i)); G.add_edge(E(s+1,i),g(s,2*q,2*i-1))
    for i in range(q+1,p+1): G.add_edge(E(s,i),E(s+1,i))
    for i in range(1,p): G.add_edge(E(s,i),E(s,i+1))
    if diag:
        G.add_edge(g(s,1,1),g(s,2,2)); G.add_edge(g(s,2*q,2*q),g(s,2*q-1,2*q-1))
def build_linear(p,cells,diag=True,offset=0):
    G=nx.Graph()
    for s,c in enumerate(cells): add_cell(G,p,c,s+offset,diag)
    for i in range(1,p+1): G.add_node(E(len(cells)+offset,i))
    return G
def build_host(p,cells,z=2,diag=True):
    N=len(cells); L=N+z
    G=build_linear(p,list(cells)+['Q']*z,diag)
    G=nx.relabel_nodes(G,{E(L,i):E(0,i) for i in range(1,p+1)})
    return G,N,L
