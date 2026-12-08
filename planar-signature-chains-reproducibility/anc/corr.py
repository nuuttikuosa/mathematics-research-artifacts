"""Independent reconstruction of the corridor of 'Quadratic Signature Chains in Planar Corridors'.
Built only from the text of main.tex (verify.py not read)."""
import networkx as nx
def E(s,i): return ("e",s,i)
def build(p, B, upto=None):
    """Cells: Q^B, then for q=2..p-2: E_q, Q^B. Returns graph, list of cells (kind,q,seam_left)."""
    G=nx.Graph(); cells=[]; s=0
    def addQ():
        nonlocal s
        for i in range(1,p+1):
            G.add_edge(E(s,i),E(s+1,i))
            if i<p: G.add_edge(E(s,i),E(s,i+1)); G.add_edge(E(s+1,i),E(s+1,i+1))
        cells.append(("Q",None,s)); s+=1
    def addE(q):
        nonlocal s
        g=lambda x,y:("g",s,x,y)
        for x in range(1,2*q+1):
            for y in range(1,2*q+1):
                if x<2*q: G.add_edge(g(x,y),g(x+1,y))
                if y<2*q: G.add_edge(g(x,y),g(x,y+1))
        for i in range(1,q+1):
            G.add_edge(E(s,i),g(1,2*i)); G.add_edge(E(s+1,i),g(2*q,2*i-1))
        for i in range(q+1,p+1): G.add_edge(E(s,i),E(s+1,i))
        for i in range(1,p): G.add_edge(E(s,i),E(s,i+1))          # left crossbar path
        for i in range(1,p+1): G.add_node(E(s+1,i))
        cells.append(("E",q,s)); s+=1
    for _ in range(B): addQ()
    for q in range(2,p-1):
        if upto is not None and q>upto: break
        addE(q)
        for _ in range(B): addQ()
    return G,cells,s
def tracks(G,cells,p):
    T={i:[E(0,i)] for i in range(1,p+1)}
    for kind,q,s in cells:
        for i in range(1,p+1):
            if kind=="E" and i<=q:
                T[i]+= [("g",s,x,2*i) for x in range(1,2*q+1)]+[("g",s,2*q,2*i-1)]
            T[i].append(E(s+1,i))
    return T
def torso(G,U):
    U=set(U); H=nx.Graph(); H.add_nodes_from(U)
    H.add_edges_from((a,b) for a,b in G.edges() if a in U and b in U)
    for K in nx.connected_components(G.subgraph(set(G)-U)):
        N=set().union(*(set(G[v]) for v in K))-K
        N=list(N); H.add_edges_from((N[a],N[b]) for a in range(len(N)) for b in range(a+1,len(N)))
    return H
def check_path_dec(H,bags,limit):
    seen={}; 
    for idx,b in enumerate(bags):
        for v in b: seen.setdefault(v,[]).append(idx)
    assert set(seen)==set(H.nodes()), "vertex missing"
    for v,occ in seen.items(): assert occ==list(range(occ[0],occ[-1]+1)), ("not contiguous",v)
    bs=[set(b) for b in bags]
    for a,b in H.edges(): assert any(a in x and b in x for x in bs), ("edge uncovered",a,b)
    return max(len(b) for b in bags)
