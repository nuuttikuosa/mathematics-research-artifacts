"""Reconstruct the two Rule 5.1 pieces described in Section 5."""

import sys

import networkx as nx

from check_host import boundary_edges, compressed_cells, faces_of
from corr import E
from host import build_host, g


def edge(a, b):
    return frozenset((a, b))


def disc_edges(graph, faces, noose, seed):
    assert len(noose) == len(set(noose)) == 6
    boundary = boundary_edges(noose)
    radial_edges = {edge(vertex, ("F", i)) for i, face in enumerate(faces)
                    for vertex in face}
    assert boundary <= radial_edges
    dual = nx.Graph()
    dual.add_nodes_from(edge(a, b) for a, b in graph.edges)
    for i, face in enumerate(faces):
        for j, vertex in enumerate(face):
            if edge(vertex, ("F", i)) not in boundary:
                dual.add_edge(edge(face[j - 1], vertex),
                              edge(vertex, face[(j + 1) % len(face)]))
    assert nx.number_connected_components(dual) == 2
    return nx.node_connected_component(dual, seed)


def run(p):
    cells, _ = compressed_cells(p)
    graph, _, circumference = build_host(p, cells)
    planar, embedding = nx.check_planarity(graph)
    assert planar
    faces = faces_of(embedding)
    perimeters = [boundary_edges(face) for face in faces]
    top_seam_vertices = {E(s, 1) for s in range(circumference)}
    x, = [("F", i) for i, face in enumerate(faces) if top_seam_vertices <= set(face)]
    checked = 0
    for s, cell in enumerate(cells):
        if cell == "Q":
            continue
        v, a, u, c = (g(s, i, j) for i, j in ((1, 1), (1, 2), (2, 1), (2, 2)))
        f, = [("F", i) for i, ring in enumerate(perimeters) if len(ring) == 4 and edge(a, c) in ring]
        h, = [("F", i) for i, ring in enumerate(perimeters) if len(ring) == 4 and edge(u, c) in ring]
        triangle_face, = [("F", i) for i, face in enumerate(faces) if set(face) == {v, u, c}]
        triangle = disc_edges(graph, faces, [v, x, a, f, c, triangle_face], edge(v, a))
        corner = disc_edges(graph, faces, [a, x, u, h, c, f], edge(v, a))
        assert triangle == {edge(v, a), edge(a, c), edge(c, v)}
        assert corner == triangle | {edge(v, u), edge(u, c)}
        assert set(graph[v]) == {a, u, c}
        piece = graph.edge_subgraph(tuple(pair) for pair in corner)
        minor = nx.contracted_nodes(piece, a, v, self_loops=False)
        assert set(minor) == {a, u, c} and minor.number_of_edges() == 3
        checked += 1
    print(f"p={p}: verified the two Rule 5.1 noose pieces in all {checked} grid cells")


if __name__ == "__main__":
    for p in map(int, sys.argv[1:]):
        run(p)
