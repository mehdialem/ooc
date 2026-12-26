from itertools import combinations

import pytest

from ooc import (
    CompatibilityGraph,
    CrossCorrelationTable,
    MultiplicativePartition,
    max_cross_correlation,
)


def build(n, w, lambda_a, lambda_c):
    p = MultiplicativePartition(n, w).filter_autocorrelation(lambda_a)
    return CompatibilityGraph(CrossCorrelationTable(p), lambda_c)


@pytest.mark.parametrize("n,w,la,lc", [(16, 4, 1, 2), (16, 4, 1, 1), (13, 3, 1, 1), (12, 4, 2, 2), (15, 4, 2, 1)])
def test_edges_match_definition(n, w, la, lc):
    g = build(n, w, la, lc)
    expected = {
        (u, v) for u, v in combinations(g.vertices, 2)
        if max_cross_correlation(u, v, n) <= lc
    }
    assert set(g.edges()) == expected
    assert g.num_edges == len(expected)
    for u in g.vertices:
        assert not g.has_edge(u, u)
        assert g.degree(u) == len(g.neighbors(u))
        assert all(g.has_edge(v, u) for v in g.neighbors(u))


def test_s73_lambda1_has_no_edges():
    # The (7,3,1)-OOC has a single codeword (Johnson bound floor(6/6) = 1),
    # so no two sequences of [{0,1,3}] are compatible.
    g = build(7, 3, 1, 1)
    assert g.num_vertices == 6
    assert g.num_edges == 0


def test_cyclic_shifts_never_joined():
    # {0,1,3} and {0,2,6} are cyclic shifts in Z_7: M = w = 3 > lambda_c.
    g = build(7, 3, 2, 2)
    assert not g.has_edge((0, 1, 3), (0, 2, 6))


def test_s16_4_graph_size_and_clique_check():
    g = build(16, 4, 1, 2)
    assert g.num_vertices == 48
    u = g.vertices[0]
    nbrs = g.neighbors(u)
    assert g.is_clique([u, nbrs[0]])
    assert not g.is_clique([u, u])  # a vertex is not joined to itself
