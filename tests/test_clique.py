import random
from itertools import combinations

import pytest

from ooc import (
    CompatibilityGraph,
    CrossCorrelationTable,
    MultiplicativePartition,
    construct_ooc,
    find_optimal_ooc,
    max_clique,
)


def brute_clique_number(adj):
    n = len(adj)
    best = min(n, 1)
    for k in range(2, n + 1):
        if not any(
            all(adj[a] >> b & 1 for a, b in combinations(c, 2))
            for c in combinations(range(n), k)
        ):
            break
        best = k
    return best


def is_clique(adj, vs):
    return all(adj[a] >> b & 1 for a, b in combinations(vs, 2))


def random_graph(n, p, seed):
    rng = random.Random(seed)
    adj = [0] * n
    for a, b in combinations(range(n), 2):
        if rng.random() < p:
            adj[a] |= 1 << b
            adj[b] |= 1 << a
    return adj


@pytest.mark.parametrize("seed", range(30))
def test_max_clique_random_graphs(seed):
    rng = random.Random(seed)
    adj = random_graph(rng.randint(1, 16), rng.choice([0.2, 0.5, 0.8]), seed)
    c = max_clique(adj)
    assert is_clique(adj, c)
    assert len(c) == brute_clique_number(adj)


def test_max_clique_empty_and_edgeless():
    assert max_clique([]) == []
    assert len(max_clique([0, 0, 0])) == 1


def graph(n, w, la, lc):
    p = MultiplicativePartition(n, w).filter_autocorrelation(la)
    return CompatibilityGraph(CrossCorrelationTable(p), lc)


@pytest.mark.parametrize(
    "n,w,la,lc",
    [(13, 3, 1, 1), (16, 4, 1, 2), (16, 4, 1, 1), (15, 4, 2, 1), (12, 4, 2, 2), (21, 3, 1, 1)],
)
def test_symmetry_search_matches_plain_search(n, w, la, lc):
    # The class-representative search must find cliques as large as a plain
    # search over every vertex, with and without the Johnson-bound stop.
    g = graph(n, w, la, lc)
    plain = max_clique(g.adjacency)
    for use_bound in (True, False):
        ooc = find_optimal_ooc(g, use_johnson_bound=use_bound)
        assert ooc.size == len(plain)
        assert g.is_clique(list(ooc.codewords))
        assert ooc.is_valid()


def test_paper_codes():
    # Eq. (12): optimal (16,4,1,2)-OOC has 4 codewords (complete search).
    o = construct_ooc(16, 4, 1, 2)
    assert o.size == 4 and o.is_valid()
    assert o.max_autocorrelation <= 1 and o.max_cross_correlation <= 2
    # Without the Johnson-bound stop (J = 8 here, never reached anyway).
    assert find_optimal_ooc(graph(16, 4, 1, 2), use_johnson_bound=False).size == 4
    # Eq. (13): (19,5,2)-OOC with 4 codewords, equal to the Johnson bound.
    o = construct_ooc(19, 5, 2)
    assert o.size == 4 == o.johnson_bound and o.is_valid()
    # Section I: (13,3,1)-OOC with 2 codewords.
    assert construct_ooc(13, 3, 1).size == 2


def test_known_small_optima():
    # (7,3,1): one codeword. (25,4,1): one codeword although J = 2, a known
    # exception for (n,4,1)-OOCs.
    assert construct_ooc(7, 3, 1).size == 1
    o = construct_ooc(25, 4, 1)
    assert o.size == 1 and o.johnson_bound == 2


def test_ooc_object():
    o = construct_ooc(13, 3, 1)
    assert len(o) == 2 and list(o) == list(o.codewords)
    assert all(len(b) == 13 and b[0] == "1" and b.count("1") == 3 for b in o.binary())
    assert str(o).startswith("(13,3,1,1)-OOC with 2 codewords")


def test_time_limit_stops_search():
    from ooc.clique import _CliqueSearch, _Timeout

    adj = random_graph(200, 0.9, 1)
    search = _CliqueSearch(adj, deadline=0.0)  # deadline already passed
    with pytest.raises(_Timeout):
        search.expand([], (1 << len(adj)) - 1)
    assert search.nodes >= 256


def test_search_ooc_without_graph_matches_graph_search():
    from ooc import search_ooc

    g = graph(16, 4, 1, 2)
    a = search_ooc(g.table, 2)
    b = find_optimal_ooc(g)
    assert a == b and a.proven_optimal
