import pytest

from ooc import (
    CrossCorrelationTable,
    MultiplicativePartition,
    act,
    construct_ooc,
    cyclic_representative,
    max_cross_correlation,
    search_ooc,
)


def shifts(x, n):
    return {tuple(sorted((a - s) % n for a in x)) for s in x}


@pytest.mark.parametrize("n,w", [(1, 1), (7, 3), (12, 4), (13, 4), (16, 4), (19, 5)])
def test_one_shift_of_every_codeword_is_kept(n, w):
    full = MultiplicativePartition(n, w)
    p = full.remove_cyclic_shifts()
    kept = list(p.sequences())
    assert len(set(kept)) == len(kept)
    covered = [s for x in kept for s in shifts(x, n)]
    assert sorted(covered) == sorted(full.sequences())  # each exactly once
    assert all(cyclic_representative(x, n) == x for x in kept)


@pytest.mark.parametrize("n,w", [(7, 3), (12, 4), (16, 4), (19, 5)])
def test_merged_classes_are_orbits(n, w):
    p = MultiplicativePartition(n, w).remove_cyclic_shifts()
    for c in p:
        assert c.representative == c.members[0]
        assert c.size * len(c.stabilizer) == len(p.group)
        for y, k in c.multipliers.items():
            assert cyclic_representative(act(k, c.representative, n), n) == y
        for x in c:
            for k in p.group:
                assert cyclic_representative(act(k, x, n), n) in c


def test_number_of_merged_classes():
    counts = {(7, 3): 2, (13, 4): 7, (16, 4): 25, (23, 5): 69}
    for (n, w), m in counts.items():
        assert len(MultiplicativePartition(n, w).remove_cyclic_shifts()) == m


def test_filter_and_removal_commute():
    p = MultiplicativePartition(16, 4)
    a = p.filter_autocorrelation(2).remove_cyclic_shifts()
    b = p.remove_cyclic_shifts().filter_autocorrelation(2)
    assert a.classes == b.classes
    assert a.lambda_a == b.lambda_a == 2
    assert a.cyclic_shifts_removed and b.cyclic_shifts_removed
    assert not p.cyclic_shifts_removed
    assert a.remove_cyclic_shifts() is a
    # Every codeword has w distinct shifts once lambda_a < w.
    assert 4 * a.num_sequences == p.filter_autocorrelation(2).num_sequences


@pytest.mark.parametrize(
    "n,w,lambda_a",
    [
        (7, 3, None),
        (12, 4, None),  # composite n, periodic sequences
        (16, 4, None),
        (16, 4, 1),
        (19, 5, 2),
        (67, 3, 1),     # n > 64: no bit masks
        (17, 14, None),  # position codes do not fit in 62 bits
        (7, 3, 0),      # nothing survives
    ],
)
def test_table_matches_direct_computation(n, w, lambda_a):
    p = MultiplicativePartition(n, w)
    if lambda_a is not None:
        p = p.filter_autocorrelation(lambda_a)
    t = CrossCorrelationTable(p.remove_cyclic_shifts())
    m = t.matrix()
    for g in range(0, len(t.sequences), max(1, len(t.sequences) // 60)):
        for h, v in enumerate(t.sequences):
            assert m[g, h] == max_cross_correlation(t.sequences[g], v, n)


@pytest.mark.parametrize("n", [9, 12, 13, 15, 16])
@pytest.mark.parametrize("w", [3, 4])
def test_code_sizes_do_not_change(n, w):
    for lambda_a in range(1, w):
        p = MultiplicativePartition(n, w).filter_autocorrelation(lambda_a)
        full, reduced = CrossCorrelationTable(p), CrossCorrelationTable(p.remove_cyclic_shifts())
        for lambda_c in range(1, min(w, 3)):
            a = search_ooc(full, lambda_c, time_limit=5)
            b = search_ooc(reduced, lambda_c, use_johnson_bound=False, time_limit=5)
            assert a.proven_optimal and b.proven_optimal
            assert a.size == b.size
            assert b.is_valid()


def test_construct_ooc_solves_23_4_2():
    # 1,496 sequences but only 374 codewords; out of reach with every shift kept.
    o = construct_ooc(23, 4, 2, time_limit=60)
    assert o.size == o.johnson_bound == 18
    assert o.proven_optimal and o.is_valid()
