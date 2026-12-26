import pytest

from ooc import CrossCorrelationTable, MultiplicativePartition, max_cross_correlation


@pytest.mark.parametrize(
    "n,w,lambda_a",
    [
        (7, 3, None),
        (12, 4, None),   # composite n, many incomplete classes
        (13, 3, None),
        (15, 4, None),
        (16, 4, None),
        (16, 4, 1),      # filtered partition
        (13, 4, 2),
    ],
)
def test_every_pair_matches_direct_computation(n, w, lambda_a):
    p = MultiplicativePartition(n, w)
    if lambda_a is not None:
        p = p.filter_autocorrelation(lambda_a)
    t = CrossCorrelationTable(p)
    seqs = t.sequences
    m = t.matrix()
    for g, u in enumerate(seqs):
        for h, v in enumerate(seqs):
            assert m[g][h] == max_cross_correlation(u, v, n)
    for u, v, val in t.pairs():
        assert val == t.value(u, v) == t.value(v, u)


def test_fewer_computations_than_pairs():
    t = CrossCorrelationTable(MultiplicativePartition(16, 4).filter_autocorrelation(1))
    # 6 complete classes of size 8: 6 intraclass blocks and 15 interclass blocks.
    assert t.num_pairs == 48 * 47 // 2
    k = len(t.partition)
    assert all(t.computed[i, j] == 8 for i in range(k) for j in range(i + 1, k))
    assert all(t.computed[j, i] == 0 for i in range(k) for j in range(i + 1, k))
    assert t.num_computed < t.num_pairs / 6


def test_table_iv_intraclass_s13_3():
    # Table IV: the complete class [{0,1,4}] in S_{13,3} needs 11 patterns
    # (|C| - 1). k and k^{-1} give the same maximum, so 6 values are enough:
    # 5 pairs {k, k^{-1}} plus the involution k = 12.
    p = MultiplicativePartition(13, 3)
    t = CrossCorrelationTable(p)
    i = p.class_index((0, 1, 4))
    assert t.computed[(i, i)] == 6


def test_table_v_interclass_s13_3():
    # Table V: between the complete class [{0,1,6}] (12 members) and the
    # incomplete class [{0,1,12}] (6 members) only 6 values are needed.
    p = MultiplicativePartition(13, 3)
    t = CrossCorrelationTable(p)
    i, j = sorted([p.class_index((0, 1, 6)), p.class_index((0, 1, 12))])
    assert p[i].size * p[j].size == 72
    assert t.computed[(i, j)] == 6
    assert len(t.reduced_values(i, j)) == p[j].size


def test_value_rejects_unknown_sequence():
    t = CrossCorrelationTable(MultiplicativePartition(16, 4).filter_autocorrelation(1))
    with pytest.raises(ValueError):
        t.value((0, 1, 2, 3), t.sequences[0])


def test_mask_and_difference_kernels_agree():
    import numpy as np

    from ooc.cross_table import _masks, _max_cross_correlations, _max_cross_correlations_masks

    for n, w in [(13, 3), (31, 5), (64, 4)]:
        rng = np.random.default_rng(n)
        vs = np.sort(np.array([rng.choice(n, w, replace=False) for _ in range(300)]), axis=1)
        x = vs[0]
        a = _max_cross_correlations(x, vs, n)
        b = _max_cross_correlations_masks(x.tolist(), _masks(vs), n)
        assert (a == b).all()
        assert all(a[k] == max_cross_correlation(x, vs[k], n) for k in range(len(vs)))
