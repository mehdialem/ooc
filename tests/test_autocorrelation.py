import pytest

from ooc import (
    MultiplicativePartition,
    SequenceSpace,
    act,
    autocorrelation,
    cross_correlation,
    max_autocorrelation,
    positions_to_binary,
    units,
)


def brute_autocorrelation(positions, n):
    x = positions_to_binary(positions, n)
    return tuple(sum(x[i] * x[(i + t) % n] for i in range(n)) for t in range(n))


def brute_cross_correlation(a, b, n):
    x, y = positions_to_binary(a, n), positions_to_binary(b, n)
    return tuple(sum(x[i] * y[(i + t) % n] for i in range(n)) for t in range(n))


def test_paper_s73_patterns():
    # Section IV: [{0,1,2}] and [{0,1,6}] have pattern (3,2,1,0,0,1,2),
    # [{0,1,3}] has (3,1,1,1,1,1,1).
    assert autocorrelation((0, 1, 2), 7) == (3, 2, 1, 0, 0, 1, 2)
    assert autocorrelation((0, 1, 6), 7) == (3, 2, 1, 0, 0, 1, 2)
    assert autocorrelation((0, 1, 3), 7) == (3, 1, 1, 1, 1, 1, 1)


@pytest.mark.parametrize("n,w", [(7, 3), (10, 4), (13, 3)])
def test_autocorrelation_matches_definition(n, w):
    for x in SequenceSpace(n, w):
        assert autocorrelation(x, n) == brute_autocorrelation(x, n)


def test_cross_correlation_matches_definition():
    n = 11
    s = list(SequenceSpace(n, 3))
    for a in s[:10]:
        for b in s:
            assert cross_correlation(a, b, n) == brute_cross_correlation(a, b, n)
    assert cross_correlation((0, 1, 3), (0, 1, 3), 7) == autocorrelation((0, 1, 3), 7)


@pytest.mark.parametrize("n,w", [(12, 4), (13, 4), (16, 4)])
def test_theorem3(n, w):
    # R_{kX}(k*tau) = R_X(tau): the autocorrelation of kX is a
    # multiplicative permutation of that of X.
    for x in SequenceSpace(n, w):
        rx = autocorrelation(x, n)
        for k in units(n):
            rkx = autocorrelation(act(k, x, n), n)
            assert all(rkx[k * t % n] == rx[t] for t in range(n))


def test_filter_s73():
    # Section IV: for a (7,3,1)-OOC the search space is the single class
    # [{0,1,3}] with 6 sequences instead of all 15.
    p = MultiplicativePartition(7, 3).filter_autocorrelation(1)
    assert [c.representative for c in p] == [(0, 1, 3)]
    assert p.num_sequences == 6
    assert len(p.space) == 15
    assert MultiplicativePartition(7, 3).filter_autocorrelation(2).num_sequences == 15


def test_filter_s16_4():
    # Section IV: for a (16,4,1,2)-OOC only 6 classes survive lambda_a = 1;
    # all are complete, so 48 of the 455 sequences remain.
    p = MultiplicativePartition(16, 4).filter_autocorrelation(1)
    assert len(p) == 6
    assert all(c.is_complete for c in p)
    assert p.num_sequences == 48


def test_filter_s19_5():
    # Section IV: for lambda_a = 2, 109 complete and 2 incomplete classes
    # remain, with 1980 of the 3060 sequences.
    p = MultiplicativePartition(19, 5).filter_autocorrelation(2)
    assert len(p.complete) == 109
    assert len(p.incomplete) == 2
    assert p.num_sequences == 1980


@pytest.mark.parametrize("n,w,lam", [(12, 4, 1), (13, 4, 1), (16, 4, 2), (15, 5, 2)])
def test_filter_matches_checking_every_sequence(n, w, lam):
    p = MultiplicativePartition(n, w)
    kept = sorted(p.filter_autocorrelation(lam).sequences())
    expected = [x for x in p.space if max_autocorrelation(x, n) <= lam]
    assert kept == expected


def test_filtered_partition_api():
    full = MultiplicativePartition(16, 4)
    p = full.filter_autocorrelation(1)
    rep = p[0].representative
    assert p.class_of(rep) is p[0]
    with pytest.raises(ValueError):
        p.class_of((0, 1, 2, 3))  # in S_{16,4}, but filtered out
    assert "lambda_a<=1" in p.summary() and "48 of 455" in p.summary()
    # Filtering twice keeps the stricter threshold.
    assert full.filter_autocorrelation(2).filter_autocorrelation(1).num_sequences == 48
    with pytest.raises(ValueError):
        full.filter_autocorrelation(-1)
