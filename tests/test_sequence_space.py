from math import comb

import pytest

from ooc import SequenceSpace, binary_to_positions, positions_to_binary


def test_paper_example_s73():
    # Eq. (4): the reference set for a (7,3,1)-OOC has 15 sequences.
    s = SequenceSpace(7, 3)
    expected = [
        (0, 1, 2), (0, 1, 3), (0, 1, 4), (0, 1, 5), (0, 1, 6),
        (0, 2, 3), (0, 2, 4), (0, 2, 5), (0, 2, 6),
        (0, 3, 4), (0, 3, 5), (0, 3, 6),
        (0, 4, 5), (0, 4, 6),
        (0, 5, 6),
    ]
    assert list(s) == expected
    assert len(s) == 15


@pytest.mark.parametrize("n,w", [(1, 1), (5, 1), (5, 5), (13, 3), (16, 4), (19, 5)])
def test_size_matches_binomial(n, w):
    s = SequenceSpace(n, w)
    items = list(s)
    assert len(items) == len(s) == comb(n - 1, w - 1)
    assert len(set(items)) == len(items)


def test_paper_sizes():
    # Values quoted in Section IV.
    assert len(SequenceSpace(16, 4)) == 455
    assert len(SequenceSpace(19, 5)) == 3060


def test_binary_form_has_weight_and_leading_one():
    s = SequenceSpace(10, 4)
    for x in s.binary():
        assert len(x) == 10 and sum(x) == 4 and x[0] == 1


def test_conversions_roundtrip():
    assert positions_to_binary((0, 1, 3), 7) == (1, 1, 0, 1, 0, 0, 0)
    assert binary_to_positions((1, 1, 0, 1, 0, 0, 0)) == (0, 1, 3)
    for p in SequenceSpace(9, 3):
        assert binary_to_positions(positions_to_binary(p, 9)) == p


@pytest.mark.parametrize("n,w", [(1, 1), (7, 3), (12, 4), (16, 4), (9, 9)])
def test_rank_unrank(n, w):
    s = SequenceSpace(n, w)
    for i, p in enumerate(s):
        assert s.rank(p) == i
        assert s.unrank(i) == p


def test_membership():
    s = SequenceSpace(7, 3)
    assert (0, 1, 3) in s
    assert (1, 2, 3) not in s      # does not start with 0
    assert (0, 3, 1) not in s      # not sorted
    assert (0, 1, 7) not in s      # outside Z_7
    assert (0, 1) not in s         # wrong weight
    assert 5 not in s


def test_invalid_parameters():
    with pytest.raises(ValueError):
        SequenceSpace(3, 0)
    with pytest.raises(ValueError):
        SequenceSpace(3, 4)
    with pytest.raises(IndexError):
        SequenceSpace(7, 3).unrank(15)
