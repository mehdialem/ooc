from fractions import Fraction
from math import floor

import pytest

from ooc import johnson_bound


def reference(n, w, lam):
    # Direct transcription of Eq. (1) with exact fractions.
    x = Fraction(1)
    for i in range(lam, 0, -1):
        x = Fraction(floor(Fraction(n - i, w - i) * x))
    return floor(x / w)


def test_paper_values():
    assert johnson_bound(13, 3, 1) == 2    # Section I example
    assert johnson_bound(7, 3, 1) == 1     # S_{7,3}: single class, single codeword
    assert johnson_bound(19, 5, 2) == 4    # Eq. (13) is optimal
    assert johnson_bound(40, 4, 1) == 3    # Eq. (2), optimal (40,4,1)-OOC


def test_unequal_lambdas_use_maximum():
    assert johnson_bound(16, 4, 1, 2) == johnson_bound(16, 4, 2, 1) == johnson_bound(16, 4, 2)
    assert johnson_bound(19, 5, 2, 2) == johnson_bound(19, 5, 2)


@pytest.mark.parametrize("n", range(3, 60))
def test_matches_formula(n):
    for w in range(2, min(n, 8) + 1):
        for lam in range(1, w):
            assert johnson_bound(n, w, lam) == reference(n, w, lam)


def test_invalid():
    with pytest.raises(ValueError):
        johnson_bound(10, 3, 3)
    with pytest.raises(ValueError):
        johnson_bound(10, 3, 0)
    with pytest.raises(ValueError):
        johnson_bound(3, 4, 1)
