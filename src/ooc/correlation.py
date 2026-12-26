"""Periodic auto- and cross-correlation of sequences in set-theoretical form.

Alem-Karladani & Salehi (2010), Definition 1 and Section IV.

For (0,1)-sequences x, y of length n the periodic correlations are

    autocorrelation   R_x(tau)    = sum_i x_i * x_{i+tau}
    cross-correlation R_{x,y}(tau) = sum_i x_i * y_{i+tau}     (indices mod n).

With X, Y the sets of positions of the 1s these become

    R_x(tau)    = |X ∩ (X - tau)|,     R_{x,y}(tau) = |X ∩ (Y - tau)|.

R_x(tau) is the number of ordered pairs (a, b) in X with b - a = tau (mod n),
so the whole vector comes from the w^2 pairwise differences of X.

An (n, w, lambda_a, lambda_c)-OOC needs R_x(tau) <= lambda_a for every
codeword and every tau != 0, and R_{x,y}(tau) <= lambda_c for every pair of
distinct codewords and every tau.
"""

from __future__ import annotations

from collections.abc import Sequence


def autocorrelation(positions: Sequence[int], n: int) -> tuple[int, ...]:
    """Periodic autocorrelation vector (R(0), ..., R(n-1)); R(0) is the weight.

    >>> autocorrelation((0, 1, 3), 7)
    (3, 1, 1, 1, 1, 1, 1)
    >>> autocorrelation((0, 1, 2), 7)
    (3, 2, 1, 0, 0, 1, 2)
    """
    r = [0] * n
    for a in positions:
        for b in positions:
            r[(b - a) % n] += 1
    return tuple(r)


def max_autocorrelation(positions: Sequence[int], n: int) -> int:
    """Largest out-of-phase autocorrelation, max over tau != 0 of R(tau).

    A sequence meets the OOC autocorrelation constraint lambda_a exactly when
    this value is <= lambda_a. Returns 0 when there is no shift (n == 1).
    """
    return max(autocorrelation(positions, n)[1:], default=0)


def cross_correlation(x: Sequence[int], y: Sequence[int], n: int) -> tuple[int, ...]:
    """Periodic cross-correlation vector (R_{x,y}(0), ..., R_{x,y}(n-1)).

    R_{x,y}(tau) = |X ∩ (Y - tau)|, the number of pairs (a in X, b in Y) with
    b - a = tau (mod n).
    """
    r = [0] * n
    for a in x:
        for b in y:
            r[(b - a) % n] += 1
    return tuple(r)


def max_cross_correlation(x: Sequence[int], y: Sequence[int], n: int) -> int:
    """Largest cross-correlation over all shifts tau."""
    return max(cross_correlation(x, y, n))
