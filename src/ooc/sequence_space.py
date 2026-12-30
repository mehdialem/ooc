"""The reference set S_{n,w} of constant-weight (0,1)-sequences.

Alem-Karladani & Salehi, "Spectral Classification and Multiplicative
Partitioning of Constant-Weight Sequences Based on Circulant Matrix
Representation of Optical Orthogonal Codes", IEEE Trans. IT 56(9), 2010,
Section I, Eqs. (3)-(4).

Every cyclic shift of an OOC codeword represents the same codeword, so each
codeword can be shifted so that its first chip is 1. The search space for any
(n, w, lambda_a, lambda_c)-OOC design is therefore

    S_{n,w} = { x = (x_0, ..., x_{n-1}) in {0,1}^n : sum(x) = w, x_0 = 1 }.

Its set-theoretical representation is the collection of all w-subsets of Z_n
that contain 0, so |S_{n,w}| = C(n-1, w-1).

In this module a sequence is stored in its set-theoretical form: a sorted
tuple of the positions of its 1s, always starting with 0. For example, the
binary sequence 1101000 (n = 7) is (0, 1, 3).
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Sequence
from itertools import combinations
from math import comb

Positions = tuple[int, ...]
"""Set-theoretical representation: sorted positions of the 1s, starting at 0."""

Binary = tuple[int, ...]
"""Binary representation: (x_0, ..., x_{n-1}) with entries 0 or 1."""


def positions_to_binary(positions: Iterable[int], n: int) -> Binary:
    """Turn a set of positions in Z_n into a length-n (0,1)-tuple."""
    x = [0] * n
    for p in positions:
        if not 0 <= p < n:
            raise ValueError(f"position {p} outside Z_{n}")
        x[p] = 1
    return tuple(x)


def binary_to_positions(x: Sequence[int]) -> Positions:
    """Turn a (0,1)-sequence into the sorted tuple of positions of its 1s."""
    if any(b not in (0, 1) for b in x):
        raise ValueError(f"not a (0,1)-sequence: {x!r}")
    return tuple(i for i, b in enumerate(x) if b)


def cyclic_representative(positions: Sequence[int], n: int) -> Positions:
    """The lexicographically smallest cyclic shift that has a 1 at position 0.

    Two sequences in S_{n,w} are cyclic shifts of each other, i.e. the same
    OOC codeword, exactly when they have the same cyclic representative.

    >>> [cyclic_representative(x, 7) for x in [(0, 1, 3), (0, 2, 6), (0, 4, 5)]]
    [(0, 1, 3), (0, 1, 3), (0, 1, 3)]
    """
    return min(
        (tuple(sorted((x - s) % n for x in positions)) for s in positions), default=()
    )


class SequenceSpace:
    """The set S_{n,w}, enumerated in lexicographic order of its position tuples.

    Supports len(), iteration, membership tests, and rank/unrank, which give a
    bijection between S_{n,w} and range(len(space)). Later steps (classes,
    correlation graphs) can use the rank as a compact integer index.

    >>> s = SequenceSpace(7, 3)
    >>> len(s)
    15
    >>> list(s)[:3]
    [(0, 1, 2), (0, 1, 3), (0, 1, 4)]
    """

    def __init__(self, n: int, w: int) -> None:
        if not (isinstance(n, int) and isinstance(w, int)):
            raise TypeError("n and w must be integers")
        if not 1 <= w <= n:
            raise ValueError(f"need 1 <= w <= n, got n={n}, w={w}")
        self.n = n
        self.w = w

    def __repr__(self) -> str:
        return f"SequenceSpace(n={self.n}, w={self.w})"

    def __len__(self) -> int:
        return comb(self.n - 1, self.w - 1)

    def __iter__(self) -> Iterator[Positions]:
        for rest in combinations(range(1, self.n), self.w - 1):
            yield (0, *rest)

    def __contains__(self, item: object) -> bool:
        try:
            positions = tuple(item)  # type: ignore[arg-type]
        except TypeError:
            return False
        return (
            len(positions) == self.w
            and positions[0] == 0
            and all(isinstance(p, int) for p in positions)
            and all(a < b for a, b in zip(positions, positions[1:]))
            and positions[-1] < self.n
        )

    def binary(self) -> Iterator[Binary]:
        """Iterate over S_{n,w} in binary form, in the same order as iteration."""
        for positions in self:
            yield positions_to_binary(positions, self.n)

    def rank(self, positions: Sequence[int]) -> int:
        """Index of a sequence in the lexicographic enumeration of S_{n,w}."""
        positions = tuple(positions)
        if positions not in self:
            raise ValueError(f"{positions!r} is not in {self!r}")
        # Drop the fixed 0 and rank the remaining (w-1)-subset of {1, ..., n-1}
        # lexicographically: count the subsets that come before it.
        m, k = self.n - 1, self.w - 1
        r, prev = 0, 0
        for i, p in enumerate(positions[1:]):
            for q in range(prev + 1, p):
                r += comb(m - q, k - i - 1)
            prev = p
        return r

    def unrank(self, r: int) -> Positions:
        """Inverse of rank()."""
        if not 0 <= r < len(self):
            raise IndexError(f"rank {r} out of range for {self!r}")
        m, k = self.n - 1, self.w - 1
        out = [0]
        q = 1
        for i in range(k):
            while True:
                block = comb(m - q, k - i - 1)
                if r < block:
                    break
                r -= block
                q += 1
            out.append(q)
            q += 1
        return tuple(out)
