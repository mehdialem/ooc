"""Multiplicative group action on S_{n,w} and the resulting partition.

Alem-Karladani & Salehi (2010), Section III.

The units of Z_n, i.e. the integers 1 <= k <= n with gcd(k, n) = 1, form a
group Z_n^* of order phi(n) under multiplication mod n. Proposition 1: the map

    Z_n^* x S_{n,w} -> S_{n,w},   (k, X) -> kX = { k*x mod n : x in X }

is a group action. kX stays in S_{n,w}: it contains k*0 = 0, and it has w
distinct elements because k is invertible mod n.

Definition 6: X ~ Y when Y = kX for some k in Z_n^*. The equivalence classes
are the orbits [X] = { kX : k in Z_n^* }; together they form the orbit space
S_{n,w} / Z_n^*. Orbit-stabilizer gives |[X]| = phi(n) / |Stab(X)|, so every
class size divides phi(n). A class of size phi(n) is called complete,
otherwise incomplete.

Theorem 2 of the paper: this partition is the same as the spectral
classification (sequences whose circulant matrices have the same eigenvalues).

Theorem 1: for prime n the number of classes is given by Burnside's lemma;
see num_classes_prime().
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from math import comb, gcd

from ooc.correlation import max_autocorrelation
from ooc.sequence_space import Positions, SequenceSpace, cyclic_representative


def units(n: int) -> list[int]:
    """The multiplicative group Z_n^*, as a sorted list of its elements."""
    if n < 1:
        raise ValueError(f"n must be positive, got {n}")
    if n == 1:
        return [0]  # Z_1 = {0}; its only element is the identity.
    return [k for k in range(1, n) if gcd(k, n) == 1]


def euler_phi(n: int) -> int:
    """Euler's totient function phi(n) = |Z_n^*|."""
    return len(units(n))


def act(k: int, positions: Iterable[int], n: int) -> Positions:
    """The action of k in Z_n^* on a set of positions: sorted { k*x mod n }."""
    return tuple(sorted((k * x) % n for x in positions))


def orbit(positions: Sequence[int], n: int) -> list[Positions]:
    """All distinct images kX, k in Z_n^*, sorted lexicographically."""
    return sorted({act(k, positions, n) for k in units(n)})


def stabilizer(positions: Sequence[int], n: int) -> list[int]:
    """{ k in Z_n^* : kX = X }, a subgroup of Z_n^*."""
    x = tuple(sorted(positions))
    return [k for k in units(n) if act(k, x, n) == x]


@dataclass(frozen=True)
class MultiplicativeClass:
    """One orbit [X] of the multiplicative action.

    representative: the lexicographically smallest member.
    members: all members, sorted lexicographically.
    stabilizer: the subgroup of Z_n^* that fixes the representative.
    multipliers: for each member Y, the smallest k in Z_n^* with
        Y = k * representative. Theorems 4 and 5 use these multipliers to
        reduce cross-correlations to ones involving the representative.

    After MultiplicativePartition.remove_cyclic_shifts, sequences stand for
    codewords, and k * X means the cyclic representative of kX throughout.
    """

    n: int
    representative: Positions
    members: tuple[Positions, ...]
    stabilizer: tuple[int, ...]
    multipliers: dict[Positions, int] = field(repr=False, compare=False)

    @property
    def size(self) -> int:
        return len(self.members)

    @property
    def is_complete(self) -> bool:
        """True when the class has phi(n) members, i.e. a trivial stabilizer."""
        return len(self.stabilizer) == 1

    def __len__(self) -> int:
        return self.size

    def __iter__(self) -> Iterator[Positions]:
        return iter(self.members)

    def __contains__(self, item: object) -> bool:
        return item in self.multipliers


class MultiplicativePartition:
    """The orbit space S_{n,w} / Z_n^*: S_{n,w} split into multiplicative classes.

    Classes are ordered by their representatives, which are the
    lexicographically smallest members.

    >>> p = MultiplicativePartition(7, 3)
    >>> [c.representative for c in p]
    [(0, 1, 2), (0, 1, 3), (0, 1, 6)]
    >>> p.size_distribution()
    {6: 2, 3: 1}
    """

    def __init__(self, n: int, w: int) -> None:
        space = SequenceSpace(n, w)
        group = tuple(units(n))
        classes: list[MultiplicativeClass] = []
        seen: set[Positions] = set()

        # The space is enumerated in lexicographic order, so the first member
        # of each orbit that we meet is its smallest one.
        for x in space:
            if x in seen:
                continue
            multipliers: dict[Positions, int] = {}
            stab = []
            for k in group:
                y = act(k, x, n)
                multipliers.setdefault(y, k)
                if y == x:
                    stab.append(k)
            members = tuple(sorted(multipliers))
            classes.append(MultiplicativeClass(n, x, members, tuple(stab), multipliers))
            seen.update(members)

        self._init(space, group, classes, description=None)

    def _init(
        self,
        space: SequenceSpace,
        group: tuple[int, ...],
        classes: list[MultiplicativeClass],
        description: str | None,
    ) -> None:
        self.space = space
        self.n, self.w = space.n, space.w
        self.group = group
        self.classes = classes
        self.description = description
        # Autocorrelation threshold applied by filter_autocorrelation, if any.
        self.lambda_a: int | None = None
        # True when only one cyclic shift of each codeword is kept.
        self.cyclic_shifts_removed = False
        self._class_index = {
            y: i for i, c in enumerate(classes) for y in c.members
        }

    def _restricted(
        self, classes: list[MultiplicativeClass], description: str
    ) -> MultiplicativePartition:
        """A partition of the same space that keeps only the given classes."""
        sub = object.__new__(MultiplicativePartition)
        sub._init(self.space, self.group, classes, description)
        sub.lambda_a = self.lambda_a
        sub.cyclic_shifts_removed = self.cyclic_shifts_removed
        return sub

    def filter_autocorrelation(self, lambda_a: int) -> MultiplicativePartition:
        """Keep the classes whose sequences have out-of-phase autocorrelation <= lambda_a.

        By Theorem 3 the autocorrelation vector of kX is a multiplicative
        permutation of that of X: R_{kX}(k*tau) = R_X(tau). All members of a
        class therefore share the same maximum, and only the representative
        is computed. The result is again a MultiplicativePartition (of the
        surviving part of S_{n,w}), so summary(), size_distribution() and
        the other methods work on it.

        >>> p = MultiplicativePartition(7, 3).filter_autocorrelation(1)
        >>> [c.representative for c in p], p.num_sequences
        ([(0, 1, 3)], 6)
        """
        if lambda_a < 0:
            raise ValueError(f"lambda_a must be non-negative, got {lambda_a}")
        kept = [
            c for c in self.classes
            if max_autocorrelation(c.representative, self.n) <= lambda_a
        ]
        prefix = f"{self.description}, " if self.description else ""
        sub = self._restricted(kept, f"{prefix}lambda_a<={lambda_a}")
        sub.lambda_a = lambda_a if self.lambda_a is None else min(lambda_a, self.lambda_a)
        return sub

    def remove_cyclic_shifts(self) -> MultiplicativePartition:
        """Keep one cyclic shift of each codeword, and merge the classes accordingly.

        S_{n,w} holds up to w cyclic shifts of each codeword, usually in
        different classes. They have the same autocorrelation maximum and the
        same maximum cross-correlation with every sequence, so one of them,
        the cyclic representative, is enough for OOC design.

        A unit k maps the shifts of X onto the shifts of kX, so Z_n^* also acts
        on codewords, by X -> cyclic_representative(kX). The classes of the
        result are the orbits of this action. Each one replaces all the
        classes that contain a shift of its members.

        Use it after filter_autocorrelation, when fewer sequences are left.

        >>> p = MultiplicativePartition(7, 3).remove_cyclic_shifts()
        >>> [c.members for c in p]
        [((0, 1, 2), (0, 1, 4), (0, 2, 4)), ((0, 1, 3), (0, 1, 5))]
        """
        if self.cyclic_shifts_removed:
            return self
        classes: list[MultiplicativeClass] = []
        seen: set[Positions] = set()
        # Classes come in the order of their smallest members, so the first
        # one met in each merged class holds the smallest member of them all,
        # which is therefore its own cyclic representative.
        for c in self.classes:
            x = c.representative
            if cyclic_representative(x, self.n) in seen:
                continue
            multipliers: dict[Positions, int] = {}
            stab = []
            for k in self.group:
                y = cyclic_representative(act(k, x, self.n), self.n)
                multipliers.setdefault(y, k)
                if y == x:
                    stab.append(k)
            members = tuple(sorted(multipliers))
            classes.append(MultiplicativeClass(self.n, x, members, tuple(stab), multipliers))
            seen.update(members)
        prefix = f"{self.description}, " if self.description else ""
        sub = self._restricted(classes, f"{prefix}one shift per codeword")
        sub.cyclic_shifts_removed = True
        return sub

    @property
    def num_sequences(self) -> int:
        """Number of sequences covered by the classes in this partition."""
        return sum(c.size for c in self.classes)

    def sequences(self) -> Iterator[Positions]:
        """All sequences in this partition, class by class."""
        for c in self.classes:
            yield from c.members

    def __repr__(self) -> str:
        extra = f", {self.description}" if self.description else ""
        return f"MultiplicativePartition(n={self.n}, w={self.w}{extra})"

    def __len__(self) -> int:
        return len(self.classes)

    def __iter__(self) -> Iterator[MultiplicativeClass]:
        return iter(self.classes)

    def __getitem__(self, i: int) -> MultiplicativeClass:
        return self.classes[i]

    def class_of(self, positions: Sequence[int]) -> MultiplicativeClass:
        """The class that contains the given sequence."""
        return self.classes[self.class_index(positions)]

    def class_index(self, positions: Sequence[int]) -> int:
        key = tuple(positions)
        try:
            return self._class_index[key]
        except KeyError:
            raise ValueError(f"{key!r} is not in {self.space!r}") from None

    @property
    def complete(self) -> list[MultiplicativeClass]:
        return [c for c in self.classes if c.is_complete]

    @property
    def incomplete(self) -> list[MultiplicativeClass]:
        return [c for c in self.classes if not c.is_complete]

    def size_distribution(self) -> dict[int, int]:
        """{class size: number of classes of that size}, largest size first.

        This is the last column of the paper's Tables I-III, where
        sum(size * count) = |S_{n,w}|.
        """
        counts = Counter(c.size for c in self.classes)
        return dict(sorted(counts.items(), reverse=True))

    def summary(self) -> str:
        """One-line description in the form the paper uses in Section IV."""
        dist = ", ".join(f"{cnt}x{size}" for size, cnt in self.size_distribution().items())
        if self.description:
            head = (
                f"S_{{{self.n},{self.w}}} ({self.description}): "
                f"{self.num_sequences} of {len(self.space)} sequences"
            )
        else:
            head = f"S_{{{self.n},{self.w}}}: |S|={len(self.space)}"
        return (
            f"{head}, phi(n)={len(self.group)}, "
            f"{len(self)} classes ({len(self.complete)} complete, "
            f"{len(self.incomplete)} incomplete); sizes: {dist}"
        )


def _is_prime(n: int) -> bool:
    return n >= 2 and all(n % p for p in range(2, int(n**0.5) + 1))


def num_classes_prime(n: int, w: int) -> int:
    """Number of multiplicative classes of S_{n,w} for prime n (Theorem 1).

    From Burnside's lemma (Appendix A): Z_n^* is cyclic of order n-1. A
    multiplier k of order d != 1 fixes only 0 in Z_n, so it fixes X exactly
    when X minus {0} is a union of cosets of <k>, each of size d. That needs
    d | (w-1) and gives C((n-1)/d, (w-1)/d) fixed sets. Z_n^* has phi(d)
    elements of order d, so

        N = 1/(n-1) * sum over d | gcd(n-1, w-1) of phi(d) * C((n-1)/d, (w-1)/d).
    """
    if not _is_prime(n):
        raise ValueError(f"Theorem 1 needs prime n, got {n}")
    if not 1 <= w <= n:
        raise ValueError(f"need 1 <= w <= n, got n={n}, w={w}")
    g = gcd(n - 1, w - 1)
    total = sum(
        euler_phi(d) * comb((n - 1) // d, (w - 1) // d)
        for d in range(1, g + 1)
        if g % d == 0
    )
    q, r = divmod(total, n - 1)
    assert r == 0, "Burnside sum must be divisible by |G|"
    return q


def num_classes_burnside(n: int, w: int) -> int:
    """Number of classes for any n, by Burnside's lemma with brute-force fixed points.

    The number of orbits is the average number of fixed points over Z_n^*.
    Use this to cross-check MultiplicativePartition when n is not prime.
    """
    space = SequenceSpace(n, w)
    group = units(n)
    fixed = sum(1 for k in group for x in space if act(k, x, n) == x)
    return fixed // len(group)
