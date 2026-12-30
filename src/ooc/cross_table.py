"""Cross-correlation values between all pairs of sequences, computing only the necessary ones.

Alem-Karladani & Salehi (2010), Section IV, Theorems 4 and 5.

Key fact: multiplying both sequences by the same unit k permutes their
cross-correlation vector,

    R_{kU,kV}(k*tau) = R_{U,V}(tau),

because a pair (a in U, b in V) with b - a = tau becomes (ka, kb) with
kb - ka = k*tau. Also R_{V,U}(tau) = R_{U,V}(-tau). So the maximum
cross-correlation M(U, V) = max_tau R_{U,V}(tau) satisfies

    M(kU, kV) = M(U, V)   and   M(U, V) = M(V, U).

Let X_i be the representative of class C_i, and U = a*X_i. Then
M(U, V) = M(X_i, a^{-1} V) (Theorems 4 and 5). So the table only needs the
rows R[i, V] = M(X_i, V) of the class representatives; every other value is
a lookup R[i, a^{-1} V].

Only part of R is computed:

* For V in a class C_j with j < i, M(X_i, V) is taken from row j by symmetry,
  without computation.
* Interclass, j > i: M(X_i, V) = M(X_i, hV) for h in Stab(X_i), so one value
  per Stab(X_i)-orbit on C_j is computed. When C_i is complete this is all
  |C_j| members, the count in the paper's Table V.
* Intraclass, j = i: on top of the stabilizer, M(X, kX) = M(X, k^{-1}X), so
  kX and k^{-1}X share one computation. For a complete class this roughly
  halves the paper's |C_i| - 1 (Table IV).

All of this also holds after MultiplicativePartition.remove_cyclic_shifts,
where kV stands for the kept cyclic shift of kV: M does not change when either
sequence is shifted.

Implementation: numpy arrays throughout. Sequences are numbered class by
class; perm[u, g] is the number of k_u * sequence g for the u-th unit k_u, and
the correlations of one representative against many sequences are computed
in one vectorised step.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from math import comb

import numpy as np

from ooc.multiplicative import MultiplicativePartition, act
from ooc.sequence_space import Positions, cyclic_representative


def _masks(pos: np.ndarray) -> np.ndarray:
    """Each row of positions as an n-bit mask (needs n <= 64)."""
    bits = np.left_shift(np.uint64(1), pos.astype(np.uint64))
    return np.bitwise_or.reduce(bits, axis=1) if pos.shape[1] else np.zeros(len(pos), np.uint64)


def _max_cross_correlations_masks(x: Sequence[int], vmasks: np.ndarray, n: int) -> np.ndarray:
    """max_tau R_{x,v}(tau) via bit masks: R_{x,v}(tau) = popcount((X + tau) & V)."""
    full = (1 << n) - 1
    xm = sum(1 << int(a) for a in x)
    out = np.zeros(len(vmasks), dtype=np.uint8)
    for tau in range(n):
        rot = ((xm << tau) | (xm >> (n - tau))) & full
        np.maximum(out, np.bitwise_count(vmasks & np.uint64(rot)), out=out)
    return out.astype(np.int8)


def _max_cross_correlations(x: np.ndarray, vs: np.ndarray, n: int) -> np.ndarray:
    """max_tau R_{x,v}(tau) for one position vector x against each row v of vs."""
    m, w = vs.shape
    out = np.empty(m, dtype=np.int8)
    chunk = max(1, (1 << 22) // (w * w))
    for s in range(0, m, chunk):
        block = vs[s:s + chunk]
        k = len(block)
        d = (block[:, None, :] - x[None, :, None]) % n          # k x w x w shifts
        d += (n * np.arange(k, dtype=np.int64))[:, None, None]
        counts = np.bincount(d.ravel(), minlength=k * n).reshape(k, n)
        out[s:s + k] = counts.max(axis=1)
    return out


class CrossCorrelationTable:
    """Maximum cross-correlation M(U, V) for every pair of sequences in a partition.

    Works on a full MultiplicativePartition or on a filtered one (for example
    after filter_autocorrelation). Only the necessary values are computed
    when the table is built; num_computed says how many, and computed[i, j]
    how many of them were for the class pair C_i x C_j (i <= j).

    >>> from ooc import MultiplicativePartition
    >>> t = CrossCorrelationTable(MultiplicativePartition(7, 3))
    >>> t.value((0, 1, 3), (0, 2, 6)), t.num_computed, t.num_pairs
    (3, 19, 105)
    """

    def __init__(self, partition: MultiplicativePartition) -> None:
        self.partition = partition
        self.n = n = partition.n
        w = partition.w
        classes = partition.classes
        self.sequences: list[Positions] = list(partition.sequences())
        self._index = {s: g for g, s in enumerate(self.sequences)}
        size, num_classes = len(self.sequences), len(classes)

        units = list(partition.group)
        unit_pos = {k: u for u, k in enumerate(units)}
        inv_unit = [unit_pos[pow(k, -1, n) if n > 1 else k] for k in units]

        sizes = np.array([c.size for c in classes], dtype=np.int64)
        self._offset = np.concatenate(([0], np.cumsum(sizes)))
        self._cls = np.repeat(np.arange(num_classes), sizes)
        self._rep = self._offset[:-1].copy()  # each class starts with its representative
        assert all(classes[i].members[0] == classes[i].representative for i in range(num_classes))

        # Unit index of a_g^{-1}, where sequence g = a_g * X_{class(g)}.
        mult = [c.multipliers[s] for c in classes for s in c.members]
        self._inv_mult = np.array([inv_unit[unit_pos[k]] for k in mult], dtype=np.int64)

        # perm[u, g] = index of units[u] * sequence g.
        pos = np.array(self.sequences, dtype=np.int64).reshape(size, w)
        self._pos = pos
        self._perm = self._permutations(pos, units, n, partition.cyclic_shifts_removed)

        # R[i, g] = M(X_i, sequence g).
        masks = _masks(pos) if n <= 64 else None
        R = np.zeros((num_classes, size), dtype=np.int8)
        computed = np.zeros((num_classes, num_classes), dtype=np.int64)
        perm, cls, rep, off = self._perm, self._cls, self._rep, self._offset
        for i, c in enumerate(classes):
            stab = np.array([unit_pos[h] for h in c.stabilizer], dtype=np.int64)
            r = rep[i]
            # Intraclass: members g != r of C_i; g = k X_i pairs with k^{-1} X_i.
            intra = np.arange(off[i] + 1, off[i + 1])
            swap = perm[self._inv_mult[intra], r]
            canon_intra = np.minimum(perm[stab][:, intra].min(axis=0), perm[stab][:, swap].min(axis=0))
            # Interclass: every sequence in classes after C_i, up to the stabilizer.
            inter = np.arange(off[i + 1], size)
            canon_inter = perm[stab][:, inter].min(axis=0) if len(stab) > 1 else inter
            targets = np.concatenate((intra, inter))
            canon = np.concatenate((canon_intra, canon_inter))
            uniq, inverse = np.unique(canon, return_inverse=True)
            if masks is not None:
                vals = _max_cross_correlations_masks(pos[r].tolist(), masks[uniq], n)
            else:
                vals = _max_cross_correlations(pos[r], pos[uniq], n)
            R[i, targets] = vals[inverse]
            R[i, r] = w  # M(X, X) = R_X(0) = w
            computed[i] = np.bincount(cls[uniq], minlength=num_classes)

        # Classes before C_i, by symmetry: for V = b X_j with j < i,
        # M(X_i, V) = M(X_j, b^{-1} X_i) = R[j, perm[b^{-1}, X_i]].
        for j in range(num_classes - 1):
            later = rep[j + 1:]
            members = np.arange(off[j], off[j + 1])
            idx = perm[self._inv_mult[members][None, :], later[:, None]]
            R[j + 1:, off[j]:off[j + 1]] = R[j][idx]

        self._R = R
        self.computed = computed
        self.num_computed = int(computed.sum())

    @staticmethod
    def _permutations(
        pos: np.ndarray, units: list[int], n: int, up_to_shift: bool = False
    ) -> np.ndarray:
        """perm[u, g] = index of units[u] * sequence g, found through a sorted code array.

        With up_to_shift, pos holds cyclic representatives, and the index is
        that of the cyclic representative of units[u] * sequence g.
        """
        size, w = pos.shape
        if size == 0:
            return np.zeros((len(units), 0), dtype=np.int64)
        if w * (n - 1).bit_length() <= 62:
            radix = np.int64(1) << (n - 1).bit_length()
            weights = radix ** np.arange(w - 1, -1, -1, dtype=np.int64)

            def encode(p: np.ndarray) -> np.ndarray:
                return np.sort(p, axis=1) @ weights

            def encode_image(p: np.ndarray) -> np.ndarray:
                if not up_to_shift:
                    return encode(p)
                # Codes sort like the position tuples, so the smallest code
                # over the shifts is that of the cyclic representative.
                code = encode((p - p[:, :1]) % n)
                for s in range(1, w):
                    np.minimum(code, encode((p - p[:, s:s + 1]) % n), out=code)
                return code

            codes = encode(pos)
            order = np.argsort(codes)
            sorted_codes = codes[order]
            perm = np.empty((len(units), size), dtype=np.int64)
            for u, k in enumerate(units):
                img = encode_image((pos * k) % n)
                perm[u] = order[np.searchsorted(sorted_codes, img)]
            return perm
        # Fallback for very long sequences: dictionary lookup.
        rows = pos.tolist()
        index = {tuple(row): g for g, row in enumerate(rows)}

        def image(k: int, row: list[int]) -> Positions:
            y = act(k, row, n)
            return cyclic_representative(y, n) if up_to_shift else y

        return np.array(
            [[index[image(k, row)] for row in rows] for k in units],
            dtype=np.int64,
        )

    def __repr__(self) -> str:
        return (
            f"CrossCorrelationTable({self.partition!r}: {self.num_computed} computed "
            f"for {self.num_pairs} pairs)"
        )

    @property
    def num_pairs(self) -> int:
        """Number of unordered pairs of distinct sequences, i.e. what a naive search computes."""
        return comb(len(self.sequences), 2)

    def _value_by_index(self, g: int, h: int) -> int:
        return int(self._R[self._cls[g], self._perm[self._inv_mult[g], h]])

    def rows(self, start: int, stop: int) -> np.ndarray:
        """Values M(U, V) for U = sequences[start:stop] and all V, as an int8 array."""
        g = np.arange(start, stop)
        return self._R[self._cls[g][:, None], self._perm[self._inv_mult[g]]]

    def value(self, u: Sequence[int], v: Sequence[int]) -> int:
        """Maximum cross-correlation max_tau R_{U,V}(tau) of two sequences.

        For u == v this is R_U(0) = w, as in max_cross_correlation.
        """
        try:
            g, h = self._index[tuple(u)], self._index[tuple(v)]
        except KeyError as e:
            raise ValueError(f"{e.args[0]!r} is not in {self.partition!r}") from None
        return self._value_by_index(g, h)

    def pairs(self) -> Iterator[tuple[Positions, Positions, int]]:
        """All unordered pairs (U, V, M(U, V)) of distinct sequences, by lookup only."""
        seqs = self.sequences
        for g in range(len(seqs)):
            row = self.rows(g, g + 1)[0]
            for h in range(g + 1, len(seqs)):
                yield seqs[g], seqs[h], int(row[h])

    def matrix(self) -> np.ndarray:
        """Symmetric matrix of M values, rows and columns in the order of self.sequences.

        The diagonal holds w. Needs len(sequences)^2 bytes of memory.
        """
        return self.rows(0, len(self.sequences))

    def reduced_values(self, i: int, j: int) -> dict[Positions, int]:
        """M(X_i, V) for every V in C_j: the table behind every pair in C_i x C_j.

        Like Tables IV and V of the paper, but with maximum values instead of
        full patterns.
        """
        a, b = self._offset[j], self._offset[j + 1]
        return dict(zip(self.partition.classes[j].members, self._R[i, a:b].tolist()))
