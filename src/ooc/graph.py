"""Compatibility graph for OOC construction.

Alem-Karladani & Salehi (2010), Section IV, example of the (16, 4, 1, 2)-OOC.

Each sequence that survives the autocorrelation filter is a vertex. Two
vertices are joined when their maximum cross-correlation is at most
lambda_c. A set of sequences is an (n, w, lambda_a, lambda_c)-OOC exactly when
it is a clique of this graph, so an optimal OOC is a maximum clique.

Cyclic shifts of one sequence that are all in S_{n,w} have cross-correlation
w > lambda_c, so they are never joined; an OOC never contains two shifts of
the same codeword.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence

import numpy as np

from ooc.cross_table import CrossCorrelationTable
from ooc.sequence_space import Positions


class CompatibilityGraph:
    """Graph on the sequences of a CrossCorrelationTable, with an edge when M(U, V) <= lambda_c.

    Vertex g is table.sequences[g]. Each vertex's neighbours are stored as a
    Python int used as a bit set (bit h set when g and h are joined), which
    keeps the graph small and makes clique search fast.

    >>> from ooc import MultiplicativePartition, CrossCorrelationTable
    >>> p = MultiplicativePartition(16, 4).filter_autocorrelation(1)
    >>> g = CompatibilityGraph(CrossCorrelationTable(p), lambda_c=2)
    >>> g.num_vertices
    48
    """

    def __init__(self, table: CrossCorrelationTable, lambda_c: int) -> None:
        if lambda_c < 0:
            raise ValueError(f"lambda_c must be non-negative, got {lambda_c}")
        self.table = table
        self.lambda_c = lambda_c
        self.vertices: list[Positions] = table.sequences
        self._index = {s: g for g, s in enumerate(self.vertices)}

        # Rows of the value matrix come from the table in chunks; each row is
        # thresholded and packed into a bit set (bit h = vertex h).
        size = len(self.vertices)
        adj: list[int] = []
        chunk = max(1, (1 << 25) // max(size, 1))
        for start in range(0, size, chunk):
            stop = min(start + chunk, size)
            joined = table.rows(start, stop) <= lambda_c
            joined[np.arange(stop - start), np.arange(start, stop)] = False  # no self-loops
            packed = np.packbits(joined, axis=1, bitorder="little")
            adj.extend(int.from_bytes(row.tobytes(), "little") for row in packed)
        self.adjacency: list[int] = adj

    def __repr__(self) -> str:
        p = self.table.partition
        return (
            f"CompatibilityGraph(n={p.n}, w={p.w}, lambda_c={self.lambda_c}: "
            f"{self.num_vertices} vertices, {self.num_edges} edges)"
        )

    @property
    def num_vertices(self) -> int:
        return len(self.vertices)

    @property
    def num_edges(self) -> int:
        return sum(a.bit_count() for a in self.adjacency) // 2

    @property
    def density(self) -> float:
        n = self.num_vertices
        return 2 * self.num_edges / (n * (n - 1)) if n > 1 else 0.0

    def index(self, u: Sequence[int]) -> int:
        try:
            return self._index[tuple(u)]
        except KeyError:
            raise ValueError(f"{tuple(u)!r} is not a vertex of {self!r}") from None

    def has_edge(self, u: Sequence[int], v: Sequence[int]) -> bool:
        return bool(self.adjacency[self.index(u)] >> self.index(v) & 1)

    def degree(self, u: Sequence[int]) -> int:
        return self.adjacency[self.index(u)].bit_count()

    def neighbors(self, u: Sequence[int]) -> list[Positions]:
        return [self.vertices[h] for h in _bits(self.adjacency[self.index(u)])]

    def edges(self) -> Iterator[tuple[Positions, Positions]]:
        for g, a in enumerate(self.adjacency):
            for h in _bits(a >> (g + 1) << (g + 1)):
                yield self.vertices[g], self.vertices[h]

    def is_clique(self, seqs: Sequence[Sequence[int]]) -> bool:
        """True when all the given sequences are pairwise joined, i.e. form a valid OOC."""
        idx = [self.index(s) for s in seqs]
        return all(self.adjacency[g] >> h & 1 for k, g in enumerate(idx) for h in idx[k + 1:])

    def to_networkx(self):
        """The graph as a networkx.Graph (needs networkx installed)."""
        import networkx as nx

        graph = nx.Graph()
        graph.add_nodes_from(self.vertices)
        graph.add_edges_from(self.edges())
        return graph


def _bits(mask: int) -> Iterator[int]:
    """Positions of the set bits of mask, lowest first."""
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low
