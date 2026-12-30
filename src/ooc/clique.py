"""Maximum clique search on the compatibility graph, returning an optimal OOC.

Alem-Karladani & Salehi (2010), Section IV: an optimal (n, w, lambda_a,
lambda_c)-OOC is a maximum clique of the compatibility graph.

Solver: exact branch and bound with greedy colouring bounds (Tomita's MCQ /
MCS family), with vertex sets stored as Python ints used as bit sets. Vertices
are renumbered by decreasing degree so the colouring gives tight bounds.

Three speedups specific to this graph:

* Symmetry. Multiplying every sequence by the same unit k keeps all
  cross-correlations (Theorems 4 and 5), so it is an automorphism of the graph
  that maps each class onto itself. Take any clique, let C_i be the
  lowest-numbered class it meets and U = a*X_i a member of it. Multiplying the
  clique by a^{-1} gives a clique of the same size that contains the
  representative X_i and lies in classes C_i, C_{i+1}, ... So the search only
  starts from the class representatives X_i, each restricted to neighbours in
  classes >= i, instead of from every vertex.
* One shift per codeword. The cyclic shifts of a sequence have the same
  neighbours and are never joined to each other (for lambda_c < w), so the
  search would repeat the same work for each. construct_ooc keeps one shift
  only, with MultiplicativePartition.remove_cyclic_shifts. The symmetry above
  still holds, with the merged classes.
* Early stop. Once a clique reaches the Johnson bound J(n, w, max(lambda_a,
  lambda_c)), no larger OOC exists and the search stops.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field

from ooc.bounds import johnson_bound
from ooc.correlation import max_autocorrelation, max_cross_correlation
from ooc.cross_table import CrossCorrelationTable
from ooc.graph import CompatibilityGraph
from ooc.sequence_space import Positions, positions_to_binary


class _Done(Exception):
    """Raised to unwind the search when the upper bound is reached."""


class _Timeout(Exception):
    """Raised to unwind the search when the time limit is reached."""


class _CliqueSearch:
    """Branch and bound for a maximum clique in a graph given as bit-set adjacency lists.

    Only cliques larger than best_size are reported; start it at the size of
    a clique already known elsewhere to prune more.
    """

    def __init__(
        self,
        adjacency: list[int],
        best_size: int = 0,
        upper: int | None = None,
        deadline: float | None = None,
    ) -> None:
        self.adj = adjacency
        self.nonadj = [~a for a in adjacency]  # bit v is set: v is not its own neighbour
        self.best_size = best_size
        self.best: list[int] | None = None  # set when a clique > initial best_size is found
        self.upper = upper
        self.deadline = deadline
        self.nodes = 0

    def _color(self, p: int, kmin: int) -> tuple[list[int], list[int]]:
        """Greedy sequential colouring of the vertex set p.

        Returns the vertices whose colour exceeds kmin, in colour order, with
        their colour numbers. A clique inside p using only vertices up to
        position m has at most color[m] vertices; vertices with colour <= kmin
        cannot lead to a larger clique, so they are not returned (they stay
        in p for the subproblems).
        """
        nonadj = self.nonadj
        order: list[int] = []
        colors: list[int] = []
        k = 0
        while p:
            k += 1
            q = p
            while q:
                low = q & -q
                v = low.bit_length() - 1
                q &= nonadj[v]
                q ^= low
                p ^= low
                if k > kmin:
                    order.append(v)
                    colors.append(k)
        return order, colors

    def expand(self, r: list[int], p: int) -> None:
        self.nodes += 1
        if self.deadline is not None and self.nodes & 255 == 0 and _now() > self.deadline:
            raise _Timeout
        order, colors = self._color(p, self.best_size - len(r))
        adj = self.adj
        for idx in range(len(order) - 1, -1, -1):
            if len(r) + colors[idx] <= self.best_size:
                return
            v = order[idx]
            r.append(v)
            np_ = p & adj[v]
            if np_:
                self.expand(r, np_)
            elif len(r) > self.best_size:
                self._record(r)
            r.pop()
            p &= ~(1 << v)

    def _record(self, clique: list[int]) -> None:
        self.best = clique.copy()
        self.best_size = len(clique)
        if self.upper is not None and self.best_size >= self.upper:
            raise _Done


def _now() -> float:
    from time import perf_counter

    return perf_counter()


def _renumber_by_degree(adjacency: list[int]) -> tuple[list[int], list[int]]:
    """Relabel vertices by decreasing degree.

    Returns (order, new_adjacency), where order[new] = old vertex.
    """
    order = sorted(range(len(adjacency)), key=lambda v: -adjacency[v].bit_count())
    new_of = [0] * len(adjacency)
    for new, old in enumerate(order):
        new_of[old] = new
    new_adj = []
    for old in order:
        mask, m = adjacency[old], 0
        while mask:
            low = mask & -mask
            m |= 1 << new_of[low.bit_length() - 1]
            mask ^= low
        new_adj.append(m)
    return order, new_adj


def max_clique(adjacency: list[int], upper_bound: int | None = None) -> list[int]:
    """Maximum clique of any graph given as bit-set adjacency lists.

    adjacency[v] has bit u set when u and v are joined (no self-loops).
    Returns the vertex numbers of one maximum clique, sorted. If upper_bound is
    given, the search stops as soon as a clique of that size is found.
    """
    if not adjacency:
        return []
    order, adj = _renumber_by_degree(adjacency)
    search = _CliqueSearch(adj, best_size=0, upper=upper_bound)
    try:
        search.expand([], (1 << len(adj)) - 1)
    except _Done:
        pass
    return sorted(order[v] for v in (search.best or []))


@dataclass(frozen=True)
class OOC:
    """An (n, w, lambda_a, lambda_c) optical orthogonal code in set-theoretical form.

    lambda_a is None when the graph was built without an autocorrelation
    filter; then only the cross-correlation constraint is guaranteed.
    proven_optimal is True when the search was exhaustive (or reached the
    Johnson bound), so no larger code exists in the searched space.
    """

    n: int
    w: int
    lambda_a: int | None
    lambda_c: int
    codewords: tuple[Positions, ...]
    proven_optimal: bool = True
    search_nodes: int = field(default=0, compare=False)

    def __len__(self) -> int:
        return len(self.codewords)

    def __iter__(self) -> Iterator[Positions]:
        return iter(self.codewords)

    @property
    def size(self) -> int:
        return len(self.codewords)

    def binary(self) -> list[str]:
        """The codewords as 0-1 strings."""
        return ["".join(map(str, positions_to_binary(c, self.n))) for c in self.codewords]

    @property
    def max_autocorrelation(self) -> int:
        """Largest out-of-phase autocorrelation over all codewords, computed directly."""
        return max((max_autocorrelation(c, self.n) for c in self.codewords), default=0)

    @property
    def max_cross_correlation(self) -> int:
        """Largest cross-correlation over all pairs of codewords, computed directly."""
        cw = self.codewords
        return max(
            (max_cross_correlation(a, b, self.n) for i, a in enumerate(cw) for b in cw[i + 1:]),
            default=0,
        )

    def is_valid(self) -> bool:
        """Check both OOC constraints by direct computation."""
        auto_ok = self.lambda_a is None or self.max_autocorrelation <= self.lambda_a
        return auto_ok and self.max_cross_correlation <= self.lambda_c

    @property
    def johnson_bound(self) -> int | None:
        lam = self.lambda_c if self.lambda_a is None else max(self.lambda_a, self.lambda_c)
        if not 1 <= lam < self.w:
            return None
        return johnson_bound(self.n, self.w, lam)

    def __str__(self) -> str:
        la = "-" if self.lambda_a is None else self.lambda_a
        sets = ", ".join("{" + ",".join(map(str, c)) + "}" for c in self.codewords)
        return f"({self.n},{self.w},{la},{self.lambda_c})-OOC with {self.size} codewords: {sets}"


def find_optimal_ooc(
    graph: CompatibilityGraph,
    use_johnson_bound: bool = True,
    time_limit: float | None = None,
) -> OOC:
    """Maximum clique of the compatibility graph, returned as an OOC.

    See search_ooc; this takes the graph's table and lambda_c.
    """
    return search_ooc(graph.table, graph.lambda_c, use_johnson_bound, time_limit)


def search_ooc(
    table: CrossCorrelationTable,
    lambda_c: int,
    use_johnson_bound: bool = True,
    time_limit: float | None = None,
) -> OOC:
    """Maximum clique of the compatibility graph for lambda_c, returned as an OOC.

    Works from the cross-correlation table directly, so the full
    CompatibilityGraph does not have to be built. Uses the multiplicative symmetry (see the module docstring): for each
    class representative X_i the search runs on the subgraph induced by its
    neighbours in classes >= i. That subgraph is built straight from the
    cross-correlation table and renumbered by degree, so the bit sets are
    only as long as the neighbourhood.

    use_johnson_bound: stop as soon as the Johnson bound is reached.
    time_limit: seconds; when reached, the best code found so far is returned
        with proven_optimal=False.
    """
    import numpy as np

    p = table.partition
    lambda_a = p.lambda_a
    upper = None
    if use_johnson_bound:
        lam = lambda_c if lambda_a is None else max(lambda_a, lambda_c)
        if 1 <= lam < p.w:
            upper = johnson_bound(p.n, p.w, lam)
    deadline = None if time_limit is None else _now() + time_limit

    R, perm, cls, inv_mult, rep = table._R, table._perm, table._cls, table._inv_mult, table._rep
    num_classes = len(p.classes)

    # Candidates of each start: neighbours of X_i in classes >= i.
    cands = []
    for i in range(num_classes):
        r = rep[i]
        row = R[i, perm[inv_mult[r]]]  # = M(X_i, V) for every V, since inv_mult[r] is the identity
        ok = (row <= lambda_c) & (cls >= i)
        ok[r] = False
        cands.append(np.nonzero(ok)[0])

    best: list[int] = [int(rep[0])] if num_classes else []
    nodes = 0
    proven = True
    # Large neighbourhoods first: they are the most likely to hold big cliques.
    try:
        if upper is not None and len(best) >= upper:
            raise _Done
        for i in sorted(range(num_classes), key=lambda i: -len(cands[i])):
            cand = cands[i]
            if 1 + len(cand) <= len(best):
                continue
            # Induced subgraph on cand: M(U, V) = R[class(U), perm[a_U^{-1}, V]].
            vals = R[cls[cand][:, None], perm[inv_mult[cand][:, None], cand[None, :]]]
            joined = vals <= lambda_c
            np.fill_diagonal(joined, False)
            order = np.argsort(-joined.sum(axis=1), kind="stable")
            joined = joined[order][:, order]
            packed = np.packbits(joined, axis=1, bitorder="little")
            adj = [int.from_bytes(row.tobytes(), "little") for row in packed]

            search = _CliqueSearch(
                adj,
                best_size=len(best) - 1,
                upper=None if upper is None else upper - 1,
                deadline=deadline,
            )
            try:
                search.expand([], (1 << len(adj)) - 1)
            finally:
                nodes += search.nodes
                if search.best is not None:
                    best = [int(rep[i])] + [int(cand[order[v]]) for v in search.best]
    except _Done:
        pass
    except _Timeout:
        proven = False

    codewords = tuple(sorted(table.sequences[g] for g in best))
    return OOC(p.n, p.w, lambda_a, lambda_c, codewords, proven, nodes)


def construct_ooc(
    n: int,
    w: int,
    lambda_a: int,
    lambda_c: int | None = None,
    time_limit: float | None = None,
) -> OOC:
    """Whole pipeline: partition, autocorrelation filter, removal of cyclic shifts,
    cross-correlation table and maximum clique search. lambda_c defaults to lambda_a.

    time_limit (seconds) bounds the clique search; if it is reached the best
    code found so far is returned with proven_optimal=False.

    >>> ooc = construct_ooc(13, 3, 1)
    >>> ooc.size, ooc.is_valid()
    (2, True)
    """
    from ooc.multiplicative import MultiplicativePartition

    lambda_c = lambda_a if lambda_c is None else lambda_c
    p = MultiplicativePartition(n, w).filter_autocorrelation(lambda_a).remove_cyclic_shifts()
    return search_ooc(CrossCorrelationTable(p), lambda_c, time_limit=time_limit)
