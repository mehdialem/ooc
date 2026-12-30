"""Plots of the compatibility graph (needs matplotlib).

draw_graph: node-link drawing on a circle, vertices grouped and coloured by
    multiplicative class. Readable up to about a hundred vertices.
draw_adjacency: the adjacency matrix as an image, rows and columns grouped by
    class, with class boundaries marked. Works for thousands of vertices.
draw_class_matrix: one cell per pair of classes, coloured by the share of
    compatible sequence pairs between them. The clearest view of large graphs.

Both can highlight a set of codewords, e.g. a clique found later.
"""

from __future__ import annotations

from collections.abc import Sequence
from math import cos, pi, sin

from ooc.graph import CompatibilityGraph, _bits


def _parameters(g: CompatibilityGraph) -> str:
    """The code parameters for a plot title; lambda_a only if an autocorrelation filter was used."""
    p = g.table.partition
    auto = "" if p.lambda_a is None else rf"$\lambda_a={p.lambda_a}$, "
    return rf"$n={p.n}$, $w={p.w}$, {auto}$\lambda_c={g.lambda_c}$"


def _class_layout(g: CompatibilityGraph, gap: float = 0.6):
    """Angles on the unit circle: classes as arcs, separated by gaps of `gap` vertex widths."""
    p = g.table.partition
    sizes = [c.size for c in p.classes]
    slots = sum(sizes) + gap * len(sizes)
    pos, cls = [], []
    t = 0.0
    for i, s in enumerate(sizes):
        for _ in range(s):
            a = 2 * pi * t / slots + pi / 2
            pos.append((cos(a), sin(a)))
            cls.append(i)
            t += 1
        t += gap
    return pos, cls


def _class_colors(num_classes: int):
    import matplotlib.pyplot as plt

    cmap = plt.get_cmap("tab10" if num_classes <= 10 else "tab20")
    return [cmap(i % cmap.N) for i in range(num_classes)]


def draw_graph(
    g: CompatibilityGraph,
    highlight: Sequence[Sequence[int]] = (),
    labels: bool | None = None,
    ax=None,
):
    """Draw the graph on a circle, grouped and coloured by multiplicative class.

    highlight: sequences to emphasise (e.g. the codewords of an OOC); their
        mutual edges are drawn in black.
    labels: write each vertex's positions next to it. Default: only when the
        graph has at most 60 vertices.
    Returns the matplotlib Axes.
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D

    if ax is None:
        _, ax = plt.subplots(figsize=(10, 10))
    pos, cls = _class_layout(g)
    p = g.table.partition
    colors = _class_colors(len(p.classes))
    marked = {g.index(s) for s in highlight}

    segments = [
        (pos[a], pos[b])
        for a, mask in enumerate(g.adjacency)
        for b in _bits(mask >> (a + 1) << (a + 1))
    ]
    alpha = max(0.03, min(0.5, 60 / max(len(segments), 1) ** 0.75))
    ax.add_collection(LineCollection(segments, colors="0.5", linewidths=0.6, alpha=alpha, zorder=1))
    if marked:
        hl = [(pos[a], pos[b]) for a in marked for b in marked if a < b and g.adjacency[a] >> b & 1]
        ax.add_collection(LineCollection(hl, colors="black", linewidths=2.2, zorder=2))

    size = max(8, min(80, 4000 / max(g.num_vertices, 1)))
    xs, ys = zip(*pos) if pos else ((), ())
    ax.scatter(xs, ys, s=size, c=[colors[c] for c in cls], edgecolors="white", linewidths=0.5, zorder=3)
    if marked:
        ax.scatter([pos[a][0] for a in marked], [pos[a][1] for a in marked],
                   s=size * 3, facecolors="none", edgecolors="black", linewidths=2, zorder=4)

    if labels is None:
        labels = g.num_vertices <= 60
    if labels:
        for (x, y), s in zip(pos, g.vertices):
            # Labels at the sides grow outwards, so they do not cover their vertex.
            ha = "left" if x > 0.3 else "right" if x < -0.3 else "center"
            ax.text(1.06 * x, 1.06 * y, ",".join(map(str, s)), fontsize=6,
                    ha=ha, va="center", rotation=0)

    if len(p.classes) <= 20:
        handles = [
            Line2D([], [], marker="o", ls="", color=colors[i],
                   label=f"[{','.join(map(str, c.representative))}]  size {c.size}")
            for i, c in enumerate(p.classes)
        ]
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.0, 1.0),
                  fontsize=8, title="class [representative]", frameon=False)

    ax.set_title(
        f"Compatibility graph ({_parameters(g)}): "
        f"{g.num_vertices} vertices, {g.num_edges} edges"
    )
    ax.set_aspect("equal")
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.25, 1.25)
    ax.axis("off")
    return ax


def draw_adjacency(
    g: CompatibilityGraph,
    highlight: Sequence[Sequence[int]] = (),
    ax=None,
):
    """Show the adjacency matrix, rows and columns grouped by class.

    A dark cell (a, b) means sequences a and b are compatible. Lines mark the
    class boundaries; highlighted sequences are marked along the axes.
    Returns the matplotlib Axes.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(8, 8))
    size = g.num_vertices
    matrix = [[(mask >> b) & 1 for b in range(size)] for mask in g.adjacency]
    ax.imshow(matrix, cmap="Greys", interpolation="nearest", vmin=0, vmax=1)

    p = g.table.partition
    edge = -0.5
    lw = 0.8
    for c in (p.classes[:-1] if len(p.classes) <= 50 else []):
        edge += c.size
        ax.axhline(edge, color="tab:blue", lw=lw, alpha=0.6)
        ax.axvline(edge, color="tab:blue", lw=lw, alpha=0.6)

    for s in highlight:
        a = g.index(s)
        ax.plot([a], [-0.02 * size], marker="v", color="tab:red", clip_on=False)
        ax.plot([-0.02 * size], [a], marker=">", color="tab:red", clip_on=False)

    ax.set_title(
        f"Adjacency ({_parameters(g)}), "
        f"{len(p.classes)} classes, density {g.density:.3f}"
    )
    ax.set_xlabel("vertex (grouped by class)")
    ax.set_ylabel("vertex (grouped by class)")
    return ax


def class_compatibility(g: CompatibilityGraph) -> list[list[float]]:
    """share[i][j] = fraction of pairs (U in C_i, V in C_j), U != V, that are joined."""
    p = g.table.partition
    masks, start = [], 0
    for c in p.classes:
        masks.append(((1 << c.size) - 1) << start)
        start += c.size
    k = len(p.classes)
    share = [[0.0] * k for _ in range(k)]
    for i, ci in enumerate(p.classes):
        rows = [g.adjacency[a] for a in _bits(masks[i])]
        for j, cj in enumerate(p.classes):
            edges = sum((r & masks[j]).bit_count() for r in rows)
            pairs = ci.size * cj.size - (ci.size if i == j else 0)
            share[i][j] = edges / pairs if pairs else 0.0
    return share


def draw_class_matrix(g: CompatibilityGraph, ax=None):
    """Heat map of class_compatibility: how compatible each pair of classes is.

    A cell of 1 means every sequence of one class is compatible with every
    sequence of the other; 0 means none is. Returns the matplotlib Axes.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(8, 7))
    share = class_compatibility(g)
    im = ax.imshow(share, cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="share of compatible pairs")
    p = g.table.partition
    if len(p.classes) <= 20:
        names = [",".join(map(str, c.representative)) for c in p.classes]
        ax.set_xticks(range(len(names)), names, rotation=90, fontsize=7)
        ax.set_yticks(range(len(names)), names, fontsize=7)
    else:
        ax.set_xlabel("class")
        ax.set_ylabel("class")
    ax.set_title(f"Class compatibility ({_parameters(g)})")
    return ax
