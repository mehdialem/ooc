import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from ooc import CompatibilityGraph, CrossCorrelationTable, MultiplicativePartition  # noqa: E402
from ooc.viz import class_compatibility, draw_adjacency, draw_class_matrix, draw_graph  # noqa: E402


@pytest.fixture(scope="module")
def graph():
    p = MultiplicativePartition(16, 4).filter_autocorrelation(1)
    return CompatibilityGraph(CrossCorrelationTable(p), 2)


def test_plots_render(graph):
    hl = [graph.vertices[0], graph.neighbors(graph.vertices[0])[0]]
    for draw in (draw_graph, draw_adjacency):
        ax = draw(graph, highlight=hl)
        ax.figure.canvas.draw()
    draw_class_matrix(graph).figure.canvas.draw()
    plt.close("all")


def test_class_compatibility_matches_edges(graph):
    share = class_compatibility(graph)
    p = graph.table.partition
    total = sum(
        share[i][j] * (ci.size * cj.size - (ci.size if i == j else 0))
        for i, ci in enumerate(p.classes)
        for j, cj in enumerate(p.classes)
    )
    assert round(total) == 2 * graph.num_edges
