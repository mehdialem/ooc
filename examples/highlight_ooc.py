"""Show the compatibility graph of the paper's (16, 4, 1, 2)-OOC with the optimal code highlighted.

Each vertex is a sequence that meets the autocorrelation constraint, coloured
by its multiplicative class. Only one cyclic shift of each sequence is kept, so
every vertex is a different candidate codeword. Two vertices are joined when
their cross-correlation is at most lambda_c. The codewords of the OOC form a
maximum clique: they are circled, and the edges between them are drawn in black.

Needs matplotlib: uv pip install ".[plot]"
"""

import matplotlib.pyplot as plt

from ooc import (
    CompatibilityGraph,
    CrossCorrelationTable,
    MultiplicativePartition,
    find_optimal_ooc,
)
from ooc.viz import draw_graph

n, w, lambda_a, lambda_c = 16, 4, 1, 2

partition = MultiplicativePartition(n, w).filter_autocorrelation(lambda_a).remove_cyclic_shifts()
graph = CompatibilityGraph(CrossCorrelationTable(partition), lambda_c)
ooc = find_optimal_ooc(graph)

print(graph)
print(ooc)

draw_graph(graph, highlight=ooc.codewords)
plt.tight_layout()
plt.show()
