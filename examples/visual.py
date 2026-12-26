import matplotlib.pyplot as plt
from ooc import MultiplicativePartition, CrossCorrelationTable, CompatibilityGraph
from ooc.viz import draw_graph, draw_adjacency, draw_class_matrix

n = 16
w = 4
la = 1
lc = 2

p = MultiplicativePartition(n, w).filter_autocorrelation(lambda_a=la)
print(p.summary())

g = CompatibilityGraph(CrossCorrelationTable(p), lambda_c=lc)

code = [(0, 1, 3, 7), (0, 9, 13, 15), (0, 1, 4, 11)]   # optional: sequences to highlight

draw_graph(g, highlight=[])       # node-link drawing
plt.show()
# draw_adjacency(g, highlight=code)   # adjacency matrix
# plt.show()
# draw_class_matrix(g)                # one cell per pair of classes
# plt.savefig("classes.png", dpi=150, bbox_inches="tight")   # or save to a file