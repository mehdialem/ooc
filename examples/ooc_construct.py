n = 31
w = 5
la = 2
lc = 2

from ooc import construct_ooc
ooc = construct_ooc(n, w, la, lc, time_limit=30)      # the whole pipeline in one call

print(ooc)
print()
# print(f"OOC Codewords: {ooc.codewords}")
# print(f"Binary Representation: {ooc.binary()}")
print(f"Size: {ooc.size}")
print(f"Is Valid: {ooc.is_valid()}")
print(f"Johnson Bound: {ooc.johnson_bound}")
print(f"Maximum Autocorrelation: {ooc.max_autocorrelation}")
print(f"Maximum Cross-Correlation: {ooc.max_cross_correlation}")


# from ooc import MultiplicativePartition, CrossCorrelationTable, CompatibilityGraph, find_optimal_ooc

# p = MultiplicativePartition(n, w).filter_autocorrelation(lambda_a=la)
# print(p.summary())

# g = CompatibilityGraph(CrossCorrelationTable(p), lambda_c=lc)
# print(g)

# ooc = find_optimal_ooc(g)
# print()
# print(ooc)
# print()
# print(f"Size: {ooc.size}")
# print(f"Is Valid: {ooc.is_valid()}")
# print(f"Johnson Bound: {ooc.johnson_bound}")
# print(f"Maximum Autocorrelation: {ooc.max_autocorrelation}")
# print(f"Maximum Cross-Correlation: {ooc.max_cross_correlation}")

# import matplotlib.pyplot as plt
# from ooc.viz import draw_graph
# draw_graph(g, highlight=ooc.codewords)
# plt.show()
