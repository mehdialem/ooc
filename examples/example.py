# from ooc import SequenceSpace
# s = SequenceSpace(16, 4)
# print(len(s))            # 455
# for x in s.binary():
#     print("".join(map(str, x)))


# from ooc import MultiplicativePartition
# p = MultiplicativePartition(16, 4)
# print(p.summary())
# c = p.class_of((0, 1, 3, 7))
# print(f"Class representative: {c.representative}")
# print(f"Is complete: {c.is_complete}")
# print(f"Class members: {c.members}")

# print("\nAutocorrelation filtering:")
# p_auto = p.filter_autocorrelation(1)
# print(p_auto.summary())

n = 19
w = 5
la = 2
lc = 2

from ooc import johnson_bound
print(f"Phi({n}, {w}, {la}, {lc}) <= {johnson_bound(n, w, la, lc)}")

from ooc import MultiplicativePartition, CrossCorrelationTable, CompatibilityGraph

p = MultiplicativePartition(n, w).filter_autocorrelation(lambda_a=la)
print(p.summary())

g = CompatibilityGraph(CrossCorrelationTable(p), lambda_c=lc)
print(g)

print(f"Number of vertices: {g.num_vertices}")
print(f"Number of edges: {g.num_edges}")
print(f"Density: {g.density:.4f}")
print(f"Vertices: {g.vertices[:3]}")

u = (0, 1, 3, 7, 14)
print(f"u = {u}")
print(f"Degree of u: {g.degree(u)}") 
print(f"Neighbors of u: {g.neighbors(u)[:4]}") 