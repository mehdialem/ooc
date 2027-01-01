# OOC Changelog

All notable changes to this project are documented in this file. The project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2027-01-01

- Initial release.
- `SequenceSpace`: the reference set $S_{n,w}$ of (0,1)-sequences of length $n$,
  weight $w$ and first chip 1, with ranking and binary conversion.
- `MultiplicativePartition`: the multiplicative group action of $\mathbb Z_n^{\ast}$ on
  $S_{n,w}$ and its classes, with stabilizers, multipliers and the class-size
  distribution. `num_classes_prime` (Theorem 1) and `num_classes_burnside`
  count the classes.
- Periodic auto- and cross-correlation functions, and
  `MultiplicativePartition.filter_autocorrelation`, which tests only class
  representatives (Theorem 3).
- `MultiplicativePartition.remove_cyclic_shifts`, which keeps one cyclic shift
  of each codeword and merges the classes accordingly. This makes the
  cross-correlation table smaller and the clique search faster, without changing
  the size of the optimal code for $\lambda_c < w$. `cyclic_representative` gives
  the shift that is kept.
- `CrossCorrelationTable`: the maximum cross-correlation of every pair of
  sequences, computing only the values that Theorems 4 and 5 make necessary.
  Vectorized with numpy, with a bit-mask kernel for $n \leq 64$.
- `CompatibilityGraph`: graph of sequences joined when their cross-correlation
  is at most $\lambda_c$.
- `johnson_bound`, using $\max(\lambda_a, \lambda_c)$ when they differ.
- Exact maximum clique search (`find_optimal_ooc`, `search_ooc`,
  `construct_ooc`) using the multiplicative symmetry, the Johnson bound and an
  optional time limit, returning an `OOC` object that verifies itself.
  `construct_ooc` runs the whole pipeline, including the removal of cyclic shifts.
- Plots of the graph in `ooc.viz` (optional, needs matplotlib).

[0.1.0]: https://github.com/mehdialem/ooc/releases/tag/v0.1.0
