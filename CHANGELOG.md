# Changelog

All notable changes to this project are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0]

### Added

- `SequenceSpace`: the reference set $S_{n,w}$ of (0,1)-sequences of length $n$,
  weight $w$ and first chip 1, with ranking and binary conversion.
- `MultiplicativePartition`: the multiplicative group action of $\mathbb Z_n^{\ast}$ on
  $S_{n,w}$ and its classes, with stabilizers, multipliers and the class-size
  distribution. `num_classes_prime` (Theorem 1) and `num_classes_burnside`
  count the classes.
- Periodic auto- and cross-correlation functions, and
  `MultiplicativePartition.filter_autocorrelation`, which tests only class
  representatives (Theorem 3).
- `CrossCorrelationTable`: the maximum cross-correlation of every pair of
  sequences, computing only the values that Theorems 4 and 5 make necessary.
  Vectorised with numpy, with a bit-mask kernel for $n \leq 64$.
- `CompatibilityGraph`: graph of sequences joined when their cross-correlation
  is at most $\lambda_c$.
- `johnson_bound`, using $\max(\lambda_a, \lambda_c)$ when they differ.
- Exact maximum clique search (`find_optimal_ooc`, `search_ooc`,
  `construct_ooc`) using the multiplicative symmetry, the Johnson bound and an
  optional time limit, returning an `OOC` object that verifies itself.
- Plots of the graph in `ooc.viz` (optional, needs matplotlib).

[Unreleased]: https://github.com/mehdialem/ooc/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/mehdialem/ooc/releases/tag/v0.1.0
