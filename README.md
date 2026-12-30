# OOC: Optical Orthogonal Codes by Multiplicative Partitioning

[![Tests](https://github.com/mehdialem/ooc/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/mehdialem/ooc/actions/workflows/tests.yml)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://img.shields.io/badge/DOI-10.1109%2FTIT.2010.2054570-blue.svg)](https://doi.org/10.1109/TIT.2010.2054570)

A Python implementation of the method in

> M. M. Alem-Karladani and J. A. Salehi, "Spectral Classification and
> Multiplicative Partitioning of Constant-Weight Sequences Based on Circulant
> Matrix Representation of Optical Orthogonal Codes," *IEEE Transactions on
> Information Theory*, vol. 56, no. 9, pp. 4659–4667, Sep. 2010.
> doi:[10.1109/TIT.2010.2054570](https://doi.org/10.1109/TIT.2010.2054570)

It constructs optimal $(n, w, \lambda_a, \lambda_c)$ optical orthogonal codes
(OOCs) by exhaustive search. The search is made practical by splitting the space of
candidate sequences into multiplicative classes.

## How it works

1. **Search space.** $S_{n,w}$ holds every (0,1)-sequence of length $n$ and
   weight $w$ that starts with a 1. Every codeword has a cyclic shift in this
   set, so nothing is lost by searching only here. It has
   $\binom{n-1}{w-1}$ members.
2. **Multiplicative partition.** The units $k$ of $\mathbb Z_n$ act on
   $S_{n,w}$ by $X \mapsto kX \bmod n$. The orbits of this action are the
   paper's spectral classes. Most classes have $\varphi(n)$ members.
3. **Autocorrelation filter.** All members of a class have the same
   autocorrelation values, in a different order (Theorem 3). So one
   representative per class decides whether the whole class meets $\lambda_a$.
4. **Cross-correlations.** The maximum cross-correlation $M$ satisfies

   $$M(kU, kV) = M(U, V),$$

   so every value reduces to one between a class representative and a class
   member (Theorems 4 and 5). This needs roughly $1/\varphi(n)$ of all
   pairwise computations.
5. **Compatibility graph and maximum clique.** Sequences are joined when
   $M \leq \lambda_c$, and an optimal OOC is a maximum clique of this graph.
   The exact search uses the same multiplicative symmetry and stops early at
   the Johnson bound.

## Installation

Requires Python 3.11 or later and [uv](https://docs.astral.sh/uv/getting-started/installation/).

```bash
git clone https://github.com/mehdialem/ooc.git
cd ooc
uv venv                      # create a virtual environment in .venv
```

Activate the environment on Linux and macOS:

```bash
source .venv/bin/activate
```

or on Windows:

```powershell
.venv\Scripts\activate
```

Then install the package:

```bash
uv pip install .             # or: uv pip install ".[plot]" for the plots
```

For development (editable install with tests):

```bash
uv pip install -e ".[test,plot]"
pytest
```

Without uv, the same `pip install` commands work in any Python environment.

## Quick start

```python
from ooc import construct_ooc

ooc = construct_ooc(19, 5, lambda_a=2, lambda_c=2)
print(ooc)                 # (19,5,2,2)-OOC with 4 codewords: {...}, ...
ooc.is_valid()             # True, checked by direct computation
ooc.johnson_bound          # 4, so this code is optimal
ooc.binary()               # codewords as 0-1 strings
```

Step by step:

```python
from ooc import (MultiplicativePartition, CrossCorrelationTable,
                 CompatibilityGraph, find_optimal_ooc, johnson_bound)

p = MultiplicativePartition(16, 4)            # 455 sequences in 69 classes
print(p.summary())
p1 = p.filter_autocorrelation(1)              # 6 classes, 48 sequences
table = CrossCorrelationTable(p1)             # only the necessary correlations
g = CompatibilityGraph(table, lambda_c=2)     # 48 vertices, 544 edges
ooc = find_optimal_ooc(g)                     # optimal (16,4,1,2)-OOC, 4 codewords
```

For large or dense cases, bound the search time. When the limit is reached,
the best code found so far is returned with `proven_optimal=False`:

```python
ooc = construct_ooc(31, 5, 2, 2, time_limit=60)
```

Plots (needs matplotlib):

```python
import matplotlib.pyplot as plt
from ooc.viz import draw_graph, draw_adjacency, draw_class_matrix

draw_graph(g, highlight=ooc.codewords)
plt.show()
```

More scripts are in [examples/](examples/).

## Example: an optimal code on its graph

The figure shows the compatibility graph for $n=16$, $w=4$, $\lambda_a=1$ and
$\lambda_c=2$, with an optimal OOC highlighted. It was made with
[examples/highlight_ooc.py](examples/highlight_ooc.py).

![Compatibility graph with 48 vertices on a circle, coloured by class. Four circled vertices, joined to each other by black lines, form the optimal code.](examples/graph_ooc.svg)

- **Vertices.** Each of the 48 dots is a sequence that meets the
  autocorrelation constraint. Its label gives the positions of its 1s: `0,1,3,12`
  is the sequence `1101000000001000`.
- **Colours.** Each colour is one multiplicative class. There are six classes of
  eight sequences, and the legend names each by its representative.
- **Grey lines.** A line joins two sequences whose cross-correlation is at most
  $\lambda_c=2$, so both can be in the same code. There are 544 such pairs.
- **Black circles and lines.** The four circled sequences are the codewords:
  {0,1,3,12}, {0,2,3,7}, {0,2,6,13} and {0,3,10,14}. All six pairs of them are
  joined, so they form a clique.

The graph has no clique of five vertices, so no code with these parameters has
more than four codewords. Other codes of the same size exist. For example,
multiplying all four codewords by the same unit of $\mathbb Z_{16}$ gives another
optimal code.

## Results reproduced from the paper

| Quantity | Paper | This package |
|---|---|---|
| Classes of $S_{16,4}$ (count × size) | 69: 48×8, 15×4, 5×2, 1×1 | same |
| Classes of $S_{19,5}$ (count × size) | 172: 168×18, 4×9 | same |
| $S_{16,4}$ with $\lambda_a = 1$ | 6 classes, 48 sequences | same |
| $S_{19,5}$ with $\lambda_a = 2$ | 109 + 2 classes, 1980 sequences | same |
| Optimal $(16,4,1,2)$ OOC | 4 codewords | 4 |
| Optimal $(19,5,2)$ OOC | 4 codewords (Johnson bound) | 4 |

These and other checks are in the test suite (`pytest`).

## Citation

If you use this package in your research, please cite the paper it
implements:

> M. M. Alem-Karladani and J. A. Salehi, "Spectral Classification and
> Multiplicative Partitioning of Constant-Weight Sequences Based on Circulant
> Matrix Representation of Optical Orthogonal Codes," *IEEE Transactions on
> Information Theory*, vol. 56, no. 9, pp. 4659–4667, Sep. 2010.
> doi:[10.1109/TIT.2010.2054570](https://doi.org/10.1109/TIT.2010.2054570)

BibTeX:

```bibtex
@article{AlemKarladani2010Spectral,
  author  = {Alem-Karladani, Mohammad M. and Salehi, Jawad A.},
  title   = {Spectral Classification and Multiplicative Partitioning of
             Constant-Weight Sequences Based on Circulant Matrix
             Representation of Optical Orthogonal Codes},
  journal = {IEEE Transactions on Information Theory},
  volume  = {56},
  number  = {9},
  pages   = {4659--4667},
  year    = {2010},
  doi     = {10.1109/TIT.2010.2054570}
}
```

The same information is in [CITATION.cff](CITATION.cff), so GitHub's
"Cite this repository" button gives this reference.

## Versioning

The project follows [Semantic Versioning](https://semver.org/). The version
is set in `pyproject.toml` and is available as `ooc.__version__`. Each
release is tagged `vX.Y.Z` in git, and the changes are listed in
[CHANGELOG.md](CHANGELOG.md).

## License

[MIT](LICENSE)
