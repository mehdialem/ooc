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
4. **One shift per codeword.** $S_{n,w}$ holds up to $w$ cyclic shifts of each
   codeword, usually in different classes. They all have the same correlation
   maxima, so one of them is kept and the classes are merged accordingly. This
   step is not in the paper; see [What is new](#what-is-new-compared-to-the-paper).
5. **Cross-correlations.** The maximum cross-correlation $M$ satisfies

   $$M(kU, kV) = M(U, V),$$

   so every value reduces to one between a class representative and a class
   member (Theorems 4 and 5). This needs roughly $1/\varphi(n)$ of all
   pairwise computations.
6. **Compatibility graph and maximum clique.** Sequences are joined when
   $M \leq \lambda_c$, and an optimal OOC is a maximum clique of this graph.
   The exact search uses the same multiplicative symmetry and stops early at
   the Johnson bound.

## What is new compared to the paper

The paper searches all of $S_{n,w}$ after the autocorrelation filter. This
package first drops the redundant cyclic shifts. The search does much less work
and is still exhaustive.

**The redundancy.** A codeword $X$ of weight $w$ can be shifted so that any of
its $w$ ones lands at position 0. $S_{n,w}$ therefore holds $w$ shifts of $X$, or
fewer if $X$ is periodic. The multiplicative partition does not remove them,
because they usually lie in different classes. For example, in $S_{7,3}$ the
sequences {0,1,2} and {0,1,6} are shifts of each other but belong to different
classes.

**Why the search is still exhaustive.** Let $\lambda_c < w$, as in any useful
design.

1. *Shifts are interchangeable.* Shifting a sequence only reorders its
   correlation values over $\tau$, so all shifts of $X$ have the same maximum
   autocorrelation and the same maximum cross-correlation with every other
   sequence.
2. *A code never contains two shifts of one codeword.* Their maximum
   cross-correlation is $w > \lambda_c$.
3. *No code size is lost.* Take any OOC in $S_{n,w}$ and replace each codeword
   by its kept shift. By 1 the result still meets both constraints, and by 2 its
   codewords are still distinct, so it has the same size. The largest code among
   the kept sequences is therefore as large as the largest code in $S_{n,w}$.

The multiplicative symmetry survives too. The shifts of $kX$ are $k$ times the
shifts of $X$, so the units of $\mathbb Z_n$ also act on the kept sequences, and
whole classes merge into larger ones. Theorems 3 to 5 apply to the merged
classes.

**Why it is faster.** For $\lambda_a < w$, exactly one in $w$ of the filtered
sequences is kept, and there are fewer classes. The cross-correlation table has
one row per class and one column per sequence, so it shrinks in both directions.
The clique search gains the most: it no longer repeats the same work for
equivalent shifts of a codeword.

| $(n, w, \lambda_a, \lambda_c)$ | Sequences | Classes | Total time |
|---|---|---|---|
| (19, 4, 2, 2) | 780 → 195 | 44 → 13 | 272 ms → 5.8 ms |
| (23, 5, 2, 2) | 5555 → 1111 | 254 → 52 | 3.1 s → 0.06 s |
| (23, 4, 2, 2) | 1496 → 374 | 68 → 19 | not finished in 6 s → 0.18 s |
| (41, 4, 1, 1) | 6400 → 1600 | 160 → 40 | 111 ms → 45 ms |

Times are for the whole pipeline on one Windows PC and will vary
between machines. Dense cases can still be out of reach: (29, 4, 2, 2) does not
finish in 6 s either way.

`construct_ooc` drops the shifts automatically. In a step-by-step run, call
`remove_cyclic_shifts()` on the filtered partition.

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
p2 = p1.remove_cyclic_shifts()                # 2 classes, 12 sequences
table = CrossCorrelationTable(p2)             # only the necessary correlations
g = CompatibilityGraph(table, lambda_c=2)     # 12 vertices, 34 edges
ooc = find_optimal_ooc(g)                     # optimal (16,4,1,2)-OOC, 4 codewords
```

These are the steps that `construct_ooc` runs. `remove_cyclic_shifts()` is
optional: without it, i.e. with `CrossCorrelationTable(p1)`, the graph keeps all
48 sequences, as in the paper. The optimal code has the same size, but the
search is slower.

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

## Examples: optimal codes on their graphs

Both figures were made with
[examples/highlight_ooc.py](examples/highlight_ooc.py). Set the code parameters
near the top of the script to choose the graph.

### The (16, 4, 1, 2)-OOC

The figure shows the compatibility graph for $n=16$, $w=4$, $\lambda_a=1$ and
$\lambda_c=2$ after removing cyclic shifts, with an optimal OOC highlighted.

![Compatibility graph with 12 vertices on a circle, colored by class. Four circled vertices, joined to each other by black lines, form the optimal code.](examples/graph_ooc_16_4_1_2.svg)

- **Vertices.** Each of the 12 dots is a sequence that meets the
  autocorrelation constraint, with one cyclic shift kept per sequence. Its label
  gives the positions of its 1s: `0,1,3,12` is the sequence `1101000000001000`.
- **Colors.** Each color is one multiplicative class. Removing the shifts
  merges the six original classes into two, with eight and four sequences. The
  legend names each by its representative.
- **Gray lines.** A line joins two sequences whose cross-correlation is at most
  $\lambda_c=2$, so both can be in the same code. There are 34 such pairs.
- **Black circles and lines.** The four circled sequences are the codewords:
  {0,1,3,7}, {0,1,4,11}, {0,1,6,13} and {0,1,10,14}. All six pairs of them are
  joined, so they form a clique.

The graph has no clique of five vertices, so no code with these parameters has
more than four codewords. Other codes of the same size exist. For example,
multiplying all four codewords by 3 modulo 16, and replacing each result by its
kept shift, gives another optimal code.

### The (19, 5, 2, 2)-OOC

This graph, for $n=19$, $w=5$ and $\lambda_a=\lambda_c=2$, is much larger. It is
drawn the same way, but without labels and legend.

![Compatibility graph with 396 vertices on a circle, colored by class, and a dense web of 4320 gray lines. Four circled vertices, joined to each other by black lines, form the optimal code.](examples/graph_ooc_19_5_2_2.svg)

- **Vertices.** Removing the cyclic shifts leaves 396 of the 1980 sequences that
  meet the autocorrelation constraint, and merges their 111 classes into 23: 21
  classes of 18 sequences and two of 9. Some colors are used for two classes.
- **Gray lines.** There are 4320 compatible pairs, about 5.5% of all pairs.
- **Black circles and lines.** The codewords are {0,1,2,5,7}, {0,1,3,9,14},
  {0,1,8,10,12} and {0,3,6,10,15}. All six pairs of them are joined.

The Johnson bound for these parameters is 4, so this code is optimal.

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

## Acknowledgments

This repository was prepared with help from [Claude](https://claude.com/claude-code),
Anthropic's AI assistant.

## License

[MIT](LICENSE)
