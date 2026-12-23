# The family of transformed MSTs

This repository implements balanced transformed minimum spanning trees
(T-MSTs) for incremental MST maintenance and path-max queries.
We will release the accompanying paper separately.

Include [tmst.h](include/tmst/tmst.h) for all structures or use an individual
header from the table below. All structures implement the same interface,
checked by the `tmst::IncrementalMST` concept in [common.h](include/tmst/common.h).

```cpp
using weight_type = W;                           // template parameter, default int
explicit T(int n);                               // n vertices, no edges
void Insert(int u, int v, W w);
std::optional<W> PathMax(int u, int v);          // nullopt if u == v or disconnected
bool Check() const;                              // verifies invariants for debugging
static std::string Name();
```

## Data structures and complexity

Height counts the vertices on a longest root-to-leaf path after an operation.
A singleton has height $1$, and a forest on $n$ vertices has height at most
$n$. Depth counts edges, so a root has depth $0$. For the link-cut baseline,
height refers to the represented minimum spanning forest (MSF).
**am.** means amortized, **w.c.** means worst case, and
**w.h.p.** means with high probability.

| Implementation | Height | `Insert` | `PathMax` | Search-tree analogue |
|---|---|---|---|---|
| `OECForest<W, LinkMode>`<br>[oec_forest.h](include/tmst/oec_forest.h) | $O(\log n)$ w.h.p. | $O(\log n)$ w.h.p. | $O(\log n)$ w.h.p. | Treap |
| `WeightedDSU<W>`<br>[weighted_dsu.h](include/tmst/weighted_dsu.h) | $O(\log n)$ w.h.p. | $O(\log n)$ w.h.p. | $O(\log n)$ w.h.p. | Treap (OEC variant) |
| `TwoThreeTree<LinkMode, W>`<br>[two_three_tree.h](include/tmst/two_three_tree.h) | $\le 1+\lfloor\log_2 n\rfloor$ | $O(\log n)$ w.c. | $O(\log n)$ w.c. | 2–3 tree |
| `AMTreePro<LinkMode, W>`<br>[am_tree_pro.h](include/tmst/am_tree_pro.h) | $\le 1+\log_{3/2} n$ | $O(\log n)$ w.c. | $O(\log n)$ w.c. | Weight-balanced tree (BB[α]) |
| `StrictAMTree<LinkMode, W>`<br>[am_tree_strict.h](include/tmst/am_tree_strict.h) | $\le 1+\log_{3/2} n$ | $O(\log n)$ am.<br>$O(\log^2 n)$ w.c. | $O(\log n)$ w.c. | Weight-balanced tree (BB[α]) |
| `LazyAMTree<LinkMode, W>`<br>[am_tree_lazy.h](include/tmst/am_tree_lazy.h) | $\le n$ | $O(\log n)$ am. | $O(\log n)$ am. | — |
| `BottleneckTree<W>`<br>[bottleneck_tree.h](include/tmst/bottleneck_tree.h) | $\le n$ | $O(\log n)$ am. | $O(\log n)$ am. | Splay tree |
| `RivalTree<LinkMode, W>`<br>[rival_tree.h](include/tmst/rival_tree.h) | $\le 1+\log_\varphi(n+1)$ | $O(\log n)$ am.<br>$O(\log^2 n)$ w.c. | $O(\log n)$ w.c. | AVL tree |
| `LinkCutTree<W>`<br>[link_cut_tree.h](include/tmst/link_cut_tree.h) · baseline | $\le n$ (MSF) | $O(\log n)$ am. | $O(\log n)$ am. | — |

Here $\varphi=(1+\sqrt{5})/2$. The height bounds for AM-tree Pro and the
strict AM-tree are approximately $1+1.71\log_2 n$, and the Rival-tree bound
is approximately $1+1.44\log_2(n+1)$.

The [2–3 T-MST](report.md#sec-23) joins two or three trees of equal height.
[AM-tree Pro](report.md#sec-am-pro) joins two trees whose sizes differ by at
most a factor of two. Both use $O(n)$ space and share the link and query
procedures in [join_tree.h](include/tmst/join_tree.h). Their deterministic
worst-case bounds cover `Perch` and `Stitch1Side` insertions and read-only
`PathMax` queries, including ties in edge weights.

The w.h.p. bounds assume uniformly random vertex priorities independent of the
operation sequence. They hold simultaneously over polynomially many insertions
and the intervening queries. `OECForest` and `WeightedDSU` default to seed `0`
for reproducibility. For a fixed vertex in a component of size $s$, the
expected depth is $H_s-1$ in the one-sided OEC-forest and at most $H_s-1$
in the weighted DSU, where $H_s=\sum_{i=1}^{s}1/i$.
[OEC depth law](report.md#thm-oec-exact) · [Weighted DSU bound](report.md#lem-wdsu)

`LinkMode` selects `Perch`, `Stitch1Side`, or `Stitch2Side`.
`TwoThreeTree` and all three AM-tree variants implement all three modes.
`OECForest` supports both Stitch modes and defaults to one-sided Stitch.
`RivalTree` supports Perch and two-sided Stitch.

The one-sided OEC-forest allows ties. The bounds for two-sided Stitch,
weighted DSU, and BottleneckTree's access rule assume distinct edge weights.
The insertion bounds for `StrictAMTree` and `RivalTree` use an array of
child-list heads that takes $O(n\log n)$ space.

The weight type `W` defaults to `int`. Every inserted weight must be less
than `std::numeric_limits<W>::max()`, the weight reserved for the virtual
parent edge of a root.

## Technical report

The [technical report](report.md) gives algorithms and proofs for the
[OEC-forest](report.md#sec-oec), [priority-based Stitch](report.md#sec-two-sided),
[weighted DSU](report.md#sec-wdsu), [Rival-tree](report.md#sec-hb),
[2–3 T-MST](report.md#sec-23), and [AM-tree Pro](report.md#sec-am-pro).

## Build

Requires CMake >= 3.18 and a C++20 compiler.

```sh
cmake -B build
cmake --build build -j
./build/test/tmst_test [seed]              # randomized tests against brute force
./build/bench/tmst_bench [n] [m] [q] [seed]
```

The bundled test and benchmark drivers cover a subset of the implementations.
See [test.cpp](test/test.cpp) and [bench.cpp](bench/bench.cpp) for the variants
they run.
