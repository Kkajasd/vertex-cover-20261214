[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Kkajasd/vertex-cover-20261214/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Kkajasd/vertex-cover-20261214/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover size for up to 64 graphs of at most 40
vertices each. Reads the single file in `/input`, writes one integer
per graph to the same-stem file in `/output`. Python 3 standard
library only, run as `python3 -P -s main.py`.

## Strategy

All adjacency is held in Python `int` bitmasks; duplicate edges are
absorbed by the masks. Per graph:

- Isolated vertices are dropped and connected components are solved
  separately and summed.
- Sparse graphs are relabelled by ascending degree, which makes the
  clique core's colouring order effective.
- Bipartite components are solved exactly by König's theorem:
  minimum cover = maximum matching (Kuhn augmenting paths seeded
  with a greedy maximal matching). This covers forests and trees.
- A domination reduction takes any vertex `v` with
  `N[u] ⊆ N[v]` for a low-degree neighbour `u` (leaves, twins,
  pendant structures), since some minimum cover contains `v`.
- General components use `min cover = n − α(G) = n − ω(complement)`,
  solved by a Tomita-style maximum-clique branch and bound on the
  complement. The greedy colouring bound is computed with bitset
  operations (colour classes extracted as greedy maximal independent
  sets), and a min-degree greedy independent set seeds the incumbent.
  Benchmarking on generated hard families (random regular degree
  3–13, G(40, p) for p = 0.08–0.9, planted covers, multipartite,
  crown) showed this core beating direct vertex-cover branching at
  every density, so branching on a maximum-degree vertex (degree-1
  reduction, maximal-matching lower bound) remains only as a fallback
  if the clique search exceeds a generous node budget.
- Identical graphs within a batch are memoised.

Worst generated 64-graph batches (random regular degree 4–5) solve in
roughly 0.15 s locally, well under the 1.9 s cap; medium-density and
dense batches take a few tens of milliseconds.
