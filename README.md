# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/samidyt/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-makefun/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/samidyt/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-makefun/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only), ranked by
least CPU time on make.fun's hidden tests.

`main.py` reads the batch from the only file in `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes one answer per graph to the matching file in
`$MAKEFUN_OUTPUT_DIR` (default `/output`). Repeated edge lines are handled
naturally by the bitmask adjacency.

## Approach

Minimum vertex cover = N − maximum independent set, and a maximum
independent set is a maximum clique of the complement graph. Everything is
bitmasks (Python ints):

- **Components first.** Each graph is split into connected components, so
  disjoint unions (odd cycles, forests, isolated vertices) stay cheap
  instead of multiplying the search space.
- **Kernel reductions on sparse components.** Isolated and leaf vertices
  are taken into the independent set for free (a leaf is in some maximum
  independent set). Degree-2 vertices whose neighbours are non-adjacent
  are folded — the vertex and its two neighbours become one new vertex
  joined to their other neighbours, preserving the answer up to the one
  vertex taken — where a component has enough degree-2 vertices for it
  to pay off. This collapses subdivided and reducible cores (paths hung
  on a hard core) before any branching.
- **Tomita-style branch and bound on the core.** A maximum-clique search
  on the complement graph: a greedy colouring of the candidate set (each
  colour class is a clique of the original graph, so the colour count
  bounds any independent set inside it) prunes the search, and candidates
  are branched on in reverse colour order. Greedy independent sets in
  both vertex orders seed the lower bound. Low-degree cores also strip
  leaves inside the search, where branching creates them.
- **Fast I/O.** The whole batch is tokenised and converted with
  `map(int, data.split())`, and adjacency masks are built from zipped
  even/odd slices of the token list.

The dispatch thresholds (when to fold, when to strip leaves inside the
search, when a component is dense enough to skip reductions) were tuned
on simulated families matching the brief: random regular graphs, medium
and dense random graphs, bipartite graphs and forests, planted covers,
subdivided cores, circulant/Petersen/Kneser/Paley graphs, and disjoint
unions. Correctness was checked against brute force on thousands of
small graphs and against the kit's public examples.

## Layout

- `main.py` — the entry, self-contained.
- `LICENSE` — MIT.
