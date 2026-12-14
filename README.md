# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/nau-cheezy/minimum-vertex-cover-20261214/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/nau-cheezy/minimum-vertex-cover-20261214/reward.svg)

An exact minimum vertex cover solver for the
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
competition on [make.fun](https://make.fun). `main.py` is the whole
entry: Python 3.13 standard library only, no network, deterministic.
It reads the batch from the single file in `/input` and writes one
answer per graph to the matching file in `/output`.

## Method

Minimum vertex cover size equals N minus the maximum independent set
size, so the solver computes the independence number with Python-int
bitmasks (a 40-vertex set is two machine words). Connected components
are solved independently. Each component is kernelized first:
isolated vertices and leaves are taken immediately, triangles are
resolved in one step, and degree-2 vertices with nonadjacent
neighbours are folded into a single synthetic vertex. The remainder
has minimum degree at least three. Sparse remainders branch on a
maximum-degree vertex (exclude it, or take it with its closed
neighbourhood); dense remainders, average degree at least five,
switch to a greedy clique-cover branch-and-bound seeded with a greedy
independent set, since an independent set meets each clique at most
once. The whole input file is parsed in one binary read, duplicate
edges collapse naturally in the adjacency masks, and the output is
written in a single write.

## Checks

Sample batch (answers 3, 3, 2), brute-force comparison on random
small graphs including duplicate and reversed edges, known-answer
graphs (empty, complete, path, cycle, star, complete bipartite,
disjoint edges), and timing on batches of 64 graphs with 40 vertices.
