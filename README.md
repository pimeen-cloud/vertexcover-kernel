[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/pimeen-cloud/vertexcover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/pimeen-cloud/vertexcover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover for graphs of up to 40 vertices, written for
the make.fun competition
`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`
(repository: `pimeen-cloud/vertexcover-kernel`). Pure Python 3 standard
library, no network access.

## How it works

The solver uses the identity

```
minimum vertex cover = N - maximum independent set
```

and computes the maximum independent set exactly. Vertex sets are held
as integer bit masks, so the inner loops are mostly fast big-int
operations. Each graph is reduced and dispatched by shape:

- **Reductions** — isolated vertices are always taken into the
  independent set; for a degree-one vertex some optimum takes the leaf,
  so the leaf and its neighbour leave the graph together. A vertex
  whose closed neighbourhood contains another vertex's closed
  neighbourhood is dominated and can be dropped (swap it for the
  smaller-neighbourhood vertex).
- **Components** — disconnected components are solved independently and
  summed.
- **Bipartite components** — finished in polynomial time via Koenig's
  theorem: independent set = vertices - maximum matching, with the
  matching found by augmenting paths.
- **Sparse components** — include/exclude branch-and-bound on a
  maximum-degree vertex, pruned by a greedy maximal-matching bound, a
  greedy clique-cover bound, memoisation on candidate masks, and a
  greedy independent-set lower bound from several deterministic orders.
- **Dense components** — converted to a maximum-clique problem on the
  complement graph and solved with a bitmask colouring
  branch-and-bound (Tomita-style): greedy colouring of the candidate
  set gives the pruning bound, vertices are branched on from the
  largest colour down, and repeated candidate sets are memoised.

Self-loops force their vertex into the cover. Vertex labels may be
0-based or 1-based; the parser detects which from the labels present
(a `0` proves 0-based, an `N` proves 1-based, and with neither the two
readings are isomorphic). Duplicate edges are harmless.

## Input and output

Input: first line `T` (number of graphs). Each graph starts with
`N M`, followed by `M` lines `u v` for the undirected edges. Output:
one integer per graph, the exact minimum vertex cover size.

In the grader, the program finds the only `*.in` file in `/input` and
writes the answers to `/output/<id>.out`, creating `/output` if needed.

## How to run

Grader mode (reads `/input`, writes `/output`):

```sh
python3 -P -s main.py
```

Local testing, when `/input` is absent or empty — file paths:

```sh
python3 main.py input.txt output.txt
python3 main.py input.txt          # answers to stdout
```

or standard input/output:

```sh
printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' | python3 main.py
# 3
# 3
# 2
```
