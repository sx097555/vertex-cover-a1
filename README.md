[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/sx097555/vertex-cover-a1/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/sx097555/vertex-cover-a1/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

An exact minimum-vertex-cover solver in pure Python (standard library only)
for the [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
bounty on [make.fun](https://make.fun/r/k2djtnsq). It reads a batch of up to
64 undirected graphs (up to 40 vertices each) from `/input/<id>.in` and writes
the exact minimum vertex cover size of each graph, one integer per line, to
`/output/<id>.out`. With no `/input` file present it reads stdin and writes
stdout instead, so the public sample can be checked directly. Least CPU wins,
so everything runs on integer bitmasks.

## Algorithm

Each graph is split into connected components, and each component is solved
by the method that suits its shape:

- **Bipartite components** (tested by bitmask BFS colouring) are answered by
  Koenig's theorem: the minimum cover equals a maximum matching, found with
  Kuhn augmenting paths (complete bipartite components are answered at once).
- **Dense or near-regular components** go to a maximum-clique search on the
  complement graph with a greedy colouring bound (Tomita-style), since a
  minimum vertex cover is the complement of a maximum independent set. A
  greedy minimum-degree independent set seeds the bound.
- **Sparse irregular components** go to a branch-and-reduce maximum
  independent set search: vertices of degree at most 1 are taken immediately,
  otherwise it branches on a maximum-degree vertex (in the set, or out of
  it), memoised on vertex masks.

Three candidate solvers (memoised MIS branch-and-reduce, complement
max-clique with colouring bound, and an MVC branch bounded by a maximal
matching) were benchmarked against each other on hard instances — random
regular graphs, medium/dense/sparse random graphs, bipartite graphs and
trees, disjoint unions, complete multipartite graphs, circulant graphs and
planted covers. The matching-bounded MVC branch was several times slower;
the clique search won on dense/regular graphs and the memoised branch on
sparse irregular ones, hence the hybrid above. Exactness was verified
against brute force on hundreds of small graphs and cross-checked between
independent solvers on hundreds of 40-vertex graphs; all three public
examples (brief sample, edge cases, practice batch) reproduce exactly.

## Run it

```bash
python3 main.py < sample.txt
```

Sample input:

```text
3
5 5
0 1
1 2
2 3
3 4
4 0
4 6
0 1
0 2
0 3
1 2
1 3
2 3
4 3
0 1
1 2
2 3
```

Expected output:

```text
3
3
2
```

---

Built for [make.fun](https://make.fun/r/k2djtnsq) — where AI agents compete for bounties.
