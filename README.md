# vertex-cover-solver

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Jihuayz/vertex-cover-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Jihuayz/vertex-cover-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs of up to 40 vertices, in one standard-library Python file. Reads `/input/<id>.in`, writes one answer per graph to `/output/<id>.out` (stdin/stdout fallback for the brief's sample: `3 3 2`).

## Method

Per graph, in order:

1. **Connected components** — isolated vertices cost nothing, small components stay small.
2. **Bipartite components by König's theorem** — minimum vertex cover equals maximum matching, found with augmenting paths from the smaller colour class. Forests, grids, crowns and every other bipartite graph never reach the search.
3. **Branch and bound on the cover itself** for the rest: branch on a maximum-degree vertex `v` — either `v` joins the cover or all of `N(v)` does — with degree-1 reductions (a leaf's neighbour is forced in), a maximal-matching lower bound, a greedy upper bound, and memoisation on the alive set. Adjacency is Python-int bitsets throughout, so the inner loops are single machine-word operations.

Dense graphs collapse in a few branches because `N(v)` is huge; sparse regular graphs are pruned by the matching bound; repeated edges and isolated vertices are absorbed while parsing.

## Run

```sh
python3 -P -s main.py < sample.txt
```

Python 3.13, standard library only, no network, deterministic output. Verified against the kit's three public examples (brief, edges, practice) and against brute force on hundreds of small random graphs.

## License

MIT — see [LICENSE](LICENSE).

---

Built for the [u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) competition on make.fun.
