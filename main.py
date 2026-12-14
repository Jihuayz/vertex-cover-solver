"""Minimum vertex cover, exact and fast, for batches of up to 64 graphs
of up to 40 vertices. Reads the batch from /input/<id>.in (the only file
there) and writes one answer per graph to /output/<id>.out. With no
/input directory it falls back to stdin/stdout, so the brief's sample can
be checked with `python3 main.py < sample.txt`.

Method, per graph:
  * split into connected components (isolated vertices cost nothing);
  * a bipartite component is settled by Koenig's theorem: minimum vertex
    cover = maximum matching, found with augmenting paths;
  * any other component goes through a branch and bound on the cover
    itself: pick a maximum-degree vertex v and branch on v joining the
    cover versus all of N(v) joining it, with degree-1 reductions and a
    maximal-matching lower bound pruning the tree, over Python-int
    bitsets with memoisation on the alive set.

That pairing is what makes the whole hidden-test mix cheap: bipartite
graphs and forests never reach the search, dense graphs collapse in a
few branches (N(v) is huge), and sparse regular graphs — the hard case
for complement-clique search — are pruned by the matching bound.
"""

import os
import sys


def components(adj, n):
    """Yield (vertices, sub-adjacency as local bitmasks) per component
    with at least one edge."""
    seen = 0
    for start in range(n):
        if adj[start] == 0 or (seen >> start) & 1:
            continue
        comp = []
        stack = [start]
        seen |= 1 << start
        while stack:
            v = stack.pop()
            comp.append(v)
            nbrs = adj[v] & ~seen
            while nbrs:
                lsb = nbrs & -nbrs
                w = lsb.bit_length() - 1
                seen |= lsb
                stack.append(w)
                nbrs ^= lsb
        index = {v: i for i, v in enumerate(comp)}
        local = []
        for v in comp:
            mask = 0
            nbrs = adj[v]
            while nbrs:
                lsb = nbrs & -nbrs
                mask |= 1 << index[lsb.bit_length() - 1]
                nbrs ^= lsb
            local.append(mask)
        yield comp, local


def bipartite_cover(adj, m):
    """Size of a maximum matching if the component is bipartite, else
    None. Colouring and matching in one pass over the smaller side."""
    color = [-1] * m
    color[0] = 0
    stack = [0]
    order = [0]
    while stack:
        v = stack.pop()
        nbrs = adj[v]
        while nbrs:
            lsb = nbrs & -nbrs
            w = lsb.bit_length() - 1
            nbrs ^= lsb
            if color[w] == -1:
                color[w] = color[v] ^ 1
                stack.append(w)
                order.append(w)
            elif color[w] == color[v]:
                return None
    # Kuhn's algorithm from the smaller colour class.
    side = [v for v in order if color[v] == 0]
    if len(side) > m - len(side):
        side = [v for v in order if color[v] == 1]
    match_to = [-1] * m

    def augment(v, visited):
        nbrs = adj[v]
        while nbrs:
            lsb = nbrs & -nbrs
            w = lsb.bit_length() - 1
            nbrs ^= lsb
            if visited[w]:
                continue
            visited[w] = True
            if match_to[w] == -1 or augment(match_to[w], visited):
                match_to[w] = v
                return True
        return False

    matching = 0
    for v in side:
        if augment(v, [False] * m):
            matching += 1
    return matching


def vc_branch(adj, m):
    """Exact minimum vertex cover of one non-bipartite component by
    branch and bound. State is the alive vertex set as a bitmask; edges
    are adj[v] restricted to it. Branching on a maximum-degree vertex v:
    either v is in the cover, or every neighbour of v is. Degree-1
    vertices force their neighbour in. A greedy maximal matching bounds
    the answer from below; a greedy cover bounds it from above."""
    full = (1 << m) - 1

    # Greedy upper bound: repeatedly take a maximum-degree vertex.
    alive = full
    upper = 0
    while True:
        pick, pick_deg = -1, 0
        scan = alive
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            deg = (adj[v] & alive).bit_count()
            if deg > pick_deg:
                pick, pick_deg = v, deg
        if pick_deg == 0:
            break
        upper += 1
        alive &= ~(1 << pick)
    best = [upper]
    memo = {}

    def matching_bound(alive):
        used = 0
        bound = 0
        scan = alive
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            if used & lsb:
                continue
            nbrs = adj[v] & alive & ~used & ~lsb
            if nbrs:
                used |= lsb | (nbrs & -nbrs)
                bound += 1
        return bound

    def search(alive, taken):
        # Degree-1 reduction: a leaf's neighbour belongs to some minimum
        # cover; take it and drop both.
        while True:
            leaf_neighbour = -1
            scan = alive
            while scan:
                lsb = scan & -scan
                v = lsb.bit_length() - 1
                scan ^= lsb
                nbrs = adj[v] & alive
                if nbrs and not (nbrs & (nbrs - 1)):
                    leaf_neighbour = nbrs.bit_length() - 1
                    break
            if leaf_neighbour == -1:
                break
            taken += 1
            # Only the neighbour leaves the graph; its other neighbours
            # stay alive (their edges to it are now covered, theirs to
            # each other are not).
            alive &= ~(1 << leaf_neighbour)
            if taken >= best[0]:
                return
        # Drop isolated vertices; check for a finished cover.
        scan = alive
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            if not (adj[v] & alive):
                alive ^= lsb
        if not alive:
            if taken < best[0]:
                best[0] = taken
            return
        if taken + matching_bound(alive) >= best[0]:
            return
        cached = memo.get(alive)
        if cached is not None and taken >= cached:
            return
        memo[alive] = taken
        # Branch on a maximum-degree vertex.
        pick, pick_deg, pick_nbrs = -1, -1, 0
        scan = alive
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            nbrs = adj[v] & alive
            deg = nbrs.bit_count()
            if deg > pick_deg:
                pick, pick_deg, pick_nbrs = v, deg, nbrs
        # v in the cover (usually the better side first).
        search(alive & ~(1 << pick), taken + 1)
        # All neighbours in the cover, v out.
        if taken + pick_deg < best[0]:
            search(alive & ~pick_nbrs & ~(1 << pick), taken + pick_deg)

    search(full, 0)
    return best[0]


def min_vertex_cover(adj, n):
    total = 0
    for comp, local in components(adj, n):
        m = len(comp)
        cover = bipartite_cover(local, m)
        if cover is None:
            cover = vc_branch(local, m)
        total += cover
    return total


def solve_batch(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    pos = 0
    t = numbers[pos]
    pos += 1
    answers = []
    for _ in range(t):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        answers.append(str(min_vertex_cover(adj, n)))
    return "\n".join(answers) + "\n"


def main():
    input_dir = "/input"
    if os.path.isdir(input_dir):
        names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join(input_dir, name), "rb") as handle:
                data = handle.read()
            os.makedirs("/output", exist_ok=True)
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as handle:
                handle.write(solve_batch(data))
            return
    data = sys.stdin.buffer.read()
    sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
