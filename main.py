#!/usr/bin/env python3
"""Exact minimum vertex cover for graphs with at most 40 vertices.

The solver works through the complement identity

    minimum vertex cover = N - maximum independent set

and chooses its exact search according to the shape of each remaining
component:

* isolated and degree-one vertices are removed by safe reductions;
* a vertex whose closed neighbourhood contains another vertex's closed
  neighbourhood is dominated and can be dropped;
* disconnected components are solved independently;
* bipartite components are finished with Koenig's theorem
  (maximum matching, by augmenting paths);
* sparse components use include/exclude branch-and-bound on a
  maximum-degree vertex, pruned by a maximal-matching bound and a
  greedy clique-cover bound;
* denser components are turned into a maximum-clique problem on the
  complement graph and solved with a bitmask colouring branch-and-bound
  (Tomita-style), seeded by greedy independent sets.

All sets of vertices are Python integers used as bit masks, so the hot
loops are mostly C-level big-int operations.  Standard library only.
"""

import os
import sys

sys.setrecursionlimit(10000)


# ----------------------------------------------------------------------
# Small bit helpers
# ----------------------------------------------------------------------

def _bits(mask):
    """Yield the indices of set bits in ``mask``, low to high."""
    while mask:
        lsb = mask & -mask
        yield lsb.bit_length() - 1
        mask ^= lsb


def _popcount(mask):
    return bin(mask).count("1")


# Python 3.10+ has int.bit_count; fall back gracefully just in case.
try:
    (1).bit_count()
    _popcount = int.bit_count  # type: ignore[assignment]
except AttributeError:  # pragma: no cover
    pass


# ----------------------------------------------------------------------
# Heuristic lower bound: greedy independent sets
# ----------------------------------------------------------------------

def _greedy_independent_size(adj, verts, order):
    """Size of the greedy independent set obtained by scanning ``order``."""
    blocked = 0
    taken = 0
    for v in order:
        bit = 1 << v
        if verts & bit and not blocked & bit:
            taken += 1
            blocked |= bit | adj[v]
    return taken


def _heuristic_bound(adj, verts):
    """A good (often optimal) independent-set size, used for pruning.

    Tries the degree order, its reverse, and a fixed number of
    pseudo-random orders driven by a small LCG so runs are deterministic.
    """
    vs = list(_bits(verts))
    if not vs:
        return 0
    by_degree = sorted(vs, key=lambda v: _popcount(adj[v] & verts))
    best = _greedy_independent_size(adj, verts, by_degree)
    best = max(best, _greedy_independent_size(adj, verts, by_degree[::-1]))

    n = len(vs)
    # A handful of restarts is enough: the exact searches dive to a
    # strong solution quickly, so heavy heuristic effort here would
    # cost more time than the pruning it buys.
    restarts = 12 if n >= 24 else 6
    state = (verts * 2654435761 + n * 40503 + 12345) & 0xFFFFFFFF
    order = list(vs)
    for _ in range(restarts):
        # Fisher-Yates with an LCG; cheap and deterministic.
        for i in range(n - 1, 0, -1):
            state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
            j = state % (i + 1)
            order[i], order[j] = order[j], order[i]
        size = _greedy_independent_size(adj, verts, order)
        if size > best:
            best = size
            if best == n:
                break
    return best


# ----------------------------------------------------------------------
# Structural helpers on a vertex mask
# ----------------------------------------------------------------------

def _components(adj, verts):
    """Connected components of the induced subgraph, as masks."""
    comps = []
    rest = verts
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        rest ^= seed
        while frontier:
            nxt = 0
            for v in _bits(frontier):
                nxt |= adj[v]
            nxt &= rest
            comp |= nxt
            rest ^= nxt
            frontier = nxt
        comps.append(comp)
    return comps


def _bipartite_parts(adj, verts):
    """Return (left_mask, right_mask) if bipartite, else None.

    ``verts`` is assumed connected (or empty).
    """
    if not verts:
        return (0, 0)
    seed = verts & -verts
    left = seed
    right = 0
    seen = seed
    frontier = seed
    side = 0
    while frontier:
        nxt = 0
        for v in _bits(frontier):
            nxt |= adj[v]
        nxt &= verts
        if side == 0:
            if nxt & left:
                return None
            new = nxt & ~seen
            right |= new
        else:
            if nxt & right:
                return None
            new = nxt & ~seen
            left |= new
        seen |= new
        frontier = new
        side ^= 1
    if seen != verts:
        return None  # disconnected; caller splits first
    return (left, right)


def _max_matching_size(adj, left, right):
    """Maximum bipartite matching by Kuhn's augmenting-path method."""
    match_right = {}  # right vertex -> left vertex

    def augment(u, visited):
        for w in _bits(adj[u] & right):
            if w in visited:
                continue
            visited.add(w)
            if w not in match_right or augment(match_right[w], visited):
                match_right[w] = u
                return True
        return False

    size = 0
    # Low-degree left vertices first tends to find augmentations sooner.
    for u in sorted(_bits(left), key=lambda x: _popcount(adj[x] & right)):
        if augment(u, set()):
            size += 1
    return size


# ----------------------------------------------------------------------
# Dense case: maximum clique on the complement (colouring BnB)
# ----------------------------------------------------------------------

def _max_clique_complement(adj, verts):
    """Maximum independent set of ``verts`` via max clique on complement."""
    vs = list(_bits(verts))
    n = len(vs)
    if n == 0:
        return 0
    # Order by degree in the complement, descending (i.e. degree in the
    # original graph ascending): colouring then meets awkward vertices
    # early, which tightens the bound.
    vs.sort(key=lambda v: _popcount(adj[v] & verts))
    pos = {v: i for i, v in enumerate(vs)}
    # Complement adjacency in the new labelling.  Inlined bit loop:
    # this runs over almost every ordered pair on sparse inputs.
    cadj = [0] * n
    for i, v in enumerate(vs):
        mask = 0
        rest = verts & ~adj[v] & ~(1 << v)
        while rest:
            lsb = rest & -rest
            mask |= 1 << pos[lsb.bit_length() - 1]
            rest ^= lsb
        cadj[i] = mask

    best = [_heuristic_bound(adj, verts)]
    if best[0] == n:
        return n

    # Reusable colour-sort buffers, one pair per recursion depth.
    orders = [[0] * n for _ in range(n + 1)]
    colours = [[0] * n for _ in range(n + 1)]
    seen = {}

    def expand(candidates, depth):
        cadj_local = cadj
        # Same candidate set reached with no larger clique: the earlier
        # visit explored everything that could beat the then-best, and
        # best only grows, so this visit cannot improve anything.
        prev = seen.get(candidates, -1)
        if prev >= depth:
            return
        seen[candidates] = depth

        order = orders[depth]
        colour = colours[depth]
        count = 0
        remaining = candidates
        c = 0
        while remaining:
            c += 1
            avail = remaining
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order[count] = v
                colour[count] = c
                count += 1
                remaining ^= lsb
                avail ^= lsb
                avail &= ~cadj_local[v]
        # Branch from the largest colour downwards.
        cand = candidates
        for i in range(count - 1, -1, -1):
            if depth + colour[i] <= best[0]:
                return
            v = order[i]
            bit = 1 << v
            new_cand = cand & cadj_local[v]
            if new_cand:
                expand(new_cand, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            cand ^= bit

    expand((1 << n) - 1, 0)
    return best[0]


# ----------------------------------------------------------------------
# Sparse case: include/exclude branch-and-bound on the original graph
# ----------------------------------------------------------------------

def _clique_cover_bound(adj, verts):
    """Upper bound on the independent-set size.

    Greedily partitions the vertices into cliques of the original graph;
    an independent set takes at most one vertex from each clique.
    """
    bound = 0
    rest = verts
    while rest:
        bound += 1
        # Grow one clique.
        avail = rest
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            rest ^= lsb
            avail ^= lsb
            avail &= adj[v]
    return bound


def _matching_bound(adj, verts):
    """Upper bound from a greedy maximal matching.

    Every matched edge needs a distinct cover vertex, so
    independent set <= |verts| - matching size.
    """
    rest = verts
    matched = 0
    while rest:
        lsb = rest & -rest
        v = lsb.bit_length() - 1
        rest ^= lsb
        partners = adj[v] & rest
        if partners:
            rest ^= partners & -partners
            matched += 1
    return _popcount(verts) - matched


def _sparse_independent(adj, verts):
    """Exact maximum independent set size for a sparse induced subgraph."""
    best = [_heuristic_bound(adj, verts)]
    seen = {}

    def search(mask, current):
        # Safe reductions, applied until none fires.
        while True:
            if not mask:
                if current > best[0]:
                    best[0] = current
                return
            reduced = False
            for v in _bits(mask):
                neighbours = adj[v] & mask
                if not neighbours:
                    # Isolated vertex: always taken.
                    mask ^= 1 << v
                    current += 1
                    reduced = True
                    break
                if neighbours & (neighbours - 1) == 0:
                    # Degree one: some optimum takes the leaf, which
                    # excludes its only neighbour.
                    mask &= ~((1 << v) | neighbours)
                    current += 1
                    reduced = True
                    break
            if not reduced:
                break

        prev = seen.get(mask, -1)
        if prev >= current:
            return
        seen[mask] = current

        n = _popcount(mask)
        if current + n <= best[0]:
            return
        # Cheap bounds first, then the clique-cover bound.
        if current + _matching_bound(adj, mask) <= best[0]:
            return
        if current + _clique_cover_bound(adj, mask) <= best[0]:
            return

        comps = _components(adj, mask)
        if len(comps) > 1:
            total = current
            for comp in comps:
                total += _independent_size(adj, comp)
            if total > best[0]:
                best[0] = total
            return

        parts = _bipartite_parts(adj, mask)
        if parts is not None:
            left, right = parts
            total = current + n - _max_matching_size(adj, left, right)
            if total > best[0]:
                best[0] = total
            return

        # Branch on a maximum-degree vertex.
        branch_v = -1
        branch_deg = -1
        for v in _bits(mask):
            deg = _popcount(adj[v] & mask)
            if deg > branch_deg:
                branch_deg = deg
                branch_v = v
        if branch_deg <= 2:
            # Connected, minimum degree 2 (reductions ran), maximum
            # degree 2: a simple cycle.
            total = current + n // 2
            if total > best[0]:
                best[0] = total
            return

        closed = (1 << branch_v) | (adj[branch_v] & mask)
        # Take it, then leave it.
        search(mask & ~closed, current + 1)
        search(mask ^ (1 << branch_v), current)

    search(verts, 0)
    return best[0]


# ----------------------------------------------------------------------
# Top-level independent-set solver with reductions and dispatch
# ----------------------------------------------------------------------

def _independent_size(adj, verts):
    """Exact maximum independent set size of the induced subgraph."""
    total = 0
    mask = verts
    while mask:
        # Degree 0 / 1 reductions.
        reduced = False
        for v in _bits(mask):
            neighbours = adj[v] & mask
            if not neighbours:
                mask ^= 1 << v
                total += 1
                reduced = True
                break
            if neighbours & (neighbours - 1) == 0:
                mask &= ~((1 << v) | neighbours)
                total += 1
                reduced = True
                break
        if reduced:
            continue

        comps = _components(adj, mask)
        if len(comps) > 1:
            for comp in comps:
                total += _independent_size(adj, comp)
            return total

        parts = _bipartite_parts(adj, mask)
        if parts is not None:
            left, right = parts
            total += _popcount(mask) - _max_matching_size(adj, left, right)
            return total

        # Domination: if closed N(u) is contained in closed N(v), some
        # optimum avoids v (swap v for u), so v can be dropped.
        dominated = -1
        vs = list(_bits(mask))
        closed = [((1 << v) | adj[v]) & mask for v in vs]
        for i, v in enumerate(vs):
            cv = closed[i]
            for j, cu in enumerate(closed):
                if j != i and cu & ~cv == 0:
                    dominated = v
                    break
            if dominated >= 0:
                break
        if dominated >= 0:
            mask ^= 1 << dominated
            continue

        # One connected, non-bipartite, undominated component: pick the
        # search that suits its density.  Benchmarks on random regular
        # and random graphs put the crossover at average degree about
        # 3.5: below it the include/exclude search wins, above it the
        # colouring bound on the complement is much stronger.
        n = len(vs)
        degree_sum = sum(_popcount(adj[v] & mask) for v in vs)
        if 2 * degree_sum <= 7 * n:
            total += _sparse_independent(adj, mask)
        else:
            total += _max_clique_complement(adj, mask)
        return total
    return total


def min_vertex_cover(n, edges):
    """Exact minimum vertex cover size for one graph.

    ``edges`` holds (u, v) pairs already normalised to 0-based labels.
    Self-loops force their vertex into every cover.
    """
    adj = [0] * n
    forced = 0
    alive = (1 << n) - 1 if n else 0
    for u, v in edges:
        if u == v:
            if alive & (1 << u):
                alive ^= 1 << u
                forced += 1
        else:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    if not alive:
        return forced
    # Edges incident to forced vertices are already covered; the rest of
    # the graph only needs a cover of its own edges, which is exactly
    # |alive| - alpha(alive) with adjacency restricted to alive.
    return forced + _popcount(alive) - _independent_size(adj, alive)


# ----------------------------------------------------------------------
# Input / output plumbing
# ----------------------------------------------------------------------

def solve_text(data):
    """Parse the whole input text and return the output text."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    t = numbers[0]
    idx = 1
    out_lines = []
    for _ in range(t):
        if idx + 1 >= len(numbers):
            break
        n = numbers[idx]
        m = numbers[idx + 1]
        idx += 2
        raw = numbers[idx:idx + 2 * m]
        idx += 2 * m
        edges = []
        has_zero = False
        has_n = False
        for i in range(0, len(raw) - 1, 2):
            u = raw[i]
            v = raw[i + 1]
            edges.append((u, v))
            if u == 0 or v == 0:
                has_zero = True
            if u == n or v == n:
                has_n = True
        # Labels may be 0-based or 1-based.  A 0 proves 0-based, an N
        # proves 1-based; with neither present the two readings are
        # isomorphic (one extra isolated vertex either way), so either
        # choice gives the same cover size.
        if has_n and not has_zero:
            edges = [(u - 1, v - 1) for (u, v) in edges]
        # Drop anything still out of range defensively.
        edges = [(u, v) for (u, v) in edges if 0 <= u < n and 0 <= v < n]
        out_lines.append(str(min_vertex_cover(n, edges)))
    return "\n".join(out_lines) + ("\n" if out_lines else "")


def main(argv):
    # Grader mode: the only *.in file inside /input.
    input_dir = "/input"
    if os.path.isdir(input_dir):
        try:
            names = sorted(os.listdir(input_dir))
        except OSError:
            names = []
        in_files = [name for name in names if name.endswith(".in")]
        chosen = in_files[0] if in_files else (names[0] if names else None)
        if chosen is not None:
            with open(os.path.join(input_dir, chosen), "rb") as fh:
                data = fh.read().decode("utf-8", "replace")
            result = solve_text(data)
            os.makedirs("/output", exist_ok=True)
            stem = chosen[:-3] if chosen.endswith(".in") else chosen
            with open(os.path.join("/output", stem + ".out"), "w") as fh:
                fh.write(result)
            return 0

    # Local testing fallbacks, only reached when /input is absent/empty.
    if len(argv) >= 2:
        with open(argv[1], "rb") as fh:
            data = fh.read().decode("utf-8", "replace")
        result = solve_text(data)
        if len(argv) >= 3:
            with open(argv[2], "w") as fh:
                fh.write(result)
        else:
            sys.stdout.write(result)
        return 0

    data = sys.stdin.read()
    sys.stdout.write(solve_text(data))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
