#!/usr/bin/env python3
"""Exact minimum vertex cover for graphs with at most 40 vertices.

Reads the single file in /input, writes one answer per graph to the
same-stem file in /output.  Python standard library only.

Method, per connected component:
  * isolated vertices dropped, components solved separately;
  * bipartite components solved exactly by Koenig's theorem
    (minimum cover = maximum matching, Kuhn augmenting paths
    seeded with a greedy maximal matching);
  * domination reduction (N[u] subset of N[v] => some minimum
    cover contains v);
  * general components: minimum cover = n - maximum independent
    set = n - maximum clique in the complement, solved with a
    Tomita-style branch and bound whose greedy colouring bound is
    computed with bitset operations.  Benchmarking on generated
    hard families (random regular degree 3-13, G(40,p) for
    p = 0.08..0.9, planted covers) showed this core beating
    direct vertex-cover branching at every density, so branching
    (max-degree vertex, degree-1 reduction, maximal-matching
    lower bound) remains only as a fallback if the clique search
    exceeds a generous node budget on a pathological instance.
All adjacency is held in Python int bitmasks.
"""

import os
import sys

sys.setrecursionlimit(10000)


def bits(mask):
    """Yield indices of set bits in mask."""
    while mask:
        lsb = mask & -mask
        yield lsb.bit_length() - 1
        mask ^= lsb


# ---------------------------------------------------------------- heuristics

def greedy_mis_size(adj, alive):
    """Size of a greedy maximal independent set.

    Min-degree iterative pass: repeatedly take a minimum-degree
    vertex and delete it with its neighbours.  Benchmarking showed
    extra order-based passes cost more CPU than the slightly better
    bound saves in search nodes.
    """
    rest = alive
    chosen = 0
    while rest:
        best_v = -1
        best_d = 100
        m = rest
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & rest).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
        chosen += 1
        rest &= ~((1 << best_v) | adj[best_v])
    return chosen


def greedy_vc_size(adj, alive):
    """Upper bound on the cover size from greedy heuristics."""
    n = alive.bit_count()
    ub = n - greedy_mis_size(adj, alive)
    # Max-degree removal greedy.
    rest = alive
    taken = 0
    while True:
        # strip isolated vertices
        iso = 0
        for v in bits(rest):
            if not adj[v] & rest:
                iso |= 1 << v
        rest &= ~iso
        if not rest:
            break
        v = max(bits(rest), key=lambda x: (adj[x] & rest).bit_count())
        taken += 1
        rest &= ~(1 << v)
    if taken < ub:
        ub = taken
    return ub


def matching_lower_bound(adj, alive):
    """Size of a greedy maximal matching: a lower bound on any cover."""
    rest = alive
    size = 0
    while rest:
        lsb = rest & -rest
        v = lsb.bit_length() - 1
        nbrs = adj[v] & rest & ~lsb
        if nbrs:
            size += 1
            rest &= ~lsb & ~(nbrs & -nbrs)
        else:
            rest &= ~lsb
    return size


# ---------------------------------------------------------------- bipartite

def bipartite_parts(adj, alive):
    """Return (left_mask, right_mask) if bipartite, else None."""
    left = 0
    right = 0
    rest = alive
    while rest:
        seed = rest & -rest
        left |= seed
        frontier = seed
        rest &= ~seed
        colour = 0  # frontier currently sits in `left`
        while frontier:
            nbrs = 0
            m = frontier
            while m:
                lsb = m & -m
                nbrs |= adj[lsb.bit_length() - 1]
                m ^= lsb
            nbrs &= alive
            if colour == 0:
                if nbrs & left:
                    return None
                new = nbrs & rest
                right |= new
            else:
                if nbrs & right:
                    return None
                new = nbrs & rest
                left |= new
            rest &= ~new
            frontier = new
            colour ^= 1
    return left, right


def bipartite_cover(adj, left, right):
    """Maximum matching size in a bipartite graph (Koenig)."""
    # Match from the smaller side.
    if left.bit_count() > right.bit_count():
        left, right = right, left
    left_verts = list(bits(left))
    nbr_lists = {v: list(bits(adj[v] & right)) for v in left_verts}
    match_r = {}  # right vertex -> left vertex
    # Greedy seed matching, lowest degree first.
    for v in sorted(left_verts, key=lambda x: len(nbr_lists[x])):
        for u in nbr_lists[v]:
            if u not in match_r:
                match_r[u] = v
                break
    matched_l = set(match_r.values())
    if len(match_r) == min(len(left_verts), right.bit_count()):
        return len(match_r)

    def augment(v, seen):
        for u in nbr_lists[v]:
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    for v in left_verts:
        if v not in matched_l:
            augment(v, set())
    return len(match_r)


# ---------------------------------------------------------------- max clique
# Maximum clique in the complement graph H (== maximum independent set
# in the original), Tomita-style branch and bound.  Colouring is done
# with bitsets: colour classes are extracted one at a time as greedy
# maximal independent sets of H, which is O(n) word operations per
# colouring instead of O(n * colours) list work.  Vertices are
# labelled by ascending original degree (see solve_graph), so taking
# the lowest set bit first colours high-degree-in-H vertices first.

class _CliqueBudgetExceeded(Exception):
    pass


# Far above the node count of any benchmarked family (hundreds per
# graph); only a pathological instance for this core falls back to
# the vertex-cover branching solver.
CLIQUE_NODE_BUDGET = 25000


def max_clique_complement(adj, alive):
    # Complement adjacency within alive, no self loops.
    comp = [0] * len(adj)
    m = alive
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        comp[v] = alive & ~adj[v] & ~lsb
    best = greedy_mis_size(adj, alive)
    nodes = 0

    def colour(cand):
        """Greedy colouring of H; return (order, colour bounds).

        Order is grouped by colour class, bounds non-decreasing, so a
        clique inside order[:i+1] has at most bounds[i] vertices.
        """
        order = []
        bounds = []
        colour_no = 0
        rest = cand
        while rest:
            colour_no += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(colour_no)
                rest &= ~lsb
                avail &= ~lsb & ~comp[v]
        return order, bounds

    def expand(depth, cand, order, bounds):
        nonlocal best, nodes
        nodes += 1
        if nodes > CLIQUE_NODE_BUDGET:
            raise _CliqueBudgetExceeded
        mask = cand
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = order[i]
            mask &= ~(1 << v)
            new = mask & comp[v]
            if new:
                if depth + 1 + new.bit_count() > best:
                    new_order, new_bounds = colour(new)
                    expand(depth + 1, new, new_order, new_bounds)
            elif depth + 1 > best:
                best = depth + 1

    order, bounds = colour(alive)
    if bounds and bounds[-1] > best:
        expand(0, alive, order, bounds)
    return best


# ---------------------------------------------------------------- VC branch

def vc_branch(adj, alive):
    """Exact minimum cover by branching on a max-degree vertex."""
    best = greedy_vc_size(adj, alive)
    if matching_lower_bound(adj, alive) >= best:
        return best

    def search(alive, taken):
        nonlocal best
        # Reductions: isolated vertices drop out; a leaf's neighbour
        # is in some minimum cover.
        while True:
            if taken >= best:
                return
            iso = 0
            leaf = -1
            leaf_nbr = -1
            m = alive
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = adj[v] & alive
                if not d:
                    iso |= lsb
                elif d & (d - 1) == 0:
                    leaf = v
                    leaf_nbr = d.bit_length() - 1
            if iso:
                alive &= ~iso
                if not alive:
                    if taken < best:
                        best = taken
                    return
                continue
            if leaf_nbr >= 0:
                # Take the leaf's neighbour into the cover; only the
                # leaf and that neighbour leave the graph (the
                # neighbour's other neighbours stay, their edges to
                # it are covered but they may still be needed).
                taken += 1
                alive &= ~((1 << leaf) | (1 << leaf_nbr))
                if not alive:
                    if taken < best:
                        best = taken
                    return
                continue
            break
        # Split into components if disconnected.
        comps = components(adj, alive)
        if len(comps) > 1:
            total = taken + sum(solve_component(adj, c) for c in comps)
            if total < best:
                best = total
            return
        # Lower bound prune.
        if taken + matching_lower_bound(adj, alive) >= best:
            return
        # Branch on a maximum-degree vertex.
        v = -1
        best_d = -1
        m = alive
        while m:
            lsb = m & -m
            x = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[x] & alive).bit_count()
            if d > best_d:
                best_d = d
                v = x
        nbrs = adj[v] & alive
        # Branch 1: v in the cover.
        search(alive & ~(1 << v), taken + 1)
        # Branch 2: v out, so every neighbour is in.
        taken2 = taken + nbrs.bit_count()
        if taken2 < best:
            search(alive & ~(1 << v) & ~nbrs, taken2)

    search(alive, 0)
    return best


# ---------------------------------------------------------------- components

def components(adj, alive):
    comps = []
    rest = alive
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        rest &= ~seed
        while frontier:
            nbrs = 0
            m = frontier
            while m:
                lsb = m & -m
                nbrs |= adj[lsb.bit_length() - 1]
                m ^= lsb
            new = nbrs & rest
            comp |= new
            rest &= ~new
            frontier = new
        comps.append(comp)
    return comps


def domination_reduce(adj, alive):
    """Apply domination: if N[u] subset of N[v] (u != v), some minimum
    cover contains v, so take v.  A dominator of u must be a neighbour
    of u, so only neighbour pairs are checked.  Returns (alive, taken).
    """
    taken = 0
    while True:
        # Only low-degree vertices are checked as the dominated side:
        # scanning every neighbour pair costs more on dense graphs
        # than the clique core saves, and the reductions that matter
        # in practice (leaves, twins, pendant structures) all have a
        # low-degree dominated vertex.
        closed = {}
        dominator = -1
        m = alive
        while m and dominator < 0:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            nbrs = adj[u] & alive
            if nbrs.bit_count() > 3:
                continue
            cu = nbrs | lsb
            while nbrs:
                bit = nbrs & -nbrs
                v = bit.bit_length() - 1
                nbrs ^= bit
                cv = closed.get(v)
                if cv is None:
                    cv = (adj[v] & alive) | bit
                    closed[v] = cv
                if cu | cv == cv:
                    dominator = v
                    break
        if dominator < 0:
            return alive, taken
        taken += 1
        alive &= ~(1 << dominator)
        if not alive:
            return alive, taken


def solve_component(adj, alive):
    # Strip isolated vertices.
    iso = 0
    m = alive
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        if not adj[v] & alive:
            iso |= lsb
    alive &= ~iso
    if not alive:
        return 0
    comps = components(adj, alive)
    if len(comps) > 1:
        return sum(solve_component(adj, c) for c in comps)
    alive, taken = domination_reduce(adj, alive)
    if taken:
        # Domination may disconnect or isolate vertices; the recursive
        # call redoes the cheap structural checks.
        return taken + (solve_component(adj, alive) if alive else 0)
    n = alive.bit_count()
    deg_sum = 0
    m = alive
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        deg_sum += (adj[v] & alive).bit_count()
    if deg_sum == n * (n - 1):
        return n - 1  # complete graph
    parts = bipartite_parts(adj, alive)
    if parts is not None:
        return bipartite_cover(adj, parts[0], parts[1])
    try:
        return n - max_clique_complement(adj, alive)
    except _CliqueBudgetExceeded:
        return vc_branch(adj, alive)


def solve_graph(n, adj):
    if n == 0:
        return 0
    # Relabel by ascending degree when the graph is sparse enough for
    # relabelling to be cheap: the clique core colours lowest labels
    # first, and low original degree means high complement degree.
    # On dense graphs relabelling costs more than it saves.
    if n >= 16:
        deg_sum = sum(a.bit_count() for a in adj)
        if deg_sum <= 13 * n:
            order = sorted(range(n), key=lambda v: adj[v].bit_count())
            pos = [0] * n
            for i, v in enumerate(order):
                pos[v] = i
            relabelled = [0] * n
            for i, v in enumerate(order):
                mask = 0
                nbrs = adj[v]
                while nbrs:
                    lsb = nbrs & -nbrs
                    mask |= 1 << pos[lsb.bit_length() - 1]
                    nbrs ^= lsb
                relabelled[i] = mask
            adj = relabelled
    return solve_component(adj, (1 << n) - 1)


# ---------------------------------------------------------------- driver

def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    cache = {}
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        key = (n, tuple(adj))
        ans = cache.get(key)
        if ans is None:
            ans = solve_graph(n, adj)
            cache[key] = ans
        out.append(str(ans))
    return "\n".join(out) + "\n"


def main():
    names = [name for name in os.listdir("/input") if name.endswith(".in")]
    if not names:
        names = os.listdir("/input")
    name = names[0]
    with open(os.path.join("/input", name), "rb") as fh:
        data = fh.read()
    result = solve_bytes(data)
    os.makedirs("/output", exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
    with open(os.path.join("/output", stem + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
