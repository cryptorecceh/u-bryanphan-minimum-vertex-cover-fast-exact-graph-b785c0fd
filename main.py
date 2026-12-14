"""Exact minimum vertex cover size for a batch of undirected graphs.

Reads /input/<id>.in and writes /output/<id>.out, one integer per graph.
Pure Python standard library.

Method: minimum vertex cover = N - (maximum independent set size).
Each graph is split into connected components with a bitmask BFS that
also two-colours the component.  Bipartite components are solved by
Koenig's theorem (size minus a maximum matching, Kuhn's algorithm with
a greedy warm start).  Small non-bipartite components use a memoised
branch-and-reduce independent-set search with leaf reductions.  Large
non-bipartite components use a maximum-clique branch and bound on the
complement graph with a greedy colouring bound (Tomita-style), seeded
by a minimum-degree greedy independent set.  Adjacency is held in
integer bitmasks throughout, so duplicate edges fold away at parse
time and every set operation is a single bigint operation.
"""

import os
import sys

BIT = [1 << i for i in range(64)]
IDX = {1 << i: i for i in range(64)}


def alpha_bbmc(adj, comp, closed, cadj):
    """Maximum independent set size inside comp, via clique search on
    the complement graph with a greedy colouring bound."""
    # Minimum-degree greedy independent set: the initial lower bound.
    P = comp
    best = 0
    while P:
        bv = -1
        bd = 99
        q = P
        while q:
            lsb = q & -q
            v = IDX[lsb]
            q ^= lsb
            d = (adj[v] & P).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        P &= ~(adj[bv] | BIT[bv])

    def expand(P, size):
        nonlocal best
        # Greedy colouring of the complement graph induced by P.
        # Colour classes are independent sets in the complement, i.e.
        # cliques in the original graph, so a vertex coloured c can
        # extend the current clique by at most c.
        verts = []
        colors = []
        un = P
        color = 0
        while un:
            color += 1
            avail = un
            while avail:
                v = avail.bit_length() - 1
                verts.append(v)
                colors.append(color)
                un &= ~BIT[v]
                avail &= ~closed[v]
        for i in range(len(verts) - 1, -1, -1):
            if size + colors[i] <= best:
                return
            v = verts[i]
            newP = P & cadj[v]
            if newP:
                expand(newP, size + 1)
            elif size + 1 > best:
                best = size + 1
            P &= ~BIT[v]

    expand(comp, 0)
    return best


def alpha_memo(adj, comp):
    """Maximum independent set size inside a small component, by
    memoised branching on a maximum-degree vertex with leaf and
    isolated-vertex reductions."""
    memo = {0: 0}

    def alpha(P):
        got = memo.get(P)
        if got is not None:
            return got
        q = P
        mv = -1
        md = -1
        leaf = -1
        while q:
            lsb = q & -q
            v = IDX[lsb]
            q ^= lsb
            d = (adj[v] & P).bit_count()
            if d <= 1:
                leaf = v
                break
            if d > md:
                md = d
                mv = v
        if leaf >= 0:
            # Some maximum independent set contains a leaf (or an
            # isolated vertex), so take it outright.
            r = 1 + alpha(P & ~(adj[leaf] | BIT[leaf]))
        else:
            a = 1 + alpha(P & ~(adj[mv] | BIT[mv]))
            b = alpha(P & ~BIT[mv])
            r = a if a > b else b
        memo[P] = r
        return r

    return alpha(comp)


def max_matching(adj, A, B):
    """Maximum bipartite matching size between parts A and B
    (Kuhn's augmenting-path algorithm, greedy warm start)."""
    if A.bit_count() > B.bit_count():
        A, B = B, A
    match_r = {}

    def try_k(u, seen):
        nb = adj[u] & B
        while nb:
            lsb = nb & -nb
            w = IDX[lsb]
            nb ^= lsb
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or try_k(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    unmatched = []
    q = A
    while q:
        lsb = q & -q
        u = IDX[lsb]
        q ^= lsb
        nb = adj[u] & B
        placed = False
        while nb:
            lb = nb & -nb
            w = IDX[lb]
            nb ^= lb
            if w not in match_r:
                match_r[w] = u
                placed = True
                break
        if not placed:
            unmatched.append(u)
    for u in unmatched:
        try_k(u, set())
    return len(match_r)


def solve_graph(n, adj):
    """Exact minimum vertex cover size of one graph."""
    full = (1 << n) - 1
    remaining = full
    alpha = 0
    closed = None
    cadj = None
    while remaining:
        # Bitmask BFS: one connected component plus its two-colouring.
        v = (remaining & -remaining).bit_length() - 1
        A = BIT[v]
        B = 0
        seen = A
        frontier = A
        color_is_a = True
        bip = True
        while frontier:
            nb = 0
            q = frontier
            while q:
                lsb = q & -q
                u = IDX[lsb]
                q ^= lsb
                nb |= adj[u]
            if bip and nb & (A if color_is_a else B):
                bip = False
            nxt = nb & remaining & ~seen
            if color_is_a:
                B |= nxt
            else:
                A |= nxt
            seen |= nxt
            frontier = nxt
            color_is_a = not color_is_a
        comp = seen
        remaining &= ~comp
        k = comp.bit_count()
        if k == 1:
            alpha += 1
        elif bip:
            alpha += k - max_matching(adj, A, B)
        elif k <= 24:
            alpha += alpha_memo(adj, comp)
        else:
            if closed is None:
                closed = [full ^ adj[x] for x in range(n)]
                cadj = [closed[x] ^ BIT[x] for x in range(n)]
            alpha += alpha_bbmc(adj, comp, closed, cadj)
    return n - alpha


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    out = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        end = i + 2 * m
        while i < end:
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(str(solve_graph(n, adj)))
    return "\n".join(out) + "\n"


def main():
    """Kernel entrypoint.

    Grading mode: read the first ``/input/*.in`` file (sorted by name),
    solve every graph in that batch, and write the answers to the
    matching ``/output/<id>.out`` file, one integer per line.
    Local mode (no ``/input`` directory or no ``.in`` files): read the
    same batch format from stdin and write the answers to stdout,
    which is handy for quick sample checks without touching /input.
    """
    names = []
    if os.path.isdir("/input"):
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    if names:
        name = sorted(names)[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        # Local sample check only; grading always provides /input.
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
