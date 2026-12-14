"""Exact minimum vertex cover sizes for a batch of small graphs.

Reads the only file in $MAKEFUN_INPUT_DIR (default /input) and writes one
answer per graph to the matching file in $MAKEFUN_OUTPUT_DIR (default
/output).

Minimum vertex cover = N - maximum independent set, and a maximum
independent set is a maximum clique of the complement graph.  The solver
works on bitmasks throughout:

* each graph is split into connected components;
* sparse components are reduced first -- isolated and leaf vertices are
  taken into the independent set for free, and degree-2 vertices whose
  neighbours are non-adjacent are folded (the two neighbours and the
  vertex become one new vertex joined to their other neighbours, which
  preserves the answer up to the one vertex taken);
* each remaining core is solved by a Tomita-style maximum-clique branch
  and bound on the complement graph: a greedy colouring of the candidate
  set (each colour class is a clique of the original graph) bounds the
  independent set still reachable, and candidates are branched on in
  reverse colour order.  Low-degree cores also strip leaves inside the
  search, where they appear after branching.
"""

import os

BIT = [1 << i for i in range(128)]


def alpha_mcq(adj, cadj, ncadj, mask, leaf):
    """Maximum independent set size inside mask, by complement clique search."""
    # Greedy independent-set lower bounds, forward and reverse order.
    best = 0
    cand = mask
    c = 0
    verts = []
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        verts.append(v)
        if cand & lsb:
            c += 1
            cand &= cadj[v]
    best = c
    cand = mask
    c = 0
    for v in reversed(verts):
        if cand & BIT[v]:
            c += 1
            cand &= cadj[v]
    if c > best:
        best = c

    def expand(size, cand_mask, cadj=cadj, ncadj=ncadj, adj=adj, leaf=leaf):
        nonlocal best
        if leaf:
            # A vertex with at most one neighbour left can always be taken.
            while True:
                m = cand_mask
                lf = -1
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    if (adj[v] & cand_mask).bit_count() <= 1:
                        lf = v
                        break
                if lf < 0:
                    break
                size += 1
                cand_mask &= ~BIT[lf] & ~adj[lf]
                if not cand_mask:
                    if size > best:
                        best = size
                    return
        # Greedy colouring of the complement graph on cand_mask.
        order = []
        cols = []
        oa = order.append
        ca = cols.append
        colour = 0
        p = cand_mask
        while p:
            colour += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                oa(v)
                ca(colour)
                p ^= lsb
                avail &= ncadj[v]
        for i in range(len(order) - 1, -1, -1):
            if size + cols[i] <= best:
                return
            v = order[i]
            new_mask = cand_mask & cadj[v]
            if new_mask:
                expand(size + 1, new_mask)
            elif size + 1 > best:
                best = size + 1
            cand_mask ^= BIT[v]

    expand(0, mask)
    return best


def components(adj, mask):
    """Connected components of the subgraph induced by mask, as masks."""
    comps = []
    remaining = mask
    while remaining:
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            neighbours = 0
            f = frontier
            while f:
                lsb = f & -f
                neighbours |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = neighbours & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        comps.append(comp)
    return comps


def solve_graph(n, adj_in):
    """Minimum vertex cover size of one graph given adjacency bitmasks."""
    if n == 0:
        return 0
    adj = adj_in[:]  # working copy; folding appends vertices
    cadj = None
    ncadj = None

    def complement():
        nonlocal cadj, ncadj
        if cadj is None:
            size = len(adj)
            all_mask = (1 << size) - 1
            cadj = [all_mask ^ BIT[v] ^ adj[v] for v in range(size)]
            ncadj = [~c ^ BIT[v] for v, c in enumerate(cadj)]
        return cadj, ncadj

    alpha = 0
    for comp in components(adj, (1 << n) - 1):
        s = comp.bit_count()
        if s == 1:
            alpha += 1
            continue
        deg = [0] * len(adj)
        e2 = 0
        verts = []
        m = comp
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            verts.append(v)
            d = (adj[v] & comp).bit_count()
            deg[v] = d
            e2 += d
        if e2 > 9 * s:
            cadj, ncadj = complement()
            alpha += alpha_mcq(adj, cadj, ncadj, comp, False)
            continue
        # Reductions: leaves (and isolated vertices) are taken for free;
        # degree-2 folding is used where a component has enough degree-2
        # vertices for it to pay off (subdivided or reducible cores).
        fold_ok = (
            s >= 16
            and e2 <= 7 * s
            and sum(1 for v in verts if deg[v] == 2) >= 4
        )
        alive = comp
        taken = 0
        queue = [v for v in verts if deg[v] <= 1 or (fold_ok and deg[v] == 2)]
        while queue:
            v = queue.pop()
            bv = BIT[v]
            if not alive & bv or deg[v] > 2:
                continue
            if deg[v] == 0:
                taken += 1
                alive ^= bv
                continue
            if deg[v] == 1:
                u = (adj[v] & alive).bit_length() - 1
                taken += 1
                alive &= ~bv & ~BIT[u]
                nb = adj[u] & alive
                while nb:
                    lsb = nb & -nb
                    w = lsb.bit_length() - 1
                    nb ^= lsb
                    deg[w] -= 1
                    if deg[w] <= 1 or (fold_ok and deg[w] == 2):
                        queue.append(w)
                continue
            if not fold_ok:
                continue
            # Degree 2: fold v with its neighbours a, b when they are
            # non-adjacent.  Some maximum independent set contains v or
            # both a and b, so the answer is 1 + alpha of the folded graph.
            nb = adj[v] & alive
            a = (nb & -nb).bit_length() - 1
            b = (nb & ~BIT[a]).bit_length() - 1
            if adj[a] & BIT[b]:
                continue
            taken += 1
            nbrs = (adj[a] | adj[b]) & alive & ~bv & ~BIT[a] & ~BIT[b]
            w = len(adj)
            adj.append(nbrs)
            deg.append(nbrs.bit_count())
            cadj = None  # adjacency changed; rebuild complement lazily
            alive = (alive & ~bv & ~BIT[a] & ~BIT[b]) | BIT[w]
            m = nbrs
            while m:
                lsb = m & -m
                x = lsb.bit_length() - 1
                m ^= lsb
                adj[x] = (adj[x] & ~BIT[a] & ~BIT[b]) | BIT[w]
                deg[x] = (adj[x] & alive).bit_count()
                if deg[x] <= 1 or deg[x] == 2:
                    queue.append(x)
            if deg[w] <= 2:
                queue.append(w)
        alpha += taken
        if not alive:
            continue
        cadj, ncadj = complement()
        for sub in components(adj, alive):
            ss = sub.bit_count()
            if ss == 1:
                alpha += 1
                continue
            ee = 0
            m = sub
            while m:
                lsb = m & -m
                ee += deg[lsb.bit_length() - 1]
                m ^= lsb
            alpha += alpha_mcq(adj, cadj, ncadj, sub, ee <= 3.5 * ss)
    return n - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        end = i + 2 * m
        if m == 0:
            answers.append("0")
            i = end
            continue
        adj = [0] * n
        for u, v in zip(nums[i:end:2], nums[i + 1:end:2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        i = end
        answers.append(str(solve_graph(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
