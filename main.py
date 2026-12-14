"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Reads the batch from /input/<id>.in and writes one answer per line to
/output/<id>.out (the graded contract).  When no /input file exists it
falls back to stdin -> stdout, which is how the public sample is checked.

Method, per connected component:
  * sparse components are tested for bipartiteness (bitmask BFS colouring);
    a bipartite component is answered exactly by Koenig's theorem as the
    size of a maximum matching (Kuhn augmenting paths);
  * dense or near-regular components go to a maximum-clique search on the
    complement graph with a greedy colouring bound (Tomita-style), since a
    minimum vertex cover is the complement of a maximum independent set;
  * sparse irregular components go to a branch-and-reduce maximum
    independent set search (degree-0/1 vertices are taken at once, otherwise
    branch on a maximum-degree vertex) with memoisation on vertex masks.
All graph state is kept in Python int bitmasks.  Standard library only.
"""
import os
import sys

BITS = [1 << i for i in range(40)]


def greedy_alpha(adj, comp):
    """Size of a greedy independent set (minimum degree first): a lower
    bound on the independence number, used to seed branch and bound."""
    mask = comp
    c = 0
    while mask:
        bv = -1
        bd = 99
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & mask).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
        c += 1
        mask &= ~((1 << bv) | adj[bv])
    return c


def cover_via_clique(adj, comp, k):
    """Minimum vertex cover of one component = k - alpha, with alpha found
    as a maximum clique of the complement graph (colouring bound)."""
    cadj = [0] * len(adj)
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        cadj[v] = comp ^ lsb ^ adj[v]
    best = [greedy_alpha(adj, comp)]

    def expand(p, depth):
        # Greedy colouring of the complement graph: vertices sharing a
        # colour form an independent set there, so the colour number of a
        # vertex bounds any clique through it.
        order = []
        colors = []
        color = 0
        rest = p
        while rest:
            color += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colors.append(color)
                rest ^= lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        pref = [0] * len(order)
        acc = 0
        for i, v in enumerate(order):
            pref[i] = acc
            acc |= 1 << v
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best[0]:
                return
            v = order[i]
            newp = cadj[v] & pref[i]
            if newp:
                expand(newp, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1

    expand(comp, 0)
    return k - best[0]


def cover_via_branch(adj, comp, k):
    """Minimum vertex cover of one component = k - alpha, with alpha found
    by branch and reduce on vertex masks, memoised per mask."""
    memo = {}

    def f(mask):
        r = memo.get(mask)
        if r is not None:
            return r
        orig = mask
        add = 0
        while True:
            if not mask:
                memo[orig] = add
                return add
            bv = -1
            bd = -1
            leaf = -1
            leaf_nb = 0
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    leaf = v
                    leaf_nb = nb
                    break
                if d > bd:
                    bd = d
                    bv = v
            if leaf >= 0:
                # A vertex of degree at most 1 is in some maximum
                # independent set together with neither neighbour.
                add += 1
                mask &= ~((1 << leaf) | leaf_nb)
                continue
            break
        v = bv
        a = 1 + f(mask & ~((1 << v) | adj[v]))   # v in the set
        b = f(mask ^ (1 << v))                    # v out of the set
        r = add + (a if a > b else b)
        memo[orig] = r
        return r

    return k - f(comp)


def bipartite_cover(adj, comp):
    """Exact cover size if the component is bipartite, else None.
    By Koenig's theorem it equals the maximum matching size."""
    color = [0, 0]
    start = comp & -comp
    color[0] = start
    seen = start
    frontier = start
    side = 0
    while frontier:
        nb = 0
        m = frontier
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb |= adj[v]
        if nb & color[side]:
            return None
        side ^= 1
        frontier = nb & ~seen
        color[side] |= frontier
        seen |= frontier
    left, right = color
    ln = left.bit_count()
    rn = right.bit_count()
    esum = 0
    m = left
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        esum += (adj[v] & right).bit_count()
    if esum == ln * rn:            # complete bipartite
        return ln if ln < rn else rn
    if ln > rn:                    # augment from the smaller side
        left, right = right, left
    match_r = {}

    def try_k(u, vis):
        nb = adj[u] & right & ~vis
        while nb:
            lsb = nb & -nb
            v = lsb.bit_length() - 1
            nb ^= lsb
            vis |= lsb
            if v not in match_r or try_k(match_r[v], vis):
                match_r[v] = u
                return True
        return False

    matching = 0
    m = left
    while m:
        lsb = m & -m
        u = lsb.bit_length() - 1
        m ^= lsb
        if try_k(u, 0):
            matching += 1
    return matching


def solve_one(n, adj):
    total = 0
    seen = 0
    for s in range(n):
        if (seen >> s) & 1:
            continue
        comp = 0
        frontier = 1 << s
        while frontier:
            comp |= frontier
            seen |= frontier
            nb = 0
            m = frontier
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb |= adj[v]
            frontier = nb & ~seen
        k = comp.bit_count()
        if k == 1:
            continue
        degsum = 0
        mindeg = 99
        m = comp
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & comp).bit_count()
            degsum += d
            if d < mindeg:
                mindeg = d
        avg = degsum / k
        if avg <= 14.0:
            bc = bipartite_cover(adj, comp)
            if bc is not None:
                total += bc
                continue
        # The clique search wins on dense and near-regular graphs; the
        # memoised branch wins on sparse irregular ones.
        if avg >= 6.5 or mindeg >= 0.6 * avg:
            total += cover_via_clique(adj, comp, k)
        else:
            total += cover_via_branch(adj, comp, k)
    return total


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        bits = BITS
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        out.append(str(solve_one(n, adj)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = [x for x in os.listdir("/input") if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
