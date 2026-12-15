import os
import sys
sys.setrecursionlimit(10000)

def max_independent(adj, n):
    full = (1 << n) - 1
    comp = [full & ~adj[i] & ~(1 << i) for i in range(n)]
    # greedy lower bound: repeatedly take the vertex with fewest
    # neighbours left in the complement graph
    cand = full
    best = 0
    while cand:
        mm = cand
        bd = 100
        bv = 0
        while mm:
            lsb = mm & -mm
            u = lsb.bit_length() - 1
            d = (comp[u] & cand).bit_count()
            if d < bd:
                bd = d
                bv = u
            mm ^= lsb
        best += 1
        cand &= comp[bv]

    def expand(P, depth):
        nonlocal best
        order = []
        colors = []
        color = 0
        rest = P
        while rest:
            color += 1
            cand = rest
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                order.append(v)
                colors.append(color)
                rest &= ~lsb
                cand &= ~lsb
                cand &= ~comp[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = order[i]
            newP = P & comp[v]
            if newP:
                expand(newP, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            P &= ~(1 << v)

    expand(full, 0)
    return best

def bipartite_mis(adj, verts, left):
    match_to = [-1] * 64
    def augment(u, visited):
        nb = adj[u]
        while nb:
            lsb = nb & -nb
            v = lsb.bit_length() - 1
            nb ^= lsb
            if (visited >> v) & 1:
                continue
            visited |= 1 << v
            if match_to[v] < 0 or augment(match_to[v], visited):
                match_to[v] = u
                return True
        return False
    matching = 0
    for u in left:
        if augment(u, 0):
            matching += 1
    return len(verts) - matching

def component_info(adj, n, start, seen):
    # returns (mask, bipartite, left_mask)
    mask = 1 << start
    frontier = mask
    left = mask
    bipartite = True
    level = 0
    while frontier:
        nxt = 0
        mm = frontier
        while mm:
            lsb = mm & -mm
            u = lsb.bit_length() - 1
            if adj[u] & frontier:
                bipartite = False
            nxt |= adj[u]
            mm ^= lsb
        nxt &= ~mask
        mask |= nxt
        level ^= 1
        if level:
            pass
        else:
            left |= nxt
        frontier = nxt
    return mask, bipartite, left

def solve_graph(adj, n):
    full = (1 << n) - 1
    mask, bipartite, left = component_info(adj, n, 0, 0)
    if mask == full:
        if not bipartite:
            return max_independent(adj, n)
        verts = list(range(n))
        left_list = [i for i in range(n) if (left >> i) & 1]
        return bipartite_mis(adj, verts, left_list)
    total = 0
    seen = 0
    while seen != full:
        rest = full & ~seen
        start = (rest & -rest).bit_length() - 1
        mask, bipartite, left = component_info(adj, n, start, seen)
        seen |= mask
        verts = [i for i in range(n) if (mask >> i) & 1]
        if len(verts) == 1:
            total += 1
        elif bipartite:
            left_list = [i for i in verts if (left >> i) & 1]
            total += bipartite_mis(adj, verts, left_list)
        else:
            remap = {old: i for i, old in enumerate(verts)}
            sub = [0] * len(verts)
            for i, old in enumerate(verts):
                nb = adj[old]
                na = 0
                while nb:
                    lsb = nb & -nb
                    na |= 1 << remap[lsb.bit_length() - 1]
                    nb ^= lsb
                sub[i] = na
            total += max_independent(sub, len(verts))
    return total

def solve():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(input_dir)[0]
    data = open(os.path.join(input_dir, name), "rb").read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]; pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]; m = nums[pos + 1]; pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]; v = nums[pos + 1]; pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        mis = solve_graph(adj, n) if n else 0
        out.append(str(n - mis))
    open(os.path.join(output_dir, name[:-3] + ".out"), "w").write("\n".join(out) + "\n")

solve()
