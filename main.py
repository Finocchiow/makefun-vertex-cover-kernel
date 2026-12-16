#!/usr/bin/env python3
"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Input batch format: T, then per graph "n m" followed by m edges "u v"
(0-based vertices). Output: one integer per graph, the size of a
minimum vertex cover.

Method, per connected component:
- A vertex with a self-loop is forced into every cover; remove it and
  count it once.
- A bipartite component is solved by Koenig's theorem: the minimum
  vertex cover equals a maximum matching (Kuhn's augmenting paths).
- Any other component uses the complement identity: minimum vertex
  cover = n - maximum clique of the complement graph, found with a
  Tomita-style branch and bound using greedy colouring bounds.

Reads every /input/<id>.in file (sorted) and writes /output/<id>.out.
With no /input directory it reads the batch from stdin and prints.
"""
import os
import sys

sys.setrecursionlimit(100000)


def bits(mask):
    """Yield indices of set bits in mask."""
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def max_matching_size(adj, left):
    """Kuhn's algorithm; left = vertices on one side of the bipartition."""
    match_right = {}

    def augment(u, seen):
        for v in bits(adj[u]):
            if v in seen:
                continue
            seen.add(v)
            if v not in match_right or augment(match_right[v], seen):
                match_right[v] = u
                return True
        return False

    return sum(1 for u in left if augment(u, set()))


def max_clique_size(comp, cadj):
    """Tomita MCS branch and bound on the complement graph."""
    order = sorted(comp, key=lambda u: -cadj[u].bit_count())

    # Greedy clique as the initial lower bound.
    best = 0
    cand = 0
    for u in comp:
        cand |= 1 << u
    for u in order:
        if cand >> u & 1:
            best += 1
            cand &= cadj[u]

    def colour_sort(p):
        ordered, colours = [], []
        colour = 0
        rest = p
        while rest:
            colour += 1
            leftover = []
            forbidden = 0
            for v in rest:
                if forbidden >> v & 1:
                    leftover.append(v)
                else:
                    ordered.append(v)
                    colours.append(colour)
                    forbidden |= cadj[v]
            rest = leftover
        return ordered, colours

    def expand(p, colours, depth):
        nonlocal best
        for idx in range(len(p) - 1, -1, -1):
            if depth + colours[idx] <= best:
                return
            v = p[idx]
            neighbours = cadj[v]
            new_p = [u for u in p[:idx] if neighbours >> u & 1]
            if new_p:
                np_, nc = colour_sort(new_p)
                expand(np_, nc, depth + 1)
            elif depth + 1 > best:
                best = depth + 1

    p, colours = colour_sort(order)
    expand(p, colours, 0)
    return best


def min_cover(n, edges):
    # Bitmask adjacency: n <= 40 per the bounty spec, so one Python
    # int per vertex keeps component walks and clique bounds cheap.
    adj = [0] * n
    forced = 0
    for u, v in edges:
        if u == v:
            forced |= 1 << u
        else:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    total = forced.bit_count()
    if forced:
        adj = [a & ~forced for a in adj]

    seen = forced
    for start in range(n):
        if seen >> start & 1 or not adj[start]:
            seen |= 1 << start
            continue
        # One connected component, with a bipartition attempt.
        comp = []
        colour = {start: 0}
        stack = [start]
        seen |= 1 << start
        bipartite = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in bits(adj[u]):
                if v not in colour:
                    colour[v] = colour[u] ^ 1
                    seen |= 1 << v
                    stack.append(v)
                elif colour[v] == colour[u]:
                    bipartite = False
        if bipartite:
            left = [u for u in comp if colour[u] == 0]
            total += max_matching_size(adj, left)
        else:
            comp_mask = 0
            for u in comp:
                comp_mask |= 1 << u
            cadj = {u: (comp_mask & ~adj[u]) & ~(1 << u) for u in comp}
            total += len(comp) - max_clique_size(comp, cadj)
    return total


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    out = []
    i = 1
    for _ in range(nums[0]):
        n, m = nums[i], nums[i + 1]
        i += 2
        edges = []
        for _ in range(m):
            edges.append((nums[i], nums[i + 1]))
            i += 2
        out.append(str(min_cover(n, edges)))
    return out


def main():
    if os.path.isdir("/input"):
        os.makedirs("/output", exist_ok=True)
        for name in sorted(os.listdir("/input")):
            if not name.endswith(".in"):
                continue
            with open(os.path.join("/input", name), "rb") as fh:
                answers = solve_batch(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write("\n".join(answers))
    else:
        sys.stdout.write("\n".join(solve_batch(sys.stdin.buffer.read())))


if __name__ == "__main__":
    main()
