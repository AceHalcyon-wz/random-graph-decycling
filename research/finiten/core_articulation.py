import sys
sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
sys.setrecursionlimit(300000)
import json
import numpy as np
from decycling.paths import out as out_path
from decycling.graphthy.graphs import sample_er_edges


def peel_core(adj):
    """2-core: iterative deletion of degree<=1 vertices. Returns (core_adj list relabeled)."""
    n = len(adj)
    deg = np.array([len(a) for a in adj])
    alive = np.ones(n, dtype=bool)
    nb = [set(a) for a in adj]
    changed = True
    while changed:
        changed = False
        for v in range(n):
            if alive[v] and deg[v] <= 1:
                alive[v] = False
                changed = True
                for u in list(nb[v]):
                    if alive[u]:
                        deg[u] -= 1
                        nb[u].discard(v)
    idx = {v: i for i, v in enumerate(np.flatnonzero(alive))}
    core = [[] for _ in idx]
    for v in np.flatnonzero(alive):
        for u in nb[v]:
            if alive[u] and u > v:
                core[idx[v]].append(idx[u])
                core[idx[u]].append(idx[v])
    return core


def articulation_points(adj):
    """Tarjan DFS. Returns set of articulation vertices."""
    n = len(adj)
    disc = [-1] * n
    low = [0] * n
    parent = [-1] * n
    ap = set()
    t = [0]

    def dfs(u):
        disc[u] = low[u] = t[0]
        t[0] += 1
        children = 0
        for v in adj[u]:
            if disc[v] == -1:
                parent[v] = u
                children += 1
                dfs(v)
                low[u] = min(low[u], low[v])
                if parent[u] == -1 and children > 1:
                    ap.add(u)
                if parent[u] != -1 and low[v] >= disc[u]:
                    ap.add(u)
            elif v != parent[u]:
                low[u] = min(low[u], disc[v])

    for i in range(n):
        if disc[i] == -1:
            dfs(i)
    return ap


def main():
    out = {}
    for c in (2.5, 3.0, 4.0, 6.0):
        frac_ap = 0
        n_ap_tot = 0
        sizes = []
        trials = 40
        for s in range(trials):
            rng = np.random.default_rng(1000 + int(c * 100) + s)
            u, v = sample_er_edges(2000, c, rng)
            adj = [[] for _ in range(2000)]
            for a, b in zip(u.tolist(), v.tolist()):
                adj[a].append(b)
                adj[b].append(a)
            core = peel_core(adj)
            if len(core) < 30:
                continue
            ap = articulation_points(core)
            if ap:
                frac_ap += 1
                n_ap_tot += len(ap)
            sizes.append(len(core))
        out[str(c)] = dict(trials=trials,
                           frac_with_articulation=frac_ap / trials,
                           mean_ap_given_nonempty=n_ap_tot / max(frac_ap, 1),
                           core_size_mean=float(np.mean(sizes)))
        print(f"c={c}: P(2-core has articulation) ~ {frac_ap}/{trials}, "
              f"core size mean {np.mean(sizes):.0f}", flush=True)
    with open(out_path("finiten", "core_articulation.json"), "w") as f:
        json.dump(out, f, indent=1)
    print('-> core_articulation.json')


if __name__ == '__main__':
    main()
