import sys
sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
import json
import numpy as np
from decycling.paths import out as out_path
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set


def thB(adj, seeds=120):
    return min(loopy_minsum_bethe(adj, seed=s, damp=0.5, iters=10000)[0]
               for s in range(seeds))


def E0(adj):
    edges = [(i, j) for i in range(len(adj)) for j in adj[i] if i < j]
    return optimal_deletion_set(len(adj), edges)[0]


def bridge_join(a1, a2, i, j):
    n1 = len(a1)
    adj = [list(x) for x in a1] + [[x + n1 for x in row] for row in a2]
    adj[i].append(j + n1)
    adj[j + n1].append(i)
    return adj


def k23():
    adj = [[] for _ in range(5)]
    for w in (2, 3, 4):
        for h in (0, 1):
            adj[h].append(w); adj[w].append(h)
    return adj


def c4():
    adj = [[] for _ in range(4)]
    for i in range(4):
        adj[i].append((i + 1) % 4); adj[(i + 1) % 4].append(i)
    return adj


def c3():
    adj = [[] for _ in range(3)]
    for i in range(3):
        adj[i].append((i + 1) % 3); adj[(i + 1) % 3].append(i)
    return adj


rows = {}
for name, a1, a2, i, j in [("k23_k23", k23(), k23(), 0, 2),
                            ("k23_c4", k23(), c4(), 0, 0),
                            ("c4_c4", c4(), c4(), 0, 0),
                            ("c3_c3", c3(), c3(), 0, 0)]:
    t1 = thB(a1); t2 = thB(a2)
    G = bridge_join(a1, a2, i, j)
    tG = thB(G)
    e1 = E0(a1); e2 = E0(a2); eG = E0(G)
    rows[name] = dict(t1=t1, t2=t2, tG=tG, e1=e1, e2=e2, eG=eG,
                      superadd=bool(tG > t1 + t2 + 1e-9),
                      gap_subadd=bool(eG - tG <= e1 + e2 - t1 - t2 + 1e-9))
    print(name, rows[name], flush=True)
open(out_path("finiten", "bridge_superadd.json"), "w").write(json.dumps(rows, indent=1))
print("done")
