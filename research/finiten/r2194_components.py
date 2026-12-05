"""R2193-A(vii) corrected: component structure of maximum pseudoforests.

BIT CONVENTION (see r2200_teprofile): flat index bit (n-1-v) is vertex v.
All vertex-level reads below use  bitpos(n,v) = 1 << (n-1-v).
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
from research.finiten.r2200_teprofile import er_edges, profile  # noqa: E402

OUT = os.path.join("decycling_results", "finiten")
os.makedirs(OUT, exist_ok=True)


def compsizes(n, elist, A):
    par = list(range(n))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    bp = [1 << (n - 1 - v) for v in range(n)]
    for (a, b) in elist:
        if (A & bp[a]) and (A & bp[b]):
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    sz = {}
    for v in range(n):
        if A & bp[v]:
            r = find(v)
            sz[r] = sz.get(r, 0) + 1
    return sorted(sz.values(), reverse=True)


def analyse(n, c, seed):
    ed = er_edges(n, c, seed)
    hist, pf, pc, ex = profile(n, ed)
    K = int(np.nonzero(hist.sum(axis=1) > 0)[0].max())
    el = [tuple(map(int, e)) for e in ed]
    sel = [int(a) for a in np.flatnonzero(pf & (pc == K))]
    cdist = {}
    blob = 0
    conn = 0
    for A in sel:
        s = compsizes(n, el, A)
        cdist[str(len(s))] = cdist.get(str(len(s)), 0) + 1
        if s[0] >= K - 2:
            blob += 1
        if len(s) == 1:
            conn += 1
    Mc = {}
    for k in range(max(0, K - 2), K + 1):
        mk = np.flatnonzero(pf & (pc == k))
        if mk.size > 300000:
            Mc[k] = {"total": int(mk.size), "conn": -1}
            continue
        cnt = sum(1 for A in mk if len(compsizes(n, el, int(A))) == 1)
        Mc[k] = {"total": int(mk.size), "conn": int(cnt)}
    return {"n": n, "c": c, "seed": int(seed), "K": K, "n_maxpf": len(sel),
            "ncomp_dist": dict(sorted(cdist.items(), key=lambda z: int(z[0]))),
            "blob_frac": blob / len(sel), "conn_frac": conn / len(sel),
            "Mconn": Mc}


def main():
    rows = []
    for c in (3, 4):
        for n in (22, 24, 26):
            for seed in (31, 32):
                r = analyse(n, c, 770000 + 37 * seed + n)
                rows.append(r)
                print(json.dumps(r, ensure_ascii=False), flush=True)
    with open(os.path.join(OUT, "r2194_components.json"), "w",
              encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
