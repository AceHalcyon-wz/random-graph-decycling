# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_subset_cuts import pf_and_alpha


def main():
    rng = np.random.default_rng(24731)
    checked = 0
    bad = []
    for n in range(2, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for em in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if em >> i & 1]
            G = nx.Graph()
            G.add_nodes_from(range(n))
            G.add_edges_from(edges)
            if not nx.is_connected(G):
                continue
            _, alpha = pf_and_alpha(n, edges)
            rows = []
            cols = []
            vals = []
            b = []
            r = 0
            for mask in range(1, 1 << n):
                vs = [i for i in range(n) if mask >> i & 1]
                rows += [r] * len(vs)
                cols += vs
                vals += [1.0] * len(vs)
                b.append(float(alpha[mask]))
                r += 1
            A = coo_matrix((vals, (rows, cols)), shape=(r, n)).tocsr()
            for rep in range(8):
                obj = rng.normal(size=n)
                res = linprog(-obj, A_ub=A, b_ub=np.array(b), bounds=[(0, 1)] * n, method="highs")
                if not res.success:
                    continue
                frac = np.minimum(res.x, 1 - res.x)
                if frac.max() > 1e-7:
                    bad.append({
                        "n": n,
                        "edges": edges,
                        "objective": obj.tolist(),
                        "x": res.x.tolist(),
                        "value": float(-res.fun),
                    })
                    break
            checked += 1
            if bad:
                break
        if bad:
            break
    out = {"checked": checked, "bad": bad}
    p = ROOT / "decycling_results/finiten/r2472_subset_cut_integrality.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
