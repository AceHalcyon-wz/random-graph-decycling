"""Diagnose F1: find explicit witnesses of insufficiency of the 5-tuple port
state tau=(a,b,conn,rs,rt) for parallel 2-sums, and identify the missing
coordinate.  Exact integer enumeration only."""
import io
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, r'D:/Users/15272/Desktop/AI4MATH/research/r2363')
from vertex_port_states import mk, phi, parallel, combine_mask, classify

OUT = os.path.join('decycling_results', 'finiten', 'r2363_f1_witness.json')


def comp_detail(n, edges, mask):
    """Return component sizes / cycle ranks and the port-to-component indices."""
    A = {v for v in range(n) if (mask >> v) & 1}
    par = {v: v for v in A}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for (u, v) in edges:
        if u in A and v in A:
            a, b = find(u), find(v)
            if a != b:
                par[a] = b
    comps = defaultdict(list)
    for v in A:
        comps[find(v)].append(v)
    info = {}
    for r, vs in comps.items():
        e = sum(1 for (u, v) in edges if u in A and v in A and find(u) == r)
        info[r] = {"size": len(vs), "edges": e, "rank": e - len(vs) + 1}
    return info, (find(0) if 0 in A else None), (find(1) if 1 in A else None)


def main():
    rows = []
    for k1, k2 in [('edge', 'path2'), ('path2', 'triangle'), ('path3', 'path2')]:
        n1, e1, _, _ = mk(k1)
        n2, e2, _, _ = mk(k2)
        n, e = parallel(n1, e1, n2, e2)
        d1, _, t1 = phi(n1, e1)
        d2, _, t2 = phi(n2, e2)
        for tau1, L1 in t1.items():
            for tau2, L2 in t2.items():
                outs = defaultdict(list)
                for m1 in L1:
                    for m2 in L2:
                        m = combine_mask(n1, n2, m1, m2)
                        to = classify(n, e, m)
                        outs['INVALID' if to is None else str(to)].append((m1, m2))
                if len(outs) > 1:
                    keys = sorted(outs.keys())
                    sample = {k: outs[k][0] for k in keys}
                    detail = {}
                    for k, (m1, m2) in sample.items():
                        i1, p1, q1 = comp_detail(n1, e1, m1)
                        i2, p2, q2 = comp_detail(n2, e2, m2)
                        mm = combine_mask(n1, n2, m1, m2)
                        ig, pg, qg = comp_detail(n, e, mm)
                        detail[k] = {
                            "A1": [v for v in range(n1) if (m1 >> v) & 1],
                            "A2": [v for v in range(n2) if (m2 >> v) & 1],
                            "comp1": {str(r): v for r, v in i1.items()},
                            "comp2": {str(r): v for r, v in i2.items()},
                            "ports1": (str(p1), str(q1)), "ports2": (str(p2), str(q2)),
                            "compG": {str(r): v for r, v in ig.items()},
                            "portsG": (str(pg), str(qg)),
                        }
                    rows.append({"nets": [k1, k2], "tau1": str(tau1), "tau2": str(tau2),
                                 "outputs": keys, "witness": detail})
                    if len(rows) >= 4:
                        break
            if len(rows) >= 4:
                break
        if len(rows) >= 4:
            break
    res = {"witnesses": rows,
           "interpretation": ("same (tau1,tau2) but different composite pseudoforest "
                              "status/output state; the 5-tuple port state is NOT "
                              "sufficient for vertex-graded parallel composition")}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"witness_count": len(rows),
                      "first": rows[0] if rows else None}, ensure_ascii=False)[:3000])
    return 0


if __name__ == '__main__':
    sys.exit(main())
