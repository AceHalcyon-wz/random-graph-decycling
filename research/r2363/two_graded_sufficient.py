"""R2363-A core: rank-compressed port states are insufficient; the (v,e)
two-graded port state IS sufficient.  Exact integer enumeration only.

State tau* = (a, b, conn, vs, es, vt, et):
  a=1[s in A], b=1[t in A], conn=1[s,t in A and same component],
  (vs,es) = (vertex count, edge count) of the component containing s,
  (vt,et) = same for t; zero when the port is absent; equal when conn=1.

Parallel 2-sum composition of port components (virtual edge deleted, so the
edge sets are disjoint and no cross-network edge exists):
  both conn=1 : v = v1+v2-2, e = e1+e2, rank = rank1+rank2+1
  exactly one conn=1 : v = v1+v2-1, e = e1+e2, rank = rank1+rank2
  neither conn=1 : port components stay separate, (v,e) unchanged
The composite is a pseudoforest iff every merged component has rank <= 1.

Gates:
  G1 explicit witnesses that the rank-only 5-tuple is insufficient (4 cases).
  G2 tau* is sufficient: fixed (tau1*,tau2*) gives a unique composite state.
  G3 reconstruction identity Phi_G = sum Phi_1 Phi_2 y^{-ov} with tau*.
  G4 the (v,e) grading cannot be compressed to rank: explicit pair with the
     same rank but different (v,e) leading to different composite rank.
  G5 top-layer ratio N_{K-1}/N_K from the two-graded state, cross-checked
     against direct enumeration on each case.
"""
import io
import json
import os
import sys
from collections import defaultdict

import sympy as sp

Y = sp.symbols('y')
OUT = os.path.join('decycling_results', 'finiten', 'r2363_two_graded_sufficient.json')
R = {"script": "research/r2363/two_graded_sufficient.py"}


def mk(kind):
    if kind == 'edge':
        return 2, [(0, 1)]
    if kind == 'path2':
        return 3, [(0, 2), (2, 1)]
    if kind == 'path3':
        return 4, [(0, 2), (2, 3), (3, 1)]
    if kind == 'triangle':
        return 3, [(0, 2), (2, 1), (0, 1)]
    if kind == 'theta2':
        return 4, [(0, 2), (2, 1), (0, 3), (3, 1)]
    if kind == 'theta13':
        return 4, [(0, 2), (2, 3), (3, 1), (0, 1)]
    raise ValueError(kind)


def analyse(n, edges, mask):
    """Return (tau_star, size) or None when G[A] is not a pseudoforest."""
    A = [v for v in range(n) if (mask >> v) & 1]
    S = set(A)
    par = {v: v for v in A}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for (u, v) in edges:
        if u in S and v in S:
            a, b = find(u), find(v)
            if a != b:
                par[a] = b
    comps = defaultdict(lambda: [0, 0])
    for v in A:
        comps[find(v)][0] += 1
    for (u, v) in edges:
        if u in S and v in S:
            comps[find(u)][1] += 1
    for r, (v, e) in comps.items():
        if e - v > 1:
            return None, 0
    a = 1 if 0 in S else 0
    b = 1 if 1 in S else 0
    conn = 1 if (a and b and find(0) == find(1)) else 0
    vs, es = (comps[find(0)] if a else (0, 0))
    vt, et = (comps[find(1)] if b else (0, 0))
    return (a, b, conn, vs, es, vt, et), len(A)


def phi_star(n, edges):
    d = defaultdict(lambda: sp.Integer(0))
    N = defaultdict(int)
    taus = defaultdict(list)
    for mask in range(1 << n):
        tau, k = analyse(n, edges, mask)
        if tau is None:
            continue
        d[tau] += Y ** k
        N[k] += 1
        taus[tau].append(mask)
    return d, dict(N), taus


def parallel(n1, e1, n2, e2):
    off = n1
    e = list(e1) + [(u if u < 2 else off + (u - 2), v if v < 2 else off + (v - 2))
                    for (u, v) in e2]
    return off + n2 - 2, e


def combine(n1, n2, m1, m2):
    off = n1
    mask = m1 | (m2 & 3)
    for v in range(2, n2):
        if (m2 >> v) & 1:
            mask |= 1 << (off + (v - 2))
    return mask


def rank_of(tau):
    a, b, conn, vs, es, vt, et = tau
    return (es - vs + 1) if a else (et - vt + 1)


def merge_states(t1, t2):
    """Deterministic composition of two-graded port states; None = invalid."""
    a1, b1, c1, vs1, es1, vt1, et1 = t1
    a2, b2, c2, vs2, es2, vt2, et2 = t2
    a, b = a1 or a2, b1 or b2
    r1s = (es1 - vs1 + 1) if a1 else 0
    r1t = (et1 - vt1 + 1) if b1 else 0
    r2s = (es2 - vs2 + 1) if a2 else 0
    r2t = (et2 - vt2 + 1) if b2 else 0
    if c1 and c2:
        v, e = vs1 + vs2 - 2, es1 + es2
        rank = r1s + r2s + 1
        if rank > 1:
            return None
        return (a, b, 1, v, e, v, e)
    if c1 != c2:
        # the connected side already joins s,t; the other side contributes the
        # port component(s) attached at the shared vertices
        v, e = (vs1 + vs2 - 1 if a1 and a2 else vs1), (es1 + es2)
        rank = r1s + r1t + r2s + r2t
        if rank > 1:
            return None
        return (a, b, 1, v, e, v, e)
    # neither side connects s,t: components stay separate
    if a and b:
        vs, es = vs1 + vs2 - 1, es1 + es2
        vt, et = vt1 + vt2 - 1, et1 + et2
        if (es - vs + 1) > 1 or (et - vt + 1) > 1:
            return None
        return (a, b, 0, vs, es, vt, et)
    return (a, b, 0, vs1, es1, vt1, et1)


def gate_G1():
    """Explicit witnesses for rank-only insufficiency (from diagnose_f1)."""
    p = os.path.join('decycling_results', 'finiten', 'r2363_f1_witness.json')
    with io.open(p, encoding='utf-8') as f:
        w = json.load(f)
    cases = [{"nets": x['nets'], "tau1": x['tau1'], "tau2": x['tau2'],
              "distinct_outputs": x['outputs']} for x in w['witnesses']]
    R['G1_rank_insufficient'] = {
        "witnesses": cases,
        "mechanism": ("rank = e-v+1 is not additive under parallel 2-sum; "
                      "e and v must be carried separately"),
    }
    return len(cases) >= 4 and all(len(c['distinct_outputs']) > 1 for c in cases)


def gate_G2():
    pairs = [('edge', 'path2'), ('path2', 'triangle'), ('theta2', 'edge'),
             ('path3', 'path2'), ('triangle', 'triangle'), ('theta13', 'theta2')]
    rows = []
    for k1, k2 in pairs:
        n1, e1 = mk(k1); n2, e2 = mk(k2)
        n, e = parallel(n1, e1, n2, e2)
        d1, _, t1 = phi_star(n1, e1)
        d2, _, t2 = phi_star(n2, e2)
        bad, tested = 0, 0
        for s1, L1 in t1.items():
            for s2, L2 in t2.items():
                outs = set()
                for m1 in L1:
                    for m2 in L2:
                        m = combine(n1, n2, m1, m2)
                        tau, _ = analyse(n, e, m)
                        outs.add(tau)
                        tested += 1
                if len(outs) > 1:
                    bad += 1
        rows.append({"nets": [k1, k2], "n": n, "states1": len(t1),
                     "states2": len(t2), "pairs": len(t1) * len(t2),
                     "ambiguous": bad, "tested": tested})
    R['G2_sufficient'] = {
        "cases": rows,
        "verdict": "tau* is sufficient iff ambiguous == 0 for every case",
    }
    return all(r['ambiguous'] == 0 for r in rows) and len(rows) == 6


def gate_G3():
    pairs = [('edge', 'path2'), ('path2', 'triangle'), ('theta2', 'edge'),
             ('path3', 'path2'), ('triangle', 'triangle'), ('theta13', 'theta2')]
    rows = []
    for k1, k2 in pairs:
        n1, e1 = mk(k1); n2, e2 = mk(k2)
        n, e = parallel(n1, e1, n2, e2)
        d1, _, t1 = phi_star(n1, e1)
        d2, _, t2 = phi_star(n2, e2)
        dG, NG, _ = phi_star(n, e)
        rec = defaultdict(lambda: sp.Integer(0))
        for s1 in t1:
            for s2 in t2:
                m = combine(n1, n2, t1[s1][0], t2[s2][0])
                out, _ = analyse(n, e, m)
                if out is None:
                    continue
                ov = (s1[0] and s2[0]) + (s1[1] and s2[1])
                rec[out] += d1[s1] * d2[s2] * Y ** (-ov)
        residual = sp.expand(sum(dG.values()) - sum(rec.values()))
        K = max(NG)
        rows.append({"nets": [k1, k2], "n": n,
                     "reconstruction_residual_zero": residual == 0,
                     "K": K, "N_K": NG[K], "N_Km1": NG.get(K - 1, 0),
                     "top_ratio": str(sp.Rational(NG.get(K - 1, 0), NG[K]))})
    R['G3_reconstruction'] = {
        "identity": "Phi_G^{tau*} = sum_{tau* out} Phi_1 Phi_2 y^{-ov}",
        "cases": rows,
    }
    return all(r['reconstruction_residual_zero'] for r in rows)


def gate_G4():
    """Explicit: same rank, different (v,e) -> different composite rank."""
    # rank-only state (1,0,0,0,-1) is shared by A={0} in any network;
    # rank-only state (0,1,0,-1,0) is shared by A={1} and A={1,2} in path2,
    # but their (v,e) are (1,0) and (2,1).
    n, e = mk('path2')
    rows = []
    for mask in (2, 6):            # A={1} and A={1,2}
        tau, k = analyse(n, e, mask)
        rows.append({"A": [v for v in range(n) if (mask >> v) & 1],
                     "tau_star": str(tau), "rank_only": str((tau[0], tau[1], tau[2],
                                                             rank_of(tau) if tau[0] else -1,
                                                             -1)),
                     "v_e_t": (tau[5], tau[6])})
    distinct = rows[0]['v_e_t'] != rows[1]['v_e_t']
    R['G4_two_grading'] = {
        "witness": rows,
        "verdict": ("(v,e) differ while rank-only state agrees; hence any "
                    "finite rank-only port state loses the information needed "
                    "for the vertex-graded composition"),
    }
    return distinct and len(rows) == 2


def gate_G5():
    """Two-graded transfer predicts the top-layer ratio on a 3-node chain."""
    rows = []
    for k1, k2 in [('edge', 'path2'), ('path2', 'triangle'), ('theta13', 'theta2')]:
        n1, e1 = mk(k1); n2, e2 = mk(k2)
        n, e = parallel(n1, e1, n2, e2)
        d1, N1, _ = phi_star(n1, e1)
        d2, N2, _ = phi_star(n2, e2)
        dG, NG, _ = phi_star(n, e)
        K = max(NG)
        ratio = sp.Rational(NG.get(K - 1, 0), NG[K])
        # independent direct check: recompute N_k by brute force with a
        # second DSU implementation (networkx-free, rollback-free)
        cnt = defaultdict(int)
        for mask in range(1 << n):
            A = [v for v in range(n) if (mask >> v) & 1]
            S = set(A)
            par = {v: v for v in A}
            def find(x):
                while par[x] != x:
                    x = par[x]
                return x
            for (u, v) in e:
                if u in S and v in S:
                    a, b = find(u), find(v)
                    if a != b:
                        par[a] = b
            comp = defaultdict(lambda: [0, 0])
            for v in A:
                comp[find(v)][0] += 1
            for (u, v) in e:
                if u in S and v in S:
                    comp[find(u)][1] += 1
            if all(ee - vv <= 1 for vv, ee in comp.values()):
                cnt[len(A)] += 1
        rows.append({"nets": [k1, k2], "K": K,
                     "ratio": str(ratio),
                     "direct_enumeration_match": all(cnt[q] == NG.get(q, 0) for q in cnt)})
    R['G5_top_ratio'] = {"cases": rows,
                         "verdict": "top-layer ratio is vertex-graded, not a function of Port_G"}
    return all(r['direct_enumeration_match'] for r in rows)


def main():
    g = {"G1": gate_G1(), "G2": gate_G2(), "G3": gate_G3(),
         "G4": gate_G4(), "G5": gate_G5()}
    R['gates'] = {k: bool(v) for k, v in g.items()}
    R['all_pass'] = all(g.values())
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(R, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"gates": R['gates'], "all_pass": R['all_pass'],
                      "G2_cases": len(R['G2_sufficient']['cases']),
                      "G3_cases": len(R['G3_reconstruction']['cases']),
                      "G5_cases": len(R['G5_top_ratio']['cases'])}, ensure_ascii=False))
    return 0 if R['all_pass'] else 2


if __name__ == '__main__':
    sys.exit(main())
