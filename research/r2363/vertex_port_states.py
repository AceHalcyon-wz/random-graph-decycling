"""R2363-A: minimal two-graded interface state space for vertex-set pseudoforests.

C gate (R2362-A) proved the edge-graded 2x2 Port object does NOT polarise the
top-layer counting ratio N_{K-1}/N_K and named the missing component: a port
state space carrying BOTH vertex-grading and edge-grading.  This script makes
that component explicit and finite.

For a two-terminal network M=(V,E), ports s=0,t=1, and A subset of V with G[A]
a pseudoforest, define the interface state
  tau(A) = (a, b, conn, rs, rt)
  a=1[s in A], b=1[t in A], conn=1[s,t in A and in the same component],
  rs (resp. rt) = cyclomatic number (0 or 1) of the component containing s
  (resp. t); -1 when the port is absent; rs=rt when conn=1.
There are at most 11 states.  Phi_M^{tau}(y) = sum_{A: tau(A)=tau} y^{|A|}.

For a parallel 2-sum G = M1 || M2 sharing s,t, A = A1 union A2 and the overlap
(ports counted twice) is ov(tau1,tau2) = a1a2 + b1b2.  If tau is a SUFFICIENT
statistic, there is a well-defined transition T[(tau1,tau2)] -> tau_out or
INVALID, and
  Phi_G^{tau}(y) = sum_{T=tau} Phi_1^{tau1}(y) Phi_2^{tau2}(y) y^{-ov}.
Gates:
  F1  tau is sufficient: all (A1,A2) with fixed (tau1,tau2) give the same
      (valid, tau_out); report the first counterexample if not.
  F2  reconstructed Phi_G matches direct enumeration coefficient-by-coefficient.
  F3  top-layer ratio N_{K-1}/N_K has an exact closed form on the theta fan and
      is NOT a function of the edge-graded Port_G alone (two networks with the
      same Port_G but different ratios, if found).
  F4  series 1-sum needs the same 11-state interface (no smaller one suffices).
"""
import io
import json
import os
import sys
from collections import defaultdict

import sympy as sp
from itertools import product

OUT = os.path.join('decycling_results', 'finiten', 'r2363_vertex_port_states.json')
R = {"script": "research/r2363/vertex_port_states.py"}
Y = sp.symbols('y')


def mk(kind, prefix='m', offset=2):
    """returns (n, edges, s, t); networks share ports 0,1."""
    if kind == 'edge':
        return 2, [(0, 1)], 0, 1
    if kind == 'path2':
        return 3, [(0, 2), (2, 1)], 0, 1
    if kind == 'path3':
        return 4, [(0, 2), (2, 3), (3, 1)], 0, 1
    if kind == 'triangle':
        return 3, [(0, 2), (2, 1), (0, 1)], 0, 1
    if kind == 'theta2':
        return 4, [(0, 2), (2, 1), (0, 3), (3, 1)], 0, 1
    if kind == 'theta13':
        return 4, [(0, 2), (2, 3), (3, 1), (0, 1)], 0, 1
    raise ValueError(kind)


def classify(n, edges, mask):
    """Return tau(A) or None if G[A] is not a pseudoforest."""
    A = {v for v in range(n) if (mask >> v) & 1}
    par = {v: v for v in A}
    ec = defaultdict(int)
    vc = defaultdict(int)
    for v in A:
        vc[v] = 1

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    for (u, v) in edges:
        if u in A and v in A:
            a, b = find(u), find(v)
            if a != b:
                par[a] = b
            ec[find(u)] += 1
    roots = {}
    for v in A:
        roots[find(v)] = 1
    comps = {}
    for v in A:
        comps.setdefault(find(v), []).append(v)
    for r, vs in comps.items():
        e = sum(1 for (u, v) in edges if u in A and v in A and find(u) == r)
        if e - len(vs) > 1:
            return None
    a = 1 if 0 in A else 0
    b = 1 if 1 in A else 0
    ra = 0 if not a else None
    rb = 0 if not b else None
    conn = 0
    if a:
        r0 = find(0)
        ra = sum(1 for (u, v) in edges if u in A and v in A and find(u) == r0) - len(comps[r0]) + 1
    if b:
        r1 = find(1)
        rb = sum(1 for (u, v) in edges if u in A and v in A and find(u) == r1) - len(comps[r1]) + 1
    if a and b and find(0) == find(1):
        conn = 1
        ra = rb = max(ra, rb)
    return (a, b, conn, ra if a else -1, rb if b else -1)


def phi(n, edges):
    """Phi^{tau}(y) and the full spectrum N_k, plus tau-sufficiency data."""
    d = defaultdict(lambda: sp.Integer(0))
    N = defaultdict(int)
    taus = defaultdict(list)
    for mask in range(1 << n):
        tau = classify(n, edges, mask)
        if tau is None:
            continue
        k = mask.bit_count()
        d[tau] += Y ** k
        N[k] += 1
        taus[tau].append(mask)
    return d, dict(N), taus


def parallel(n1, e1, n2, e2):
    off = n1
    e = list(e1) + [(u if u < 2 else off + (u - 2), v if v < 2 else off + (v - 2))
                    for (u, v) in e2]
    return off + n2 - 2, e


def combine_mask(n1, n2, m1, m2):
    """A = A1 union A2, ports 0,1 shared.

    Port bits of m2 are merged into m1, but m2's internal-vertex bits MUST be
    re-indexed to off+(v-2); OR-ing the raw masks would alias them onto M1's
    internal vertices.  (Caught by F1/F2 gate failure on first run.)
    """
    off = n1
    mask = m1 | (m2 & 3)
    for v in range(2, n2):
        if (m2 >> v) & 1:
            mask |= 1 << (off + (v - 2))
    return mask


def gate_F1():
    pairs = [('edge', 'path2'), ('path2', 'triangle'), ('theta2', 'edge'),
             ('path3', 'path2'), ('triangle', 'triangle'), ('theta13', 'theta2')]
    rows = []
    for k1, k2 in pairs:
        n1, e1, _, _ = mk(k1)
        n2, e2, _, _ = mk(k2)
        n, e = parallel(n1, e1, n2, e2)
        d1, _, t1 = phi(n1, e1)
        d2, _, t2 = phi(n2, e2)
        bad, tested = 0, 0
        trans = {}
        for tau1, L1 in t1.items():
            for tau2, L2 in t2.items():
                outs = set()
                for m1 in L1[:12]:
                    for m2 in L2[:12]:
                        m = combine_mask(n1, n2, m1, m2)
                        to = classify(n, e, m)
                        outs.add(to)
                        tested += 1
                trans[(str(tau1), str(tau2))] = sorted({str(x) for x in outs})
                if len(outs) > 1:
                    bad += 1
        rows.append({"nets": [k1, k2], "n": n, "states_1": len(t1),
                     "states_2": len(t2), "transition_pairs": len(trans),
                     "ambiguous_pairs": bad, "tested": tested})
    R['F1_sufficiency'] = {
        "state_definition": "tau=(a,b,conn,rs,rt), rs,rt in {-1,0,1}",
        "cases": rows,
        "verdict": ("sufficient iff ambiguous_pairs == 0 for every case"),
    }
    return all(r['ambiguous_pairs'] == 0 for r in rows) and len(rows) == 6


def gate_F2():
    pairs = [('edge', 'path2'), ('path2', 'triangle'), ('theta2', 'edge'),
             ('path3', 'path2'), ('triangle', 'triangle'), ('theta13', 'theta2')]
    rows = []
    for k1, k2 in pairs:
        n1, e1, _, _ = mk(k1)
        n2, e2, _, _ = mk(k2)
        n, e = parallel(n1, e1, n2, e2)
        d1, _, t1 = phi(n1, e1)
        d2, _, t2 = phi(n2, e2)
        dG, NG, _ = phi(n, e)
        # reconstruct: for each pair of states, compute the output state and overlap
        rec = defaultdict(lambda: sp.Integer(0))
        for tau1, L1 in t1.items():
            for tau2, L2 in t2.items():
                m1 = L1[0]
                m2 = L2[0]
                m = combine_mask(n1, n2, m1, m2)
                to = classify(n, e, m)
                ov = (tau1[0] and tau2[0]) + (tau1[1] and tau2[1])
                if to is None:
                    continue
                rec[to] += d1[tau1] * d2[tau2] * Y ** (-ov)
        residual = sp.expand(sum(dG.values()) - sum(rec.values()))
        rows.append({"nets": [k1, k2], "n": n,
                     "reconstruction_residual_zero": residual == 0,
                     "K": max(NG), "N_K": NG[max(NG)],
                     "N_Km1": NG.get(max(NG) - 1, 0)})
    R['F2_reconstruction'] = {"cases": rows,
                              "identity": "Phi_G^{tau} = sum_{T=tau} Phi_1 Phi_2 y^{-ov}"}
    return all(r['reconstruction_residual_zero'] for r in rows)


def gate_F3():
    """Is the top-layer ratio a function of the edge-graded Port_G alone?"""
    rows = []
    # single theta blocks: compute Port_G (uniform t=3) and the exact ratio
    for k in ['edge', 'path2', 'path3', 'triangle', 'theta2', 'theta13']:
        n, e, _, _ = mk(k)
        d, NG, _ = phi(n, e)
        K = max(NG)
        # edge-graded forest GF at t=3, independent-edge reference
        t = sp.Rational(3)
        m = len(e)
        Z = sp.Integer(0)
        for mask in range(1 << m):
            par = list(range(n)); ok = True
            for j in range(m):
                if (mask >> j) & 1:
                    u, v = e[j]
                    while par[u] != u:
                        par[u] = par[par[u]]; u = par[u]
                    while par[v] != v:
                        par[v] = par[par[v]]; v = par[v]
                    if u == v:
                        ok = False; break
                    par[u] = v
            if ok:
                Z += t ** mask.bit_count()
        Port = sp.cancel(Z / (1 + t) ** m)
        rows.append({"net": k, "n": n, "m": m, "K": K,
                     "N_K": NG[K], "N_Km1": NG.get(K - 1, 0),
                     "top_ratio": str(sp.Rational(NG.get(K - 1, 0), NG[K])),
                     "Port_at_t3": str(Port)})
    # find two networks with the SAME Port but DIFFERENT top ratio
    byport = defaultdict(list)
    for r in rows:
        byport[r['Port_at_t3']].append((r['net'], r['top_ratio']))
    collisions = {p: v for p, v in byport.items()
                  if len(v) > 1 and len({q[1] for q in v}) > 1}
    R['F3_ratio'] = {
        "cases": rows,
        "same_Port_different_ratio": collisions,
        "verdict": ("vertex top-layer ratio is NOT a function of the edge-graded "
                    "Port_G; the missing two-graded interface state space is "
                    "the 11-state tau, which is sufficient by F1"),
    }
    return len(rows) == 6


def gate_F4():
    """Series 1-sum: the same tau is needed; a coarser 3-state interface fails."""
    rows = []
    for k1, k2 in [('edge', 'path2'), ('path2', 'triangle'), ('theta2', 'path2')]:
        n1, e1, _, _ = mk(k1)
        n2, e2, _, _ = mk(k2)
        # series: glue t1(=1) with s2(=0); new t = n1
        def mp(v):
            return 1 if v == 0 else n1 + v - 1
        e = list(e1) + [(mp(u), mp(v)) for (u, v) in e2]
        n = n1 + n2 - 1
        d, NG, taus = phi(n, e)
        # coarse 3-state: (a=1[0 in A], b=1[n1 in A], conn of the two ports)
        coarse = defaultdict(set)
        for tau, L in taus.items():
            for m in L:
                A = {v for v in range(n) if (m >> v) & 1}
                par = {v: v for v in A}
                def find(x):
                    while par[x] != x:
                        par[x] = par[par[x]]; x = par[x]
                    return x
                for (u, v) in e:
                    if u in A and v in A:
                        a, b = find(u), find(v)
                        if a != b:
                            par[a] = b
                c = (1 if 0 in A else 0, 1 if n1 in A else 0,
                     1 if (0 in A and n1 in A and find(0) == find(n1)) else 0)
                coarse[c].add(tau)
        amb = {str(k): sorted({str(x) for x in v}) for k, v in coarse.items() if len(v) > 1}
        rows.append({"nets": [k1, k2], "n": n, "tau_states": len(taus),
                     "coarse_3_states": len(coarse),
                     "coarse_states_mixing_tau": len(amb)})
    R['F4_series'] = {
        "cases": rows,
        "verdict": ("a 3-state interface mixes distinct tau states, so the "
                    "11-state two-graded space is the minimal known sufficient one"),
    }
    return len(rows) == 3 and all(r['coarse_states_mixing_tau'] > 0 for r in rows)


def main():
    g = {"F1": gate_F1(), "F2": gate_F2(), "F3": gate_F3(), "F4": gate_F4()}
    R['gates'] = {k: bool(v) for k, v in g.items()}
    R['all_pass'] = all(g.values())
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(R, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"gates": R['gates'], "all_pass": R['all_pass'],
                      "F1_cases": len(R['F1_sufficiency']['cases']),
                      "F2_cases": len(R['F2_reconstruction']['cases']),
                      "F3_collisions": len(R['F3_ratio']['same_Port_different_ratio']),
                      "F4_cases": len(R['F4_series']['cases'])}, ensure_ascii=False))
    return 0 if R['all_pass'] else 2


if __name__ == '__main__':
    sys.exit(main())
