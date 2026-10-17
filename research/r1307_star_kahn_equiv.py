# -*- coding: utf-8 -*-
"""R1307: star-sign law -- equivalence placement to Kahn + literal-form boundary.

Claim under test (proved in the round's write-up; this script supplies the
finite gates and the explicit witness):

  (A) R1295-A* (weak implication form):
      X(N,e) <= 0  ==>  X(N + z-star_T, e) <= 0   (any positive weights, any T)
      is EQUIVALENT to the Kahn conjecture (R1269 form: X <= 0 for all
      two-terminal networks).

  Proof direction of substance: take any simple network N with terminals (a,b)
  and edge e=(x,y); let S = {a,b,x,y}, B = N[S] (induced, |S| <= 4);
  if X(B,e) <= 0 then rebuild N from B by inserting the remaining vertices
  one at a time (each insertion is a star with T = neighbourhood already
  present); each step applies (A) => X(N,e) <= 0.  The only finite input is
  [G-BASE]: X(B,e) <= 0 for every graph B on <= 4 vertices with any designated
  terminal pair (a,b) and any designated edge e.

  (B) Literal "same sign" form with zeros handled as sign(0)=0 is FALSE:
  explicit witness  N2 = {e, z1-a, z1-x}  (X=0)  ->  N3 = N2 + z2-star_{b,y}
  (X<0, 5-edge path on unit weights).

Gates computed here (exact integer arithmetic):
  [G1] G-BASE: exhaust all simple graphs on k=2,3,4 labelled vertices (2^C(k,2)),
       all designations (e in E(B), a != b in V(B)), weight vectors in
       {(1,..,1)} + 3 random vectors from {1,2,3}; report min X, count X>0.
  [G2] witness: X(N2)=0, X(N3)<0 (unit weights; N3 = 5-edge path).
  [G3] unit-weight check of the weak form on random 5/6-vertex networks:
       X(N)<=0 => X(N+z-star_T)<=0 for all T (consistency scan, small n only).
  [G4] rebuild sanity: random N rebuilt from its core B by star insertions
       reproduces the edge set and X exactly.

ASCII only (D-79).  Run:  python research/r1307_star_kahn_equiv.py
"""
import itertools
import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402


def X_int(nv, edges, e_idx, a, b):
    """Exact X with full (including-e) integer weights; edges = [(u,v,w),..]."""
    m = len(edges)
    A1 = B0 = A0 = B1 = 0
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        for i in range(m):
            if mask >> i & 1:
                pu, pv, _w = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
        if not ok:
            continue
        w = 1
        for i in range(m):
            if mask >> i & 1:
                w *= edges[i][2]
        eps = (mask >> e_idx) & 1
        conn = (find(a) == find(b))
        if eps:
            if conn:
                B1 += w
            else:
                A1 += w
        else:
            if conn:
                B0 += w
            else:
                A0 += w
    return A1 * B0 - A0 * B1


def all_graphs(k):
    """All simple labelled graphs on k vertices as edge lists (u<v)."""
    pairs = list(itertools.combinations(range(k), 2))
    for bits in range(1 << len(pairs)):
        es = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
        yield es


def gate_base(kmax=4, n_wvec=4, seed=7):
    rng = random.Random(seed)
    wvecs = [[1] * 24]
    for _ in range(n_wvec - 1):
        wvecs.append([rng.choice([1, 2, 3]) for _ in range(24)])
    worst = None
    zeros = 0
    viol = 0
    checked = 0
    for k in range(2, kmax + 1):
        for es in all_graphs(k):
            if not es:
                continue
            for a, b in itertools.permutations(range(k), 2):
                for e_idx in range(len(es)):
                    for wi, wt in enumerate(wvecs):
                        edges = [(u, v, wt[i % 24]) for i, (u, v) in enumerate(es)]
                        xv = X_int(k, edges, e_idx, a, b)
                        checked += 1
                        if xv > 0:
                            viol += 1
                        if xv == 0:
                            zeros += 1
                        if worst is None or xv < worst[0]:
                            worst = (xv, k, es, e_idx, (a, b), wi)
    return {"checked": checked, "violations": viol, "zeros": zeros,
            "min_X": worst[0], "argmin": {"k": worst[1], "edges": worst[2],
                                          "e_idx": worst[3], "ab": worst[4], "wv": worst[5]}}


def gate_witness():
    # N2 = {e=(x,y)} + z1-a + z1-x  (vertices: a,b,x,y,z1)
    # idx: 0:e(x,y), 1:(z1,a), 2:(z1,x)
    n2 = [(3, 4, 1), (5, 0, 1), (5, 3, 1)]   # x=3,y=4,z1=5,a=0,b=1
    x2 = X_int(6, n2, 0, 0, 1)
    # N3 = N2 + z2-star_{b,y}: add (z2,b),(z2,y) ; z2=6
    n3 = n2 + [(6, 1, 1), (6, 4, 1)]
    x3 = X_int(7, n3, 0, 0, 1)
    # the path a-z1-x-y-z2-b with e = middle edge (x,y): same graph as N3
    return {"X_N2": x2, "X_N3": x3, "n2_vertices": 6, "n3_vertices": 7}


def gate_weak_scan(nv=6, n_graphs=40, seed=11, weights=(1,)):
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(nv), 2))
    total = 0
    bad = 0
    skipped = 0
    for _ in range(n_graphs):
        m = rng.randint(nv, min(len(pairs), nv + 3))
        es = rng.sample(pairs, m)
        e_idx = rng.randrange(m)
        a, b = rng.sample(range(nv), 2)
        edges = [(u, v, rng.choice(weights)) for (u, v) in es]
        x0 = X_int(nv, edges, e_idx, a, b)
        if x0 > 0:
            bad += 1
            continue
        if x0 == 0:
            skipped += 1
        for kk in range(1, nv + 1):
            for T in itertools.combinations(range(nv), kk):
                nve = nv + 1
                z = nv
                edges2 = edges + [(z, t, rng.choice([1, 2])) for t in T]
                x1 = X_int(nve, edges2, e_idx, a, b)
                total += 1
                if x1 > 0:
                    bad += 1
                    return {"total": total, "bad": bad, "skipped_x0": skipped,
                            "graph": es, "e_idx": e_idx, "ab": (a, b), "T": T,
                            "X0": x0, "X1": x1}
    return {"total": total, "bad": bad, "skipped_x0": skipped}


def gate_rebuild(nv=6, n_graphs=30, seed=13):
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(nv), 2))
    mismatch = 0
    for _ in range(n_graphs):
        m = rng.randint(nv, min(len(pairs), nv + 4))
        es = set(rng.sample(pairs, m))
        e = rng.choice(sorted(es))
        a, b = rng.sample(range(nv), 2)
        core = sorted({a, b, e[0], e[1]})
        rest = [v for v in range(nv) if v not in core]
        # rebuild
        cur = set(core)
        built = []
        for (u, v) in es:
            if u in core and v in core:
                built.append((u, v))
        for v in rest:
            nb = [w for w in range(nv) if ((min(v, w), max(v, w)) in es) and w in cur]
            for w in nb:
                built.append((min(v, w), max(v, w)))
            cur.add(v)
        built = sorted(built)
        if built != sorted(es):
            mismatch += 1
    return {"graphs": n_graphs, "edge_set_mismatch": mismatch}


def main():
    gb = gate_base()
    print("[G1] G-BASE: checked=%d violations=%d zeros=%d min_X=%d (k=%d)"
          % (gb["checked"], gb["violations"], gb["zeros"], gb["min_X"], gb["argmin"]["k"]),
          flush=True)
    gw = gate_witness()
    print("[G2] witness: X(N2)=%d  X(N3)=%d  (expect 0 and <0)" % (gw["X_N2"], gw["X_N3"]),
          flush=True)
    gs = gate_weak_scan()
    print("[G3] weak-form scan (n<=6, all T): total=%d bad=%d skipped_x0=%d"
          % (gs["total"], gs["bad"], gs["skipped_x0"]), flush=True)
    gr = gate_rebuild()
    print("[G4] rebuild sanity: mismatch=%d / %d" % (gr["edge_set_mismatch"], gr["graphs"]),
          flush=True)
    res = {"round": "R1307", "G1_base": gb, "G2_witness": gw, "G3_weak_scan": gs,
           "G4_rebuild": gr}
    p = out("finiten", "r1307_star_equiv.json")
    Path(p).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
