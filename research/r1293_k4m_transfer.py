# -*- coding: utf-8 -*-
"""R1293 (v2): hub transfer system for X(N_m, e0) <= 0 on N_m = K_{4,m} + e0.

Object (the R1292 exception family, NO f edge):
    N_m: vertices {0,1,2,3} + hubs {4..3+m},
         edges = e0(0,2) + all spokes i-h (i in 0..3, h a hub),
    distinguished edge e0, terminals a,b = 1,3.
    X(N_m,e0) = A1 B0 - A0 B1 (forests of N_m; A = 1~3 false, B = 1~3 true;
    s = 1[e0 in F]; weights include w_e0, so X = w_e0 * Xtilde).

Equivalence chain (verified numerically by the gates below):
    X(N_m, e0) = -w_e0 * Delta_true(G_m),  G_m = N_m + f(1,3),
    Delta_true = Z10*Z01 - Z00*Z11 (coefficients without w_e0, w_f);
    and X is invariant under adding the terminal edge (a,b): X(N+(a,b),e) = X(N,e).

State system (30 slots): forests of N_m classified by
    pi  = connectivity partition of {0,1,2,3} in F,
    eps = 1[e0 in F].
Adding hub h: choose S subset of {h0..h3}, legal iff endpoints pairwise in
distinct pi-blocks, merge the blocks of S, multiply by prod_{i in S} w_{i,h}.

Gates:
  G1  transfer vs brute force (X_value), m = 0..4, integer weights.
  G2  m=2 symbolic: Xtilde == -(F1*F2)  (correct AM-GM parameter slots!).
  G3a hub-order independence.
  G3b symmetric slices (same (x0,x1,x2,x3) per hub), m = 1..7; sign pattern.
  G4  add-terminal-edge invariance  X(N+(a,b),e) == X(N,e), m=1..3.
"""
import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1292_digon_gate import X_value, forest_masks_and_conn  # noqa: E402

import sympy as sp  # noqa: E402


def canon(par):
    mp = {}
    res = []
    nxt = 0
    for x in par:
        if x not in mp:
            mp[x] = nxt
            nxt += 1
        res.append(mp[x])
    return tuple(res)


PARTS = sorted({canon(p) for p in itertools.product(range(4), repeat=4)})
PIDX = {p: i for i, p in enumerate(PARTS)}
SUBSETS4 = [tuple(c) for k in range(5) for c in itertools.combinations(range(4), k)]


def st2(pi, eps):
    return PIDX[pi] * 2 + eps


def merge_blocks(pi, S):
    if not S:
        return pi
    roots = {pi[i] for i in S}
    tgt = min(roots)
    return canon([tgt if x in roots else x for x in pi])


def apply_hub2(v, xs):
    nv = [0] * 30
    for idx, val in enumerate(v):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        for S in SUBSETS4:
            bs = [pi[i] for i in S]
            if len(set(bs)) != len(bs):
                continue
            pi2 = merge_blocks(pi, S)
            wgt = 1
            for i in S:
                wgt = wgt * xs[i]
            nv[st2(pi2, eps)] += val * wgt
    return nv


def extract_X2(v):
    A0 = A1 = B0 = B1 = 0
    for idx, val in enumerate(v):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        conn = (pi[1] == pi[3])
        if eps:
            if conn:
                B1 += val
            else:
                A1 += val
        else:
            if conn:
                B0 += val
            else:
                A0 += val
    return sp.expand(A1 * B0 - A0 * B1)


def initial2(we0):
    v = [0] * 30
    v[st2(canon((0, 1, 2, 3)), 0)] = sp.Integer(1)
    v[st2(canon((0, 1, 0, 2)), 1)] = we0
    return v


def transfer_X_noF(m, wts, order=None):
    """wts = [we0, then 4 per hub]."""
    v = initial2(wts[0])
    hubs = list(range(m)) if order is None else order
    for h in hubs:
        v = apply_hub2(v, wts[1 + 4 * h: 5 + 4 * h])
    return extract_X2(v)


def brute_X_noF(m, wts):
    nv = 4 + m
    edges = [(0, 2, 1)]
    for h in range(m):
        for i in range(4):
            edges.append((i, 4 + h, 1))
    cache = forest_masks_and_conn(nv, edges)
    return X_value(nv, edges, 0, 1, 3, wts, cache)


def brute_X_withF(m, wts):
    """G_m = N_m + f(1,3); wts = [we0, wf, 4m spokes]."""
    nv = 4 + m
    edges = [(0, 2, 1), (1, 3, 1)]
    for h in range(m):
        for i in range(4):
            edges.append((i, 4 + h, 1))
    cache = forest_masks_and_conn(nv, edges)
    return X_value(nv, edges, 0, 1, 3, wts, cache)


def amgm(a, b, c, d):
    """R1212-B factor: a,d = one perfect matching, b,c = the other."""
    return sp.expand(a * d * (1 + a) * (1 + d) + b * c * (1 + b) * (1 + c) - 2 * a * b * c * d)


def gate1():
    rng = random.Random(12930)
    rows = []
    ok = True
    for m in range(0, 5):
        for rep in range(3):
            wts = [sp.Integer(rng.randint(1, 6)) for _ in range(1 + 4 * m)]
            xt = transfer_X_noF(m, wts)
            xb = brute_X_noF(m, wts)
            good = (xt == xb)
            ok = ok and good
            rows.append({"m": m, "rep": rep, "transfer": str(xt), "brute": str(xb), "ok": bool(good)})
    return ok, rows


def gate2():
    """m=2 symbolic: Xtilde (=X with we0=1) == -(F1*F2)."""
    w = sp.symbols("s0:8", positive=True)
    # spokes hub4: (0,4),(1,4),(2,4),(3,4) = s0,s1,s2,s3
    # spokes hub5: (0,5),(1,5),(2,5),(3,5) = s4,s5,s6,s7
    Xt = transfer_X_noF(2, [sp.Integer(1)] + list(w))
    w04, w14, w24, w34 = w[0], w[1], w[2], w[3]
    w05, w15, w25, w35 = w[4], w[5], w[6], w[7]
    F1 = amgm(w14, w15, w34, w35)  # matching pairs {14,35} and {15,34}
    F2 = amgm(w04, w05, w24, w25)  # matching pairs {04,25} and {05,24}
    check = sp.simplify(sp.expand(Xt + F1 * F2))
    return check == 0, Xt, sp.expand(F1 * F2)


def gate3a():
    rng = random.Random(12931)
    rows = []
    ok = True
    for m in (3, 4):
        wts = [sp.Integer(rng.randint(1, 6)) for _ in range(1 + 4 * m)]
        base = transfer_X_noF(m, wts)
        for rep in range(2):
            order = list(range(m))
            rng.shuffle(order)
            alt = transfer_X_noF(m, wts, order=order)
            good = (alt == base)
            ok = ok and good
            rows.append({"m": m, "order": order, "ok": bool(good)})
    return ok, rows


def sym_slice2(m, x0, x1, x2, x3):
    wts = [sp.Integer(1)]
    for h in range(m):
        wts.extend((x0, x1, x2, x3))
    return transfer_X_noF(m, wts)


def gate3b(maxm=7):
    x0, x1, x2, x3 = sp.symbols("x0:4", positive=True)
    rows = []
    for m in range(1, maxm + 1):
        Xm = sp.expand(sym_slice2(m, x0, x1, x2, x3))
        pol = sp.Poly(Xm, x0, x1, x2, x3)
        terms = pol.terms()
        nterms = len(terms)
        negs = [c for _, c in terms if c < 0]
        poss = [c for _, c in terms if c > 0]
        rng = random.Random(12932 + m)
        worst = None
        bad = 0
        for _ in range(400):
            xs = [sp.Rational(rng.randint(1, 40), rng.randint(1, 40)) for _ in range(4)]
            fv = float(Xm.subs({x0: xs[0], x1: xs[1], x2: xs[2], x3: xs[3]}))
            if worst is None or fv > worst:
                worst = fv
            if fv > 0:
                bad += 1
        rows.append({
            "m": m, "terms": nterms, "neg": len(negs), "pos": len(poss),
            "min_neg": str(min(negs)) if negs else None,
            "max_pos": str(max(poss)) if poss else None,
            "num_scan_bad": bad, "num_scan_max": worst,
            "factor_small": str(sp.factor(Xm))[:240],
        })
        print("m=%d terms=%d neg=%d pos=%d maxX=%.6g bad=%d" % (m, nterms, len(negs), len(poss), worst, bad), flush=True)
    return rows


def gate4():
    rng = random.Random(12934)
    rows = []
    ok = True
    for m in (1, 2, 3):
        wts2 = [rng.randint(1, 6) for _ in range(1 + 4 * m)]
        w0 = wts2[0]
        wf = rng.randint(1, 6)
        wtsf = [w0, wf] + wts2[1:]
        xt = transfer_X_noF(m, [sp.Integer(x) for x in wts2])
        xb = brute_X_withF(m, [sp.Integer(x) for x in wtsf])
        good = (xt == xb)
        ok = ok and good
        rows.append({"m": m, "noF": str(xt), "withF": str(xb), "ok": bool(good)})
    return ok, rows


def main():
    print("G1: noF transfer vs brute ...", flush=True)
    ok1, rows1 = gate1()
    print("G1:", "PASS" if ok1 else "FAIL", flush=True)
    for r in rows1:
        if not r["ok"]:
            print("  FAIL:", r, flush=True)

    print("G2: m=2 symbolic Xtilde == -(F1*F2) ...", flush=True)
    ok2, X2, FF = gate2()
    print("G2:", "PASS" if ok2 else "FAIL", flush=True)
    if not ok2:
        print("  Xtilde:", str(X2)[:200], flush=True)
        print("  -F1F2 :", str(-FF)[:200], flush=True)

    print("G3a: hub-order independence ...", flush=True)
    ok3a, rows3a = gate3a()
    print("G3a:", "PASS" if ok3a else "FAIL", flush=True)

    print("G3b: symmetric slices ...", flush=True)
    rows3b = gate3b()

    print("G4: add-terminal-edge invariance ...", flush=True)
    ok4, rows4 = gate4()
    print("G4:", "PASS" if ok4 else "FAIL", flush=True)

    data = {
        "gate1": {"pass": ok1, "rows": rows1},
        "gate2": {"pass": ok2},
        "gate3a": {"pass": ok3a, "rows": rows3a},
        "gate3b": rows3b,
        "gate4": {"pass": ok4, "rows": rows4},
    }
    p = out("finiten", "r1293_k4m_transfer.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", p, flush=True)


if __name__ == "__main__":
    main()
