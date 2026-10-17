# -*- coding: utf-8 -*-
"""
R1355 v2 -- exhaustive sweep for the D_g edge recursion gates and the
one-edge coefficient sign, per star-key.

Structure claim under test:
    D_g(N + e) = D_g(N) + w * Btilde_e(N) + w^2 * D_g(N/e)      (exact)
with the two END segments exact (class linearity / contraction bijection)
and Btilde_e = first-order coefficient.  Split Btilde_e by the star-d
exponents (i,j) in {0,1,2}^2 (9 keys).  Test coefficientwise >= 0 per key.

Mode exh n mmax : exhaustive over H (all edge subsets of the allowed pairs,
                  |H| <= mmax), all e (one representative per type), fixed
                  marker assignment (rotations of the ordinary vertex).
Mode rand trials nmax : random sampling, all 4 e-types per trial.
Usage:
  python research/r1355_dg_edge_recursion.py exh 6 6
  python research/r1355_dg_edge_recursion.py rand 300 7 909
"""
import sys
import itertools
import random
import time
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, padd, monom
from r1341l_second_coeff import Dg_poly


def poly_add(P, Q, s=1):
    R = dict(P)
    for k, c in Q.items():
        R[k] = R.get(k, 0) + s * c
    return {k: v for k, v in R.items() if v != 0}


def split_by_last(P, idx):
    out = {}
    for e, c in P.items():
        j = e[idx]
        rest = e[:idx] + e[idx + 1:]
        out.setdefault(j, {})
        out[j][rest] = out[j].get(rest, 0) + c
    return {k: {e: c for e, c in v.items() if c != 0} for k, v in out.items()}


def contract_graph(H, e, markers):
    u, v = min(e), max(e)
    HH = [(x if x != v else u, y if y != v else u) for (x, y) in H]
    HH = [(min(x, y), max(x, y)) for (x, y) in HH]
    ms = [(x if x != v else u) for x in markers]
    return HH, ms


def etype(e, g, a, b, y1, y2):
    s = set(e)
    if g in s:
        return "touch_g"
    if a in s and b in s:
        return "C_ab"
    if a in s or b in s:
        return "B_touch_ab"
    if y1 in s or y2 in s:
        return "touch_y"
    return "A_plain"


def analyze(n, H, g, a, b, y1, y2, e, Dn):
    """gates + per-key negativity for one (graph, e)."""
    mH = len(H)
    Dp, mHp = Dg_poly(n, H + [e], g, a, b, [y1, y2])
    assert mHp == mH + 1
    lvl = split_by_last(Dp, mH)
    C0, C1, C2 = lvl.get(0, {}), lvl.get(1, {}), lvl.get(2, {})
    ok0 = (C0 == Dn)
    Hc, ms = contract_graph(H, e, [g, a, b, y1, y2])
    gc, ac, bc, y1c, y2c = ms
    Dc, _ = Dg_poly(n, Hc, gc, ac, bc, [y1c, y2c])
    ok2 = (C2 == Dc)
    # per-key negativity of C1 (keys = star exponents at last two coords)
    keyneg = Counter()
    keymin = {}
    for ekey, c in C1.items():
        dj = (ekey[mH], ekey[mH + 1])
        if c < 0:
            keyneg[dj] += 1
        if dj not in keymin or c < keymin[dj]:
            keymin[dj] = c
    return {"ok0": ok0, "ok2": ok2, "keyneg": keyneg, "keymin": keymin,
            "nC1": len(C1)}


def run_batch(cases, stat, keyg, keymin_all, budget, t0, label):
    """cases: iterable of (n, H, g, a, b, y1, y2, e)."""
    for (n, H, g, a, b, y1, y2, e) in cases:
        if time.time() - t0 > budget:
            stat["budget_stop"] += 1
            print(f"[{label}] budget stop", flush=True)
            return False
        try:
            Dn, _ = Dg_poly(n, H, g, a, b, [y1, y2])
            res = analyze(n, H, g, a, b, y1, y2, e, Dn)
        except Exception as exc:               # noqa: BLE001
            stat["exc"] += 1
            if stat["exc"] <= 3:
                print("EXC:", n, H, (g, a, b, y1, y2), e, repr(exc))
            continue
        tp = etype(e, g, a, b, y1, y2)
        stat["cfg"] += 1
        stat[tp + "_ok0"] += res["ok0"]
        stat[tp + "_ok2"] += res["ok2"]
        if res["keyneg"]:
            stat["negcfg"] += 1
            stat["neg_" + tp] += 1
        for k, c in res["keyneg"].items():
            keyg[k] += c
        for k, v in res["keymin"].items():
            if k not in keymin_all or v < keymin_all[k]:
                keymin_all[k] = v
    return True


def cases_exh(n, mmax, nrot):
    """exhaustive over H and e for fixed marker assignments.
    n = 5: markers fill all vertices (no ordinary point).
    n >= 6: rotate the ordinary point among n-1 positions."""
    g = n - 1
    others = [w for w in range(n) if w != g]
    allp = [p for p in itertools.combinations(range(n), 2) if g not in p]
    out = []
    assignments = []
    if len(others) == 4:
        assignments.append(tuple(others))          # n = 5: all markers
    else:
        for rot in range(min(nrot, len(others))):
            z = others[rot]
            pool = [w for w in others if w != z]
            assignments.append((pool[0], pool[1], pool[2], pool[3]))
    for (a, b, y1, y2) in assignments:
        for m in range(0, mmax + 1):
            for H in itertools.combinations(allp, m):
                H = list(H)
                picks = {}
                for p in allp:
                    tp = etype(p, g, a, b, y1, y2)
                    if tp == "touch_g":
                        continue
                    picks.setdefault(tp, p)
                for tp, e in picks.items():
                    out.append((n, H, g, a, b, y1, y2,
                                (min(e), max(e))))
    return out


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "rand"
    stat = Counter()
    keyg = Counter()
    keymin_all = {}
    t0 = time.time()
    budget = 3000.0
    if mode == "exh":
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        mmax = int(sys.argv[3]) if len(sys.argv) > 3 else 6
        nrot = int(sys.argv[4]) if len(sys.argv) > 4 else 1
        cases = cases_exh(n, mmax, nrot)
        print(f"[exh] n={n} mmax={mmax} nrot={nrot} total cases={len(cases)}",
              flush=True)
        run_batch(cases, stat, keyg, keymin_all, budget, t0, "exh")
    else:
        trials = int(sys.argv[2]) if len(sys.argv) > 2 else 300
        nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 7
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 909
        rnd = random.Random(seed)
        cases = []
        for trial in range(trials):
            n = rnd.randint(6, nmax)
            g = rnd.randrange(n)
            rest = [w for w in range(n) if w != g]
            a, b, y1, y2 = rnd.sample(rest, 4)
            allp = [p for p in itertools.combinations(range(n), 2)
                    if g not in p]
            mm = rnd.randint(1, min(7, len(allp)))
            H = sorted(rnd.sample(allp, mm))
            picks = {}
            for p in allp:
                tp = etype(p, g, a, b, y1, y2)
                if tp == "touch_g":
                    continue
                picks.setdefault(tp, p)
            for tp, e in picks.items():
                cases.append((n, H, g, a, b, y1, y2, (min(e), max(e))))
            if trial % 50 == 0 and trial > 0:
                print(f"[rand] trial {trial} cfg={stat['cfg']} "
                      f"elapsed={time.time()-t0:.1f}s", flush=True)
        run_batch(cases, stat, keyg, keymin_all, budget, t0, "rand")
    print("== R1355v2 summary ==")
    for k in sorted(stat):
        print(f"  {k}: {stat[k]}")
    print("per-key negative-coeff counts:", dict(keyg))
    print("per-key minimal coefficient:", dict(sorted(keymin_all.items())))
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
