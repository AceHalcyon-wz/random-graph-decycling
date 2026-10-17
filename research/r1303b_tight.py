# -*- coding: utf-8 -*-
"""R1303b: tightness anatomy of the star law (three-block decomposition).

Target:  tau' = -X' = (U00-rho0)(U11+rho1) - (U10-rho1)(U01+rho0)  >= 0  whenever
         tau = U00*U11 - U10*U01 > 0  (equivalently X = -tau < 0).

NEW identity (this arc): tau' = U11*(U00-rho0) - U01*(U10-rho1) + (rho1*U00-rho0*U10)
                              = U11*hat_c - U01*hat_a + E,
with hat_c = U00-rho0 (>=0), hat_a = U10-rho1 (>=0), E = rho1*U00-rho0*U10 (sign free).
Also: tau' = tau + rho1*(U00+U01) - rho0*(U10+U11).

Purpose: gather the tight configurations (min tau'/scale) and their full scalar
anatomy (U00,U01,U10,U11,rho0,rho1,hat_a,hat_c,E and the (eps,p) sub-sums),
to locate the mechanism of positivity.

Also counts violations of candidate sub-lemmas:
  C1 = hat_a*U01 - hat_c*U11   (viol <=> U11*hat_c < U01*hat_a)
  C2 = rho0*U10 - rho1*U00     (= -E)
  C3 = hat_a - hat_c
  C4 = (U01+rho0) - (U11+rho1)

Exact integer arithmetic throughout.

Scans: K_{4,2}+e0, K_{4,3}+e0 bases with adversarial/extreme weight families;
random nets n=5..7. Records the 6 tightest (tau'/scale) configs and prints
their anatomy.

Landed: finiten/r1303b_tight.json
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


def _find(par, x):
    while par[x] != x:
        x = par[x]
    return x


def star_probe(nv, edges, ei, ta, tb, T, x0):
    m = len(edges)
    kT = len(T)
    U11 = U10 = U01 = U00 = 0
    rho1 = rho0 = 0
    A1 = B0 = A0 = B1 = 0
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        w = 1
        for i in range(m):
            if mask >> i & 1:
                u, v, ww = edges[i]
                ru, rv = _find(par, u), _find(par, v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= ww
        if not ok:
            continue
        eps = (mask >> ei) & 1
        p = (_find(par, ta) == _find(par, tb))
        troot = [_find(par, t) for t in T]
        rt_a = _find(par, ta)
        rt_b = _find(par, tb)
        Phi = 0
        phiP = 0
        for Smask in range(1 << kT):
            roots = [troot[k] for k in range(kT) if Smask >> k & 1]
            if len(set(roots)) != len(roots):
                continue
            ws = 1
            for k in range(kT):
                if Smask >> k & 1:
                    ws *= x0[k]
            Phi += ws
            if p:
                conn2 = True
            else:
                a_hit = any((Smask >> k & 1) and (troot[k] == rt_a) for k in range(kT))
                b_hit = any((Smask >> k & 1) and (troot[k] == rt_b) for k in range(kT))
                conn2 = a_hit and b_hit
            if conn2:
                phiP += ws
        if eps == 1 and p == 1:
            U11 += w * Phi
        elif eps == 1 and p == 0:
            U10 += w * Phi
        elif eps == 0 and p == 1:
            U01 += w * Phi
        else:
            U00 += w * Phi
        if p == 0:
            if eps == 1:
                rho1 += w * phiP
            else:
                rho0 += w * phiP
        if eps == 1:
            if p:
                B1 += w
            else:
                A1 += w
        else:
            if p:
                B0 += w
            else:
                A0 += w
    X = A1 * B0 - A0 * B1
    hat_a = U10 - rho1
    hat_c = U00 - rho0
    E = rho1 * U00 - rho0 * U10
    taup = U11 * hat_c - U01 * hat_a + E
    tau = U00 * U11 - U10 * U01
    return {"U00": U00, "U01": U01, "U10": U10, "U11": U11,
            "rho0": rho0, "rho1": rho1, "hat_a": hat_a, "hat_c": hat_c, "E": E,
            "tau": tau, "taup": taup, "X": X,
            "C1": hat_a * U01 - hat_c * U11,
            "C2": rho0 * U10 - rho1 * U00,
            "C3": hat_a - hat_c,
            "C4": (U01 + rho0) - (U11 + rho1)}


def main():
    rng = random.Random(13033)
    stats = {"n": 0, "pos_tau": 0, "neg_taup_with_pos_tau": 0,
             "C1_viol": 0, "C2_viol": 0, "C3_viol": 0, "C4_viol": 0,
             "min_ratio_num": None, "min_ratio_den": None}
    tight = []

    def check(nv, edges, ei, ta, tb, T, x0, tag=""):
        r = star_probe(nv, edges, ei, ta, tb, T, x0)
        stats["n"] += 1
        if r["X"] >= 0:
            return r
        stats["pos_tau"] += 1
        if r["taup"] < 0:
            stats["neg_taup_with_pos_tau"] += 1
            print("TAUP NEG", tag, nv, edges, ei, ta, tb, T, x0, r, flush=True)
        if r["C1"] > 0:
            stats["C1_viol"] += 1
        if r["C2"] > 0:
            stats["C2_viol"] += 1
        if r["C3"] > 0:
            stats["C3_viol"] += 1
        if r["C4"] > 0:
            stats["C4_viol"] += 1
        scale = (r["U00"] + r["U01"] + r["U10"] + r["U11"]) ** 2
        if scale > 0:
            tight.append((r["taup"] / scale, r["taup"], scale, tag, nv,
                          list(edges), ei, ta, tb, list(T), list(x0), r))
        return r

    # K_{4,2}/K_{4,3} bases, adversarial families
    for m in (2, 3):
        EN = [(0, 2)]
        for h in range(m):
            for i in range(4):
                EN.append((i, 4 + h))
        fams = [[1] * len(EN)]
        for _ in range(2):
            fams.append([rng.choice([1, 2, 3, 5, 8, 13]) for _ in EN])
        fams.append([10 ** rng.randint(0, 3) for _ in EN])
        for wts in fams:
            E = [(u, v, w) for (u, v), w in zip(EN, wts)]
            for _ in range(8):
                x0 = [rng.choice([1, 2, 3, 5, 10 ** rng.randint(0, 2)]) for _ in range(4)]
                check(4 + m, E, 0, 1, 3, (0, 1, 2, 3), x0, tag="K4m")
    print("bases done, n =", stats["n"], flush=True)

    # random nets
    for rep in range(300):
        nv = rng.choice([5, 6, 6, 7])
        maxe = min(nv * (nv - 1) // 2, 9)
        ne = rng.randint(nv - 1, maxe)
        allp = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        rng.shuffle(allp)
        edges = allp[:ne]
        par = list(range(nv))

        def f(x):
            while par[x] != x:
                x = par[x]
            return x
        for (u, v) in edges:
            par[f(u)] = f(v)
        if len({f(i) for i in range(nv)}) != 1:
            continue
        E = [(u, v, rng.choice([1, 2, 3, 5])) for (u, v) in edges]
        ei = rng.randrange(ne)
        ta, tb = rng.sample(range(nv), 2)
        u, v = edges[ei]
        T = tuple(sorted({u, v, ta, tb}))
        if len(T) < 3:
            continue
        x0 = [rng.choice([1, 2, 3]) for _ in range(len(T))]
        check(nv, E, ei, ta, tb, T, x0, tag="rnd")
    print("random done, n =", stats["n"], flush=True)

    tight.sort(key=lambda z: z[0])
    top = []
    for z in tight[:6]:
        top.append({"ratio": str(z[0]) if z[0] != 0 else "0",
                    "taup": z[1], "scale": z[2], "tag": z[3], "nv": z[4],
                    "edges": z[5], "ei": z[6], "ta": z[7], "tb": z[8],
                    "T": z[9], "x0": z[10],
                    "scalars": {k: z[11][k] for k in ("U00", "U01", "U10", "U11",
                                                      "rho0", "rho1", "hat_a", "hat_c",
                                                      "E", "tau", "taup", "C1", "C2")}})
    print("tightest ratio =", top[0]["ratio"] if top else None, flush=True)
    for t in top[:3]:
        print(json.dumps(t, ensure_ascii=False)[:600], flush=True)
    stats["tight"] = top
    fn = out("finiten", "r1303b_tight.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
