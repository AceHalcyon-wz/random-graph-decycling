# -*- coding: utf-8 -*-
"""R1303a: A/B split of the star law (six-scalar mechanics, independent re-derivation).

Setup: two-terminal network N (edges (u,v,w); distinguished edge index ei;
terminals (ta,tb)); target set T (vertices); star weights x0 (list over T).

Exact per-forest quantities (R1296 mechanics, re-derived from scratch):
  Phi(F)  = sum over transversals S of T (<=1 T-vertex per F-component) of prod x0(S)
  phiP(F) = same sum restricted to S making ta~tb true in F+S
            [ta~tb(F+S) <=> p(F) or (S hits both the ta-side and the tb-side);
             when p(F)=1 every transversal qualifies, so r=1]
  W(F)=w(F)*Phi(F),  r(F)=phiP/Phi.
Buckets (eps=[ei in F], p=[ta~tb in F]):
  U11=sum_{eps=1,p=1}W, U10=sum_{eps=1,p=0}W, U01=sum_{eps=0,p=1}W, U00=sum_{eps=0,p=0}W
  rho1=sum_{eps=1,p=0} w*phiP, rho0=sum_{eps=0,p=0} w*phiP   [= W*r]
IDENTITY under test (this arc; three-line algebra, NEW):
  X' = (U10-rho1)(U01+U00) - (U00-rho0)(U10+U11)
and X' must equal the brute-force starred value A1'B0'-A0'B1' (independent path).

Unstarred X = A1*B0 - A0*B1  (omega buckets); X'(x0=0)=X.

Sufficient conditions for sign preservation (hat_a=U10-rho1, hat_c=U00-rho0):
  C1: hat_a*U01 <= hat_c*U11          (<=0 required)
  C2: hat_a*U00 <= hat_c*U10          (<=0 required)
  (C1 and C2  =>  X' = hat_a(U01+U00) - hat_c(U10+U11) <= 0)
Also recorded: E1: hat_a<=hat_c ; E2: (U01+U00)<=(U10+U11) ; target: X'*X>=0.

ALL ARITHMETIC IS EXACT INTEGER (weights int); only the counting uses python ints.

Gates:
  G1  identity above == brute force X' (random small nets, all T subsets)
  G2  x0=0  => X'==X
  G3  T=empty => X'==X
Scans:
  S1  K_{4,1,2,3}+e0 bases, T={0,1,2,3}, several weight families
  S2  random nets n<=7 (edges<=10) x random e,(ta,tb),T=4-subset, weights {1,2,3}
Landed: finiten/r1303a_ab_split.json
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
    """Exact integer probe. Returns all scalars; X' by identity AND brute force."""
    m = len(edges)
    kT = len(T)
    U11 = U10 = U01 = U00 = 0
    rho1 = rho0 = 0
    A1 = B0 = A0 = B1 = 0              # unstarred omega buckets
    A1p = B0p = A0p = B1p = 0          # brute starred buckets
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
            if eps == 1:
                if conn2:
                    B1p += w * ws
                else:
                    A1p += w * ws
            else:
                if conn2:
                    B0p += w * ws
                else:
                    A0p += w * ws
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
    hat_a = U10 - rho1
    hat_c = U00 - rho0
    Xp_id = hat_a * (U01 + U00) - hat_c * (U10 + U11)
    Xp_br = A1p * B0p - A0p * B1p
    X = A1 * B0 - A0 * B1
    return {
        "U10": U10, "U01": U01, "U00": U00, "U11": U11,
        "rho1": rho1, "rho0": rho0,
        "hat_a": hat_a, "hat_c": hat_c,
        "X": X, "Xp_id": Xp_id, "Xp_br": Xp_br,
        "C1": hat_a * U01 - hat_c * U11,          # <=0 required
        "C2": hat_a * U00 - hat_c * U10,          # <=0 required
        "E1": hat_a - hat_c,                       # <=0 desirable
        "E2": (U01 + U00) - (U10 + U11),           # <=0 desirable
        "E3": hat_a - hat_c, "E4": U10 - U11, "E5": U00 - U01,
    }


def check(nv, edges, ei, ta, tb, T, x0, stats, tag=""):
    T = tuple(T)
    r = star_probe(nv, edges, ei, ta, tb, T, x0)
    stats["n"] += 1
    if r["Xp_id"] != r["Xp_br"]:
        stats["G_ident_fail"] += 1
        if stats["G_ident_fail"] <= 3:
            print("IDENT FAIL", tag, nv, ei, ta, tb, T, x0,
                  r["Xp_id"], r["Xp_br"], flush=True)
    nx = any(x != 0 for x in x0)
    if nx:
        if r["X"] < 0 and r["Xp_id"] > 0:
            stats["target_viol"] += 1
            if stats["target_viol"] <= 5:
                print("TARGET VIOL", tag, nv, edges, ei, ta, tb, T, x0,
                      r["X"], r["Xp_id"], flush=True)
        if r["X"] > 0 and r["Xp_id"] < 0:
            stats["target_viol"] += 1
        if r["X"] != 0:
            if r["C1"] > 0:
                stats["C1_viol"] += 1
            if r["C2"] > 0:
                stats["C2_viol"] += 1
            if r["E1"] > 0:
                stats["E1_viol"] += 1
            if r["E2"] > 0:
                stats["E2_viol"] += 1
            if r["C1"] <= 0 and r["C2"] <= 0 and r["Xp_id"] > 0 and r["X"] < 0:
                stats["cond_fail"] += 1
    return r


def zero_gate(stats):
    edges = [(0, 1, 1), (1, 2, 2), (0, 2, 1), (2, 3, 1)]
    for T, x0 in [((0, 1), (0, 0)), ((0, 1, 2, 3), (0, 0, 0, 0)), ((), ())]:
        r = star_probe(4, edges, 2, 0, 3, T, list(x0))
        stats["n"] += 1
        if r["X"] != r["Xp_br"] or r["Xp_id"] != r["X"]:
            stats["G_zero_fail"] += 1
            print("ZERO GATE FAIL", T, x0, r["X"], r["Xp_id"], r["Xp_br"], flush=True)


def scan_bases(stats):
    rng = random.Random(13031)
    for m in (1, 2, 3):
        EN = [(0, 2)]
        for h in range(m):
            for i in range(4):
                EN.append((i, 4 + h))
        fams = [[1] * len(EN)]
        for _ in range(3):
            fams.append([rng.choice([1, 2, 3, 5, 8]) for _ in EN])
        for wts in fams:
            E = [(u, v, w) for (u, v), w in zip(EN, wts)]
            for _ in range(6):
                x0 = [rng.choice([1, 2, 3, 5]) for _ in range(4)]
                check(4 + m, E, 0, 1, 3, (0, 1, 2, 3), x0, stats, tag="K4m")
                # also a few general 4-subsets
                if m >= 2:
                    T2 = rng.sample(range(4 + m), 4)
                    x2 = [rng.choice([1, 2, 3]) for _ in range(4)]
                    check(4 + m, E, 0, 1, 3, tuple(T2), x2, stats, tag="K4m-T")


def scan_random(stats):
    rng = random.Random(13032)
    for rep in range(240):
        nv = rng.choice([5, 6, 6, 7])
        maxe = min(nv * (nv - 1) // 2, 10)
        ne = rng.randint(nv - 1, maxe)
        allp = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        rng.shuffle(allp)
        edges = allp[:ne]
        # ensure connectivity (retry join components crudely)
        par = list(range(nv))

        def f(x):
            while par[x] != x:
                x = par[x]
            return x
        for (u, v) in edges:
            par[f(u)] = f(v)
        if len({f(i) for i in range(nv)}) != 1:
            continue
        E = [(u, v, rng.choice([1, 2, 3])) for (u, v) in edges]
        ei = rng.randrange(ne)
        ta, tb = rng.sample(range(nv), 2)
        u, v = edges[ei]
        # general 4-subsets and the {u,v,ta,tb} pattern
        subs = []
        if len({u, v, ta, tb}) >= 3:
            subs.append(tuple(sorted({u, v, ta, tb})))
        for _ in range(2):
            subs.append(tuple(sorted(rng.sample(range(nv), min(4, nv)))))
        for T in subs:
            x0 = [rng.choice([1, 2, 3]) for _ in range(len(T))]
            # exclude trivial X==0 cases from C-statistics but keep in identity gate
            check(nv, E, ei, ta, tb, tuple(T), x0, stats, tag="rnd")


def main():
    stats = {"n": 0, "G_ident_fail": 0, "G_zero_fail": 0, "target_viol": 0,
             "C1_viol": 0, "C2_viol": 0, "E1_viol": 0, "E2_viol": 0,
             "cond_fail": 0}
    zero_gate(stats)
    print("zero gates done, fails =", stats["G_zero_fail"], flush=True)
    scan_bases(stats)
    print("bases done, n =", stats["n"], flush=True)
    scan_random(stats)
    print("random done, n =", stats["n"], flush=True)
    print(json.dumps(stats, ensure_ascii=False, indent=1), flush=True)
    fn = out("finiten", "r1303a_ab_split.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
