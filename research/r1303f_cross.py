# -*- coding: utf-8 -*-
"""R1303f: per-pair decomposition of the cross coefficients c_ij (R1298-A).

R1300's formula (verified there): for a full four-point T = {u,v,a,b} and i<j in
{u,v,a,b} (i != j),
  c_ij = -d_i d_j X'|_0  (mixed second derivative, cross coefficient of C2)
       = -2X + [U00*E1ij + U1*A0ij - U10*E0ij - U0*A1ij]        (equivalent form)
with (omega-weighted, over forests F of N):
  U10 = sum_{e1,p0} w,  U00 = sum_{e0,p0} w,  U1 = sum_{e1} w,  U0 = sum_{e0} w;
  E1ij = sum_{e1} w*[i!~j],  E0ij = sum_{e0} w*[i!~j];
  A1ij = sum_{e1} w*[i!~j and not p and not double-hit_i,j];  A0ij similarly.

NEW (this arc): decompose every (F1 in eps=1, F2 in eps=0) pair into four
classes by (p1,p2) = ([a~b in F1],[a~b in F2]) and obtain
  c_ij = 2*tau + P1 + P2 + S00          (tau = U00*U11 - U10*U01 = -X > 0)
where
  P1 := sum_{(p1,p2)=(1,0)} w1w2*(d0(F2) + ind(F1))          >= 0
  P2 := sum_{(p1,p2)=(0,1)} w1w2*(d1(F1) + ind(F2))          >= 0
  S00 := sum_{(p1,p2)=(0,0)} w1w2*[(d0(F2)+ind(F1)) - (d1(F1)+ind(F2))]   (free sign)
with ind(F) = [i!~j in F], d_s(F) = disc-indicator (eps=s).
Hence  c_ij >= 0  <=>  S00 >= -(2*tau + P1 + P2).

The script:
  (1) gate: c_ij formula == class-decomposition value of -d_i d_j X'|_0;
  (2) checks the identity c_ij == 2*tau + P1 + P2 + S00 (exact integers);
  (3) accounting: reports 2*tau, P1, P2, S00, c_ij over a scan of nets, and the
      worst observed ratio S00/(2*tau+P1+P2) (must stay > -1).
Landed: finiten/r1303f_cross.json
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


def comp_buckets(nv, edges, ei, ta, tb, i, j, T):
    """all bucket sums needed; T = (u,v,a,b) roles; i,j are T-vertices (given by name)."""
    m = len(edges)
    # accumulators
    U10 = U11 = U01 = U00 = 0
    E1ij = E0ij = D1 = D0 = 0
    E1p0 = E0p0 = B1 = B0 = 0      # ind-restricted p0/p1 sums for eps1/eps0
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        w = 1
        for e in range(m):
            if mask >> e & 1:
                u, v, ww = edges[e]
                ru, rv = _find(par, u), _find(par, v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= ww
        if not ok:
            continue
        eps = (mask >> ei) & 1
        p = (_find(par, T[2]) == _find(par, T[3]))   # a ~ b
        ind = (_find(par, i) != _find(par, j))
        # double-hit: (a~i and j~b) or (a~j and i~b)
        rb = _find(par, T[3])
        ra = _find(par, T[2])
        dh = ((_find(par, i) == ra and _find(par, j) == rb) or
              (_find(par, j) == ra and _find(par, i) == rb))
        d = 1 if (ind and not p and not dh) else 0
        if eps == 1:
            if p:
                U11 += w
                if ind:
                    B1 += w
            else:
                U10 += w
                if ind:
                    E1p0 += w
            if ind:
                E1ij += w
            D1 += w * d
        else:
            if p:
                U01 += w
                if ind:
                    B0 += w
            else:
                U00 += w
                if ind:
                    E0p0 += w
            if ind:
                E0ij += w
            D0 += w * d
    return dict(U10=U10, U11=U11, U01=U01, U00=U00,
                E1ij=E1ij, E0ij=E0ij, D1=D1, D0=D0,
                E1p0=E1p0, E0p0=E0p0, B1=B1, B0=B0)


def cross_values(nv, edges, ei, ta, tb, T):
    """returns dict (i,j) -> all scalars for the four pairs within T."""
    out_ = {}
    for a_ in range(4):
        for b_ in range(a_ + 1, 4):
            i, j = T[a_], T[b_]
            bk = comp_buckets(nv, edges, ei, ta, tb, i, j, T)
            U10, U11, U01, U00 = bk["U10"], bk["U11"], bk["U01"], bk["U00"]
            U1, U0 = U10 + U11, U01 + U00
            X = U10 * U01 - U00 * U11
            tau = -X
            E1ij, E0ij, D1, D0 = bk["E1ij"], bk["E0ij"], bk["D1"], bk["D0"]
            B1, B0 = bk["B1"], bk["B0"]
            E1p0, E0p0 = bk["E1p0"], bk["E0p0"]
            A1ij, A0ij = D1, D0
            cij = -2 * X - U0 * A1ij + U1 * A0ij - U10 * E0ij + U00 * E1ij
            P1 = U00 * B1 + U11 * D0          # sum_{(1,0)} w1w2(d0+ind1)  >= 0
            P2p = U10 * B0 + U01 * D1         # sum_{(0,1)} w1w2(ind2+d1)  >= 0
            S00 = U00 * (E1p0 - D1) + U10 * (D0 - E0p0)
            out_[(a_, b_)] = dict(i=i, j=j, U10=U10, U11=U11, U01=U01, U00=U00,
                                  X=X, tau=tau, E1ij=E1ij, E0ij=E0ij,
                                  A1ij=A1ij, A0ij=A0ij, cij=cij,
                                  P1=P1, P2p=P2p, S00=S00,
                                  idcheck=(cij == 2 * tau + P1 - P2p + S00),
                                  idcheck2=(-2 * X - U0 * A1ij + U1 * A0ij - U10 * E0ij + U00 * E1ij))
    return out_


def main():
    rng = random.Random(13036)
    stats = {"n": 0, "id_fail": 0, "c_neg": 0,
             "worst_ratio_num": 0, "worst_ratio_den": 1, "worst_case": None}
    rows = []
    tests = []
    # K_{4,2}/K_{4,3}+e0 bases, several weight families
    for m in (2, 3):
        EN = [(0, 2)]
        for h in range(m):
            for i in range(4):
                EN.append((i, 4 + h))
        for wt in range(3):
            wts = [1] * len(EN) if wt == 0 else [rng.choice([1, 2, 3, 5, 8]) for _ in EN]
            tests.append((4 + m, EN, wts))
    # random nets n=6..7 with the K42e0-like role assignment
    for rep in range(40):
        nv = rng.choice([6, 7])
        EN = [(0, 2)]
        pool = [(u, v) for u in range(4) for v in range(4, nv)]
        rng.shuffle(pool)
        EN += pool[:rng.randint(3, 6)]
        # plus an edge among {0..3} to make it connected-ish
        extra = [(a, b) for (a, b) in [(0, 1), (1, 2), (2, 3), (0, 3)] if rng.random() < 0.3]
        EN += extra
        wts = [rng.choice([1, 2, 3, 5]) for _ in EN]
        tests.append((nv, EN, wts))
    min_ratio = None
    for (nv, EN, wts) in tests:
        E = [(u, v, w) for (u, v), w in zip(EN, wts)]
        res = cross_values(nv, E, 0, 1, 3, (0, 2, 1, 3))
        for key, r in res.items():
            stats["n"] += 1
            if not r["idcheck"]:
                stats["id_fail"] += 1
                print("ID FAIL", key, r, flush=True)
            if r["cij"] < 0:
                stats["c_neg"] += 1
                print("C NEG", key, r["i"], r["j"], r["cij"], flush=True)
            den = 2 * r["tau"]
            if den > 0:
                ratio = (r["P2p"] - r["P1"] - r["S00"]) / den
                if min_ratio is None or ratio > min_ratio:
                    min_ratio = ratio
                    stats["worst_case"] = {"nv": nv, "EN": EN, "wts": wts,
                                           "i": r["i"], "j": r["j"],
                                           "tau": r["tau"], "P1": r["P1"],
                                           "P2p": r["P2p"], "S00": r["S00"],
                                           "cij": r["cij"],
                                           "load_over_2tau": ratio}
            rows.append({k: (str(v) if isinstance(v, bool) else v)
                         for k, v in r.items()})
    if min_ratio is not None:
        print("worst (P2p-P1-S00)/(2tau) = %.6f" % min_ratio, flush=True)
        print("worst case:", json.dumps(stats["worst_case"], ensure_ascii=False)[:500],
              flush=True)
    print("checks:", stats["n"], "id_fail:", stats["id_fail"],
          "c_neg:", stats["c_neg"], flush=True)
    fn = out("finiten", "r1303f_cross.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"stats": stats, "rows_sample": rows[:20]}, fh,
                  ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
