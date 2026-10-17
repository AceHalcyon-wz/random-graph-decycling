# -*- coding: utf-8 -*-
"""R1294c: merge-vs-split sign scan (transfer-system version, large m).

For N_m = K_{4,m}+e0, add a new hub of weights (a0,a1,a2,a3) in two ways:
  merged : one vertex z joined to 0,1,2,3        (16-term transfer, R1293 machine)
  split  : z1 joined to 0,2 and z2 joined to 1,3  (4+4 term; by R1294-A/B:
           Xsplit = (1+a0+a2)^2 (1+a1+a3)^2 X(N_m), verified 24/24 exactly)

Question: sign(Xmerge) == sign(Xsplit)?  (rho = Xmerge / Xsplit > 0?)
If rho > 0 holds universally, then with X(N_2) = -F1F2 < 0 (R1292/R1293-C,
PROVED) the induction m -> m+1 closes X<=0 for all m >= 2 -- this scan hunts
for a rho < 0 counterexample.

Landed: finiten/r1294c_rho.json
"""
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import initial2, apply_hub2, extract_X2, PARTS  # noqa: E402
import itertools  # noqa: E402


def canon4(pi):
    mp = {}
    res = []
    nxt = 0
    for x in pi:
        if x not in mp:
            mp[x] = nxt
            nxt += 1
        res.append(mp[x])
    return tuple(res)


def apply_half(v, xs, pts):
    """Transfer adding a half-hub with spokes to the vertex set pts (size 2).

    xs: dict vertex -> weight (two entries).  Legal sets: subsets S of pts with
    pairwise-distinct pi-blocks; merge blocks of S.
    """
    SUBS = [(), (pts[0],), (pts[1],), (pts[0], pts[1])]
    nv = [0] * 30
    for idx, val in enumerate(v):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        for S in SUBS:
            blocks = [pi[i] for i in S]
            if len(set(blocks)) != len(blocks):
                continue
            if len(S) == 2:
                roots = {pi[S[0]], pi[S[1]]}
                tgt = min(roots)
                pi2 = canon4([tgt if x in roots else x for x in pi])
            else:
                pi2 = pi
            wgt = Fr(1)
            for i in S:
                wgt *= xs[i]
            nv[(PARTS.index(pi2) * 2 + eps)] += val * wgt
    return nv


def XN(m, wts):
    """wts = [we0, 4 per hub]; returns Xtilde (we0 = 1 convention)."""
    v = initial2(Fr(1))
    for h in range(m):
        v = apply_hub2(v, [Fr(x) for x in wts[1 + 4 * h: 5 + 4 * h]])
    return extract_X2(v)


def X_merged(m, wts, hubw):
    v = initial2(Fr(1))
    for h in range(m):
        v = apply_hub2(v, [Fr(x) for x in wts[1 + 4 * h: 5 + 4 * h]])
    v = apply_hub2(v, [Fr(x) for x in hubw])
    return extract_X2(v)


def X_split(m, wts, hubw):
    v = initial2(Fr(1))
    for h in range(m):
        v = apply_hub2(v, [Fr(x) for x in wts[1 + 4 * h: 5 + 4 * h]])
    v = apply_half(v, {0: Fr(hubw[0]), 2: Fr(hubw[2])}, (0, 2))
    v = apply_half(v, {1: Fr(hubw[1]), 3: Fr(hubw[3])}, (1, 3))
    return extract_X2(v)


def main():
    rng = random.Random(12943)
    rows = []
    bad = 0
    tot = 0
    worst = None
    for m in (2, 3, 4, 5):
        for rep in range(20):
            wts = [1] + [Fr(rng.randint(1, 6)) for _ in range(4 * m)]
            hubw = [Fr(rng.randint(1, 6)) for _ in range(4)]
            X0 = XN(m, wts)
            Xm_ = X_merged(m, wts, hubw)
            Xs_ = X_split(m, wts, hubw)
            fac = (1 + hubw[0] + hubw[2]) ** 2 * (1 + hubw[1] + hubw[3]) ** 2
            cons = (Xs_ == fac * X0)          # R1294-A/B combination, must hold
            tot += 1
            if not cons:
                rows.append({"kind": "consistency-fail", "m": m, "rep": rep})
                print("CONSISTENCY FAIL m=%d rep=%d" % (m, rep), flush=True)
                continue
            if Xs_ == 0:
                rows.append({"kind": "zero-split", "m": m, "rep": rep})
                continue
            rho = Fr(Xm_, Xs_)
            if rho <= 0:
                bad += 1
                rows.append({"kind": "sign-flip", "m": m, "rep": rep,
                             "rho": str(rho), "Xmerge": str(Xm_), "Xsplit": str(Xs_)})
                print("SIGN FLIP m=%d rep=%d rho=%s" % (m, rep, rho), flush=True)
            else:
                f = float(rho)
                if worst is None or f < worst:
                    worst = f
        print("m=%d done" % m, flush=True)
    print("rho-scan: sign flips %d / %d ; min rho = %s" % (bad, tot, worst), flush=True)
    fn = out("finiten", "r1294c_rho.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"sign_flips": bad, "total": tot, "min_rho": worst, "rows": rows},
                  fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
