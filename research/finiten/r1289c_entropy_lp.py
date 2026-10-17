# -*- coding: utf-8 -*-
"""R1289c: exploratory probe for the 'entropy-corrected LP certificate' idea.

Mission (team-lead, R1289c): can one prove a per-graph correction c(G) > 0 with
    k_max(G) <= LP*(G) - c(G)      [<=>  E_0(G) >= n - LP* + c]
where the correction would come from entropy / marginal counting on integer
pseudoforests near the fractional LP optimum?

This script implements the three numerical probes used in the note:

  A. gap table: n = 10..16, c = 3,4, 10 seeds, c = 3 also (exact k_max by
     bitmask zeta per R1048-A; LP* by load_form_lp).
     -> tests LP* >= k_max (R1179-A regression) and measures the gap.

  B. floor-lemma probe: solve the ownership LP in x and test the (newly proved)
     floor lemma: B = {v : x_v = 1} must induce a pseudoforest; then
     gap = LP* - k_max <= SumFrac(x*) = sum_v frac(x*_v); record #frac.

  C. polytope-P check (small graphs): LP* == max sum x over the deficiency
     (Hall-type) polytope
         P: 0<=x<=1, w_e >= (x_a+x_b-1)^+, sum_{e in E(G[U])} w_e
            <= sum_{v in V(E(G[U]))} x_v  for all U subset V.

Output: decycling_results/finiten/r1289c_entropy_lp.json
Run:    python research/finiten/r1289c_entropy_lp.py
ASCII only (D-79).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.lp_load_field import sample_er, load_form_lp  # noqa: E402


# ---------------- exact / LP helpers ----------------
def kmax_exact(n, u, v):
    """Exact max pseudoforest size (R1048-A max-zeta on e(S) - |S|)."""
    N = 1 << n
    g = np.zeros(N, dtype=np.int32)
    for a, b in zip(u.tolist(), v.tolist()):
        g[(1 << a) | (1 << b)] += 1
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        gv[:, 1, :] += gv[:, 0, :]
    pc = np.bitwise_count(np.arange(N, dtype=np.uint32))
    g -= pc
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
    ok = g <= 0
    return int(pc[ok].max()), (ok & (pc == int(pc[ok].max())))


def ownership_x(n, u, v):
    """Solve ownership LP, return (value, x in [0,1]^n)."""
    m = len(u)
    nx = n + 2 * m
    c = np.zeros(nx); c[:n] = -1.0
    rows = []; cols = []; vals = []; b = []; r = 0
    for ei in range(m):
        a = u[ei]; bb = v[ei]
        rows += [r, r, r, r]; cols += [a, bb, n + 2 * ei, n + 2 * ei + 1]
        vals += [1.0, 1.0, -1.0, -1.0]; b.append(1.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei, a]; vals += [1.0, -1.0]
        b.append(0.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei + 1, bb]; vals += [1.0, -1.0]
        b.append(0.0); r += 1
    for vv in range(n):
        idx = np.where((u == vv) | (v == vv))[0]
        rows += [r] * (1 + len(idx))
        cols += [vv] + [n + 2 * e + (1 if v[e] == vv else 0) for e in idx]
        vals += [-1.0] + [1.0] * len(idx)
        b.append(0.0); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nx)).tocsr()
    rr = linprog(c, A_ub=A, b_ub=np.array(b),
                 bounds=[(0, 1)] * n + [(0, None)] * (2 * m), method="highs")
    return -rr.fun, rr.x[:n]


def is_pf(n, u, v, mask):
    """Check G[mask] pseudoforest via psi <= 0 (independent of kmax_exact)."""
    verts = [i for i in range(n) if (mask >> i) & 1]
    mm = len(verts)
    if mm == 0:
        return True
    idx = {vv: j for j, vv in enumerate(verts)}
    g = np.zeros(1 << mm, dtype=np.int32)
    for a, b in zip(u.tolist(), v.tolist()):
        if (mask >> a) & 1 and (mask >> b) & 1:
            g[(1 << idx[a]) | (1 << idx[b])] += 1
    for i in range(mm):
        gv = g.reshape(1 << (mm - 1 - i), 2, 1 << i)
        gv[:, 1, :] += gv[:, 0, :]
    pc = np.bitwise_count(np.arange(1 << mm, dtype=np.uint32))
    g -= pc
    for i in range(mm):
        gv = g.reshape(1 << (mm - 1 - i), 2, 1 << i)
        np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
    return bool((g <= 0).all())


def maxP_lp(n, u, v):
    """max sum x over the Hall/deficiency polytope P (linearized with w_e)."""
    m = len(u)
    nv = n + m
    c = np.zeros(nv); c[:n] = -1.0
    rows = []; cols = []; vals = []; b = []; r = 0
    for e in range(m):
        rows += [r, r, r]; cols += [n + e, u[e], v[e]]
        vals += [-1.0, 1.0, 1.0]; b.append(1.0); r += 1
    for U in range(1, 1 << n):
        emask = [e for e in range(m)
                 if (U >> u[e]) & 1 and (U >> v[e]) & 1]
        if not emask:
            continue
        nz = set()
        for e in emask:
            nz.add(u[e]); nz.add(v[e])
        rows += [r] * len(emask) + [r] * len(nz)
        cols += [n + e for e in emask] + list(nz)
        vals += [1.0] * len(emask) + [-1.0] * len(nz)
        b.append(0.0); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    rr = linprog(c, A_ub=A, b_ub=np.array(b),
                 bounds=[(0, 1)] * n + [(0, None)] * m, method="highs")
    if not rr.success:
        return None
    return -rr.fun


def main():
    t0 = time.time()
    res = dict(round="R1289c", mode="entropy_lp_probe",
               partA=[], partB=[], partC=[])

    # ---- Part A: gap table ----
    for c, n in ((3.0, 10), (3.0, 12), (3.0, 14), (3.0, 16),
                 (4.0, 10), (4.0, 12), (4.0, 14), (4.0, 16)):
        for sd in range(10):
            u, v = sample_er(n, c, 991 * n + 7 * sd + int(10 * c))
            km, top = kmax_exact(n, u, v)
            lp, s = load_form_lp(n, u, v)
            row = dict(c=c, n=n, sd=sd, m=int(u.size), kmax=km, lp=float(lp),
                       gap=float(lp - km), ntop=int(top.sum()))
            res["partA"].append(row)
            print("A c=%.0f n=%2d sd=%d m=%2d kmax=%2d LP*=%8.4f gap=%7.4f"
                  % (c, n, sd, u.size, km, lp, lp - km), flush=True)

    # ---- Part B: floor lemma + SumFrac ----
    for c, n in ((3.0, 10), (3.0, 12), (3.0, 14), (4.0, 12), (4.0, 14)):
        for sd in range(10):
            u, v = sample_er(n, c, 991 * n + 7 * sd + int(10 * c))
            km, _ = kmax_exact(n, u, v)
            lp = load_form_lp(n, u, v)[0]
            lp2, x = ownership_x(n, u, v)
            xr = np.clip(np.round(x, 9), 0.0, 1.0)
            frac = xr - np.floor(xr)
            fl_mask = 0
            for i in range(n):
                if xr[i] >= 1 - 1e-9:
                    fl_mask |= 1 << i
            fl_pf = is_pf(n, u, v, fl_mask)
            row = dict(c=c, n=n, sd=sd, kmax=km, lp=float(lp), lp_own=float(lp2),
                       gap=float(lp - km), sumfrac=float(frac.sum()),
                       nfrac=int(((xr > 1e-9) & (xr < 1 - 1e-9)).sum()),
                       fl_size=int(bin(fl_mask).count("1")), fl_pf=bool(fl_pf))
            res["partB"].append(row)
            print("B c=%.0f n=%2d sd=%d kmax=%2d gap=%.4f SumFrac=%.4f "
                  "#frac=%d floor=%d pf=%s"
                  % (c, n, sd, km, lp - km, frac.sum(), row["nfrac"],
                     row["fl_size"], fl_pf), flush=True)

    # ---- Part C: P-polytope check ----
    for c, n, sd in ((3.0, 10, 6), (3.0, 10, 7), (3.0, 12, 4), (3.0, 12, 2),
                     (3.0, 14, 1), (4.0, 12, 0), (4.0, 14, 9)):
        u, v = sample_er(n, c, 991 * n + 7 * sd + int(10 * c))
        lp = load_form_lp(n, u, v)[0]
        lpP = maxP_lp(n, u, v)
        res["partC"].append(dict(c=c, n=n, sd=sd, lp=float(lp), lpP=float(lpP),
                                 diff=float(abs(lp - lpP))))
        print("C c=%.0f n=%2d sd=%d LP*=%10.6f maxP=%10.6f diff=%.1e"
              % (c, n, sd, lp, lpP, abs(lp - lpP)), flush=True)

    # ---- summaries ----
    A = res["partA"]; B = res["partB"]
    g = np.array([r["gap"] for r in A])
    res["summary"] = dict(
        nA=len(A), viol_lp_ge_kmax=int((g < -1e-7).sum()),
        gap_min=float(g.min()), gap_max=float(g.max()),
        nB=len(B),
        floor_pf_all=bool(all(r["fl_pf"] for r in B)),
        gap_le_sumfrac_all=bool(all(r["gap"] <= r["sumfrac"] + 1e-7 for r in B)),
        gap_eq_sumfrac=sum(1 for r in B
                           if abs(r["gap"] - r["sumfrac"]) < 1e-7),
        kmax_eq_floorset=sum(1 for r in B if r["kmax"] == r["fl_size"]),
        P_exact_all=bool(all(r["diff"] < 1e-9 for r in res["partC"])))
    out = ROOT / "decycling_results" / "finiten" / "r1289c_entropy_lp.json"
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("summary:", json.dumps(res["summary"]), flush=True)
    print("saved:", out, "elapsed %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
