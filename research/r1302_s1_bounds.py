# -*- coding: utf-8 -*-
"""R1302: S1-side probe -- M-matrix / inverse-positivity / resolvent bounds.

Object (R798/R809 renewal form): P = block matrix with
    b0 = P[0,0],  p = P[0,1:],  beta = P[1:,0],  Q = P[1:,1:],
    F_minus(c) = 1/c + b0 - <p, (Q + I/c)^{-1} beta>.
S1 (rho_2(P_c) < 1/c)  <=>  F_minus(c) > 0  for c <= 5.4.

This probe asks whether the classical Z-/M-matrix toolkit can certify S1:
  (a) is Q (numerically) a Z-matrix?  (off-diag <= 0, diag >= 0)
  (b) is A := Q + I/c inverse-positive (M-matrix)?  (positive stable)
  (c) candidate BOUNDS on R = <p, A^{-1} beta> with margin vs (1/c + b0):
      B1: ||p||_2 ||beta||_2 / sigma_min(A)
      B2: ||p||_1 * ||A^{-1} beta||_inf      (row-sum bound after solve)
      B3: Neumann series bound via Jacobi rho(D^{-1} N) if < 1:
          <p, A^{-1} beta> <= (p . (1/(1-rho))) ... (Gershgorin-type)
      B4: exact solve = reference value R (needs R < 1/c + b0 already).
Report which (if any) closes the margin.

Landed: finiten/r1302_s1_bounds.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def one_point(c, M, nsamp, reps, seed=0):
    X = 0.5
    a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, 2000, 0.3, 0.2,
                                         np.ones(M), seed=seed)
    A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=seed + 99,
                                      reps=reps)
    P = (A + L0[:, None]) / c
    b0 = float(P[0, 0])
    p = P[0, 1:].copy()
    beta = P[1:, 0].copy()
    Q = P[1:, 1:].copy()
    n = Q.shape[0]
    I = np.eye(n)
    Ac = Q + I / c
    # structure checks
    offdiag = Q - np.diag(np.diag(Q))
    min_off = float(offdiag.min())
    max_off = float(offdiag.max())
    n_pos_off = int((offdiag > 1e-12).sum())
    n_pos_off_T = int((offdiag.T > 1e-12).sum())
    pos_idx = np.argwhere(offdiag > 1e-12)
    top_pos = sorted([(float(offdiag[i, j]), int(i), int(j))
                      for i, j in pos_idx[:2000]], reverse=True)[:5]
    diagQ = np.diag(Q)
    # eigenvalues of Ac
    eigs = np.linalg.eigvals(Ac)
    min_re = float(eigs.real.min())
    # Jacobi splitting rho(D^{-1} N), D = diag(Ac), N = -offdiag(Q) >= 0
    D = np.diag(np.diag(Ac)).copy()
    N = -offdiag
    try:
        J = np.linalg.solve(D, N)
        rho_J = float(np.max(np.abs(np.linalg.eigvals(J))))
    except np.linalg.LinAlgError:
        rho_J = None
    # inverse positivity of Ac
    try:
        Ainv = np.linalg.inv(Ac)
        min_Ainv = float(Ainv.min())
    except np.linalg.LinAlgError:
        Ainv = None
        min_Ainv = None
    R = float(p @ np.linalg.solve(Ac, beta))
    Fm = 1.0 / c + b0 - R
    need = 1.0 / c + b0
    # bounds
    B1 = float(np.linalg.norm(p) * np.linalg.norm(beta) /
               (np.linalg.svd(Ac, compute_uv=False).min()))
    y = np.linalg.solve(Ac, beta)
    B2 = float(np.linalg.norm(p, 1) * np.max(np.abs(y)))
    B3 = None
    if rho_J is not None and rho_J < 1:
        # crude: ||(I-J)^{-1}||_inf <= 1/(1-rho_J); A^{-1} = (I-J)^{-1} D^{-1}
        dmin = float(np.diag(D).min())
        B3 = float(np.linalg.norm(p, 1) * (1.0 / (1.0 - rho_J)) *
                   np.max(np.abs(beta)) / dmin)
    # diagonally-dominant row-sum bound if applicable
    rowsum = np.abs(Ac).sum(axis=1) - 2 * np.abs(np.diag(Ac))
    dd = float((np.diag(Ac) - rowsum).min())  # min over rows of (diag - offabs)
    return {
        "c": c, "b0": round(b0, 6), "R": round(R, 6), "F_minus": round(Fm, 6),
        "min_offdiag_Q": min_off, "max_offdiag_Q": max_off,
        "n_pos_offdiag_Q": n_pos_off, "n_pos_offdiag_QT": n_pos_off_T,
        "top_pos_offdiag_Q": top_pos,
        "min_diag_Q": float(diagQ.min()), "min_diag_Ac": float(np.diag(Ac).min()),
        "min_Re_eig_Ac": min_re, "rho_jacobi": None if rho_J is None else round(rho_J, 6),
        "min_entry_Ainv": min_Ainv,
        "B1_general": round(B1, 6), "B2_inf": round(B2, 6),
        "B3_neumann": None if B3 is None else round(B3, 6),
        "rowsum_margin": dd,
        "closes_B1": bool(B1 < need), "closes_B2": bool(B2 < need),
        "closes_B3": (None if B3 is None else bool(B3 < need)),
    }


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                             else ["4.0", "5.0", "5.4"])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 40000
    reps = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    rows = []
    for c in cs:
        r = one_point(c, M, nsamp, reps)
        rows.append(r)
        print(("c=%.2f b0=%.5f R=%.5f F-=%.5f | Q: min_off=%.2e max_off=%.2e "
               "min_diag=%.2e | Ac: minRe=%.4f rhoJ=%s invpos_min=%s | "
               "B1=%.5f B2=%.5f B3=%s | closes B1/B2/B3 = %s/%s/%s"
               % (c, r["b0"], r["R"], r["F_minus"], r["min_offdiag_Q"],
                  r["max_offdiag_Q"], r["min_diag_Q"], r["min_Re_eig_Ac"],
                  r["rho_jacobi"], r["min_entry_Ainv"], r["B1_general"],
                  r["B2_inf"], r["B3_neumann"], r["closes_B1"], r["closes_B2"],
                  r["closes_B3"])), flush=True)
    out = Path(ROOT, "decycling_results", "finiten", "r1302_s1_bounds.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump({"rows": rows}, fh, ensure_ascii=False, indent=1)
    print("saved:", out, flush=True)


if __name__ == "__main__":
    main()
