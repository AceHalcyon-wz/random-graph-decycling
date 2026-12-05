# -*- coding: utf-8 -*-
"""R2312: the Phi matrix of R2311-A(i), its inertia, the Farkas weight as a
negative-cone witness, and the idempotent projection P (e -> c) which
compresses ALL coefficientwise negativity of T_c to a one-dimensional obstacle.

  Phi[alpha,beta] = 1_A(x)1_B(y)+1_A(y)1_B(x) - [x=n] - [y=n]
  2 T_c(z) = z^T Phi z
  P: (n,a,b,c,e) -> (n,a,b,c+e,0),  P^2 = P
  T_c(z) = T_c(Pz) - e (2n + a + b + 2c + e)
  => on im(P) = {z_e = 0}, T_c is coefficientwise nonnegative.
Output: research/cert/r2312_projection.json
"""
import json
import os
import sys
from itertools import combinations

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from r2311_syzygy import CL, phi_table, graph_set, class_gfs  # noqa: E402

n, a, b, c, e = sp.symbols("n a b c e")
Z = sp.Matrix([n, a, b, c, e])


def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return tuple(r)


def padd(*ps):
    m = max(len(p) for p in ps)
    return tuple(sum((p[i] if i < len(p) else 0) for p in ps) for i in range(m))


def graph_poly_tc(z):
    parts = (pmul(z["a"], z["b"]), pmul(z["a"], z["c"]),
             pmul(z["b"], z["c"]), pmul(z["c"], z["c"]),
             pmul(z["c"], z["n"]), tuple(-x for x in pmul(z["n"], z["e"])))
    m = max(len(p) for p in parts)
    return tuple(sum(x) for x in zip(*[p + (0,) * (m - len(p)) for p in parts]))


def main():
    tab = phi_table()
    Phi = sp.Matrix(5, 5, lambda i, j: tab[(CL[i], CL[j])])
    assert Phi == Phi.T
    Tc = sp.expand((Z.T * Phi * Z)[0] / 2)
    closed = sp.expand(a * b + a * c + b * c + c ** 2 + c * n - n * e)
    residual_closed = sp.expand(Tc - closed)

    P = sp.Matrix([[1, 0, 0, 0, 0],
                   [0, 1, 0, 0, 0],
                   [0, 0, 1, 0, 0],
                   [0, 0, 0, 1, 1],
                   [0, 0, 0, 0, 0]])
    idempotent = (P * P - P) == sp.zeros(5, 5)
    PZ = P * Z
    TcP = sp.expand((PZ.T * Phi * PZ)[0] / 2)
    diff = sp.expand(Tc - TcP)
    obstacle = sp.expand(-e * (2 * n + a + b + 2 * c + e))
    residual_obstacle = sp.expand(diff - obstacle)
    min_coeff_TcP = min(int(x) for x in sp.Poly(TcP, n, a, b, c, e).coeffs())

    M = np.array(Phi.tolist(), dtype=float)
    ev = np.linalg.eigvalsh(M)
    npos = int((ev > 1e-9).sum())
    nneg = int((ev < -1e-9).sum())
    nzero = 5 - npos - nneg
    w = sp.Matrix([2, -2, -2, -2, 2])
    wPhiw = int((w.T * Phi * w)[0])

    rows = []
    for name, (E, nv) in graph_set().items():
        for trip in list(combinations(range(nv), 3))[:3]:
            F = class_gfs(E, nv, trip)
            zg = {x: {} for x in CL}
            for cl, k, sel, vec in F:
                zg[cl][k] = zg[cl].get(k, 0) + 1
            z = {x: tuple(zg[x].get(i, 0) for i in range(
                 (max(zg[x]) + 1) if zg[x] else 1)) for x in CL}
            tc = graph_poly_tc(z)
            zP = dict(z)
            zP["c"] = padd(z["c"], z["e"])
            zP["e"] = (0,)
            tcp = graph_poly_tc(zP)
            inner = padd(pmul((2,), z["n"]), z["a"], z["b"],
                         pmul((2,), z["c"]), z["e"])
            obs = tuple(-x for x in pmul(z["e"], inner))
            L = max(len(tc), len(tcp), len(obs))
            p3 = lambda p: p + (0,) * (L - len(p))
            ok = all(p3(tcp)[i] + p3(obs)[i] == p3(tc)[i] for i in range(L))
            rows.append({"graph": name, "terminals": list(trip),
                         "identity_holds": ok,
                         "Tc_min_coeff": min(tc),
                         "TcP_min_coeff": min(tcp)})

    summary = {
        "Phi_symmetric": True,
        "residual_Tc_closed_form": str(residual_closed),
        "P_idempotent": bool(idempotent),
        "residual_obstacle_identity": str(residual_obstacle),
        "Tc_on_imP_min_coeff": min_coeff_TcP,
        "Tc_on_imP_coefficientwise_nonnegative": min_coeff_TcP >= 0,
        "Phi_charpoly": str(sp.factor(Phi.charpoly().as_expr())),
        "Phi_eigenvalues": [round(float(v), 8) for v in ev],
        "Phi_inertia": {"positive": npos, "negative": nneg, "zero": nzero},
        "Farkas_weight_w": [2, -2, -2, -2, 2],
        "w_Phi_w": wPhiw,
        "w_in_negative_cone": wPhiw < 0,
        "Phi_table": {f"{x},{y}": v for (x, y), v in tab.items()},
        "graph_gate_cases": len(rows),
        "graph_gate_all_identity": all(r["identity_holds"] for r in rows),
        "graph_gate_TcP_min_coeffs": sorted({r["TcP_min_coeff"] for r in rows}),
        "graph_gate_failures": [r for r in rows if not r["identity_holds"]][:3],
    }
    p = os.path.join(HERE, "r2312_projection.json")
    json.dump({"summary": summary, "detail": rows},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "Phi_table"},
                     indent=1)[:2600], flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
