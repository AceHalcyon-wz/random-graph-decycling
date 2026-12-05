# -*- coding: utf-8 -*-
"""R2368-A 门：P 扇族（N 条 s-t 长 2 路并联）上双分次口径税的谱定标。

要点：Theta_N = N 次 2-和，故 Phi_N = M^{N-1} Phi_1，M = M(Phi^{non}_{P3}) 为 6x6
多项式矩阵；率 = log rho(M)。顶点分次口径取 u=y=lam，边分次口径为 det(I+lam L)，
其每块增长率为 log(1+2 lam)。税 = log rho(M(lam,lam)) - log(1+2 lam)。
不经过任何 BP，故绕开 R2365-A 的 P 扇不动点障碍。
"""
import json
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "r2367"))
from port_algebra import phi, compose, T_from_phi, T_direct, states  # noqa: E402

OUT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "decycling_results", "finiten", "r2368_fan_spectral_tax.json")


def transfer_matrix():
    u, y = sp.symbols("u y")
    ph_non = phi(3, [(0, 2), (2, 1)], 0, 1, u, y, owner=False)
    S = states()
    M = sp.zeros(len(S), len(S))
    for j, sj in enumerate(S):
        e = {s: sp.Integer(0) for s in S}
        e[sj] = sp.Integer(1)
        out = compose(e, ph_non, y)
        for i, si in enumerate(S):
            M[i, j] = sp.expand(out[si])
    return M, S, u, y, ph_non


def fan_edges(N):
    """Theta_N: 顶点 0=s, 1=t, 内部点 2..N+1；第 i 条路 s - (i+2) - t。"""
    es = []
    for i in range(N):
        v = 2 + i
        es.append((0, v))
        es.append((v, 1))
    return N + 2, es



def closed_form_checks():
    """闭式 T_ThetaN = y(Nu+y)((N+2)u+y)(2u+y)^{N-1}；特征多项式 (2u+y-z)^6。"""
    M, S, u, y, _ = transfer_matrix()
    z = sp.Symbol("z")
    chi = sp.factor(M.charpoly(z).as_expr())
    ph1 = phi(3, [(0, 2), (2, 1)], 0, 1, u, y, owner=True)
    vec = sp.Matrix([ph1[s] for s in S])
    lam = sp.Matrix([y ** (1 if s[0] else 2) if all(s[1]) else 0 for s in S])
    rows = []
    for N in range(1, 9):
        Mn = M ** (N - 1) * vec if N > 1 else vec
        T = sp.expand((lam.T * Mn)[0])
        cf = sp.expand(y * (N * u + y) * ((N + 2) * u + y) * (2 * u + y) ** (N - 1))
        rows.append({"N": N, "closed_form": sp.expand(T - cf) == 0})
    # y=1 切片对撞 R2363-A(vii) 的 det 闭式
    n, es = fan_edges(4)
    L = sp.zeros(n, n)
    for a, b in es:
        L[a, b] -= u
        L[b, a] -= u
        L[a, a] += u
        L[b, b] += u
    det4 = sp.expand((sp.eye(n) + L).det())
    T4_y1 = sp.expand(T_direct(n, es, u, 1))
    return {"charpoly": str(chi), "charpoly_is_scalar_plus_nilpotent": chi == sp.expand((2 * u + y - z) ** 6),
            "closed_form": rows, "closed_all": all(r["closed_form"] for r in rows),
            "det_y1_match_N4": sp.expand(det4 - T4_y1) == 0,
            "det4": str(det4), "T4_y1": str(T4_y1)}


def main():
    u, y, lam = sp.symbols("u y lam")
    M, S, uu, yy, ph_non = transfer_matrix()
    ph1 = phi(3, [(0, 2), (2, 1)], 0, 1, u, y, owner=True)
    vec = sp.Matrix([ph1[s] for s in S])

    checks = []
    for N in (1, 2, 3, 4, 5):
        n, es = fan_edges(N)
        Mn = M ** (N - 1) * vec if N > 1 else vec
        pred = T_from_phi({S[i]: Mn[i] for i in range(len(S))}, y)
        direct = T_direct(n, es, u, y)
        checks.append({"N": N, "match": sp.expand(pred - direct) == 0,
                       "T": str(direct)})

    # 谱：数值取 rho(M(lam,lam)) 与每块 det 率 log(1+2lam)
    rows = []
    for lv in (0.5, 1, 2, 5, 10, 100, 10 ** 4, 10 ** 6):
        Mn = M.subs({u: lv, y: lv})
        ev = [complex(sp.N(e)) for e in Mn.eigenvals().keys() for _ in range(1)]
        rho = max(abs(z) for z in ev)
        import math
        rows.append({"lambda": lv, "rho": rho, "rate_T": math.log(rho),
                     "rate_det": math.log(1 + 2 * lv),
                     "tax_per_block": math.log(rho) - math.log(1 + 2 * lv),
                     "lam_times_tax": lv * (math.log(rho) - math.log(1 + 2 * lv))})
    # y=1 切片：rho 应等于 1+2u
    Mn1 = M.subs(y, 1)
    ev1 = [complex(sp.N(e)) for e in Mn1.subs(u, 3).eigenvals().keys()]
    rho1 = max(abs(z) for z in ev1)

    cf = closed_form_checks()
    res = {"closed": cf, "meta": {"script": "research/r2368/fan_spectral_tax.py", "sympy": sp.__version__},
           "M_entries_nonzero": int(sum(1 for e in M if e != 0)),
           "checks": checks, "spectrum": rows,
           "y1_rho_at_u3": rho1, "y1_expect": 7.0,
           "y1_match": abs(rho1 - 7.0) < 1e-9}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    for c in checks:
        print("Theta_%-2d match=%s" % (c["N"], c["match"]))
    for r in rows:
        print("lam=%-8g rho=%.10g rate_T=%.8f rate_det=%.8f tax=%+.8f lam*tax=%+.6f"
              % (r["lambda"], r["rho"], r["rate_T"], r["rate_det"], r["tax_per_block"], r["lam_times_tax"]))
    print("y=1 rho(u=3)=", rho1, "expect 7", res["y1_match"])
    print("->", OUT)


if __name__ == "__main__":
    main()
