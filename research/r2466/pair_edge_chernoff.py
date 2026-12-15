#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""First-moment rate for two maximum pseudoforest sets with symmetric difference d.

Necessary conditions only: e(C)+e(C,S)+e(S)<=K and e(C)+e(C,T)+e(T)<=K.
The three edge families are disjoint and independent in G(n,c/n).
"""
import math
import json
from scipy.optimize import minimize_scalar


def entropy(parts):
    return -sum(x * math.log(x) for x in parts if x > 0)


def rate(delta, kappa=0.865201, c=3.0):
    eps0 = 1 - kappa
    if not (0 <= delta <= eps0 + 1e-12):
        return None
    gamma = kappa - delta
    rho = eps0 - delta
    H = entropy((gamma, delta, delta, rho))
    qx = gamma * gamma / 2
    qy = gamma * delta + delta * delta / 2

    def phi(theta):
        return (H + 2 * theta * kappa
                + c * qx * (math.exp(-2 * theta) - 1)
                + 2 * c * qy * (math.exp(-theta) - 1))

    res = minimize_scalar(phi, bounds=(0, 20), method="bounded",
                          options={"xatol": 1e-12})
    return res.fun, res.x, H, qx, qy, phi(0.0)


def main():
    rows = []
    for i in range(1, 135):
        delta = (1 - 0.865201) * i / 134
        val = rate(delta)
        rows.append((delta,) + val)
    print("delta rate theta H qx qy")
    for z in rows[::10]:
        print(" ".join(f"{x:.6f}" for x in z[:6]))
    neg = [z for z in rows if z[1] < 0]
    print("negative count", len(neg), "/", len(rows))
    if neg:
        print("first negative", neg[0][:3])
        print("last negative", neg[-1][:3])
    # Locate zero crossing on delta grid.
    cross = None
    prev = rows[0]
    for z in rows[1:]:
        if prev[1] >= 0 and z[1] < 0:
            lo, hi = prev[0], z[0]
            for _ in range(50):
                mid = (lo + hi) / 2
                if rate(mid)[0] >= 0:
                    lo = mid
                else:
                    hi = mid
            cross = (lo + hi) / 2
            break
        prev = z
    print("first zero crossing", cross)
    out = {"kappa": 0.865201, "c": 3.0, "rows": rows,
           "first_negative": neg[0] if neg else None,
           "zero_crossing": cross}
    with open("decycling_results/finiten/r2466_pair_edge_chernoff.json", "w",
              encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False)


if __name__ == "__main__":
    main()
