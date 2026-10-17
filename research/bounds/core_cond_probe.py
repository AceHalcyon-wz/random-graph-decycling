# -*- coding: utf-8 -*-
"""R58 决定性实验 (精确定根): 核条件化一阶矩 beta_d(core) 的 FOC 二分."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np
from decycling.graphthy import mathcore as mc
from decycling.combinatorics import degcond

C = 3.0; Q = 30
ac = mc.analytic_core(C)
lam, n2, m2 = ac['lam'], ac['n2'], ac['m2']
dbar = 2.0 * m2 / n2
q = np.arange(Q + 1, dtype=float)
p = np.exp(-lam + q * np.log(lam) - np.array([math.lgamma(i + 1) for i in range(Q + 1)]))
P = np.zeros(Q + 1); P[2:] = p[2:]; P /= P.sum()

theta_rs = 0.13479925127958434
alpha_d = 0.8758404238665543
beta_true = (1 - theta_rs - (1 - n2)) / n2
beta_be = (alpha_d - (1 - n2)) / n2

def foc(b, warm=None):
    v, g, d, bp, info = degcond.g_d_foc(b, dbar, Q=Q, pi=P, n_rand=8,
                                        warm=True, warm_state=warm, return_details=True)
    return float(v), (info['state'] if info is not None else None)

state = None
lo, hi = 0.82, 0.84
vl, state = foc(lo)
vh, state = foc(hi)
print(f"FOC(0.82)={vl:+.6f}  FOC(0.84)={vh:+.6f}", flush=True)
assert vl > 0 > vh, f"括号失败 {vl} {vh}"

for it in range(14):
    mid = 0.5 * (lo + hi)
    vm, state = foc(mid, state)
    if vm > 0:
        lo = mid
    else:
        hi = mid
    print(f"iter{it}: [{lo:.5f},{hi:.5f}]", flush=True)

bdc = 0.5 * (lo + hi)
a2 = n2 * bdc + (1 - n2)
ell = 1 - a2
out = {
    "C": C, "lam": lam, "n2": n2, "dbar_core": dbar,
    "beta_true": beta_true, "beta_be": beta_be,
    "beta_d_core": bdc, "alpha_d_2core": a2, "ell_2core": ell,
    "alpha_d_theoremG": alpha_d, "ell_theoremG": 1 - alpha_d, "theta_rs": theta_rs,
    "improve": bool(bdc < beta_be),
    "gain": ell - (1 - alpha_d),
}
print(f"\nbeta_d(core)={bdc:.6f}  break_even={beta_be:.6f}  true={beta_true:.6f}")
print(f"alpha_d(2核)={a2:.6f}  ell(2核)={ell:.6f}")
print(f"vs 定理G ell={1-alpha_d:.6f}  增益={out['gain']:+.6f}  距 theta_RS={theta_rs-ell:+.6f}")
print(f"改进判定: {'YES' if out['improve'] else 'NO'}")

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                    "decycling_results", "firstmoment", "core_cond_probe.json")
with open(path, "w") as f:
    json.dump(out, f, indent=1)
print("落盘", path, flush=True)
