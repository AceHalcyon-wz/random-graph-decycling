# -*- coding: utf-8 -*-
"""
解析常数表 (全部常数按全图 n 计, 无采样).

三张表对应第二轮会话的三份对照:
  upper_bound_table   定理 A/B/C/D/D* 的上界阶梯 (c 从 1.25 到 12)
  nopeel_table        有中间剥叶 (定理 D*) vs 无剥叶变体的代价对照
  small_c_table       小 c 区间 (1.02 起) 加入核构造界 u_new 的对照
"""
import numpy as np

from ..graphthy import mathcore as mc

UPPER_BOUND_CS = [1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0,
                  10.0, 12.0]
NOPEEL_CS = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0]
SMALL_C_CS = [1.02, 1.05, 1.08, 1.1, 1.15, 1.2, 1.3, 1.5, 2.0, 3.0]


def _fmt(floats, spec="8.4f"):
    return " ".join(f"{x:{spec}}" for x in floats)


def upper_bound_table(cs=None, verbose=True):
    """定理 A/B/C/D/D* 的上界阶梯. 返回行字典列表."""
    cs = UPPER_BOUND_CS if cs is None else cs
    if verbose:
        print(f"{'c':>5} {'Psi':>8} {'1-a*':>8} {'r(c)':>8} {'u_G':>8} "
              f"{'u_core':>8} {'u_multi':>8} {'best u':>8}")
    rows = []
    for c in cs:
        ps = mc.psi_const(c)
        al = mc.alpha_star(c)
        rc = mc.r_const(c)
        uG, JG, thG = mc.u_oneshot_G(c)
        uC, JC, thC = mc.u_oneshot_core(c)
        uM, JM, thM = mc.multi_round(c)
        uM = uM if uM is not None else float("nan")
        best = min(1.0, rc, uG, uC, uM)
        rows.append(dict(c=c, rho=mc.rho_of_c(c), Psi=ps,
                         one_minus_alpha=1 - al, r=rc,
                         u_G=uG, J_G=JG, theta_G=thG,
                         u_core=uC, J_core=JC, theta_core=thC,
                         u_multi=uM, J_multi=JM, theta_multi=thM,
                         best_upper=best))
        if verbose:
            print(f"{c:5.2f} {_fmt([ps, 1 - al, rc, uG, uC, uM, best])}")
    return rows


def nopeel_table(cs=None, verbose=True):
    """有中间剥叶 (定理 D*, 需核递归 (F2')) vs 无剥叶变体 (仅需定理 D)."""
    cs = NOPEEL_CS if cs is None else cs
    if verbose:
        print(f"{'c':>5} {'Psi':>8} {'1-a*':>8} {'ell':>8} {'u_1':>8} "
              f"{'u*(peel)':>9} {'u2(nopeel)':>11} {'nopeel/peel':>12}")
    rows = []
    for c in cs:
        ps = mc.psi_const(c)
        al = mc.alpha_star(c)
        rc = mc.r_const(c)
        u1 = mc.u_oneshot_G(c)[0]
        up = mc.multi_round(c)[0]
        u2 = mc.multi_nopeel_frac(c)
        ell = max(ps, 1 - al)
        rows.append(dict(c=c, Psi=ps, one_minus_alpha=1 - al, r=rc,
                         ell=ell, u_oneshot=u1, u_star=up, u_nopeel=u2,
                         ratio=u2 / up if up else float("nan")))
        if verbose:
            print(f"{c:5.2f} {_fmt([ps, 1 - al, ell, u1], '8.4f')} "
                  f"{up:9.4f} {u2:11.4f} {u2 / up:12.3f}")
    return rows


def fluid_table(cs=None, verbose=True, rels=(2e-4, 1e-4)):
    """定理 D** (连续流体删除) 对定理 D* (bang-bang 整类扫描) 的改进.

    u_inf 是 "每步删当前最高核度顶点 + 每步免费剥叶" 在 eps -> 0 下的极限代价,
    由 ODE 积分 + 一阶 Richardson 外推得到. 它严格优于定理 D* 的 u_multi
    (整类自顶向下删): 后者一次性删掉 {d >= J} 整类, 而连续策略的删除集是
    自适应定义的 D = {d_0 >= J_0} u {d_1 >= J_1} u ...
    """
    cs = UPPER_BOUND_CS if cs is None else cs
    if verbose:
        print(f"{'c':>5} {'ell(下界)':>10} {'u*(D*)':>9} {'u_inf(D**)':>11} "
              f"{'u_inf/u*':>9} {'u/ell 新':>9} {'u/ell 旧':>9}")
    rows = []
    for c in cs:
        b = mc.bounds(c)
        ui = mc.u_fluid_extrap(c, rels=rels)
        rows.append(dict(c=c, ell=b["lower"], u_star=b["u_star"], u_inf=ui,
                         ratio=ui / b["u_star"], width_new=ui / b["lower"],
                         width_old=b["width"]))
        if verbose:
            print(f"{c:5.2f} {b['lower']:10.6f} {b['u_star']:9.6f} {ui:11.6f} "
                  f"{ui / b['u_star']:9.4f} {ui / b['lower']:9.3f} "
                  f"{b['width']:9.3f}", flush=True)
    return rows


def small_c_table(cs=None, verbose=True, detail_at=(1.05, 1.1)):
    """小 c 区间: 加入核构造界 u_new (删核度 >= 4 + 极大诱导树引理)."""
    cs = SMALL_C_CS if cs is None else cs
    if verbose:
        print(f"{'c':>6} {'Psi':>10} {'1-a*':>10} {'r':>10} {'u1':>10} "
              f"{'u*':>10} {'u_new':>10} {'u*/u_new':>9}")
    rows = []
    for c in cs:
        ps = mc.psi_const(c)
        al = 1 - mc.alpha_star(c)
        rc = mc.r_const(c)
        u1 = mc.u_oneshot_G(c)[0]
        us = mc.multi_round(c)[0]
        un, det = mc.new_bound(c)
        rows.append(dict(c=c, Psi=ps, one_minus_alpha=al, r=rc, u_oneshot=u1,
                         u_star=us, u_new=un, ratio=us / un if un else float("nan"),
                         detail={k: float(v) for k, v in det.items()}))
        if verbose:
            print(f"{c:6.2f} {_fmt([ps, al, rc, u1, us, un], '10.3e')} "
                  f"{us / un:9.3f}")
            if c in detail_at:
                print("      details:", {k: round(v, 8) for k, v in det.items()})
    return rows
