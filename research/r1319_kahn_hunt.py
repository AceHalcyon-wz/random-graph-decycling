# -*- coding: utf-8 -*-
"""
R1315 — Kahn 猜想的**值级对抗反例猎杀**（D-132 纪律）。

规范形（R1191）：H = G − e − f，e=(u,v)，f=(a,b)，
    Δ_{ef}(w) = Z_{¬X}·Z_{¬Y} − Z_H·Z_{BAD}，
    ¬X=[u≁v]，¬Y=[a≁b]，BAD = ¬X∧¬Y∧¬cross。
关键效率：H 的森林列表**只枚举一次**，之后对任意权重向量用
    Z_C(w) = Σ_{F∈C} exp(⟨1_F, log w⟩)
以 numpy 向量化求值（A 为 #forests × m 的 0/1 矩阵）。

浮点仅用于**筛选**候选；任何 r<0 的候选一律用 Fraction / mpmath 精确复核（D-121）。
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.r1314_cone_hub import DSU, _out   # noqa: E402


def forest_matrix(nV, edges, T):
    """枚举 H 的森林，返回 (A: #forests×m 的 0/1, nX, nY, bad 布尔向量)。"""
    dsu = DSU(nV)
    m = len(edges)
    tu, tv, ta, tb = T
    rows = []
    fx, fy, fb = [], [], []

    def add(mask):
        rows.append(mask)
        ru, rv, ra, rb = (dsu.find(tu), dsu.find(tv), dsu.find(ta),
                          dsu.find(tb))
        nX = (ru != rv)
        nY = (ra != rb)
        cross = nX and nY and ((ru == ra and rv == rb) or
                               (ru == rb and rv == ra))
        fx.append(nX)
        fy.append(nY)
        fb.append(nX and nY and (not cross))

    def rec(i, mask):
        if i == m:
            add(mask)
            return
        rec(i + 1, mask)
        u, v = edges[i]
        if dsu.find(u) != dsu.find(v):
            s = dsu.snap()
            dsu.union(u, v)
            rec(i + 1, mask | (1 << i))
            dsu.rest(s)

    rec(0, 0)
    A = np.zeros((len(rows), m), dtype=np.float64)
    for r, mask in enumerate(rows):
        for i in range(m):
            if mask >> i & 1:
                A[r, i] = 1.0
    return A, np.array(fx), np.array(fy), np.array(fb)


class PairEval:
    def __init__(self, nV, edges, T):
        self.A, self.mx, self.my, self.mb = forest_matrix(nV, edges, T)
        self.m = len(edges)
        self.nf = self.A.shape[0]

    def delta_float(self, lw):
        v = np.exp(self.A @ lw)
        s_all = v.sum()
        s_x = v[self.mx].sum()
        s_y = v[self.my].sum()
        s_b = v[self.mb].sum()
        return s_x * s_y - s_all * s_b

    def ratio_float(self, lw):
        v = np.exp(self.A @ lw)
        s_all = v.sum()
        s_x = v[self.mx].sum()
        s_y = v[self.my].sum()
        s_b = v[self.mb].sum()
        if s_x <= 0 or s_y <= 0:
            return 10.0
        return 1.0 - (s_all * s_b) / (s_x * s_y)

    def delta_exact(self, w):
        """精确（Fraction）求值。"""
        one = Fraction(1)
        zero = Fraction(0)
        lw = None
        s_all = zero
        s_x = zero
        s_y = zero
        s_b = zero
        for r in range(self.nf):
            p = one
            for i in range(self.m):
                if self.A[r, i]:
                    p = p * w[i]
            s_all += p
            if self.mx[r]:
                s_x += p
            if self.my[r]:
                s_y += p
            if self.mb[r]:
                s_b += p
        return s_x * s_y - s_all * s_b


def minimize_ratio(ev, rng, nstart=6, steps=80, bound=14.0):
    try:
        from scipy.optimize import minimize
    except Exception:
        return None
    m = ev.m
    best = (10.0, None)
    starts = [[0.0] * m,
              [bound] * m,
              [-bound] * m,
              [rng.choice([-12.0, -8.0, -4.0, 0.0, 4.0, 8.0, 12.0])
               for _ in range(m)]]
    for _ in range(max(0, nstart - len(starts))):
        starts.append([rng.uniform(-bound, bound) for _ in range(m)])

    def obj(z):
        lw = np.clip(np.asarray(z, dtype=np.float64), -30.0, 30.0)
        return ev.ratio_float(lw)

    for lw0 in starts:
        try:
            r = minimize(obj, lw0, method='Nelder-Mead',
                         options={'maxiter': steps, 'maxfev': 4 * steps,
                                  'xatol': 1e-4, 'fatol': 1e-12})
        except Exception:
            continue
        if r.fun < best[0]:
            best = (float(r.fun), [float(x) for x in r.x])
    return best


def mode_hunt(seed=0, nstart=6, steps=80, maxpairs=8, nrand=8):
    rng = random.Random(seed)
    graphs = [
        ('K4', 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        ('K5', 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        ('K33', 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        ('K44', 8, [(i, 4 + j) for i in range(4) for j in range(4)]),
        ('Q3', 8, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7),
                   (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]),
        ('Petersen', 10,
         [(i, (i + 1) % 5) for i in range(5)] +
         [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
         [(i, 5 + i) for i in range(5)]),
        ('K43', 7, [(i, 4 + j) for i in range(4) for j in range(3)]),
        ('C8+chord', 8, [(i, (i + 1) % 8) for i in range(8)] + [(0, 4)]),
    ]
    for gi in range(nrand):
        nV = rng.randint(7, 9)
        pool = [(i, j) for i in range(nV) for j in range(i + 1, nV)]
        m = rng.randint(nV, min(nV + 4, len(pool)))
        graphs.append((f'rnd{gi}', nV, rng.sample(pool, m)))

    rows = []
    t0 = time.time()
    for name, nV, edges in graphs:
        edges = [tuple(e) for e in edges]
        m = len(edges)
        pairs = list(itertools.combinations(range(m), 2))
        if len(pairs) > maxpairs:
            pairs = rng.sample(pairs, maxpairs)
        worst = (1.0, None, None)
        for (i, j) in pairs:
            e_, f_ = edges[i], edges[j]
            Hedges = [edges[k] for k in range(m) if k != i and k != j]
            T = [e_[0], e_[1], f_[0], f_[1]]
            if len(set(T)) < 4:
                continue
            if len(Hedges) > 20:
                continue
            ev = PairEval(nV, Hedges, T)
            res = minimize_ratio(ev, rng, nstart, steps)
            if res is None:
                continue
            r, lw = res
            if r < worst[0]:
                worst = (r, (i, j), lw, Hedges, T)
        rec = {'graph': name, 'nV': nV, 'm': m, 'min_r': worst[0],
               'pair': worst[1]}
        if worst[2] is not None and worst[0] < 0.05:
            Hedges, T = worst[3], worst[4]
            ev = PairEval(nV, Hedges, T)
            w = [Fraction(int(math.exp(min(20.0, max(-20.0, x))) * 10**6),
                          10**6) for x in worst[2]]
            d = ev.delta_exact(w)
            rec['exact_Delta'] = str(d)
            rec['exact_negative'] = (d < 0)
            rec['w'] = [str(x) for x in w]
            rec['Hedges'] = [list(e) for e in Hedges]
            rec['T'] = T
        rows.append(rec)
        print(f'{name}: n={nV} m={m} min_r={worst[0]:.6g} pair={worst[1]} '
              f'[{time.time()-t0:.0f}s]', flush=True)

    rows.sort(key=lambda r: r['min_r'])
    rep = {'seed': seed, 'ngraphs': len(rows), 'rows': rows}
    _out(f'r1315_hunt_s{seed}.json', rep)
    print('WORST:', json.dumps(rows[:3], ensure_ascii=False, default=str)
          [:1500])
    return rep


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'hunt'
    if mode == 'hunt':
        mode_hunt(seed=int(sys.argv[2]) if len(sys.argv) > 2 else 0,
                  nstart=int(sys.argv[3]) if len(sys.argv) > 3 else 6,
                  steps=int(sys.argv[4]) if len(sys.argv) > 4 else 80)
    else:
        print('unknown', mode)


if __name__ == '__main__':
    main()
