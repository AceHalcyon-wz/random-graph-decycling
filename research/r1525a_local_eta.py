# -*- coding: utf-8 -*-
"""R1525-A: eta 能否写成「层度数」的局部线性函数？
对单边翻转图每个顶点 v 计算：
  up = #邻居 c_A 更大者, dn = #邻居 c_A 更小者, pp = [型 == (P,P)], iso = [孤立]
尝试精确解  eta(v) = a*up + b*dn + c*pp + d*iso + e*deg  （有理数系数）。
若在多个实例上同一组 (a,b,c,d,e) 可行 => 局部分离恒等式 => S = -#PP 可证。
"""
import importlib.util, os, random, json, collections
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1525a', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TYPES = ('S', 'T1', 'T2', 'P', 'I')


def build(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    if not masks:
        return None
    m = len(E)
    info = {}
    for x in masks:
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        info[x] = (tA, cA, tB, cB, med.eta(tA, tB))
    maskset = set(masks)
    nb = {x: [x ^ (1 << i) for i in range(m) if (x ^ (1 << i)) in maskset] for x in masks}
    rows = []
    for x in masks:
        tA, cA, tB, cB, et = info[x]
        up = sum(1 for w in nb[x] if info[w][1] > cA)
        dn = sum(1 for w in nb[x] if info[w][1] < cA)
        rows.append((up, dn, 1 if (tA, tB) == ('P', 'P') else 0,
                     1 if len(nb[x]) == 0 else 0, up + dn, et))
    return rows


def solve_exact(rows, ncols):
    """最小二乘/可行性：解 rows * coef = eta（超定，精确高斯消元求最小二乘无意义；
    这里直接对每组候选系数组合测试）。返回 None（不对每实例求解）。"""
    return None


def check_fixed(rows, coef):
    a, b, c, d, e = coef
    bad = []
    for (up, dn, pp, iso, deg, et) in rows:
        val = a * up + b * dn + c * pp + d * iso + e * deg
        if val != et:
            bad.append((up, dn, pp, iso, deg, et, val))
    return bad


def rand_multigraph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    E = allp[:m]
    while len(E) < m:
        u, v = rng.sample(range(n), 2)
        if u > v:
            u, v = v, u
        E.append((u, v))
    return E


def main():
    rng = random.Random(90210)
    insts = []
    for n in (7, 8):
        for m in (2 * n - 4, 2 * n - 5):
            for t in range(2):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                rows = build(n, E, g, a, b)
                if rows:
                    insts.append((n, m, rows))
    print('instances', len(insts), 'vertices', sum(len(r) for _, _, r in insts))
    # 候选系数：a,b in {-1,-1/2,0,1/2,1}; c,d,e in ...
    cands = []
    for a in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)):
        for b in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)):
            for c in (Fraction(-1), Fraction(0), Fraction(1)):
                for d in (Fraction(-1), Fraction(0), Fraction(1)):
                    for e in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)):
                        cands.append((a, b, c, d, e))
    best = None
    for coef in cands:
        totbad = 0
        for (n, m, rows) in insts:
            totbad += len(check_fixed(rows, coef))
        if best is None or totbad < best[1]:
            best = (coef, totbad)
        if totbad == 0:
            print('EXACT COEFF', coef)
            break
    print('best', best)
    json.dump({'instances': len(insts),
               'best_coef': [str(x) for x in best[0]], 'best_bad': best[1]},
              open(os.path.join(HERE, 'r1525a_local_eta.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1525a_local_eta.json')


if __name__ == '__main__':
    main()