# -*- coding: utf-8 -*-
"""R1525-B(2): class-constant divergence feasibility via exact Fractions.

对实例建翻转图，标签按特征类，检查线性系统
   sum_{e: v 低层端} (-f_e) + sum_{e: v 高层端} (+f_e) = eta(v) + [PP]
(f_e 只依赖类) 是否可行（Fraction 高斯消元），可行则求一个解并统计简单值比例。
"""
import importlib.util, os, random, json
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1525b2', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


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
    flip = []
    for x in masks:
        for i in range(m):
            y = x ^ (1 << i)
            if y in maskset and (x ^ (1 << i)) > x and info[x][1] != info[y][1]:
                lo, hi = (x, y) if info[x][1] < info[y][1] else (y, x)
                flip.append((lo, hi, i))
    return masks, info, flip, m


def gauss(rows, ncols, rhs):
    """rows: list of list[(col,coeff)]; returns (consistent, solution list or None, rank)."""
    # dense
    mat = [[Fraction(0)] * (ncols + 1) for _ in range(len(rows))]
    for r, eq in enumerate(rows):
        for (c, co) in eq:
            mat[r][c] += Fraction(co)
        mat[r][ncols] = Fraction(rhs[r])
    n = len(mat)
    piv = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, n):
            if mat[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        mat[r], mat[p] = mat[p], mat[r]
        pv = mat[r][c]
        mat[r] = [x / pv for x in mat[r]]
        for i in range(n):
            if i != r and mat[i][c] != 0:
                f = mat[i][c]
                mat[i] = [a - f * b for a, b in zip(mat[i], mat[r])]
        piv.append(c)
        r += 1
        if r == n:
            break
    # consistency: rows all zero in coefficients but rhs != 0
    for i in range(r, n):
        if all(mat[i][c] == 0 for c in range(ncols)) and mat[i][ncols] != 0:
            return False, None, r
    sol = [Fraction(0)] * ncols
    for i, c in enumerate(piv):
        sol[c] = mat[i][ncols]
    return True, sol, r


def run(n, E, g, a, b, featfun):
    r = build(n, E, g, a, b)
    if r is None:
        return None
    masks, info, flip, m = r
    classes = {}
    for (lo, hi, i) in flip:
        classes.setdefault(featfun(info, lo, hi, i, E), len(classes))
    nv, nc = len(masks), len(classes)
    rows = []
    rhs = []
    for x in masks:
        eq = []
        for (lo, hi, i) in flip:
            if lo == x:
                eq.append((classes[featfun(info, lo, hi, i, E)], -1))
            elif hi == x:
                eq.append((classes[featfun(info, lo, hi, i, E)], +1))
        tA, cA, tB, cB, et = info[x]
        rows.append(eq)
        rhs.append(et + (1 if (tA, tB) == ('P', 'P') else 0))
    ok, sol, rank = gauss(rows, nc, rhs)
    res = {'n': n, 'm': m, 'nv': nv, 'nc': nc, 'rank': rank, 'consistent': ok,
           'nSI': sum(1 for x in masks if info[x][4] > 0),
           'nNEG': sum(1 for x in masks if info[x][4] < 0),
           'nPP': sum(1 for x in masks if (info[x][0], info[x][2]) == ('P', 'P'))}
    if ok and sol is not None:
        vals = sorted(set(sol))
        res['n_distinct_vals'] = len(vals)
        res['vals_sample'] = [str(v) for v in vals[:8]]
        res['simple_frac'] = sum(1 for v in sol if v.denominator <= 4) / max(1, len(sol))
    return res


def f_edge(info, lo, hi, i, E):
    return ('E', i)


def f_tend(info, lo, hi, i, E):
    x, y = E[i]
    tt = (x in (0, 1, 2)) + (y in (0, 1, 2))
    return ('T', tt)


def f_tp(info, lo, hi, i, E):
    return ('P', info[lo][0], info[lo][2], info[hi][0], info[hi][2])


def f_lt(info, lo, hi, i, E):
    return ('L', info[lo][1], info[lo][0], info[lo][2], info[hi][0], info[hi][2])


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
    rng = random.Random(24680)
    feats = [('edge_index', f_edge), ('term_ends', f_tend),
             ('typepair', f_tp), ('layer_type', f_lt)]
    out = {}
    for name, fun in feats:
        res = []
        for n in (7, 8):
            for m in (2 * n - 4, 2 * n - 5):
                E = rand_multigraph(n, m, rng)
                r = run(n, E, 0, 1, 2, fun)
                if r:
                    res.append(r)
        out[name] = res
        print('==', name)
        for r in res:
            print(r)
    json.dump(out, open(os.path.join(HERE, 'r1525b_flow.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1525b_flow.json')


if __name__ == '__main__':
    main()