# -*- coding: utf-8 -*-
"""R1534-A: (i) 定向构造「非终端子图 = 少量边」的图，检验坏边/停滞的出现条件；
(ii) 基例族（无非终端边）的 R 因式分解，找闭式结构。"""
import importlib.util, os, json, random, itertools
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
TERMS = (0, 1, 2, 3)


def bad_edge(n, E, e):
    R = rr.N_X_R(n, E, TERMS)[2]
    n1, E1, _ = rr.remove(n, E, e)
    R1 = rr.N_X_R(n1, E1, TERMS)[2]
    n2, E2, t2 = rr.contract(n, E, e, TERMS)
    R2 = rr.N_X_R(n2, E2, t2)[2]
    num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
    if len(num) == 0 or num[0] != 0:
        return None
    M = rr.trim(num[1:])
    return {'bad': not rr.nonneg(M), 'M': M, 'R_nonneg': rr.nonneg(R)}


def poly_to_sym(p):
    t = sp.symbols('t')
    return sum(c * t ** i for i, c in enumerate(p))


def part_A(rng):
    out = []
    for trial in range(60):
        n = 8
        # 非终端点 4,5,6；选 J 的边集（1 或 2 条）
        k = rng.choice([1, 1, 2])
        nonterm_vs = [4, 5, 6]
        pairs = [(a, b) for a, b in itertools.combinations(nonterm_vs, 2)]
        rng.shuffle(pairs)
        J = pairs[:k]
        E = list(J)
        # 终端-非终端边：随机
        for w in nonterm_vs:
            for t in TERMS:
                if rng.random() < 0.45:
                    E.append((t, w))
        # 终端间边
        for a, b in itertools.combinations(TERMS, 2):
            if rng.random() < 0.4:
                E.append((a, b))
        E = [tuple(sorted(e)) for e in dict.fromkeys(E)]
        res = {}
        anybad = False
        for e in J:
            r = bad_edge(n, E, e)
            if r is None:
                res[str(e)] = 'nondiv'
                continue
            res[str(e)] = {'bad': r['bad'], 'R_nonneg': r['R_nonneg']}
            anybad = anybad or r['bad']
        out.append({'E': E, 'J': J, 'res': res, 'anybad': anybad,
                    'stall': all(isinstance(v, dict) and v.get('bad') for v in res.values())})
    return out


def part_B(rng):
    """基例族：无非终端边；打印 R 的因式分解。"""
    cases = []
    # 例1: 4 终端全边 K4 + 一个只连终端的非终端点
    E = [(a, b) for a, b in itertools.combinations(TERMS, 2)]
    cases.append((5, E + [(0, 4), (1, 4), (2, 4)]))
    cases.append((5, E + [(0, 4), (1, 4), (2, 4), (3, 4)]))
    # 例2: 去掉部分终端边 + 两个附着点
    E = [(0, 1), (2, 3), (0, 2)]
    cases.append((6, E + [(1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (3, 5)]))
    # 例3: 终端间只有两条不交边
    E = [(0, 1), (2, 3)]
    cases.append((5, E + [(0, 4), (1, 4), (2, 4), (3, 4)]))
    res = []
    for (n, E) in cases:
        E = [tuple(sorted(e)) for e in dict.fromkeys(E)]
        N, X, R = rr.N_X_R(n, E, TERMS)
        p = poly_to_sym(R)
        res.append({'n': n, 'E': E, 'R': R, 'factor': str(sp.factor(p)),
                    'nonneg': rr.nonneg(R), 'X': X})
        print('n=%d E=%s' % (n, E))
        print('  R =', R)
        print('  factor =', sp.factor(p))
        print('  X =', X)
    return res


def main():
    rng = random.Random(20261024)
    A = part_A(rng)
    nbad = sum(1 for r in A if r['anybad'])
    nstall = sum(1 for r in A if r['stall'])
    print('PART A: graphs', len(A), 'anybad', nbad, 'stall', nstall)
    for r in A:
        if r['anybad']:
            print('  ANYBAD J=%s res=%s E=%s' % (r['J'], r['res'], r['E']))
    B = part_B(rng)
    json.dump({'A': A, 'B': B},
              open(os.path.join(HERE, 'r1534a_structured.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1534a_structured.json')


if __name__ == '__main__':
    main()