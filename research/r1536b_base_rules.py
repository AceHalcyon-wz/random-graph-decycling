# -*- coding: utf-8 -*-
"""R1536-B: (A) 基例族（四终端多重图）R 的非负性系统检验（重数 ≤3，m≤12）；
(B) 好边的候选规范规则：多条简单规则在某图上的成功率。"""
import importlib.util, os, json, random, itertools, collections
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
TERMS = (0, 1, 2, 3)
PAIRS = list(itertools.combinations(TERMS, 2))


def R_mults(mults):
    E = []
    for (pr, k) in zip(PAIRS, mults):
        E += [pr] * k
    return rr.N_X_R(4, [tuple(sorted(e)) for e in E], TERMS)[2]


def part_A():
    t = sp.symbols('t')
    # 单对重数 k
    print('--- single pair multiplicity ---')
    for k in range(0, 6):
        mults = [0] * 6
        mults[0] = k
        R = R_mults(tuple(mults))
        print(' k=%d R=%s' % (k, R))
    # 三角形 012 重数 (k,k,k)
    print('--- triangle with uniform multiplicity ---')
    for k in range(0, 4):
        mults = [0] * 6
        for i in (0, 1, 3):  # (0,1),(0,2),(1,2)
            mults[i] = k
        R = R_mults(tuple(mults))
        print(' k=%d R=%s' % (k, R))
    # K4 一对加倍 k
    print('--- K4 + pair(0,1) multiplicity k ---')
    for k in range(1, 5):
        mults = [1] * 6
        mults[0] = k
        R = R_mults(tuple(mults))
        print(' k=%d R=%s' % (k, R))
    # 全枚举（重数 ≤3，m≤12）
    print('--- exhaustive multiplicities 0..3 with m<=12 ---')
    bad = 0
    tot = 0
    maxm = 12
    for mults in itertools.product(range(4), repeat=6):
        if sum(mults) > maxm:
            continue
        tot += 1
        R = R_mults(mults)
        if not rr.nonneg(R):
            bad += 1
            if bad <= 5:
                print(' NEG', mults, R)
    print(' base cases', tot, 'neg', bad)


def M_bad(n, E, e):
    R = rr.N_X_R(n, E, TERMS)[2]
    n1, E1, _ = rr.remove(n, E, e)
    R1 = rr.N_X_R(n1, E1, TERMS)[2]
    n2, E2, t2 = rr.contract(n, E, e, TERMS)
    R2 = rr.N_X_R(n2, E2, t2)[2]
    num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
    if len(num) == 0 or num[0] != 0:
        return None
    M = rr.trim(num[1:])
    return rr.nonneg(M)


def part_B(rng):
    print('--- candidate selection rules ---')
    rules = {
        'min_deg_sum': lambda E, e: (sum(1 for f in E if e[0] in f) + sum(1 for f in E if e[1] in f)),
        'neg_deg_sum': lambda E, e: -(sum(1 for f in E if e[0] in f) + sum(1 for f in E if e[1] in f)),
        'has_terminal_first': lambda E, e: (0 if (e[0] in TERMS or e[1] in TERMS) else 1),
        'max_deg_sum': lambda E, e: -(sum(1 for f in E if e[0] in f) + sum(1 for f in E if e[1] in f)),
    }
    res = {k: {'tried': 0, 'ok': 0, 'fail_ex': []} for k in rules}
    for trial in range(60):
        n = rng.choice([5, 6, 7, 8])
        m = rng.randint(n, min(12, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        legal = [e for e in E if not (e[0] in TERMS and e[1] in TERMS)]
        if not legal:
            continue
        for name, f in rules.items():
            # 选规则最小值对应的边（有多个取第一个）
            e = min(legal, key=lambda x: f(E, x))
            v = M_bad(n, E, e)
            if v is None:
                continue
            res[name]['tried'] += 1
            if v:
                res[name]['ok'] += 1
            elif len(res[name]['fail_ex']) < 4:
                res[name]['fail_ex'].append({'n': n, 'E': E, 'e': e})
    for name, r in res.items():
        print(' %-22s tried=%d ok=%d' % (name, r['tried'], r['ok']))
    return res


def main():
    part_A()
    rng = random.Random(271828)
    resB = part_B(rng)
    json.dump({'rules': resB},
              open(os.path.join(HERE, 'r1536b_base_rules.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1536b_base_rules.json')


if __name__ == '__main__':
    main()