# -*- coding: utf-8 -*-
"""R1535-B: 扩展验证器更大样本 + 合法坏边统计 + 基例族（四终端多重图）R 的因子结构。"""
import importlib.util, os, json, random, itertools, collections
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
spec2 = importlib.util.spec_from_file_location('ext', os.path.join(HERE, 'r1535a_extended.py'))
ext = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(ext)
TERMS = (0, 1, 2, 3)


def legal_edges(E):
    out = []
    for e in E:
        u, v = e
        if (u in TERMS) and (v in TERMS):
            continue
        out.append(e)
    return out


def main():
    rng = random.Random(31415926)
    # (i) 更大样本
    ver = ext.ExtVerifier()
    tot = 0
    fails = []
    for trial in range(160):
        n = rng.choice([6, 7, 8, 9])
        m = rng.randint(n, min(13, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        tot += 1
        if not ver.verify(n, E, TERMS):
            fails.append({'n': n, 'E': E})
    print('PART i: graphs', tot, 'fail', len(fails), 'base_cases', ver.base_cases,
          'base_bad', len(ver.base_bad), 'memo', len(ver.memo))
    for f in fails[:6]:
        print('FAIL', f)
    # (ii) 合法坏边统计
    bad_cnt = 0
    tot_edges = 0
    samples = []
    for trial in range(80):
        n = rng.choice([5, 6, 7, 8])
        m = rng.randint(n, min(12, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        R = rr.N_X_R(n, E, TERMS)[2]
        for e in legal_edges(E):
            n1, E1, _ = rr.remove(n, E, e)
            n2, E2, t2 = rr.contract(n, E, e, TERMS)
            R1 = rr.N_X_R(n1, E1, TERMS)[2]
            R2 = rr.N_X_R(n2, E2, t2)[2]
            num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
            if len(num) == 0 or num[0] != 0:
                continue
            M = rr.trim(num[1:])
            tot_edges += 1
            if not rr.nonneg(M):
                bad_cnt += 1
                if len(samples) < 10:
                    samples.append({'n': n, 'm': len(E), 'e': e, 'M': M})
    print('PART ii: legal edges', tot_edges, 'bad', bad_cnt)
    for s in samples[:6]:
        print('  BADLEGAL', s)
    # (iii) 基例族（四终端多重图）R
    print('PART iii: base family R')
    cases = []
    pairs = list(itertools.combinations(TERMS, 2))
    cases.append(('K4', [(a, b) for a, b in pairs]))
    cases.append(('2K4', [(a, b) for a, b in pairs for _ in range(2)]))
    cases.append(('K4-pair-twice', [(a, b) for a, b in pairs] + [(0, 1)]))
    cases.append(('K4-e', [(a, b) for a, b in pairs if (a, b) != (0, 1)]))
    cases.append(('C4', [(0, 1), (1, 2), (2, 3), (0, 3)]))
    cases.append(('K4+3extra', [(a, b) for a, b in pairs] + [(0, 1), (0, 1), (2, 3)]))
    t = sp.symbols('t')
    out = []
    for name, E in cases:
        E = [tuple(sorted(e)) for e in E]
        N, X, R = rr.N_X_R(4, E, TERMS)
        p = sum(c * t ** i for i, c in enumerate(R))
        fac = sp.factor(p)
        allpos = all(c >= 0 for c in R)
        print('  %-14s R=%s' % (name, R))
        print('                 factor=%s allpos=%s' % (fac, allpos))
        out.append({'name': name, 'E': E, 'R': R, 'factor': str(fac), 'allpos': allpos})
    json.dump({'part1': {'graphs': tot, 'fails': fails,
                         'base_cases': ver.base_cases, 'base_bad': ver.base_bad[:20]},
               'part2': {'edges': tot_edges, 'bad': bad_cnt, 'samples': samples},
               'part3': out},
              open(os.path.join(HERE, 'r1535b_base.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1535b_base.json')


if __name__ == '__main__':
    main()