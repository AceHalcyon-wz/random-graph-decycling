# -*- coding: utf-8 -*-
"""R1531-B: R-递推的深入检验：
 (i) 验证文档公式 M_R = M_N - 2 X_0 X_1（X_0=X(H-e), X_1=X(H/e)）；
 (ii) 对每个非终端边计算 M_R，统计「全部边好 / 部分好 / 全不好」；
 (iii) 检验平均形式 sum_e M_R(e) 是否系数非负。
"""
import importlib.util, os, json, random

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)


def all_M(n, E, terms=(0, 1, 2, 3)):
    N, X, R = rr.N_X_R(n, E, terms)
    out = {'N': N, 'X': X, 'R': R, 'edges': {}}
    nonterm = [(x, y) for (x, y) in E if x not in terms and y not in terms]
    for e in nonterm:
        n1, E1, _ = rr.remove(n, E, e)
        N1, X1, R1 = rr.N_X_R(n1, E1, terms)
        n2, E2, t2 = rr.contract(n, E, e, terms)
        N2, X2, R2 = rr.N_X_R(n2, E2, t2)
        # M_N
        numN = rr.psub(rr.psub(N, N1), [0, 0] + N2)
        # M_R
        numR = rr.psub(rr.psub(R, R1), [0, 0] + R2)
        okN = (len(numN) > 0 and numN[0] == 0)
        okR = (len(numR) > 0 and numR[0] == 0)
        if not (okN and okR):
            out['edges'][e] = {'ok': False, 'divN': okN, 'divR': okR}
            continue
        MN = rr.trim(numN[1:])
        MR = rr.trim(numR[1:])
        # 文档公式：MR = MN - 2*X0*X1，试两种配对
        cands = {}
        for name, (A1, B1) in {'(X1,X2)': (X1, X2), '(X1,X)': (X1, X),
                               '(X,X2)': (X, X2)}.items():
            corr = rr.pmul(A1, B1)
            pred = rr.psub(MN, [2 * c for c in corr])
            # 对齐长度
            n2max = max(len(pred), len(MR))
            p1 = pred + [0] * (n2max - len(pred))
            m1 = MR + [0] * (n2max - len(MR))
            cands[name] = all(a == b for a, b in zip(p1, m1))
        out['edges'][e] = {'ok': True, 'MN': MN, 'MR': MR,
                           'MR_nonneg': rr.nonneg(MR), 'docmatch': cands}
    return out


def main():
    rng = random.Random(42424242)
    stats = {'graphs': 0, 'R_nonneg': 0, 'all_good': 0, 'some_good': 0, 'none_good': 0,
             'none_good_ex': [], 'docmatch': {}, 'sum_nonneg': 0, 'sum_total': 0}
    for trial in range(120):
        n = rng.choice([5, 6, 7, 8])
        m = rng.randint(n, min(2 * n, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        terms = (0, 1, 2, 3)
        nonterm = [(x, y) for (x, y) in E if x not in terms and y not in terms]
        if not nonterm:
            continue
        stats['graphs'] += 1
        r = all_M(n, E)
        if rr.nonneg(r['R']):
            stats['R_nonneg'] += 1
        goods = 0
        tot = 0
        s = [0]
        for e, rec in r['edges'].items():
            if not rec.get('ok'):
                continue
            tot += 1
            if rec['MR_nonneg']:
                goods += 1
            s = rr.padd(s, rec['MR'])
            for name, val in rec['docmatch'].items():
                stats['docmatch'].setdefault(name, [0, 0])
                stats['docmatch'][name][0] += 1
                stats['docmatch'][name][1] += int(val)
        if tot == 0:
            continue
        if goods == tot:
            stats['all_good'] += 1
        elif goods > 0:
            stats['some_good'] += 1
        else:
            stats['none_good'] += 1
            if len(stats['none_good_ex']) < 5:
                stats['none_good_ex'].append({'n': n, 'E': E})
        stats['sum_total'] += 1
        if rr.nonneg(rr.trim(s)):
            stats['sum_nonneg'] += 1
    print('graphs', stats['graphs'], 'R_nonneg', stats['R_nonneg'])
    print('all_good', stats['all_good'], 'some_good', stats['some_good'],
          'none_good', stats['none_good'])
    print('sum M_R nonneg:', stats['sum_nonneg'], '/', stats['sum_total'])
    print('doc formula match (X1,X2)/(X1,X)/(X,X2):', stats['docmatch'])
    for x in stats['none_good_ex']:
        print('NONEGOOD', x)
    json.dump(stats, open(os.path.join(HERE, 'r1531b_Rdeep.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1531b_Rdeep.json')


if __name__ == '__main__':
    main()