# -*- coding: utf-8 -*-
"""R1532-C: 归纳失败的诊断（为什么某个图无法用「好边递归」验证）。"""
import importlib.util, os, json, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
sys.setrecursionlimit(20000)
TERMS = (0, 1, 2, 3)


def key_of(n, E, terms):
    return (n, tuple(sorted(tuple(sorted(e)) for e in E)), tuple(terms))


def analyze(n, E, memo, depth=0, path=""):
    k = key_of(n, E, TERMS)
    if k in memo:
        return memo[k]
    nonterm = [(x, y) for (x, y) in E if x not in TERMS and y not in TERMS]
    if not nonterm:
        ok = rr.nonneg(rr.N_X_R(n, E, TERMS)[2])
        memo[k] = ok
        return ok
    R = rr.N_X_R(n, E, TERMS)[2]
    details = []
    for e in nonterm:
        n1, E1, _ = rr.remove(n, E, e)
        n2, E2, t2 = rr.contract(n, E, e, TERMS)
        R1 = rr.N_X_R(n1, E1, TERMS)[2]
        R2 = rr.N_X_R(n2, E2, t2)[2]
        num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
        if len(num) == 0 or num[0] != 0:
            details.append((e, 'nondiv'))
            continue
        M = rr.trim(num[1:])
        if not rr.nonneg(M):
            details.append((e, 'badM'))
            continue
        a = analyze(n1, E1, memo, depth + 1)
        b = analyze(n2, E2, memo, depth + 1)
        details.append((e, 'good', a, b))
    ok = any(d[1] == 'good' and d[2] and d[3] for d in details)
    memo[k] = ok
    if depth <= 3 or not ok:
        status = 'OK' if ok else 'STALL'
        print('%s n=%d m=%d depth=%d %s nonterm=%d details=%s'
              % ('  ' * depth, n, len(E), depth, status, len(nonterm),
                 [(str(d[0]), d[1], d[2:] if len(d) > 2 else '') for d in details]))
    return ok


def main():
    cases = [
        (9, [(0, 6), (4, 5), (3, 7), (1, 4), (6, 7), (2, 6), (4, 7), (3, 4), (5, 8),
             (0, 8), (0, 7), (4, 8), (4, 6)]),
        (9, [(2, 4), (5, 6), (1, 2), (2, 8), (5, 8), (3, 8), (1, 5), (0, 4), (6, 7),
             (1, 7), (4, 6)]),
    ]
    for (n, E) in cases:
        E = [tuple(sorted(e)) for e in E]
        memo = {}
        print('=== TOP n=%d m=%d' % (n, len(E)))
        ok = analyze(n, E, memo)
        # 列出所有 STALL 图
        stalls = []
        for k, v in memo.items():
            if not v:
                stalls.append(k)
        print('  result', ok, 'memo', len(memo), 'stalls', len(stalls))
        for k in stalls[:5]:
            print('  STALL n=%d m=%d E=%s' % (k[0], len(k[1]), k[1]))


if __name__ == '__main__':
    main()