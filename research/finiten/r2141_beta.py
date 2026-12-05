# -*- coding: utf-8 -*-
"""R2141-B: test the sufficient condition  beta >= R_uv  coefficientwise.

With Z3 = Z_{H/uvw}, alpha = Z_{H/uv} - Z3 (= connection of u with the (vw)-class in H/uvw),
beta = Z_{H/vw} - Z3, R_uv = Z_H - Z_{H/uv}:
    Delta = Z3*beta + alpha*beta - Z3*R_uv ,
so beta >= R_uv (coeffwise, nonneg series) implies Delta >= 0.
Test beta >= R_uv on exhaustive n<=4 and the battery.
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')
from r2141_quotient import poly, ident_map, padd


def parts(n, E, u, v, w):
    P0 = poly(n, E)
    P1 = poly(n, E, ident_map(n, [(u, v)]))
    P2 = poly(n, E, ident_map(n, [(v, w)]))
    P3 = poly(n, E, ident_map(n, [(u, v), (v, w)]))
    R_uv = padd(P0, P1, -1)
    alpha = padd(P1, P3, -1)
    beta = padd(P2, P3, -1)
    return P0, P1, P2, P3, R_uv, alpha, beta


def le(A, B):
    """Coefficientwise A <= B (both nonneg dicts)."""
    for k, c in A.items():
        if B.get(k, 0) < c:
            return False, k
    return True, None


def main():
    cases = bad_beta = bad_delta = 0
    ex = []
    for nv in (3, 4):
        pairs = list(combinations(range(nv), 2))
        for mask in range(1 << len(pairs)):
            E = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            for u in range(nv):
                for v in range(nv):
                    if u == v:
                        continue
                    for w in range(nv):
                        if w in (u, v):
                            continue
                        cases += 1
                        P0, P1, P2, P3, R_uv, alpha, beta = parts(nv, E, u, v, w)
                        okb, kb = le(R_uv, beta)
                        if not okb:
                            bad_beta += 1
                            if len(ex) < 4:
                                ex.append((nv, E, (u, v, w), kb, R_uv.get(kb), beta.get(kb, 0)))
                        # delta from quotient form
                        from r2141_quotient import pmul
                        D = padd(pmul(P1, P2), pmul(P3, P0), -1)
                        if any(c < 0 for c in D.values()):
                            bad_delta += 1
    print(f'exhaustive n<=4: cases={cases}  beta>=R_uv failures={bad_beta}  Delta<0 cases={bad_delta}')
    for e in ex:
        print('   beta-fail', e)
    battery = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
        'Q3': (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
                   (0, 4), (1, 5), (2, 6), (3, 7)], (0, 1, 6)),
    }
    for nm, (n, E, tr) in battery.items():
        P0, P1, P2, P3, R_uv, alpha, beta = parts(n, E, *tr)
        okb, kb = le(R_uv, beta)
        oka, ka = le(R_uv, alpha)
        print(f'{nm}: beta>=R_uv {okb}   alpha>=R_uv {oka}')


if __name__ == '__main__':
    main()
