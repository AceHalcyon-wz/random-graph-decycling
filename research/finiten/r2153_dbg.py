# -*- coding: utf-8 -*-
"""Debug R2153 lemma failures."""
import sys
sys.path.insert(0, '.')
from r2153_hybrid import build, cls_of, vw_path


def dbg(name, n, E, u, v, w, lim=6):
    m, N, acyc, root = build(n, E)
    Fs = [x for x in range(N) if acyc[x]]
    path = {x: vw_path(n, E, x, v, w) for x in Fs}
    clsm = {x: cls_of(root[x], u, v, w) for x in Fs}
    cnt = 0
    for F in Fs:
        if clsm[F] != '1':
            continue
        for G in Fs:
            if clsm[G] != '5':
                continue
            P = path[G]
            rf = root[F]
            cross = [i for i in P if rf[E[i][0]] != rf[E[i][1]]]
            e = cross[-1] if cross else None
            why = None
            if e is None:
                why = 'no-cross'
            else:
                Fp = F | (1 << e)
                Gp = G & ~(1 << e)
                cFp = cls_of(root[Fp], u, v, w) if acyc[Fp] else 'CYC'
                cGp = cls_of(root[Gp], u, v, w) if acyc[Gp] else 'CYC'
                okA = (root[Fp][u] != root[Fp][v]) and (root[Gp][v] != root[Gp][w]) if acyc[Fp] and acyc[Gp] else False
                if cFp == '1':
                    why = 'Fp-class1'
                elif cFp == 'CYC' or cGp == 'CYC':
                    why = 'cyc'
                elif not okA:
                    why = f'notA {cFp} {cGp}'
            if why:
                cnt += 1
                if cnt <= lim:
                    print(f'  FAIL {why}: F={[E[i] for i in sorted(range(m)) if F >> i & 1]} '
                          f'G={[E[i] for i in sorted(range(m)) if G >> i & 1]} '
                          f'e={E[e] if e is not None else None} cross={[(E[i]) for i in cross]}')
    print(f'{name}: class5-fail={cnt}')


if __name__ == '__main__':
    dbg('C5', 5, [(i, (i + 1) % 5) for i in range(5)], 0, 1, 2)
    dbg('W4', 5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], 0, 1, 2)
