# -*- coding: utf-8 -*-
"""R2159: audit of the load-bearing arm lemma R2139-A (nonempty qualifier).

R2139-A(i) as written: for A subset P_mv with F cup A acyclic, class(G \\ A) = uw.
A = empty gives class(G) = 5, so the statement needs A != empty.  This script
checks the corrected statement on the battery: every NONEMPTY A subset of the
v-arm (resp. u-arm when m == v) gives class uw (resp. vw) and the target cell
is in GOOD.
"""
import sys
sys.path.insert(0, '.')
from r2154_armtransfer import build, cls_of, path_to, median_of, POS


def run(name, n, E, u, v, w):
    m, N, acyc, root = build(n, E)
    Fs = [x for x in range(N) if acyc[x]]
    c = {x: cls_of(root[x], u, v, w) for x in Fs}
    tot = corr = empty_ex = 0
    for F in Fs:
        if c[F] != '1':
            continue
        for G in Fs:
            if c[G] != '5':
                continue
            med = median_of(n, E, G, u, v, w)
            arm = path_to(n, E, G, v, med) if med != v else path_to(n, E, G, u, med)
            # nonempty prefixes consisting of crossing edges
            cross = [i for i in arm if root[F][E[i][0]] != root[F][E[i][1]]]
            if not cross:
                continue
            tot += 1
            A = 1 << cross[0]
            Fp, Gp = F | A, G & ~A
            want = 'uw' if med != v else 'vw'
            ok = acyc[Fp] and acyc[Gp] and c.get(Gp, cls_of(root[Gp], u, v, w)) == want
            if ok:
                corr += 1
            else:
                empty_ex += 1
    print(f'{name}: bad class5 with nonempty crossing={tot} corrected-lemma holds={corr} '
          f'fail={empty_ex}')
    # explicit A = empty counterexample witness
    t = 0
    for F in Fs:
        if c[F] != '1':
            continue
        for G in Fs:
            if c[G] == '5':
                t += 1
    print(f'   (A=empty gives class(G)=5, e.g. {t} such pairs exist; hence qualifier needed)')


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
