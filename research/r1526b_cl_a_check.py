# -*- coding: utf-8 -*-
"""R1526-B: 对 R1526-A 找到的 CL-a 系数级负例做精确复核，并检查 Q 值级符号。"""
import importlib.util, os, json

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('cl', os.path.join(HERE, 'r1526a_cl_a.py'))
cl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cl)


def polyval(p, t):
    return sum(c * (t ** i) for i, c in enumerate(p))


def main():
    cases = [
        {'n': 6, 'E': [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5),
                       (2, 4), (3, 4), (4, 5)], 'e': (0, 2), 'f': (4, 5), 'g': (1, 3)},
        {'n': 7, 'E': [(0, 1), (0, 4), (0, 6), (1, 2), (1, 3), (1, 5), (2, 3),
                       (2, 4), (2, 5), (3, 4), (3, 6), (5, 6)], 'e': (3, 6),
         'f': (2, 4), 'g': (0, 1)},
    ]
    for case in cases:
        n, E = case['n'], case['E']
        e, f, g = case['e'], case['f'], case['g']
        Q = cl.Qpoly(n, E, e, f)
        n_g, E_g = cl.remove_edge(n, E, g)
        Qg = cl.Qpoly(n_g, E_g, e, f)
        # G/g 下 e,f 的像
        def mapedge(g1, x, y):
            a, b = g1
            mp = {}
            nxt = 0
            for v in range(n):
                if v == b:
                    continue
                mp[v] = nxt
                nxt += 1
            mp[b] = mp[a]
            return (mp[x], mp[y])
        e2 = mapedge(g, *e)
        f2 = mapedge(g, *f)
        n_c, E_c = cl.contract(n, E, g)
        Qc = cl.Qpoly(n_c, E_c, tuple(sorted(e2)), tuple(sorted(f2)))
        C = cl.CROSSpoly(n, E, e, f, g)
        print('case n=%d' % n)
        print('  Q_G  =', Q)
        print("  Q'   =", Qg)
        print("  Q''  =", Qc)
        print('  CROSS=', C)
        # identity check
        diff = cl.psub(cl.psub(Q, Qg), cl.psub(cl.pshift(C, 1), cl.pshift(Qc, 2)))
        diff = cl.psub(cl.psub(Q, Qg), [a + b for a, b in zip(cl.pshift(C, 1), cl.pshift(Qc, 2))])
        print('  identity residual:', diff)
        for t in (1, 2, 5, 10, 20, 100):
            print('  t=%4d  Q=%d  CROSS=%d  Q\'=%d  t^2Q\'\'=%d' %
                  (t, polyval(Q, t), polyval(C, t), polyval(Qg, t),
                   (t * t) * polyval(Qc, t)))


if __name__ == '__main__':
    main()