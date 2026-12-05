r"""r1671_conv.py : calibrate the rings() conventions against unambiguous subgraph counts.
For each graph: rings K4 (call Kr), rings T4 (call Tr) vs N4,N5,N6 = #4-vertex sets
inducing exactly 4,5,6 edges and C4 = #4-cycles as subgraphs (= N4_cycle + N5 + 3 N6).
usage: r1671_conv.py d n G seed
"""
import sys, itertools, importlib.util, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; rings = sw.rings

def main():
    d, n, G, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = Rng(seed)
    rows = []
    for gi in range(G):
        adj, Elist = build_regular(n, d, rng)
        E = [(min(u, v), max(u, v)) for (u, v) in Elist]
        T3r, T4r, K4r = rings(adj, n)
        N4c = N4p = N5 = N6 = 0
        for comb in itertools.combinations(range(n), 4):
            S = set(comb)
            e = sum(1 for (u, v) in E if u in S and v in S)
            if e == 4:
                degs = [sum(1 for (a, b) in E if (a in S and b in S) and (a == v or b == v)) for v in comb]
                if all(dg == 2 for dg in degs): N4c += 1
                else: N4p += 1
            elif e == 5: N5 += 1
            elif e == 6: N6 += 1
        C4 = N4c + N5 + 3 * N6
        rows.append(dict(T3=T3r, T4r=T4r, K4r=K4r, C4=C4, N4c=N4c, N4p=N4p, N5=N5, N6=N6))
    A = {k: np.array([r[k] for r in rows], float) for k in rows[0]}
    print('d=%d n=%d G=%d' % (d, n, G))
    print('  K4r vs 3*N6: maxdiff=%.3e   (means %.3f vs %.3f)' % (np.max(np.abs(A['K4r'] - 3*A['N6'])), A['K4r'].mean(), 3*A['N6'].mean()))
    print('  T4r vs C4 - 9N6: maxdiff=%.3e  (means %.3f vs %.3f)' % (np.max(np.abs(A['T4r'] - (A['C4'] - 9*A['N6']))), A['T4r'].mean(), (A['C4']-9*A['N6']).mean()))
    print('  T4r vs C4: maxdiff=%.3e ; N4p vs 3(d-2)T3: maxdiff=%.2f (means %.2f vs %.2f)' % (
        np.max(np.abs(A['T4r'] - A['C4'])), np.max(np.abs(A['N4p'] - 3*(d-2)*A['T3'])), A['N4p'].mean(), 3*(d-2)*A['T3'].mean()))

if __name__ == '__main__':
    main()
