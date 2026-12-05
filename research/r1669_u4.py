r"""r1669_u4.py : pin down U^{(4)}_4 exactly.
U4_4 = #4-edge subsets spanning exactly 4 vertices.  For a 4-vertex set X with e_X
edges, the number of 4-edge subsets of E(X) spanning X is C(e_X,4) (all subsets span
X for e_X>=5; for e_X=4 the unique subset spans X).  So
  U4_4 = N_{e=4} + 5*N_{e=5} + 15*N_{e=6}
with N_{e} = #4-vertex sets inducing exactly e edges.  Also test whether the diamond
count is affine in (T3, C4, K4).
usage: r1669_u4.py d n G seed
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
        T3, T4, K4 = rings(adj, n)
        N4 = N5 = N6 = 0
        for comb in itertools.combinations(range(n), 4):
            S = set(comb)
            e = sum(1 for (u, v) in E if u in S and v in S)
            if e == 4: N4 += 1
            elif e == 5: N5 += 1
            elif e == 6: N6 += 1
        # brute force U4_4 (4-edge subsets spanning exactly 4 vertices)
        U44 = 0
        for R in itertools.combinations(range(len(E)), 4):
            vs = set()
            for ei in R:
                vs.add(E[ei][0]); vs.add(E[ei][1])
            if len(vs) == 4:
                U44 += 1
        Dm = 0
        for (u, v) in E:
            c = (adj[u] & adj[v]).bit_count()
            Dm += c * (c - 1) // 2
        Dm -= 6 * K4
        rows.append(dict(N4=N4, N5=N5, N6=N6, U44=U44, T3=T3, T4=T4, K4=K4, Dm=Dm))
    A = np.array(rows, float) if False else rows
    N4 = np.array([r['N4'] for r in rows], float); N5 = np.array([r['N5'] for r in rows], float)
    N6 = np.array([r['N6'] for r in rows], float); U44 = np.array([r['U44'] for r in rows], float)
    pred = N4 + 5*N5 + 15*N6
    print('d=%d n=%d G=%d : max|U44-(N4+5N5+15N6)| = %.3e' % (d, n, G, np.max(np.abs(pred-U44))))
    T3 = np.array([r['T3'] for r in rows], float); T4 = np.array([r['T4'] for r in rows], float)
    K4 = np.array([r['K4'] for r in rows], float); Dm = np.array([r['Dm'] for r in rows], float)
    print('  mean N4=%.2f N5=%.2f N6=%.3f | T3=%.2f T4=%.2f K4=%.3f Dm=%.2f' % (
        N4.mean(), N5.mean(), N6.mean(), T3.mean(), T4.mean(), K4.mean(), Dm.mean()))
    X = np.column_stack([np.ones(len(rows)), T3, T4, K4])
    beta, *_ = np.linalg.lstsq(X, Dm, rcond=None)
    r = Dm - X @ beta
    print('  Dm ~ 1+T3+T4+K4: beta=%s  maxres=%.3e  (sd(Dm)=%.2f)' % (
        ' '.join('%+.5f' % b for b in beta), np.max(np.abs(r)), Dm.std()))
    # also: N4 vs T4 + 3(d-2)T3 and N5 vs Dm, N6 vs K4
    print('  check N4 = T4 + 3(d-2)T3 ?  maxdiff=%.3e ; N5 = Dm ? maxdiff=%.3e ; N6 = K4 ? maxdiff=%.3e' % (
        np.max(np.abs(N4 - (T4 + 3*(d-2)*T3))), np.max(np.abs(N5 - Dm)), np.max(np.abs(N6 - K4))))

if __name__ == '__main__':
    main()
