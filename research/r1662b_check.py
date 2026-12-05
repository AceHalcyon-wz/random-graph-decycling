r"""r1662b_check.py : decisive test of the T3 coefficient of E[A^3].
Computes E[A^3] over all k-subsets and T3 per graph, verifies the factorial-moment
identity with the corrected edge-subset enumeration (nEdges = dn/2), then regresses.
usage: r1662b_check.py d n G seed
"""
import sys, itertools, importlib.util, os, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; rings = sw.rings

def fall(x, j):
    r = 1.0
    for i in range(j):
        r *= (x - i)
    return r

def main():
    d, n, G, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    k = d * n // (2 * d - 2); nE = d * n // 2
    rng = Rng(seed)
    rows = []
    for gi in range(G):
        adj, Elist = build_regular(n, d, rng)
        E = [(min(u, v), max(u, v)) for (u, v) in Elist]
        assert len(E) == nE, (len(E), nE)
        T3, T4, K4 = rings(adj, n)
        mom = np.zeros(4); cnt = 0
        for comb in itertools.combinations(range(n), k):
            Sset = set(comb)
            e = sum(1 for (u, v) in E if u in Sset and v in Sset)
            cnt += 1; mom[1] += e; mom[2] += e*e; mom[3] += e*e*e
        mom /= cnt
        # U_u^{(j)} brute force over j-edge subsets
        U = {}
        for j in (1, 2, 3):
            hist = {}
            for R in itertools.combinations(range(nE), j):
                vs = set()
                for ei in R:
                    vs.add(E[ei][0]); vs.add(E[ei][1])
                hist[len(vs)] = hist.get(len(vs), 0) + 1
            U[j] = hist
        c = {u: fall(k, u)/fall(n, u) for u in range(2, n+1)}
        fm = {}
        for j in (1, 2, 3):
            fm[j] = math.factorial(j) * sum(cnt_*c[u] for u, cnt_ in U[j].items())
        E3f = fm[3] + 3*fm[2] + fm[1]
        if gi == 0:
            print('edges=%d k=%d m_iso=%d' % (nE, k, n-k))
            for j in (1, 2, 3):
                print('  U^%d hist=%s' % (j, dict(sorted(U[j].items()))))
            print('  analytic U3=%d U4=%d U5=%d U6=%d  (brute %s)' % (
                T3, n*(d*(d-1)*(d-2)//6) + nE*(d-1)**2 - 3*T3,
                n*(d*(d-1)//2)*(nE-3*d+2),
                nE*(nE-1)*(nE-2)//6 - T3 - (n*(d*(d-1)*(d-2)//6) + nE*(d-1)**2 - 3*T3) - n*(d*(d-1)//2)*(nE-3*d+2),
                {u: U[3].get(u, 0) for u in (3, 4, 5, 6)}))
        rows.append(dict(gi=gi, E3=mom[3], E3f=E3f, E1=mom[1], T3=T3, T4=T4, K4=K4))
    A = np.array([[r['T3'], 1.0] for r in rows])
    y = np.array([r['E3'] for r in rows])
    yf = np.array([r['E3f'] for r in rows])
    beta, *_ = np.linalg.lstsq(A, y, rcond=None)
    beta2, *_ = np.linalg.lstsq(A, yf, rcond=None)
    print('measured  E3 ~ T3: slope=%+.6f intercept=%.4f  maxres=%.2e' % (beta[0], beta[1], np.max(np.abs(y - A@beta))))
    print('formula   E3 ~ T3: slope=%+.6f intercept=%.4f  maxres=%.2e' % (beta2[0], beta2[1], np.max(np.abs(yf - A@beta2))))
    print('max |E3 - E3f| over graphs = %.3e  (rel %.2e)' % (np.max(np.abs(y-yf)), np.max(np.abs(y-yf))/np.mean(y)))
    c3, c4, c6 = c[3], c[4], c[6]
    print('analytic dE3/dT3 = 6[c3-3c4+2c6] = 6(%.6f - %.6f + %.6f) = %+.6f' % (c3, 3*c4-2*c6, 0.0, 6*(c3-3*c4+2*c6)))
    print('T3 range: %d..%d (sd %.2f)' % (min(r['T3'] for r in rows), max(r['T3'] for r in rows), np.std([r['T3'] for r in rows])))

if __name__ == '__main__':
    main()
