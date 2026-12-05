r"""r1662_check_factorial.py : verify the factorial-moment identity
  E[(A)_j] = j! * sum_u (k)_u/(n)_u * U_u^{(j)},   U_u^{(j)} = # j-edge subsets spanning u vertices
and locate the T3 dependence of each U_u^{(3)} (analytic: U4 = n*C(d,3)+m(d-1)^2-3*T3,
U5 = n*C(d,2)*(m-3d+2), U3 = T3, U6 = C(m,3)-U3-U4-U5).  One small graph.
usage: r1662_check_factorial.py d n G seed
"""
import sys, itertools, importlib.util, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; rings = sw.rings

def falling(x, j):
    r = 1.0
    for i in range(j):
        r *= (x - i)
    return r

def main():
    d, n, G, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    k = d * n // (2 * d - 2); m = n - k
    rng = Rng(seed)
    for gi in range(G):
        adj, E = build_regular(n, d, rng)
        edges = list(E)
        E = [(min(u, v), max(u, v)) for (u, v) in edges]
        T3, T4, K4 = rings(adj, n)
        # exact moments over k-subsets
        mom = np.zeros(4)
        cnt = 0
        for comb in itertools.combinations(range(n), k):
            Sset = set(comb)
            e = sum(1 for (u, v) in E if u in Sset and v in Sset)
            cnt += 1
            mom[1] += e; mom[2] += e * e; mom[3] += e * e * e
        mom /= cnt
        # U_u^{(j)} for j=1..3 by brute force over j-edge subsets
        U = {}
        for j in (1, 2, 3):
            hist = {}
            for R in itertools.combinations(range(m), j):
                vs = set()
                for ei in R:
                    vs.add(E[ei][0]); vs.add(E[ei][1])
                u = len(vs)
                hist[u] = hist.get(u, 0) + 1
            U[j] = hist
        # factorial moments from U
        for j in (1, 2, 3):
            fm = 0.0
            for u, c in U[j].items():
                fm += c * falling(k, u) / falling(n, u)
            fm *= np.math.factorial(j) if hasattr(np, 'math') else __import__('math').factorial(j)
            print('j=%d  E[(A)_j] from U = %.10f' % (j, fm), end='  ')
            # direct factorial moment
            print('(direct check skipped)')
        # analytic U's
        U3a = T3
        U4a = n * (d * (d - 1) * (d - 2) // 6) + m * (d - 1) ** 2 - 3 * T3
        U5a = n * (d * (d - 1) // 2) * (m - 3 * d + 2)
        U6a = (m * (m - 1) * (m - 2) // 6) - U3a - U4a - U5a
        print('graph %d: T3=%d T4=%d K4=%d' % (gi, T3, T4, K4))
        print('   U3 brute=%d analytic=%d' % (U[3].get(3, 0), U3a))
        print('   U4 brute=%d analytic=%d' % (U[3].get(4, 0), U4a))
        print('   U5 brute=%d analytic=%d' % (U[3].get(5, 0), U5a))
        print('   U6 brute=%d analytic=%d' % (U[3].get(6, 0), U6a))
        # E3 from analytic U + Stirling  x^3 = (x)_3 + 3(x)_2 + (x)_1
        c = {u: falling(k, u) / falling(n, u) for u in range(2, 7)}
        fm3 = 6 * (c[3] * U3a + c[4] * U4a + c[5] * U5a + c[6] * U6a)
        fm2 = 2 * (c[3] * U[2].get(3, 0) + c[4] * U[2].get(4, 0))
        fm1 = c[2] * m
        print('   E3 analytic = %.10f   direct = %.10f' % (fm3 + 3 * fm2 + fm1, mom[3]))
        print('   B_analytic = dE3/dT3 = %.6f' % (6 * (c[3] - 3 * c[4] + 2 * c[6])))
        return

if __name__ == '__main__':
    main()
