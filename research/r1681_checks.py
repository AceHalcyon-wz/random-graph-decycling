r"""r1681_checks.py : three checks for R1641.
(1) the THIRD constant spectral moment: sum_u u(u-1) U_u is graph-independent at fixed (n,d,j);
    regular-graph formula: n(n-1)C(m,j) - 2n(n-1)C(m-d,j) + 2m C(m-2d+1,j) + (n(n-1)-2m) C(m-2d,j).
(2) the rank bound #\{u\} - 3 against the observed rank ladder (equality check).
(3) U_4^(5) = N5 + 6*N6  (the 5-edge subsets spanning 4 vertices are exactly the K4-e and K4 cases).
usage: r1681_checks.py <json> [...]"""
import json, sys, math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def umin(j):
    u = 1
    while u * (u - 1) // 2 < j:
        u += 1
    return u

def third(n, d, m, j):
    a = n * (n - 1) * math.comb(m, j)
    b = 2 * n * (n - 1) * math.comb(m - d, j)
    c = 2 * m * math.comb(m - 2 * d + 1, j)
    e = (n * (n - 1) - 2 * m) * math.comb(m - 2 * d, j)
    return a - b + c + e

def vrank(M, tol=1e-8):
    Mc = M - M.mean(0)
    s = np.linalg.svd(Mc, compute_uv=False)
    return int((s > tol * max(s[0], 1e-300)).sum())

out = {}
for path in sys.argv[1:]:
    D = json.load(open(path))
    d, n, k, G, m = D['d'], D['n'], D['k'], D['G'], D['m']
    rows = D['rows']
    print('== %s d=%d n=%d G=%d m=%d' % (path, d, n, G, m))
    # (1) three constant spectral moments
    for j in range(1, 6):
        us = list(range(umin(j), 2 * j + 1))
        s0 = [sum(r['U'][j - 1][u] for u in us) for r in rows]
        s1 = [sum(u * r['U'][j - 1][u] for u in us) for r in rows]
        s2 = [sum(u * (u - 1) * r['U'][j - 1][u] for u in us) for r in rows]
        e0 = math.comb(m, j)
        e1 = n * (math.comb(m, j) - math.comb(m - d, j))
        e2 = third(n, d, m, j)
        rng0 = max(s0) - min(s0); rng1 = max(s1) - min(s1); rng2 = max(s2) - min(s2)
        print('   j=%d const-moments: ranges (%.0f, %.0f, %.0f) vs exact (%.0f, %.0f, %.0f)' % (
            j, rng0, rng1, rng2, s0[0] - e0, s1[0] - e1, s2[0] - e2))
    # (2) rank ladder vs bound #cols-3
    lad = []
    for j in range(1, 6):
        us = list(range(umin(j), 2 * j + 1))
        M = np.column_stack([np.array([r['U'][j - 1][u] for r in rows], float) for u in us])
        rk = vrank(M)
        lad.append((j, len(us), rk, len(us) - 3))
        print('   j=%d cols=%d rank=%d bound(cols-3)=%d equal=%s' % (j, len(us), rk, len(us) - 3, rk == max(0, len(us) - 3) if len(us) > 3 else rk == 0))
    # (3) U_4 = N5 + 6 N6
    dev = []
    for r in rows:
        dev.append(r['U'][4][4] - (r['N5'] + 6 * r['N6']))
    print('   U_4^(5) - (N5+6*N6): max|dev| = %d  (N5,N6 = 4-vertex sets with 5,6 induced edges)' % max(abs(x) for x in dev))
    out[path] = dict(d=d, n=n, G=G, m=m, ladder=lad, U4_dev=int(max(abs(x) for x in dev)))
json.dump(out, open('D:/Users/15272/Desktop/AI4MATH/logs/r1681_checks.json', 'w'), indent=1)
print('WROTE logs/r1681_checks.json')
