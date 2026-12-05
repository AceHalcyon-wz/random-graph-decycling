r"""r1685_u6shape.py : (a) fix the rank-bound computation (rank WITHOUT centering for the constraint rows),
(b) shape of the three missing directions of the j=6 spectrum relative to the nine standard coordinates,
(c) test the Pascal-row-6 hypothesis (0,0,1,6,15,20,15,6,1) on u=4..12.
usage: r1685_u6shape.py outjson"""
import sys, json, glob
import numpy as np, math
sys.stdout.reconfigure(encoding='utf-8')
COORD = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']

def matrank(M, tol=1e-8):
    s = np.linalg.svd(np.asarray(M, float), compute_uv=False)
    if s.size == 0 or s[0] <= 0: return 0
    return int((s > tol * s[0]).sum())

def vrank(M, tol=1e-8):
    Mc = M - M.mean(0)
    return matrank(Mc, tol)

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'D:/Users/15272/Desktop/AI4MATH/logs/r1685_u6shape.json'
    res = {}
    for p in sorted(glob.glob('D:/Users/15272/Desktop/AI4MATH/logs/r1683_*.json')):
        D = json.load(open(p)); d, n, G, m = D['d'], D['n'], D['G'], D['m']
        R = D['rows']
        US = np.array([[r['U'][5][u] for u in range(4, 13)] for r in R], float)
        co = np.array([[r[c] for c in COORD] for r in R], float)
        E6 = np.array([r['F'][5] for r in R], float)
        us = list(range(4, 13))
        var = US.var(0)
        nz = [i for i in range(9) if var[i] > 0]
        # (a) correct bound: 3 constant moments + structural-zero rows, rank WITHOUT centering
        rowsC = [[1.0] * 9, [float(u) for u in us], [float(u * (u - 1)) for u in us]]
        rowsC += [[1.0 if i == z else 0.0 for i in range(9)] for z in range(9) if var[z] == 0]
        bnd = 9 - matrank(np.array(rowsC))
        rU = vrank(US)
        print('== %s d=%d n=%d G=%d m=%d' % (p.split('/')[-1], d, n, G, m))
        print('   structural zeros u=%s ; rank(U6)=%d ; bound=%d ; equals=%s' % (
            [us[z] for z in range(9) if var[z] == 0], rU, bnd, rU == bnd))
        # overlap with coords span
        X = np.column_stack([np.ones(G), co])
        B, *_ = np.linalg.lstsq(X, US, rcond=None)
        Res = US - X @ B
        # per-column relative residual (max abs)
        colrel = [float(np.abs(Res[:, i]).max() / max(np.abs(US[:, i]).max(), 1e-300)) for i in range(9)]
        print('   per-column rel residual vs (1,coords):', {us[i]: '%.2e' % colrel[i] for i in range(9)})
        # SVD of residual (only nonzero columns)
        Rn = Res[:, nz]
        Un, s, Vt = np.linalg.svd(Rn, full_matrices=False)
        keep = s > 1e-8 * max(s[0], 1e-300)
        dirs = []
        for k in range(int(keep.sum())):
            v = np.zeros(9); v[nz] = Vt[k]
            if v.sum() < 0: v = -v
            dirs.append(v)
            print('   dir%d var=%.3e loadings u=4..12: %s' % (k + 1, s[k] ** 2, ['%+.4f' % x for x in v]))
        # (c) Pascal-row-6 hypothesis and neighbours
        pascal = np.zeros(9)
        for i in range(7):
            pascal[2 + i] = math.comb(6, i)   # u=6..12
        pascal = pascal / np.linalg.norm(pascal)
        print('   Pascal row6 (0,0,1,6,15,20,15,6,1) cos-angle with each dir:', [
            '%.4f' % abs(float(dirs[k] @ pascal)) for k in range(len(dirs))])
        res[p] = dict(d=d, n=n, G=G, m=m, zero=[us[z] for z in range(9) if var[z] == 0], rank=rU, bound=bnd,
                      colrel=colrel, sv=[float(x) for x in s], dirs=[d.tolist() for d in dirs])
    json.dump(res, open(out, 'w'), indent=1)
    print('WROTE', out)

if __name__ == '__main__':
    main()
