r"""r1664_closed.py : closed-form test for the moment hierarchy.
(1) E3 = A(n,d) + B(n,d) T3 with B = 6[c3-3c4+3c5-c6], verified at machine precision
    from the exact U^{(3)} profiles.
(2) E4 = E[(A)_4] + 7E[(A)_3] + 6E[(A)_2] + E[(A)_1]; test whether E4 is affine in
    (T3,T4) (i.e. whether U^{(4)}_u for u=5..8 are affine in T3,T4).
usage: r1664_closed.py [glob]
"""
import glob, json, sys, math
import numpy as np

def fall(x, j):
    r = 1.0
    for i in range(j):
        r *= (x - i)
    return r

def ols_report(y, cols, names):
    n = len(y)
    X = np.column_stack([np.ones(n)] + cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    rms = float(np.sqrt(np.mean(r * r))); mx = float(np.max(np.abs(r)))
    return dict(beta=[float(b) for b in beta], rms=rms, maxabs=mx,
                rms_rel=rms / float(np.sqrt(np.mean(y * y))),
                maxabs_rel=mx / float(np.sqrt(np.mean(y * y))))

def main():
    pat = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1663_d*.json'
    files = sorted(glob.glob(pat))
    out = []
    print('%-4s %-3s %5s | %-11s %-11s %-11s | %-10s %-10s | %s' % (
        'd', 'n', 'G', 'B_formula', 'B_fit', 'B_asym', 'E4res(T3)', 'E4res(T3T4)', 'U4 closure'))
    for f in files:
        D = json.load(open(f))
        d, n, k, nE, rows = D['d'], D['n'], D['k'], D['nE'], D['rows']
        c = {u: fall(k, u) / fall(n, u) for u in range(2, n + 1)}
        G = len(rows)
        T3 = np.array([r['T3'] for r in rows], float)
        T4 = np.array([r['T4'] for r in rows], float)
        K4 = np.array([r['K4'] for r in rows], float)
        E1 = np.array([r['E1'] for r in rows]); E2 = np.array([r['E2'] for r in rows])
        E3 = np.array([r['E3'] for r in rows]); E4 = np.array([r['E4'] for r in rows])
        # ---- identity check of E3 from U^{(3)} profile
        pred3 = np.zeros(G)
        for gi, r in enumerate(rows):
            U = {int(u): v for u, v in r['U3'].items()}
            adj2 = n * (d * (d - 1) // 2)
            dis2 = nE * (nE - 1) // 2 - adj2
            fm1 = c[2] * nE
            fm2 = 2 * (c[3] * adj2 + c[4] * dis2)
            fm3 = 6 * sum(c[u] * v for u, v in U.items())
            pred3[gi] = fm3 + 3 * fm2 + fm1
        id3 = float(np.max(np.abs(pred3 - E3)))
        # ---- formula B and fit
        Bf = 6 * (c[3] - 3 * c[4] + 3 * c[5] - c[6])
        x = k / n
        Basym = 6 * x ** 3 * (1 - x) ** 3
        fit3 = ols_report(E3, [T3], ['T3'])
        # ---- E4: exact from U^{(4)} profile, then affine tests
        pred4 = np.zeros(G)
        for gi, r in enumerate(rows):
            U4 = {int(u): v for u, v in r['U4'].items()}
            fm4 = 24 * sum(c[u] * v for u, v in U4.items())
            pred4[gi] = fm4 + 7 * pred3[gi] - 3 * 0  # placeholder replaced below
        # recompute E4 from profiles properly (needs all factorial moments)
        pred4 = np.zeros(G)
        for gi, r in enumerate(rows):
            U3 = {int(u): v for u, v in r['U3'].items()}
            U4 = {int(u): v for u, v in r['U4'].items()}
            adj2 = n * (d * (d - 1) // 2)
            dis2 = nE * (nE - 1) // 2 - adj2
            fm1 = c[2] * nE
            fm2 = 2 * (c[3] * adj2 + c[4] * dis2)
            fm3 = 6 * sum(c[u] * v for u, v in U3.items())
            fm4 = 24 * sum(c[u] * v for u, v in U4.items())
            # A^4 = (A)_4 + 7(A)_3 + 6(A)_2 + (A)_1
            pred4[gi] = fm4 + 6 * fm3 + 7 * fm2 + fm1
        id4 = float(np.max(np.abs(pred4 - E4)))
        r4a = ols_report(E4, [T3], ['T3'])
        r4b = ols_report(E4, [T3, T4], ['T3', 'T4'])
        r4c = ols_report(E4, [T3, T4, K4], ['T3', 'T4', 'K4'])
        # U4 profile closure: fit each U_u^{(4)} on (T3,T4,K4)
        clo = []
        for u in sorted({int(u) for r in rows for u in r['U4']}):
            y = np.array([r['U4'].get(str(u), 0) for r in rows], float)
            rr = ols_report(y, [T3, T4, K4], ['T3', 'T4', 'K4'])
            clo.append((u, rr['maxabs'], rr['maxabs_rel'], rr['beta']))
        out.append(dict(d=d, n=n, G=G, Bf=Bf, Basym=Basym, fit3=fit3, id3=id3,
                        id4=id4, r4=[r4a, r4b, r4c], U4clo=clo,
                        T3sd=float(np.std(T3)), T4sd=float(np.std(T4)),
                        E4sd=float(np.std(E4)), E4mean=float(np.mean(E4))))
        print('%-4d %-3d %5d | %-11.6f %-11.6f %-11.6f | %-10.2e %-10.2e | %s' % (
            d, n, G, Bf, fit3['beta'][1], Basym, r4a['maxabs'], r4b['maxabs'],
            ' '.join('u%d:%.1e' % (u, mx) for (u, mx, _, _) in clo)), flush=True)
        print('        [check] |E3-profiles|max=%.2e  |E4-profiles|max=%.2e  B_fit_err=%.2e  T3sd=%.2f T4sd=%.2f E4sd=%.3f' % (
            id3, id4, abs(fit3['beta'][1] - Bf), np.std(T3), np.std(T4), np.std(E4)), flush=True)
        print('        [E3 fit] intercept=%.4f  res=%.2e  | [E4 (T3,T4)] beta=%s  res=%.2e' % (
            fit3['beta'][0], fit3['maxabs'], ' '.join('%+.6f' % b for b in r4b['beta']), r4b['maxabs']), flush=True)
    json.dump(out, open('logs/r1664_closed.json', 'w'))
    print('WROTE logs/r1664_closed.json')

if __name__ == '__main__':
    main()
