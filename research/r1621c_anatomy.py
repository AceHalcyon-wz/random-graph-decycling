# -*- coding: utf-8 -*-
# r1621c_anatomy.py : mixture-form anatomy of the (A4) ratio over component classes.
#   ratio - 1 = sum_c f_c^2 (ratio_c - 1) + 2 sum_{c<c'} f_c f_c' (R_{cc'} - 1),
#   f_c = E X_c / E X_pf,  ratio_c = E X_c^2/(E X_c)^2,  R_{cc'} = E[X_c X_c']/(E X_c E X_c')
import json, sys

def load(path):
    txt = open(path, encoding='utf-8').read()
    i = txt.find('JSON_BEGIN')
    if i < 0: return {}
    j = txt.find('JSON_END', i)
    return json.loads(txt[i + len('JSON_BEGIN'):j])

def table(path, tag):
    D = load(path)
    if not D:
        print('== %s : (no JSON yet)' % tag); return
    print('== %s ==' % tag)
    print(' n  G      EX_pf    ratio-1(se)        C     f1     alpha  ratio_1  R12   win1     winrest  cross12  crossrest  total   meas   resid')
    for key in sorted(D, key=lambda k: int(k[1:])):
        r = D[key]; n = r['n']; ex = r['EX_pf']; tot = r['ratio_pf']; se = r['se']
        EXc = {int(c): v for c, v in r['EXc'].items()}
        rc = {int(c): v[0] for c, v in r['ratio_c'].items()}
        M = {}
        for kk, v in r['M'].items():
            a, b = kk.split(','); M[(int(a), int(b))] = v[0]
        cs = sorted(EXc)
        f = {c: EXc[c] / ex for c in cs}
        R = {k: v / (f[k[0]] * f[k[1]]) for k, v in M.items()}
        win1 = f[1] ** 2 * (rc[1] - 1)
        winrest = sum(f[c] ** 2 * (rc[c] - 1) for c in cs if c > 1)
        cr12 = 2 * f[1] * f[2] * (R.get((1, 2), 1.0) - 1) if 2 in f else 0.0
        crtot = 2 * sum(f[a] * f[b] * (R[(a, b)] - 1) for (a, b) in R if a < b)
        crrest = crtot - cr12
        s = win1 + winrest + crtot
        print('%3d %5d %8.2f  %9.5f(%.5f) %7.4f %6.4f %6.4f %7.4f %5.3f %8.5f %8.5f %8.5f %8.5f %9.5f %9.5f %8.5f'
              % (n, r['graphs'], ex, tot - 1, se, (tot - 1) * n ** 0.5, f[1], 1 - f[1], rc[1],
                 R.get((1, 2), float('nan')), win1, winrest, cr12, crrest, s, tot - 1, s - (tot - 1)))
        print('     f: ' + ' '.join('c%d:%.4f' % (c, f[c]) for c in cs) +
              ' | ratio_c: ' + ' '.join('c%d:%.4f' % (c, rc[c]) for c in cs) +
              ' | R: ' + ' '.join('%s:%.3f' % (kk, v) for kk, v in R.items() if kk[0] != kk[1]))

table('logs/r1621b_class_d4.log', 'd=4, k=2n/3 (CM+swap simple 4-regular)')
table('logs/r1621b_class_d3.log', 'd=3, k=3n/4 (CM+swap simple 3-regular)')


# ---- constant fits (weighted) ----
def fit_const(vals, errs):
    w = [1.0 / (e * e) for e in errs]
    m = sum(v * wi for v, wi in zip(vals, w)) / sum(w)
    sm = (1.0 / sum(w)) ** 0.5
    chi = sum(((v - m) / e) ** 2 for v, e in zip(vals, errs))
    return m, sm, chi, len(vals) - 1

def fits(path, tag):
    D = load(path)
    if not D: return
    ns, C1, eC1, Ct, eCt = [], [], [], [], []
    for key in sorted(D, key=lambda k: int(k[1:])):
        r = D[key]; n = r['n']; r1 = r['ratio_c']['1'][0]; s1 = r['ratio_c']['1'][1]
        ns.append(n); C1.append((r1 - 1) * n ** 0.5); eC1.append(s1 * n ** 0.5)
        Ct.append((r['ratio_pf'] - 1) * n ** 0.5); eCt.append(r['se'] * n ** 0.5)
    m1, s1_, c1, d1 = fit_const(C1, eC1)
    mt, st, ct, dt = fit_const(Ct, eCt)
    print('== %s : constant fits of C=(ratio-1)*sqrt(n) ==' % tag)
    print('   dominant class c=1 : C_1 = %.4f +- %.4f   chi2 = %.2f/%d   point values %s'
          % (m1, s1_, c1, d1, ' '.join('%.3f' % v for v in C1)))
    print('   total              : C   = %.4f +- %.4f   chi2 = %.2f/%d   point values %s'
          % (mt, st, ct, dt, ' '.join('%.3f' % v for v in Ct)))
    print('   ratio C_1/C = %.3f' % (m1 / mt))
    # unweighted log-log index of C_1 and C (free exponent test)
    import math
    if len(ns) >= 3:
        for nm, vals, errs in [('C_1', C1, eC1), ('C', Ct, eCt)]:
            w = [1.0 / (e * e) for e in errs]
            S = sum(w); Sx = sum(wi * math.log(n) for wi, n in zip(w, ns))
            Sy = sum(wi * math.log(v) for wi, v in zip(w, vals))
            Sxx = sum(wi * math.log(n) ** 2 for wi, n in zip(w, ns))
            Sxy = sum(wi * math.log(n) * math.log(v) for wi, n, v in zip(w, ns, vals))
            den = S * Sxx - Sx * Sx
            b = (S * Sxy - Sx * Sy) / den; a = (Sy - b * Sx) / S
            print('   %s free exponent: C ~ n^%.3f  (amp %.4f)' % (nm, b, math.exp(a)))

fits('logs/r1621b_class_d4.log', 'd=4, k=2n/3')
fits('logs/r1621b_class_d3.log', 'd=3, k=3n/4')


def laws(path, tag):
    D = load(path)
    if not D: return
    vals, errs, ns = [], [], []
    for key in sorted(D, key=lambda k: int(k[1:])):
        r = D[key]; n = r['n']; r1 = r['ratio_c']['1'][0]; s1 = r['ratio_c']['1'][1]
        vals.append(r1 - 1); errs.append(s1); ns.append(n)
    m, s, chi, dof = fit_const(vals, errs)
    print('== %s : law tests for the dominant class ==' % tag)
    print('   H_const : ratio_1-1 = %.5f +- %.5f   chi2 = %.2f/%d  (dof=%d)' % (m, s, chi, dof, dof))
    print('   H_sqrt  : (ratio_1-1)*sqrt(n) = const  ->  chi2 = %.2f/%d' % fit_const([v * n ** 0.5 for v, n in zip(vals, ns)], [e * n ** 0.5 for e, n in zip(errs, ns)])[2:4])
    print('   H_const total: chi2 = %.2f/%d' % fit_const([D[k]['ratio_pf'] - 1 for k in sorted(D, key=lambda x: int(x[1:]))],
          [D[k]['se'] for k in sorted(D, key=lambda x: int(x[1:]))])[2:4])

laws('logs/r1621b_class_d4.log', 'd=4')
laws('logs/r1621b_class_d3.log', 'd=3')
