# -*- coding: utf-8 -*-
"""R1744: exponential rate of the degree-deficit upper bound on N_{k_max}.

R1743-A: for A a pseudoforest and B = V \\ A,
    e(G[A]) = e(G) - sum_{b in B} deg_G(b) + e(G[B]),
so  e(G[A]) <= |A|  <=>  sum_B deg - e(G[B]) >= e(G) - |A|.
At |A| = k the two candidate sets are therefore *identical*:
    {B : |B| = n-k, sum_B deg - e(G[B]) >= e(G)-k} = {A : |A| = k, e(G[A]) <= k}.
Hence the bound of R1743-A is exactly the "one-subset relaxation"
    N_k <= #{A : |A| = k, e(G[A]) <= k} .

This script
 (i)  gates that identity by brute force on small graphs;
 (ii) evaluates the exact first-moment (large-deviation) rate of that count on
      G(n,c/n) and compares it with a direct binomial evaluation;
 (iii) reports the critical slack: how much the constraint e(A) <= |A| would
      have to be tightened for the relaxation to have rate 0.

Rate.  For |A| = kappa n and e(A) = w n the expected count has rate
    Phi(kappa,w) = H(kappa) + w*log(e*kappa^2*c/(2w)) - c*kappa^2/2 .
d/dw Phi = log(kappa^2 c/(2w)), so Phi is concave in w with maximum at
    w* = kappa^2 c / 2   (= E e(A)/n for a uniform kappa n-set),
and the count with e(A) <= w n is dominated by the largest admissible w, i.e.
    Phi_c(kappa) = Phi(kappa, min(kappa, w*)).
For kappa >= 2/c this is  Phi(kappa,kappa)=H(kappa)+kappa*log(e*kappa*c/2)-c*kappa^2/2.
"""
from __future__ import annotations
import json, math, os
import itertools, random
from math import comb, log, exp, lgamma

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')

THETA = {1.5: 0.01339, 2.0: 0.04925, 3.0: 0.13480, 4.0: 0.21289,
         6.0: 0.33452, 8.0: 0.41882, 10.0: 0.48370}


def H(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * log(x) - (1 - x) * log(1 - x)


def phi(kappa, w, c):
    if w <= 0.0:
        return H(kappa) - c * kappa * kappa / 2.0
    return H(kappa) + w * log(math.e * kappa * kappa * c / (2.0 * w)) - c * kappa * kappa / 2.0


def phi_sup(kappa, c):
    w = min(kappa, kappa * kappa * c / 2.0)
    return phi(kappa, w, c), w


def critical_w(kappa, c, lo=1e-8):
    """largest w <= min(kappa,w*) with Phi(kappa,w) <= 0 (Phi increasing there)."""
    hi = min(kappa, kappa * kappa * c / 2.0)
    if phi(kappa, hi, c) <= 0.0:
        return float('nan')
    a, b = lo, hi
    for _ in range(200):
        m = 0.5 * (a + b)
        if phi(kappa, m, c) < 0.0:
            a = m
        else:
            b = m
    return 0.5 * (a + b)


# ---------------------------------------------------------------- gate (i)
def brute_identity(nmax=7, seed=11):
    rng = random.Random(seed)
    bad = tot = 0
    for n in range(3, nmax + 1):
        allpairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
        for _ in range(30):
            m = rng.randrange(n - 1, min(len(allpairs), 2 * n) + 1)
            es = rng.sample(allpairs, m)
            deg = [0] * n
            for (u, v) in es:
                deg[u] += 1
                deg[v] += 1

            def is_pf(A):
                sA = set(A)
                par = {x: x for x in sA}

                def find(x):
                    while par[x] != x:
                        par[x] = par[par[x]]
                        x = par[x]
                    return x
                ins = [(u, v) for (u, v) in es if u in sA and v in sA]
                for (u, v) in ins:
                    ru, rv = find(u), find(v)
                    if ru != rv:
                        par[ru] = rv
                vv, ee = {}, {}
                for x in sA:
                    r = find(x)
                    vv[r] = vv.get(r, 0) + 1
                for (u, v) in ins:
                    r = find(u)
                    ee[r] = ee.get(r, 0) + 1
                return all(ee.get(r, 0) <= vv[r] for r in vv)

            kmax = -1
            for r in range(n, -1, -1):
                if any(is_pf(A) for A in itertools.combinations(range(n), r)):
                    kmax = r
                    break
            cA = 0
            for A in itertools.combinations(range(n), kmax):
                sA = set(A)
                eA = sum(1 for (u, v) in es if u in sA and v in sA)
                cA += (eA <= kmax)
            cB = 0
            for B in itertools.combinations(range(n), n - kmax):
                sB = set(B)
                eB = sum(1 for (u, v) in es if u in sB and v in sB)
                cB += (sum(deg[b] for b in B) - eB >= m - kmax)
            tot += 1
            bad += (cA != cB)
    return dict(cases=tot, mismatches=bad)


# ------------------------------------------------------ numeric check of rate
def check_rate(n, c):
    kappa = 1.0 - THETA[c]
    k = int(round(kappa * n))
    kap = k / n
    wstar = kap * kap * c / 2.0
    wdom = min(kap, wstar)          # dominant edge density of the constrained count
    jmax = int(math.floor(kap * n + 1e-9))
    j0 = int(round(wdom * n))
    M = comb(k, 2)
    p = c / n

    def logpmf(j):
        if j < 0 or j > M:
            return -1e300
        if j == 0:
            return M * log(1 - p)
        if j == M:
            return M * log(p)
        return (lgamma(M + 1) - lgamma(j + 1) - lgamma(M - j + 1)
                + j * log(p) + (M - j) * log(1 - p))

    lo = max(0, j0 - 60)
    hi = min(jmax, j0 + 60)
    logs = [logpmf(j) for j in range(lo, hi + 1)]
    mx = max(logs)
    lp = mx + log(sum(exp(x - mx) for x in logs))
    tot = lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) + lp
    pred = n * phi_sup(kap, c)[0]
    return dict(n=n, c=c, k=k, kappa=kap, w_dom=wdom, logE=tot, nPhi=pred,
                ratio=tot / pred, diff=tot - pred)


def main():
    rep = {}
    rep['gate_identity'] = brute_identity()
    print('gate (identity of the two counting sides):', rep['gate_identity'], flush=True)

    checks = [(200, 3.0), (800, 3.0), (400, 4.0), (800, 4.0),
              (600, 1.5), (2000, 1.5), (320, 10.0), (800, 10.0)]
    rep['numeric_rate_check'] = [check_rate(n, c) for (n, c) in checks]
    for r in rep['numeric_rate_check']:
        print('  c=%-4.1f n=%-5d  logE=%10.4f   n*Phi=%10.4f   ratio=%.5f  diff=%.3f'
              % (r['c'], r['n'], r['logE'], r['nPhi'], r['ratio'], r['diff']), flush=True)

    rows = []
    for c, th in sorted(THETA.items()):
        kap = 1.0 - th
        val, w = phi_sup(kap, c)
        wc = critical_w(kap, c)
        rows.append(dict(c=c, theta_RS=th, kappa_q=kap, Phi=val, w_star=w,
                         H_kappa=H(kap), critical_w=wc,
                         critical_slack=kap - wc,
                         gain_vs_binom=H(kap) - val))
        print('c=%-4g kappa_q=%.5f  Phi=%.4f  H(kappa)=%.4f  gain_vs_binom=%.4f'
              '  crit_w=%.4f (tighten by %.4f n edges)'
              % (c, kap, val, H(kap), H(kap) - val, wc, kap - wc), flush=True)
    rep['rate_table'] = rows
    rep['gap24_c3'] = 0.24374

    tighten = []
    for c in (3.0, 4.0, 6.0):
        kap = 1.0 - THETA[c]
        row = dict(c=c, kappa=kap, points=[])
        for eps in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.55):
            w = kap - eps
            if w <= 0:
                continue
            row['points'].append(dict(eps=eps, w=w, Phi=phi(kap, w, c)))
        tighten.append(row)
    rep['tightening'] = tighten
    print('tightening the constraint to e(A) <= (kappa-eps) n  (rate must reach 0):')
    for r in tighten:
        print('  c=%-3g ' % r['c'] + '  '.join('eps=%.2f:%.3f' % (q['eps'], q['Phi'])
                                               for q in r['points']), flush=True)

    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1744_deficit_rate.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
