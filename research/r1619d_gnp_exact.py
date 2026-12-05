# -*- coding: utf-8 -*-
# r1619d_gnp_exact.py : EXACT edge-channel ratio for the independent-edge model
# (G(n,p), p = 4/(n-1) so that E[m] = 2n = d n / 2 with d = 4), at k = 2n/3.
# Goal: is ratio-1 = C/sqrt(n) a property of the binomial/lattice second-order term
# alone (model independent), with C_toy comparable to the CM value C = 0.2107 +- 0.0084?
# Exact by product structure of independent edges:
#   e(A) = e11 + e12 + e1,  e(B) = e11 + e21 + e2,
#   e11 ~ Bin(C(r,2),p) shared, e12,e21 ~ Bin(r(k-r),p), e1,e2 ~ Bin(C(k-r,2),p).
from math import lgamma, log, log1p, exp
import json, sys, time

def lcomb(N, x):
    return lgamma(N + 1) - lgamma(x + 1) - lgamma(N - x + 1)

def lbin(N, x, logp, logq):
    return lcomb(N, x) + x * logp + (N - x) * logq

def lsum(terms):
    m = max(terms)
    if m == float('-inf'): return m
    return m + log(sum(exp(t - m) for t in terms))

def run(n, k=None):
    t0 = time.time()
    if k is None: k = 2 * n // 3
    p = 4.0 / (n - 1)
    logp, logq = log(p), log1p(-p)
    logCnk = lcomb(n, k)
    # cache binomial log pmfs we need
    def S_log(jmax, a, b):
        # log pmf of Bin(a,p)+Bin(b,p) at 0..jmax
        out = []
        for j in range(jmax + 1):
            lo = max(0, j - b); hi = min(a, j)
            if lo > hi: out.append(float('-inf')); continue
            out.append(lsum([lbin(a, e, logp, logq) + lbin(b, j - e, logp, logq) for e in range(lo, hi + 1)]))
        return out
    ratios = []; logW = []; logp2 = []; rho_out = {}
    logp0 = None
    for r in range(max(0, 2 * k - n), k + 1):
        n11 = r * (r - 1) // 2
        m = k - r
        a = r * m              # cross-block edges (A\B | A cap B)
        b = m * (m - 1) // 2   # inside A\B
        S_logv = S_log(k, a, b)            # log P[S = j] for j = 0..k
        # log p0 = P[e(A)=k] = sum_{e11} Bin(n11,e11) S(k-e11)
        lp0 = lsum([lbin(n11, e, logp, logq) + S_logv[k - e] for e in range(0, min(n11, k) + 1)])
        # log p2(r) = sum_{e11} Bin(n11,e11) S(k-e11)^2
        lp2 = lsum([lbin(n11, e, logp, logq) + 2 * S_logv[k - e] for e in range(0, min(n11, k) + 1)])
        if logp0 is None: logp0 = lp0
        w = lcomb(k, r) + lcomb(n - k, k - r)
        logW.append(w); logp2.append(lp2)
        rho_out[r] = round(exp(lp2 - 2 * lp0), 4) if lp2 - 2 * lp0 < 700 else float('inf')
    lognum = lsum([logW[i] + logp2[i] for i in range(len(logW))])
    logratio = lognum - (logCnk + 2 * logp0)
    ratio = exp(logratio)
    return dict(n=n, k=k, p=round(p, 5), ratio=round(ratio, 6),
                C=round((ratio - 1) * n ** 0.5, 4), p0=float('%.4e' % exp(logp0)),
                EX=float('%.2f' % exp(logp0 + logCnk)), rho=rho_out, secs=round(time.time() - t0, 1))

def main():
    plan = [int(x) for x in sys.argv[1:]] or [12, 15, 18, 21, 24, 27, 30, 36, 45, 60, 80, 100, 150, 200]
    out = {}
    for n in plan:
        r0 = run(n)
        out['n%d' % n] = r0
        print('n=%d k=%d ratio=%.6f  C=(ratio-1)sqrt(n)=%.4f  p0=%.3e EX=%.2f  %.1fs'
              % (n, r0['k'], r0['ratio'], r0['C'], r0['p0'], r0['EX'], r0['secs']), flush=True)
        print('   rho: ' + ' '.join('%d:%.3f' % (r, v) for r, v in sorted(r0['rho'].items())), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN'); print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != 'rho'} for k, v in out.items()})); print('JSON_END')

if __name__ == '__main__':
    main()
