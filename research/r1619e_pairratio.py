# -*- coding: utf-8 -*-
# r1619e_pairratio.py : EXACT edge-channel ratio in the PAIRING model (d-regular multigraph,
# uniformly random perfect matching of 4n stubs), at k = 2n/3.  Uses the exact 4-block
# formula p_joint(n,k,r) = P[e(A1)=e(A2)=k] and p_single = P[e(A)=k] from r1618h_edgeexact.py.
#   ratio_e = sum_r W'(r) p_joint(r) / (C(n,k) p_single^2),  W'(r)=C(k,r)C(n-k,k-r).
# Question: does ratio_e-1 = C_pair/sqrt(n) hold with C_pair of the same order as the simple
# graph's C = 0.2107 +- 0.0084, and as the simple-graph edge channel's ratio_e(n)?  If yes the
# sqrt(n) law lives in the degree-constrained (hypergeometric) edge channel + lattice sum,
# simplicity conditioning only shifting the O(1) level (R1618(iii)).
import json, sys, time
from math import comb, lgamma, log, exp
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from r1618h_edgeexact import p_single, p_joint

def run(n, verbose=True):
    t0 = time.time()
    k = 2 * n // 3
    p0 = p_single(n, k)
    logW = []; logP = []
    prof = {}
    for r in range(max(0, 2 * k - n), k + 1):
        pe = p_joint(n, k, r)
        if pe <= 0: continue
        w = comb(k, r) * comb(n - k, k - r)
        logW.append(log(w)); logP.append(log(pe))
        prof[r] = dict(pe=pe, rho=pe / (p0 * p0))
    m = max(logW)
    num = exp(m) * sum(exp(logW[i] - m + logP[i]) for i in range(len(logW)))
    ratio = num / (comb(n, k) * p0 * p0)
    res = dict(n=n, k=k, p_e0=p0, EX_e=comb(n, k) * p0, ratio_e=ratio,
               C=(ratio - 1) * n ** 0.5, secs=round(time.time() - t0, 1),
               rho={r: round(v['rho'], 4) for r, v in prof.items()})
    if verbose:
        print('n=%d k=%d p_e0=%.4e EX_e=%.2f ratio_e=%.5f  C=(ratio-1)sqrt(n)=%.4f  %.1fs'
              % (n, k, p0, res['EX_e'], ratio, res['C'], res['secs']), flush=True)
        print('   rho_e: ' + ' '.join('%d:%.3f' % (r, v['rho']) for r, v in sorted(prof.items())), flush=True)
    return res

def main():
    plan = [int(x) for x in sys.argv[1:]] or [12, 15, 18, 21, 24, 27, 30]
    out = {}
    for n in plan:
        out['n%d' % n] = run(n)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
