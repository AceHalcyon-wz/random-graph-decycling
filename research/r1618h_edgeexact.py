# -*- coding: utf-8 -*-
# r1618h_edgeexact.py : EXACT edge-channel (A4) formula in the pairing model.
# Block sizes R=r, S=T=k-r, U=n-2k+r; stub counts 4|.|.  A uniform random perfect
# matching of 4n stubs has colour-pair counts n_ab with
#   P(N) = [ prod_a (N_a)! / ( prod_{a<b} n_ab! * prod_a 2^{n_aa} n_aa! ) ] / (4n-1)!!
# Edge channel: p_e(r) = P[e(A1)=k, e(A2)=k] where e(A1)=n_RR+n_RS+n_SS, e(A2)=n_RR+n_RT+n_TT.
# Single: p_e0 = P[e(A)=k] (2 blocks). Exact sum over 4 free integer parameters.
import json, sys
from math import lgamma, log, exp, comb

L2 = log(2.0)

def log_double_fact(n):
    # log((4n-1)!!) = lgamma(4n+1) - 2n log2 - lgamma(2n+1)
    return lgamma(4 * n + 1) - 2 * n * L2 - lgamma(2 * n + 1)

def p_single(n, k):
    # 2 blocks: A (4k stubs), C (4(n-k)); y = n_AC, x = n_AA, z = n_CC
    logden = log_double_fact(n)
    y = 4 * k - 2 * k   # e(A) = k  <=> x = k <=> y = 4k - 2k
    x = k
    z = (4 * (n - k) - y) // 2
    if y < 0 or z < 0: return 0.0
    lp = (lgamma(4 * k + 1) + lgamma(4 * (n - k) + 1)
          - lgamma(x + 1) - lgamma(y + 1) - lgamma(z + 1)
          - x * L2 - z * L2 - logden)
    return exp(lp)

def p_joint(n, k, r):
    s = k - r; u = n - 2 * k + r
    if u < 0 or s < 0: return 0.0
    logden = log_double_fact(n)
    base = (lgamma(4 * r + 1) + 2 * lgamma(4 * s + 1) + lgamma(4 * u + 1) - logden)
    tot = 0.0; terms = []
    for a in range(0, min(r, k) + 1):              # n_RR
        for b in range(0, 4 * r - 2 * a + 1):      # n_RS
            e1 = k - a - b                          # n_SS
            if e1 < 0 or e1 > 4 * s // 2 + 1: continue
            for c in range(0, 4 * r - 2 * a - b + 1):  # n_RT
                h = k - a - c                        # n_TT
                if h < 0: continue
                d = 4 * r - 2 * a - b - c            # n_RU
                if d < 0: continue
                # remaining: f = n_ST, g = n_SU, i = n_TU, j = n_UU
                # (ii) 2e + b + f + g = 4s  -> f + g = 4s - 2e - b
                rem2 = 4 * s - 2 * e1 - b
                rem3 = 4 * s - 2 * h - c
                if rem2 < 0 or rem3 < 0: continue
                for f in range(0, min(rem2, rem3) + 1):   # n_ST
                    g = rem2 - f
                    i = rem3 - f
                    if g < 0 or i < 0: continue
                    rem4 = 4 * u - d - g - i
                    if rem4 < 0 or rem4 % 2: continue
                    j = rem4 // 2
                    lp = (base - lgamma(a + 1) - lgamma(b + 1) - lgamma(c + 1) - lgamma(d + 1)
                          - lgamma(e1 + 1) - lgamma(f + 1) - lgamma(g + 1)
                          - lgamma(h + 1) - lgamma(i + 1) - lgamma(j + 1)
                          - (a + e1 + h + j) * L2)
                    tot += exp(lp)
    return tot

def main():
    out = {}
    for n in (12, 15, 18, 21):
        k = 2 * n // 3
        p0e = p_single(n, k)
        prof = {}
        for r in range(max(0, 2 * k - n), k + 1):
            pe = p_joint(n, k, r)
            prof[r] = dict(pe=pe, rho=(pe / (p0e * p0e) if p0e > 0 else None))
        out[n] = dict(k=k, p_e0=p0e, prof={str(r): v for r, v in prof.items()})
        print('n=%d k=%d  p_e0=%.6e' % (n, k, p0e), flush=True)
        print('   rho_e(exact): ' + ' '.join('%d:%.4f' % (r, prof[r]['rho']) for r in sorted(prof) if prof[r]['rho'] is not None), flush=True)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
