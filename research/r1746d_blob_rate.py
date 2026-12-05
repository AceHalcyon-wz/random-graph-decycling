# -*- coding: utf-8 -*-
"""R1746-D: first-moment rate of connected unicyclic *induced* subgraphs.

Exact count (classical): u_N = N!/(2N) * sum_{j=0}^{N-3} N^j / j!  (connected
unicyclic labelled graphs on N vertices; u_4 = 15).  Hence
    (1/n) log E#{S : |S| = s n, G[S] connected unicyclic}
        -> Xi_blob_c(s) = H(s) + s log(s c) - c s^2 / 2 .
This is verified against the exact binomial/labelled count at moderate n, and
Xi_blob_3(s) is tabulated: it is strictly positive on the observed giant-blob
size range 0.35..0.84 and vanishes at s = 0.90138.
"""
from __future__ import annotations
import json, os
from math import log, lgamma, exp

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def H(x):
    return -x * log(x) - (1 - x) * log(1 - x) if 0.0 < x < 1.0 else 0.0


def xi_blob(s, c):
    return H(s) + s * log(s * c) - c * s * s / 2.0


def log_u(N):
    logs = [j * log(N) - lgamma(j + 1) for j in range(0, N - 2)]
    m = max(logs)
    return lgamma(N + 1) - log(2 * N) + m + log(sum(exp(x - m) for x in logs))


def exact_logE(n, c, N):
    p = c / n
    return (lgamma(n + 1) - lgamma(N + 1) - lgamma(n - N + 1)
            + log_u(N) + N * log(p) + (N * (N - 1) / 2 - N) * log(1 - p))


def main():
    rep = {}
    # sanity: u_N exact values
    for N in (3, 4, 5, 6):
        logs = [j * log(N) - lgamma(j + 1) for j in range(0, N - 2)]
        m = max(logs)
        u = exp(lgamma(N + 1) - log(2 * N) + m + log(sum(exp(x - m) for x in logs)))
        print('u_%d = %.4f' % (N, u), flush=True)
        rep.setdefault('u_exact', {})[N] = u

    rows = []
    for (n, c, s) in [(200, 3.0, 0.5), (400, 3.0, 0.5), (600, 3.0, 0.8),
                      (400, 3.0, 0.8), (300, 3.0, 0.4), (500, 4.0, 0.6)]:
        N = int(round(s * n))
        ss = N / n
        le = exact_logE(n, c, N) / n
        rows.append(dict(n=n, c=c, s=ss, logE=le, xi=xi_blob(ss, c), diff=le - xi_blob(ss, c)))
        print('n=%-4d c=%.1f s=%.2f  logE/n=%.4f  xi_blob=%.4f  diff=%+.3f'
              % (n, c, ss, le, xi_blob(ss, c), le - xi_blob(ss, c)), flush=True)
    rep['rows'] = rows

    tab = []
    print('\nXi_blob at c=3:')
    for s in (0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.85, 0.88, 0.90, 0.92, 0.95):
        tab.append(dict(s=s, xi=xi_blob(s, 3.0)))
        print('  s=%.2f  xi=%+.4f' % (s, xi_blob(s, 3.0)), flush=True)
    rep['table_c3'] = tab

    lo, hi = 0.80, 0.999
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if xi_blob(m, 3.0) > 0:
            lo = m
        else:
            hi = m
    rep['s_dagger_c3'] = 0.5 * (lo + hi)
    print('\nXi_blob_3 zero: s_dagger = %.5f' % rep['s_dagger_c3'])

    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1746d_blob_rate.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
