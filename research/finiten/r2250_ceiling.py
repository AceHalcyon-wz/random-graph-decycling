"""R2250: refined first-moment ceiling for N_{k_max} -- maximality via the
tree/unicyclic split, exact microcanonical entropy of pseudoforests.

Ingredients
-----------
1.  Exact DP for P(N,j) = # pseudoforests on N labelled vertices with j edges
    (every component a tree or unicyclic), from F = exp(C):
        n P(n,j) = sum_k C(n-1,k-1) k [ k^{k-2} P(n-k,j-k+1) + U_k P(n-k,j-k) ]
    with U_k = # connected unicyclic labelled graphs.
2.  Reduced entropy   Sigma(w') = lim_N [ (1/N) log P(N,w'N) - w' log N ]
    claimed  =  -(1-w')log(1-w') + (1-w')(1-log 2).
3.  Ceiling for the annealed first moment of MAXIMUM pseudoforests:
    level  e(A) = w n  (w = kappa w'),  |A| = kappa n,  t = kappa n - w n trees.
    At the entropy saddle the tree components are singletons, so the unicyclic
    part carries  alpha_u n = w n  vertices.
    Maximality  <=>  d_A(v) - t_S(v) >= 2 for all v in B; with singleton trees
    t_S(v) <= (tree neighbours), hence it SUFFICES and is essentially necessary
    that every v in B has >= 2 neighbours in the unicyclic part:
        Pr = 1 - exp(-mu)(1+mu),   mu = c w.
    Ceiling:
      theta(c) = max_{w' in [0,1]}  H(kappa) - c kappa^2/2
                + kappa [ w' log(c kappa) + Sigma(w') ]
                - beta log( 1 - exp(-c kappa w')(1 + c kappa w') )
"""
import math
from fractions import Fraction

import numpy as np


def unicyclic_counts(nmax):
    U = [0] * (nmax + 1)
    for m in range(3, nmax + 1):
        s = 0
        for k in range(3, m + 1):
            s += math.factorial(m) // (2 * math.factorial(m - k)) * m ** (m - k - 1)
        U[m] = s
    return U


def pseudoforest_dp(nmax):
    """P[n][j] exact integers."""
    U = unicyclic_counts(nmax)
    P = [[0] * (nmax + 1) for _ in range(nmax + 1)]
    P[0][0] = 1
    for n in range(1, nmax + 1):
        row = P[n]
        for k in range(1, n + 1):
            ck = math.comb(n - 1, k - 1)
            tr = k ** (k - 2) if k >= 1 else 0      # tree on k labels (k=1 -> 1)
            un = U[k]
            pk = P[n - k]
            for j in range(0, nmax + 1):
                v = 0
                if tr and j - k + 1 >= 0:
                    v += tr * pk[j - k + 1]
                if un and j - k >= 0:
                    v += un * pk[j - k]
                row[j] += ck * v
    return P


def sigma_formula(wp):
    if wp >= 1.0:
        return 0.0
    return -(1 - wp) * math.log(1 - wp) + (1 - wp) * (1 - math.log(2))


def kappa_q(c):
    """kappa_q = 1 - theta_RS(c).  Values from the locked table (doc sec.1)."""
    tab = {3: 0.865201, 4: 0.78711, 6: 0.66548, 8: 0.58118, 10: 0.51630}
    return tab[c]


def ceiling(c, kq, with_maximality=True):
    kappa = kq
    beta = 1 - kappa
    best = (-1e9, None)
    for i in range(1, 2001):
        wp = i / 2000.0
        w = kappa * wp
        val = (-kappa * math.log(kappa) - beta * math.log(beta)
               - c * kappa * kappa / 2.0
               + kappa * (wp * math.log(c * kappa) + sigma_formula(wp)))
        if with_maximality:
            # mean size of a tree component at the saddle: <s> = rho T2'(rho)/T2(rho)
            MS = 1.3612
            alpha_u = kappa - (kappa - w) * MS
            if alpha_u <= 0:
                continue
            mu = c * alpha_u
            pr = 1.0 - math.exp(-mu) * (1.0 + mu)
            if pr <= 0:
                continue
            val += beta * math.log(pr)
        if val > best[0]:
            best = (val, wp)
    return best


if __name__ == "__main__":
    nmax = 60
    P = pseudoforest_dp(nmax)
    print("P(6,6) =", P[6][6], " (expect 3670)", flush=True)
    print("P(4,4) =", P[4][4], " (expect 15)", flush=True)
    print("P(5,5) =", P[5][5], " (expect ?)", flush=True)
    # validate Sigma on the diagonal and off-diagonal
    for wp in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5):
        vals = []
        for N in (30, 40, 50, 60):
            j = int(round(wp * N))
            if P[N][j] <= 0:
                continue
            vals.append((N, math.log(P[N][j]) / N - wp * math.log(N)))
        print(f"w'={wp}: Sigma_emp {[round(v,4) for _,v in vals]} vs formula {sigma_formula(wp):.4f}",
              flush=True)
    print()
    for c in (3, 4, 6, 8, 10):
        kq = kappa_q(c)
        b0 = ceiling(c, kq, with_maximality=False)
        b1 = ceiling(c, kq, with_maximality=True)
        print(f"c={c} kappa={kq:.5f} | ceiling w/o maximality {b0[0]:.4f} at w'={b0[1]:.3f}"
              f" | with maximality {b1[0]:.4f} at w'={b1[1]:.3f}", flush=True)
