"""R1715 auxiliary computations.

(A) Scale fragility of the naive orientation encoding.
    R1714 gives, for a pseudoforest A,  m(A) = prod_{tree C}|C| * 2^{u(A)}.
    At the physical point the measure concentrates on near-maximal A, and every tree component
    of G is kept whole, so the multiplicity acquires the deterministic per-vertex constant

        sigma(c) := sum_{k>=1} [ (c k)^{k-1} / (k * k!) ] e^{-c k} log k ,

    which is the expected number of tree components of size k per vertex (Cayley count)
    weighted by log k.  Then  (1/n) log prod_{tree C}|C| -> sigma(c)  in probability.
    sigma(c) > 0 means the naive encoding distorts the count by e^{Theta(n)}, hence cannot
    transport any e^{o(n)}-scale statement.

(B) The "parity window" lemma used inside the ETH refutation: a degree-(R-1) polynomial
    agreeing with (-1)^j on R consecutive integers; the mismatch probability under
    Bin(Q,p) is a binomial tail.  We verify the tail bound numerically (Chernoff form).

    STATEMENT. For Q >= 1, p in [0,1], R >= 1 there is a polynomial f of degree <= R-1 with
        f(j) = (-1)^j   for every integer j in some window I of R consecutive integers
    (Lagrange interpolation on I).  If W ~ Bin(Q,p) and I is chosen to contain round(Qp),
    then P[f(W) != (-1)^W] = P[W not in I] <= 2 exp(-R^2/(8Q)).
"""

import math

import numpy as np


def sig_term(c, k):
    """(c k)^{k-1}/(k k!) e^{-c k} log k, evaluated in log space."""
    if k < 2:
        return 0.0
    lg = (k - 1) * math.log(c * k) - math.log(k) - math.lgamma(k + 1) - c * k + math.log(math.log(k))
    return math.exp(lg) if lg > -745 else 0.0


def den_term(c, k):
    """(c k)^{k-1}/k! e^{-c k}: per-vertex number of vertices in tree comps of size k."""
    lg = (k - 1) * math.log(c * k) - math.lgamma(k + 1) - c * k
    return math.exp(lg) if lg > -745 else 0.0


def sigma(c, kmax=2000):
    tot = 0.0
    for k in range(2, kmax + 1):
        t = sig_term(c, k)
        tot += t
        if k > 40 and t < 1e-20:
            break
    return tot


def check_cayley_density(c, kmax=2000):
    return sum(den_term(c, k) for k in range(1, kmax + 1))


def interp_sign_window(R, centre):
    """Degree R-1 polynomial f with f(j) = (-1)^j on the R integers centre..centre+R-1,
    represented by its values (we only ever evaluate on the window, so we return the set)."""
    return set(range(centre, centre + R))


def parity_window_gate():
    print("=" * 74)
    print("(B) parity-window lemma: mismatch probability vs Chernoff bound 2exp(-R^2/(8Q))")
    rng = np.random.default_rng(20261027)
    for Q in (100, 400, 1600):
        for frac in (0.10, 0.20, 0.40):
            R = max(2, int(round(frac * Q)))
            p = 0.497
            centre = int(round(Q * p)) - R // 2
            lo, hi = centre, centre + R - 1
            # exact binomial mass outside [lo,hi] via scipy (no overflow)
            from scipy.stats import binom
            tail = float(binom.cdf(lo - 1, Q, p) + binom.sf(hi, Q, p))
            b8 = 2 * math.exp(-R * R / (8.0 * Q))
            b2 = 2 * math.exp(-R * R / (2.0 * Q))
            print("   Q=%4d R=%3d (R/sqrtQ=%.1f)  exact=%.3e   2e^{-R^2/8Q}=%.2e   2e^{-R^2/2Q}=%.2e  %s"
                  % (Q, R, R / math.sqrt(Q), tail, b8, b2,
                     "OK" if tail <= min(b8, 1.0) and tail <= b2 else "CHECK"))
    print("   window interpolation itself is exact on I by construction (Lagrange);")
    print("   the only error is the binomial tail.")

    print("=" * 74)
    print("   scale check: R = sqrt(Q log(1/eps)) makes the failure <= eps")
    for Q in (100, 400, 1600, 6400):
        for eps in (1e-2, 1e-4, 1e-8):
            R = math.sqrt(8 * Q * math.log(2 / eps))
            print("   Q=%5d eps=%.0e -> R=%.1f  (R/sqrt(Q)=%.2f)" % (Q, eps, R, R / math.sqrt(Q)))


def main():
    print("=" * 74)
    print("(A) multiplicity constant sigma(c) of the naive orientation encoding")
    print("     c     sigma(c)     vertex-density of tree part     sum over sizes<=400")
    for c in (1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0):
        s = sigma(c)
        d = check_cayley_density(c)
        print("   %4.1f   %10.6f   %10.6f" % (c, s, d))
    print("   => (1/n) log prod_{tree C}|C| -> sigma(c) > 0: the naive 3-state orientation")
    print("      encoding shifts the free energy by Theta(1), NOT o(1).")

    print("=" * 74)
    print("   direct check on exact enumeration at n<=6 is in r1714 (multiplicity formula),")
    print("   this file only evaluates the asymptotic constant.")

    parity_window_gate()


if __name__ == "__main__":
    main()
