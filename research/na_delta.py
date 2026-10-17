"""Printed gamma-alpha polynomial probe for an explicit configuration."""
import sys
from fractions import Fraction
from na_probe import try_forest


def delta(n, E, e, uv, ts):
    E = sorted(E)
    m = len(E)
    a, b = e
    u, v = uv
    Zw = [0] * (m + 1)
    A = [0] * (m + 1)
    Q = [0] * (m + 1)
    G = [0] * (m + 1)
    for mask in range(1 << m):
        es = [E[i] for i in range(m) if (mask >> i) & 1]
        part = try_forest(n, es)
        if part is None:
            continue
        k = len(es)
        Zw[k] += 1
        cu = part[u]; cv = part[v]; ca = part[a]; cb = part[b]
        if cu == cv:
            A[k] += 1
        if ca != cb:
            Q[k] += 1
            if cu == cv or (cu == ca and cv == cb) or (cu == cb and cv == ca):
                G[k] += 1
    for t in ts:
        pk = [t ** k for k in range(m + 1)]
        Z = sum(Zw[k] * pk[k] for k in range(m + 1))
        Qs = sum(Q[k] * pk[k] for k in range(m + 1))
        As = sum(A[k] * pk[k] for k in range(m + 1))
        Gs = sum(G[k] * pk[k] for k in range(m + 1))
        d = Gs / Qs - As / Z
        print('t=%-10s  Z=%-14s alpha=%-16s q=%-16s gamma=%-16s  d=%.6e' %
              (str(t), str(Z), str(As / Z), str(Qs / Z), str(Gs / Qs), float(d)))
    # rational numerator of d as polynomial in t via cross multiplication
    # d = Gs/Qs - As/Z  ; numerator = Gs*Z - As*Qs  (denominator Qs*Z > 0)
    P = [0] * (2 * m + 1)
    for i in range(m + 1):
        for j in range(m + 1):
            P[i + j] += G[i] * Zw[j] - A[i] * Q[j]
    while P and P[-1] == 0:
        P.pop()
    print('numerator(Gs*Z - As*Qs) coeffs (t^0..):', P)


if __name__ == '__main__':
    n = 6
    E = [(0, 2), (0, 5), (1, 3), (1, 4), (2, 3), (3, 4), (3, 5)]
    e = (0, 3)
    uv = (1, 4)
    ts = [Fraction(j, 20) for j in range(1, 20)] + [Fraction(1, 100), Fraction(99, 100)]
    delta(n, E, e, uv, ts)
