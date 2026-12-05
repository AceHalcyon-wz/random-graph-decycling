# -*- coding: utf-8 -*-
"""R1738: Lagrange collapse of the k-cut expansion, and the covariance form of Kahn k=2.

R1727-A gives, for a vertex cut S separating e from f,
    Delta_ef(N) = sum_{{pi,sigma}} (A_pi a_sigma - A_sigma a_pi)(w_pi u_sigma - u_pi w_sigma)
with A_pi = Z^{not pi}(H), a_pi = d_e A_pi, u_pi = Z^pi(M), w_pi = d_f u_pi.
LAGRANGE'S IDENTITY  sum_{i<j}(x_i y_j - x_j y_i)(z_i w_j - z_j w_i)
                     = (x.z)(y.w) - (x.w)(y.z)
collapses the whole sum to ONE 2x2 determinant:
    Delta_ef(N) = <A,w><a,u> - <A,u><a,w> = -(sum_pi A_pi u_pi)^2 * Cov_m(R,S),
    m_pi = A_pi u_pi,  R_pi = w_pi/u_pi = d_f log Z^pi(M),
                       S_pi = a_pi/A_pi = d_e log Z^{not pi}(H).
So Kahn k=2 (for cut-separated pairs) <=> the two families of log-derivatives are
NEGATIVELY correlated across the connectivity pattern pi.

Verified here: the identity for k=2 and k=3, and a sign census of the two sequences.
"""
from __future__ import annotations
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725a_twocut import pmul, psub, padd
from r1725_final import zS_poly, ptrim
from r1727_kcut import PATS3, enum_forests_buckets, nopi_buckets
from fractions import Fraction

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def ev(p, t):
    s = Fraction(0)
    for c in reversed(p):
        s = s * t + c
    return s


def dot(x, y, t):
    return sum(ev(x[p], t) * ev(y[p], t) for p in x)


def main():
    rng = random.Random(5150)
    bad = tot = 0
    negcov = poscov = 0
    for _ in range(25):
        nH, nM = rng.randint(5, 6), rng.randint(4, 5)
        EH = [(i, i + 1) for i in range(nH - 1)]
        while len(EH) < rng.randint(nH, min(nH + 1, 8)):
            u, v = rng.randrange(nH), rng.randrange(nH)
            if u != v:
                EH.append((min(u, v), max(u, v)))
        EM = [(i, i + 1) for i in range(nM - 1)]
        while len(EM) < rng.randint(nM, min(nM + 1, 7)):
            u, v = rng.randrange(nM), rng.randrange(nM)
            if u != v:
                EM.append((min(u, v), max(u, v)))
        remap = {0: 0, 1: 1, 2: 2}
        for v in range(3, nM):
            remap[v] = nH + v - 3
        nN = nH + max(0, nM - 3)
        EN = list(EH) + [(remap[u], remap[v]) for (u, v) in EM]
        if len(EN) > 12:
            continue
        e = rng.randrange(len(EH))
        fl = rng.randrange(len(EM))
        f = len(EH) + fl
        D = ptrim(psub(pmul(zS_poly(nN, EN, (f,), (e,)), zS_poly(nN, EN, (e,), (f,))),
                       pmul(zS_poly(nN, EN, (e, f)), zS_poly(nN, EN, (), (e, f)))))
        U = enum_forests_buckets(nM, EM, fl)
        A = nopi_buckets(nH, EH, e)
        Av = {p: A[p][0] for p in PATS3}
        av = {p: A[p][1] for p in PATS3}
        uv = {p: U.get(p, ([0], [0]))[0] for p in PATS3}
        wv = {p: U.get(p, ([0], [0]))[1] for p in PATS3}
        tot += 1
        for t in (Fraction(1), Fraction(2)):
            lhs = ev(D, t)
            rhs = (dot(Av, wv, t) * dot(av, uv, t) - dot(Av, uv, t) * dot(av, wv, t))
            if lhs != rhs:
                bad += 1
                print('LAGRANGE FAIL nH=%d nM=%d e=%d f=%d t=%s : %s vs %s'
                      % (nH, nM, e, f, t, lhs, rhs))
            # covariance sign
            m = {p: ev(Av[p], t) * ev(uv[p], t) for p in PATS3}
            sm = sum(m.values())
            if sm == 0:
                continue
            R = {}
            S = {}
            for p in PATS3:
                up = ev(uv[p], t)
                Ap = ev(Av[p], t)
                R[p] = ev(wv[p], t) / up if up else None
                S[p] = ev(av[p], t) / Ap if Ap else None
            ok = all(R[p] is not None and S[p] is not None for p in PATS3)
            if not ok:
                continue
            num = sm * sum(m[p] * R[p] * S[p] for p in PATS3) - \
                sum(m[p] * R[p] for p in PATS3) * sum(m[p] * S[p] for p in PATS3)
            if num < 0:
                negcov += 1
            elif num > 0:
                poscov += 1
                print('  POSITIVE COV (would break Kahn) nH=%d nM=%d' % (nH, nM))
    print('Lagrange collapse: %d identity failures / %d ; cov signs: neg %d, pos %d'
          % (bad, tot, negcov, poscov))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(bad=bad, tot=tot, negcov=negcov, poscov=poscov),
              open(os.path.join(OUT, 'r1738_lagrange.json'), 'w'))


if __name__ == '__main__':
    main()
