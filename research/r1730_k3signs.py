# -*- coding: utf-8 -*-
"""R1730: sign census of the 10 terms of the k=3 determinant expansion (R1727-A).

For a 3-cut the expansion  Delta = sum_{{pi,sigma}} (A_pi a_sigma - A_sigma a_pi)
(w_pi u_sigma - u_pi w_sigma)  has 10 terms.  If every term were coefficientwise
nonnegative, the k=3 case would be closed like k=2 (one term, both factors >=0 by
R1725-D).  This script censuses the individual terms.
"""
from __future__ import annotations
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725a_twocut import pmul, psub, padd
from r1725_final import zS_poly, ptrim
from r1727_kcut import PATS3, enum_forests_buckets, nopi_buckets

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def main():
    rng = random.Random(303)
    term_neg = term_pos = term_zero = 0
    cases = 0
    delta_neg = 0
    first_bad = None
    for _ in range(30):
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
        EN = list(EH) + [(remap[u], remap[v]) for u, v in EM]
        if len(EN) > 12:
            continue
        e = rng.randrange(len(EH))
        fl = rng.randrange(len(EM))
        f = len(EH) + fl
        D = ptrim(psub(pmul(zS_poly(nN, EN, (f,), (e,)), zS_poly(nN, EN, (e,), (f,))),
                       pmul(zS_poly(nN, EN, (e, f)), zS_poly(nN, EN, (), (e, f)))))
        cases += 1
        if any(c < 0 for c in D):
            delta_neg += 1
        U = enum_forests_buckets(nM, EM, fl)
        A = nopi_buckets(nH, EH, e)
        for i in range(len(PATS3)):
            for j in range(i + 1, len(PATS3)):
                p, q = PATS3[i], PATS3[j]
                up, wq = U.get(p, ([0], [0]))[0], U.get(q, ([0], [0]))[1]
                uq, wp = U.get(q, ([0], [0]))[0], U.get(p, ([0], [0]))[1]
                Ap, aq = A[p][0], A[q][1]
                Aq, ap = A[q][0], A[p][1]
                X = ptrim(psub(pmul(Ap, aq), pmul(Aq, ap)))
                Y = ptrim(psub(pmul(wp, uq), pmul(up, wq)))
                T = ptrim(pmul(X, Y))
                if T == [0]:
                    term_zero += 1
                elif any(c < 0 for c in T):
                    term_neg += 1
                    if first_bad is None:
                        first_bad = dict(nH=nH, nM=nM, e=e, f=f, pair=[p, q],
                                         X=X, Y=Y, T=T, Delta=D)
                else:
                    term_pos += 1
    print('k=3 terms: positive %d, negative %d, zero %d ; Delta-negative cases %d / %d'
          % (term_pos, term_neg, term_zero, delta_neg, cases))
    if first_bad:
        print('  example: X=%s\n           Y=%s\n           T=%s' %
              (first_bad['X'], first_bad['Y'], first_bad['T']))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(term_pos=term_pos, term_neg=term_neg, term_zero=term_zero,
                   delta_neg=delta_neg, cases=cases, first=first_bad),
              open(os.path.join(OUT, 'r1730_k3signs.json'), 'w'), default=str)


if __name__ == '__main__':
    main()
