# -*- coding: utf-8 -*-
"""R1725: 2-vertex-cut structure of the DISJOINT-pair Kahn difference.

Objects.  Multigraph P, fugacity t on every edge,
    Z(P)  = sum over forests F of t^{|F|} ,   Zc(P) = same with s ~ t ,  Zd = Z - Zc ,
    d_g   = formal derivative in the weight of g, at weight t.
    A_P(g) := Zd d_g Zc - Zc d_g Zd = (Z(P)^2 / t) * Cov_mu( 1[g in F] , 1[s~t] )
    Delta_ef(N) := (d_e Z)(d_f Z) - Z d_e d_f Z  = z10 z01 - z00 z11   [R1720-A]

RESULTS (this script)
  R1725-A  (2-sum, same piece; PROVED).  N = H + M, V(H) cap V(M) = {s,t},
           e,f in E(H):   Delta_ef(N) = Zd(M)^2 * Delta_ef(H + st^{w}),  w = Zc(M)/Zd(M) > 0.
           => sign-exact collapse.
  R1725-B  (2-sum, straddling; PROVED).  e in E(H), f in E(M):
           Delta_ef(N) = A_H(e) * A_M(f).
  R1725-C  (1-cut, straddling; PROVED).  Delta_ef(N) = 0.
  R1725-D  (conjecture, strong evidence): A_P(g) >=_coeff 0 for all P, g, s, t.
           Equivalent forms: d_{w_g} p(s~t) >= 0 ;  Zc/Zd nondecreasing in w_g ;
           Cov(1[g in F], 1[s~t]) >= 0.
  R1725-E  (consequence): Kahn k=2 (Delta >= 0) for every pair separated by a
           1-cut (unconditional) or a 2-cut (conditional on R1725-D).

Everything exact (int / Fraction).  No floating point decisions.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725a_twocut import (RDSU, enum_forests, connected_pred, disconnected_pred,
                           pmul, padd, psub, ev, two_sum)

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def zS_poly(n, edges, forb=(), forced=()):
    forb, forced = set(forb), set(forced)
    free = [i for i in range(len(edges)) if i not in forb and i not in forced]
    poly = [0] * (len(free) + 1)
    d = RDSU(n)
    for i in forced:
        if not d.union(*edges[i]):
            return [0]

    def rec(k, cnt):
        if k == len(free):
            poly[cnt] += 1
            return
        i = free[k]
        s = d.snap()
        if d.union(*edges[i]):
            rec(k + 1, cnt + 1)
        d.roll(s)
        rec(k + 1, cnt)

    rec(0, 0)
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def piece(n, edges, s, t, watch):
    Z = zS_poly(n, edges)
    Zc = enum_forests(n, edges, connected_pred(s, t))['poly']
    Zd = psub(Z, Zc)
    dZ = {}
    for i in watch:
        dz = enum_forests(n, edges, watch=[i])['we'][i]
        dzc = enum_forests(n, edges, connected_pred(s, t), watch=[i])['we'][i]
        dZ[i] = (dz, dzc, psub(dz, dzc))
    return dict(Z=Z, Zc=Zc, Zd=Zd, d=dZ, n=n, edges=edges)


def A_of(dat, i):
    dz, dzc, dzd = dat['d'][i]
    return psub(pmul(dat['Zd'], dzc), pmul(dat['Zc'], dzd))


def rand_piece(n, lo, hi, rng):
    m = rng.randint(max(lo, n - 1), hi)
    es = [(i, i + 1) for i in range(n - 1)]
    while len(es) < m:
        u, v = rng.randrange(n), rng.randrange(n)
        if u != v:
            es.append((min(u, v), max(u, v)))
    return es


def main():
    rng = random.Random(20251028)
    report = {}

    # ---------------- R1725-A : same-piece collapse
    badA = cntA = 0
    for _ in range(30):
        nH, nM = rng.randint(4, 6), rng.randint(3, 4)
        EH = rand_piece(nH, nH - 1, min(nH + 1, 8), rng)
        EM = rand_piece(nM, nM - 1, min(nM + 2, 6), rng)
        nN, EN = two_sum(nH, EH, nM, EM, 0, 1)
        if len(EN) > 13 or len(EH) < 2:
            continue
        ZM = zS_poly(nM, EM)
        ZdM = enum_forests(nM, EM, disconnected_pred(0, 1))['poly']
        ZcM = psub(ZM, ZdM)
        e, f = sorted(rng.sample(range(len(EH)), 2))
        for t in (Fraction(1), Fraction(2)):
            D = psub(pmul(zS_poly(nN, EN, (f,), (e,)), zS_poly(nN, EN, (e,), (f,))),
                     pmul(zS_poly(nN, EN, (e, f)), zS_poly(nN, EN, (), (e, f))))
            w = ev(ZcM, t) / ev(ZdM, t)
            EHp = list(EH) + [(0, 1)]

            def zval(forb, forced, t=t, w=w, EHp=EHp, nH=nH, mH=len(EH)):
                # z_S convention: the forced edges are NOT weighted (they only
                # impose "F' u S is a forest"); only F' carries t^{|F'|} / w.
                fr = [i for i in range(len(EHp)) if i not in forb and i not in forced]
                tot = Fraction(0)
                dd = RDSU(nH)
                for i in forced:
                    if not dd.union(*EHp[i]):
                        return Fraction(0)
                base = Fraction(1)

                def rec2(k, wacc):
                    nonlocal tot
                    if k == len(fr):
                        tot += wacc
                        return
                    i = fr[k]
                    s0 = dd.snap()
                    if dd.union(*EHp[i]):
                        rec2(k + 1, wacc * (w if i == mH else t))
                    dd.roll(s0)
                    rec2(k + 1, wacc)
                rec2(0, base)
                return tot
            val = (zval({f}, {e}) * zval({e}, {f}) - zval({e, f}, set()) * zval(set(), {e, f}))
            cntA += 1
            if ev(D, t) != ev(ZdM, t) ** 2 * val:
                badA += 1
                print('A FAIL', nH, nM, t, ev(D, t), ev(ZdM, t) ** 2 * val)
    print('R1725-A (same piece): %d failures / %d' % (badA, cntA))
    report['A'] = [badA, cntA]

    # ---------------- R1725-B : straddling factorisation
    badB = cntB = negB = 0
    for _ in range(50):
        nH, nM = rng.randint(4, 6), rng.randint(3, 4)
        EH = rand_piece(nH, nH - 1, min(nH + 1, 8), rng)
        EM = rand_piece(nM, nM - 1, min(nM + 2, 6), rng)
        nN, EN = two_sum(nH, EH, nM, EM, 0, 1)
        if len(EN) > 12:
            continue
        e = rng.randrange(len(EH))
        fl = rng.randrange(len(EM))
        f = len(EH) + fl
        D = psub(pmul(zS_poly(nN, EN, (f,), (e,)), zS_poly(nN, EN, (e,), (f,))),
                 pmul(zS_poly(nN, EN, (e, f)), zS_poly(nN, EN, (), (e, f))))
        dH = piece(nH, EH, 0, 1, [e])
        dM = piece(nM, EM, 0, 1, [fl])
        pred = pmul(A_of(dH, e), A_of(dM, fl))
        cntB += 1
        if ptrim(D) != ptrim(pred):
            badB += 1
            print('B FAIL nH=%d nM=%d e=%d f=%d\n  D=%s\n  AB=%s'
                  % (nH, nM, e, f, ptrim(D), ptrim(pred)))
        if any(c < 0 for c in D):
            negB += 1
    print('R1725-B (straddling factorisation): %d failures / %d ; Delta has a negative'
          ' coefficient in %d cases' % (badB, cntB, negB))
    report['B'] = [badB, cntB, negB]

    # ---------------- R1725-C : 1-cut straddling  => Delta == 0
    badC = cntC = 0
    for _ in range(20):
        nH, nM = rng.randint(4, 6), rng.randint(3, 4)
        EH = rand_piece(nH, nH - 1, min(nH + 1, 8), rng)
        EM = rand_piece(nM, nM - 1, min(nM + 2, 6), rng)
        nN = nH + nM - 1
        EN = list(EH) + [((0 if u == 0 else nH + u - 1), (0 if v == 0 else nH + v - 1))
                         for (u, v) in EM]
        if len(EN) > 12:
            continue
        e = rng.randrange(len(EH))
        f = len(EH) + rng.randrange(len(EM))
        D = ptrim(psub(pmul(zS_poly(nN, EN, (f,), (e,)), zS_poly(nN, EN, (e,), (f,))),
                       pmul(zS_poly(nN, EN, (e, f)), zS_poly(nN, EN, (), (e, f)))))
        cntC += 1
        if D != [0]:
            badC += 1
            print('C FAIL', nH, nM, e, f, D)
    print('R1725-C (1-cut straddling): %d failures / %d' % (badC, cntC))
    report['C'] = [badC, cntC]

    # ---------------- R1725-D : coefficientwise nonnegativity of A
    fam = {}
    fam['K4'] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    fam['K33'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    fam['Q3'] = (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))])
    fam['W4'] = (5, [(0, i) for i in range(1, 5)] + [(i, i % 4 + 1) for i in range(1, 5)])
    fam['C6'] = (6, [(i, (i + 1) % 6) for i in range(6)])
    fam['Petersen'] = (10, [(i, (i + 1) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)]
                       + [(5 + i, 5 + (i + 2) % 5) for i in range(5)])
    fam['K5-e'] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (0, 1)])
    det = {}
    rng0 = random.Random(5)
    for name, (n, es) in fam.items():
        es = list(dict.fromkeys([tuple(sorted(e)) for e in es]))
        pairs = list(itertools.combinations(range(n), 2))
        if len(pairs) > 10:
            pairs = rng0.sample(pairs, 10)
        nz = coefneg = valneg = 0
        for (s, t) in pairs:
            idxs = list(range(len(es)))
            if len(idxs) > 6:
                idxs = rng0.sample(idxs, 6)
            dat = piece(n, es, s, t, idxs)
            for i in idxs:
                A = A_of(dat, i)
                if all(c == 0 for c in A):
                    continue
                nz += 1
                if any(c < 0 for c in A):
                    coefneg += 1
                for tv in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5), Fraction(10)):
                    if ev(A, tv) < 0:
                        valneg += 1
        det[name] = dict(nonzero=nz, coefneg=coefneg, valneg=valneg)
        print('  %-9s nonzero A %4d ; coeff-neg %3d ; value-neg %3d'
              % (name, nz, coefneg, valneg))
    # random graphs
    pos = neg = zer = 0
    for _ in range(70):
        n = rng.randint(4, 7)
        es = rand_piece(n, n - 1, min(2 * n - 2, 11), rng)
        if len(es) > 11:
            continue
        s, t = rng.sample(range(n), 2)
        dat = piece(n, es, s, t, list(range(len(es))))
        for i in range(len(es)):
            A = A_of(dat, i)
            if any(c < 0 for c in A):
                print('  A COEFF-NEG', n, s, t, i, A)
                neg += 1
            for tv in (Fraction(1), Fraction(2), Fraction(3)):
                v = ev(A, tv)
                if v > 0:
                    pos += 1
                elif v < 0:
                    neg += 1
                    print('  A VALUE-NEG', n, s, t, i, tv, v)
                else:
                    zer += 1
    print('R1725-D census: random graphs pos %d neg %d zero %d' % (pos, neg, zer))
    report['D'] = dict(structured=det, pos=pos, neg=neg, zer=zer)

    # ---------------- R1725-E : K4 2-sum tree, all sampled pairs
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cur = list(K4)
    ncur = 4
    link = (0, 1)
    for _ in range(3):
        s0, t0 = link
        a, b = ncur, ncur + 1
        ncur += 2
        cur += [(s0, a), (t0, a), (a, b), (s0, b), (t0, b)]
        link = (a, b)
    n, m = ncur, len(cur)
    rng2 = random.Random(11)
    pairs = sorted(rng2.sample([(i, j) for i in range(m) for j in range(i + 1, m)], 30))
    bad = 0
    for (e, f) in pairs:
        D = psub(pmul(zS_poly(n, cur, (f,), (e,)), zS_poly(n, cur, (e,), (f,))),
                 pmul(zS_poly(n, cur, (e, f)), zS_poly(n, cur, (), (e, f))))
        for tv in (Fraction(1), Fraction(2), Fraction(3, 2)):
            if ev(D, tv) < 0:
                bad += 1
                print('  E NEG', e, f, tv)
    print('R1725-E: K4 2-sum tree n=%d m=%d, 30 pairs x 3 t, negative: %d' % (n, m, bad))
    report['E'] = dict(n=n, m=m, bad=bad)

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1725_2cut_kahn.json'), 'w', encoding='utf-8') as fh:
        json.dump(report, fh, indent=1, default=str)


if __name__ == '__main__':
    main()
