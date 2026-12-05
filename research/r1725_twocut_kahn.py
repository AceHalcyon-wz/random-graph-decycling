# -*- coding: utf-8 -*-
"""R1725: 2-vertex-cut reduction for the DISJOINT-pair Kahn inequality.

Setting.  N is a multigraph, {s,t} a 2-vertex-cut: N = H + M, V(H) cap V(M) = {s,t},
E(H) cap E(M) = empty.  Uniform fugacity t; all edges of H and of M have weight t.

Notation (all polynomials in t, exact integer coefficients):
    Z(P)   = sum over forests F of P of t^{|F|}
    Zc(P)  = same with s,t CONNECTED ;   Zd(P) = Z - Zc
    d_e    = d/dw_e at w_e = t   (formal derivative; Z is multiaffine)
    Delta_ef(N) = (d_e Z)(d_f Z) - Z d_e d_f Z   [ = z10 z01 - z00 z11 , R1720-A ]

THEOREM 1 (same piece).  If e,f in E(H) then
    Delta_ef(N) = Zd(M)^2 * Delta_ef( H + st^{w} ),     w = Zc(M)/Zd(M) > 0 ,
so sign Delta_ef(N) = sign Delta_ef(H+st^w): the 2-sum collapse is sign-exact.

THEOREM 2 (straddling).  If e in E(H), f in E(M) then
    Delta_ef(N) = A_H(e) * A_M(f),
    A_P(g) := Zd(P) d_g Zc(P) - Zc(P) d_g Zd(P).
Equivalently Delta_ef(N) = (Z(H)^2/t)(Z(M)^2/t) C_H(e) C_M(f) with
    C_P(g) := Cov_mu( 1[g in F], 1[s~t] ) = A_P(g) t / Z(P)^2 .

COROLLARY 3.  Kahn k=2 fails for some 2-sum iff one finds (H,e) with C_H(e)<0 and
(M,f) with C_M(f)>0 (or vice versa).  Hence "C >= 0 always" is a SUFFICIENT
condition for all straddling pairs; it is also *necessary* up to sign agreement.

All arithmetic exact (int / Fraction).  Verified here:
  T1: 40 random 2-sums, polynomial identity.
  T2: 60 random straddling configurations, polynomial identity.
  C : sign census of C(e;s,t) over structured families and random graphs,
      coefficientwise (uniform t) and value-wise (random weights).
  F : Kahn k=2 verified exactly on 2-sum trees of K4 (non-SP family).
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


# ---------------------------------------------------------------- correct z_S
def zS_poly(n, edges, forb, forced):
    """sum over F subset E \ (forb u forced), F u forced a forest, of t^{|F|}."""
    free = [i for i in range(len(edges)) if i not in forb and i not in forced]
    poly = [0] * (len(free) + 1)
    d = RDSU(n)
    for i in forced:
        if not d.union(*edges[i]):
            return [0]
    base = len(forced)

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


def delta_poly(n, edges, e, f):
    z00 = zS_poly(n, edges, {e, f}, set())
    z10 = zS_poly(n, edges, {f}, {e})
    z01 = zS_poly(n, edges, {e}, {f})
    z11 = zS_poly(n, edges, set(), {e, f})
    return psub(pmul(z10, z01), pmul(z00, z11))


def piece_data(n, edges, s, t, watch):
    Z = zS_poly(n, edges, set(), set())
    Zc = enum_forests(n, edges, connected_pred(s, t))['poly']
    Zd = psub(Z, Zc)
    dZ = {}
    for i in watch:
        dz = enum_forests(n, edges, watch=[i])['we'][i]
        dzc = enum_forests(n, edges, connected_pred(s, t), watch=[i])['we'][i]
        dZ[i] = (dz, dzc, psub(dz, dzc))
    return dict(Z=Z, Zc=Zc, Zd=Zd, d=dZ)


def A_poly(dat, i):
    dz, dzc, dzd = dat['d'][i]
    return psub(pmul(dat['Zd'], dzc), pmul(dat['Zc'], dzd))


def Cval(dat, i, t):
    return ev(A_poly(dat, i), t) * t / ev(dat['Z'], t) ** 2


# ---------------------------------------------------------------- random pieces
def rand_piece(n, lo, hi, rng):
    m = rng.randint(max(lo, n - 1), hi)
    es = [(i, i + 1) for i in range(n - 1)]
    while len(es) < m:
        u, v = rng.randrange(n), rng.randrange(n)
        if u != v:
            es.append((min(u, v), max(u, v)))
    return es


# ---------------------------------------------------------------- tests
def test_T1(rng, trials=40):
    bad = tested = 0
    for _ in range(trials):
        nH = rng.randint(4, 6)
        nM = rng.randint(3, 5)
        EH = rand_piece(nH, nH - 1, min(nH + 2, 8), rng)
        EM = rand_piece(nM, nM - 1, min(nM + 3, 8), rng)
        nN, EN = two_sum(nH, EH, nM, EM, 0, 1)
        if len(EN) > 15 or len(EH) < 2:
            continue
        ZH = zS_poly(nH, EH, set(), set())
        ZdH = enum_forests(nH, EH, disconnected_pred(0, 1))['poly']
        ZM = zS_poly(nM, EM, set(), set())
        ZdM = enum_forests(nM, EM, disconnected_pred(0, 1))['poly']
        ZcM = psub(ZM, ZdM)
        ZN = zS_poly(nN, EN, set(), set())
        tested += 1
        if ZN != padd(pmul(ZdM, ZH), pmul(ZcM, ZdH)):
            bad += 1
            print('T1 FAIL', nH, nM, ZN, padd(pmul(ZdM, ZH), pmul(ZcM, ZdH)))
        # same-piece sign check at two t
        e, f = sorted(rng.sample(range(len(EH)), 2))
        for t in (Fraction(1), Fraction(2)):
            dN = ev(delta_poly(nN, EN, e, f), t)
            zdm = ev(ZdM, t)
            w = ev(ZcM, t) / zdm
            EHp = list(EH) + [(0, 1)]
            # weighted piece: edge st has weight w, the rest t  -> use brute force
            val = weighted_delta(nH, EHp, e, f, t, {len(EH): w})
            if dN != zdm * zdm * val:
                bad += 1
                print('T1-sign FAIL', nH, nM, t, dN, zdm * zdm * val)
    print('T1: %d failures / %d cases' % (bad, tested))
    return bad, tested


def weighted_delta(n, edges, e, f, t, wspecial):
    """Delta_ef for edge weights wspecial (dict) and t for all others."""
    def zval(forb, forced):
        free = [i for i in range(len(edges)) if i not in forb and i not in forced]
        tot = [Fraction(0)] * (len(free) + 1)
        d = RDSU(n)
        for i in forced:
            if not d.union(*edges[i]):
                return [Fraction(0)]
        basew = Fraction(1)
        for i in forced:
            basew *= wspecial.get(i, t)

        def rec(k, cnt, w):
            if k == len(free):
                tot[cnt] += w
                return
            i = free[k]
            s = d.snap()
            if d.union(*edges[i]):
                rec(k + 1, cnt + 1, w * wspecial.get(i, t))
            d.roll(s)
            rec(k + 1, cnt, w)

        rec(0, 0, basew)
        return tot

    z00 = zval({e, f}, set())
    z10 = zval({f}, {e})
    z01 = zval({e}, {f})
    z11 = zval(set(), {e, f})

    def ee(p):
        s = Fraction(0)
        for c in p:
            s += c
        return s
    return ee(pmul(z10, z01)) - ee(pmul(z00, z11))


def test_T2(rng, trials=60):
    bad = tested = 0
    pos = neg = zer = 0
    for _ in range(trials):
        nH = rng.randint(4, 6)
        nM = rng.randint(3, 5)
        EH = rand_piece(nH, nH - 1, min(nH + 2, 8), rng)
        EM = rand_piece(nM, nM - 1, min(nM + 2, 8), rng)
        nN, EN = two_sum(nH, EH, nM, EM, 0, 1)
        if len(EN) > 14:
            continue
        e = rng.randrange(len(EH))
        fl = rng.randrange(len(EM))
        f = len(EH) + fl
        dH = piece_data(nH, EH, 0, 1, [e])
        dM = piece_data(nM, EM, 0, 1, [fl])
        D = delta_poly(nN, EN, e, f)
        pred = pmul(A_poly(dH, e), A_poly(dM, fl))
        tested += 1
        if D != pred:
            bad += 1
            print('T2 FAIL nH=%d nM=%d e=%d f=%d\n  D=%s\n  A=%s' % (nH, nM, e, f, D, pred))
        for t in (Fraction(1), Fraction(2), Fraction(1, 2)):
            cH, cM = Cval(dH, e, t), Cval(dM, fl, t)
            if cH > 0 and cM > 0:
                pos += 1
            elif cH < 0 and cM < 0:
                neg += 1
            elif cH == 0 or cM == 0:
                zer += 1
            else:
                print('  SIGN CONFLICT (would violate Kahn):', nH, nM, e, f, t, cH, cM)
                bad += 1
    print('T2: %d failures / %d cases ; sign pairs same-positive %d, same-negative %d, zero %d'
          % (bad, tested, pos, neg, zer))
    return bad, tested


def C_census():
    """C(e;s,t) on structured families: coefficientwise + value-wise."""
    fam = {}
    fam['K4'] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    fam['K33'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    fam['Q3'] = (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))])
    fam['W4'] = (5, [(0, i) for i in range(1, 5)] + [(i, i % 4 + 1) for i in range(1, 5)])
    fam['C6'] = (6, [(i, (i + 1) % 6) for i in range(6)])
    fam['Petersen'] = (10, [(i, (i + 1) % 5) for i in range(5)] +
                       [(i, 5 + i) for i in range(5)] +
                       [(5 + i, 5 + (i + 2) % 5) for i in range(5)])
    rep = {}
    rng0 = random.Random(99)
    for name, (n, es) in fam.items():
        es = list(dict.fromkeys([tuple(sorted(e)) for e in es]))
        cnt = coefneg = valneg = 0
        worst = None
        pairs = list(itertools.combinations(range(n), 2))
        if len(pairs) > 8:
            pairs = rng0.sample(pairs, 8)
        for (s, t) in pairs:
            idxs = list(range(len(es)))
            if len(idxs) > 6:
                idxs = rng0.sample(idxs, 6)
            dat = piece_data(n, es, s, t, idxs)
            for i in idxs:
                A = A_poly(dat, i)
                if all(c == 0 for c in A):
                    continue
                cnt += 1
                if any(c < 0 for c in A):
                    coefneg += 1
                for tv in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5), Fraction(10)):
                    v = Cval(dat, i, tv)
                    if v < 0:
                        valneg += 1
                        if worst is None:
                            worst = (s, t, i, str(tv), str(v))
        rep[name] = dict(nonzero=cnt, coefneg=coefneg, valneg=valneg, worst=worst)
        print('  %-9s nonzero A: %4d ; coeff-negative: %3d ; value-negative: %3d %s'
              % (name, cnt, coefneg, valneg, worst or ''))
    return rep


def C_random(rng, trials=60):
    pos = neg = zer = 0
    exneg = []
    for _ in range(trials):
        n = rng.randint(4, 7)
        es = rand_piece(n, n - 1, min(2 * n - 2, 11), rng)
        if len(es) > 11:
            continue
        s, t = rng.sample(range(n), 2)
        dat = piece_data(n, es, s, t, list(range(len(es))))
        for i in range(len(es)):
            for tv in (Fraction(1), Fraction(2), Fraction(3)):
                v = Cval(dat, i, tv)
                if v > 0:
                    pos += 1
                elif v < 0:
                    neg += 1
                    if len(exneg) < 5:
                        exneg.append((n, s, t, i, str(tv), str(v), es))
                else:
                    zer += 1
    print('C random census: pos %d neg %d zero %d' % (pos, neg, zer))
    for e in exneg:
        print('   NEG', e)
    return dict(pos=pos, neg=neg, zer=zer, ex=[list(map(str, e)) for e in exneg])


def k4_tree_check():
    """Kahn k=2 on 2-sum trees of K4 (all 3-connected nodes = K4)."""
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cur = list(K4)
    ncur = 4
    links = [(0, 1)]
    for _ in range(3):
        s, t = links[-1]
        a, b = ncur, ncur + 1
        ncur += 2
        cur += [(s, a), (t, a), (a, b), (s, b), (t, b)]
        links.append((a, b))
    n, m = ncur, len(cur)
    rng = random.Random(11)
    pairs = sorted(rng.sample([(i, j) for i in range(m) for j in range(i + 1, m)], 30))
    bad = 0
    cache = {}

    def ZP(forb, forced):
        key = (tuple(sorted(forb)), tuple(sorted(forced)))
        if key in cache:
            return cache[key]
        cache[key] = zS_poly(n, cur, set(forb), set(forced))
        return cache[key]

    for (e, f) in pairs:
        D = psub(pmul(ZP({f}, {e}), ZP({e}, {f})), pmul(ZP({e, f}, set()), ZP(set(), {e, f})))
        for tv in (Fraction(1), Fraction(2), Fraction(3, 2)):
            if ev(D, tv) < 0:
                bad += 1
                print('  K4-tree NEG', e, f, tv, ev(D, tv))
    print('K4-tree: n=%d m=%d, 30 pairs x 3 t, negative Delta values: %d' % (n, m, bad))
    return dict(n=n, m=m, bad=bad, npairs=len(pairs))


def main():
    rng = random.Random(20251028)
    r1 = test_T1(rng)
    r2 = test_T2(rng)
    print('C census (structured):')
    rep = C_census()
    rc = C_random(rng)
    rt = k4_tree_check()
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1725_twocut.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(T1=r1, T2=r2, C_structured=rep, C_random=rc, K4tree=rt),
                  fh, indent=1, default=str)


if __name__ == '__main__':
    main()
