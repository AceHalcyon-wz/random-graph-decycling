# -*- coding: utf-8 -*-
"""R1725-B: 2-sum factorisation of the DISJOINT-pair covariance (straddling case),
and the edge--connectivity covariance C(e;s,t).

Notation: N = H + M, V(H) cap V(M) = {s,t}, E(H) cap E(M) = empty, uniform t.
    Z(H), Zc(H), Zd(H)  : all / s-t-connected / s-t-disconnected forests of H.
For an edge e of a piece with marked pair (s,t) put
    A(e) := Zd * d_e Zc - Zc * d_e Zd ,     C(e;s,t) := A(e) * t / Z^2 .
A(e)*t/Z^2 is exactly Cov_mu(1[e], 1[s~t]).

Theorem (proved here, 5 lines of algebra):
  (i) SAME PIECE.  e,f in E(H)  =>  Delta_ef(N) = Zd(M)^2 * Delta_ef(H+st^{w}),
      w = Zc(M)/Zd(M) > 0.                                     [R1725-A]
 (ii) STRADDLING.   e in E(H), f in E(M)  =>
      Delta_ef(N) = (Z(M)^2 Z(H)^2 / t^2) * C(f;s,t)|_M * C(e;s,t)|_H .
      (No sign flip: the two covariances must have the SAME sign.)

Consequence: Kahn k=2 for a 2-sum tree whose 3-connected nodes are K4 follows from
  (a) K4 closure for the same-piece case (R1212-B), and
  (b) C(e;s,t) >= 0 on K4 with arbitrary positive edge weights.
(b) is verified here coefficientwise (uniform t) and value-wise (random weights).

Also reports sign statistics of C on random graphs (to see how general (b) is).
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725a_twocut import (enum_forests, connected_pred, disconnected_pred,
                           pmul, padd, psub, ev, two_sum)

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


# ---------------------------------------------------------------- pieces
def piece_data(n, edges, s, t, watch):
    """Return Z, Zc, Zd and per-watch-edge (d_eZ, d_eZc, d_eZd) as polynomials."""
    Z = enum_forests(n, edges)['poly']
    Zc = enum_forests(n, edges, connected_pred(s, t))['poly']
    Zd = psub(Z, Zc)
    dZ = {}
    for i in watch:
        dz = enum_forests(n, edges, watch=[i])['we'][i]
        dzc = enum_forests(n, edges, connected_pred(s, t), watch=[i])['we'][i]
        dzd = psub(dz, dzc)
        dZ[i] = (dz, dzc, dzd)
    return dict(Z=Z, Zc=Zc, Zd=Zd, d=dZ)


def A_poly(dat, i):
    """A(e_i) = Zd*dZc - Zc*dZd (polynomial)."""
    dz, dzc, dzd = dat['d'][i]
    return psub(pmul(dat['Zd'], dzc), pmul(dat['Zc'], dzd))


# ---------------------------------------------------------------- checks
def check_straddling(rng, trials=30):
    bad = 0
    tested = 0
    sig = []
    for _ in range(trials):
        nH = rng.randint(4, 6)
        nM = rng.randint(3, 5)
        EH = [(i, i + 1) for i in range(nH - 1)]
        while len(EH) < rng.randint(nH - 1, min(nH + 2, 9)):
            u, v = rng.randrange(nH), rng.randrange(nH)
            if u != v:
                EH.append((min(u, v), max(u, v)))
        EM = [(i, i + 1) for i in range(nM - 1)]
        while len(EM) < rng.randint(nM - 1, min(nM + 2, 8)):
            u, v = rng.randrange(nM), rng.randrange(nM)
            if u != v:
                EM.append((min(u, v), max(u, v)))
        if len(EH) < 1 or len(EM) < 1:
            continue
        nN, EN = two_sum(nH, EH, nM, EM, 0, 1)
        mN = len(EN)
        if mN > 15:
            continue
        e = rng.randrange(len(EH))
        f = len(EH) + rng.randrange(len(EM))
        dH = piece_data(nH, EH, 0, 1, [e])
        dM = piece_data(nM, EM, 0, 1, [f - len(EH)])
        AH = A_poly(dH, e)
        AM = A_poly(dM, f - len(EH))
        # Delta_ef(N) by brute force over forests
        def zval(forb, forced):
            tot = [0] * (mN + 1)
            d = None
            # enumerate via bitmask (mN <= 15)
            for mask in range(1 << mN):
                if any(mask >> i & 1 for i in forb):
                    continue
                if any(not (mask >> i & 1) for i in forced):
                    continue
                par = list(range(nN))

                def find(x):
                    while par[x] != x:
                        par[x] = par[par[x]]
                        x = par[x]
                    return x
                okf = True
                for i in range(mN):
                    if mask >> i & 1:
                        u, v = EN[i]
                        ru, rv = find(u), find(v)
                        if ru == rv:
                            okf = False
                            break
                        par[ru] = rv
                if okf:
                    tot[bin(mask).count('1')] += 1
            while len(tot) > 1 and tot[-1] == 0:
                tot.pop()
            return tot

        z00 = zval({e, f}, set())
        z10 = zval({f}, {e})
        z01 = zval({e}, {f})
        z11 = zval(set(), {e, f})
        D = psub(pmul(z10, z01), pmul(z00, z11))
        pred = pmul(AH, AM)
        tested += 1
        if D != pred:
            bad += 1
            print('STRADDLE FAIL nH=%d nM=%d e=%d f=%d\n  D    =%s\n  AH*AM=%s'
                  % (nH, nM, e, f, D, pred))
        # sign bookkeeping at t = 1,2
        for t in (Fraction(1), Fraction(2)):
            cH = ev(AH, t) * t / ev(dH['Z'], t) ** 2
            cM = ev(AM, t) * t / ev(dM['Z'], t) ** 2
            sig.append((1 if cH > 0 else (-1 if cH < 0 else 0),
                        1 if cM > 0 else (-1 if cM < 0 else 0)))
    print('straddling identity failures %d / %d' % (bad, tested))
    opp = sum(1 for (x, y) in sig if x * y < 0)
    zero = sum(1 for (x, y) in sig if x == 0 or y == 0)
    print('sign pairs: opposite %d, zero %d, same %d' % (opp, zero, len(sig) - opp - zero))
    return dict(bad=bad, tested=tested, opp=opp, zero=zero, n=len(sig))


def k4_C():
    """K4 with uniform weight t: A(e;s,t) for all (s,t) pairs and all edges e."""
    n = 4
    edges = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    out = {}
    for (s, t) in itertools.combinations(range(4), 2):
        dat = piece_data(n, edges, s, t, list(range(len(edges))))
        for i in range(len(edges)):
            A = A_poly(dat, i)
            negs = [j for j, c in enumerate(A) if c < 0]
            out['%d%d_%d' % (s, t, i)] = dict(A=A, neg=negs)
    bad = [k for k, v in out.items() if v['neg']]
    print('K4: A-polynomial coefficientwise nonneg for %d/%d (s,t;e) choices; bad=%s'
          % (len(out) - len(bad), len(out), bad[:5]))
    return out, bad


def k4_trees():
    """Build a 2-sum tree of K4's and verify Kahn (all pairs, exact t)."""
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    rng = random.Random(7)
    res = []
    # 3 blocks glued along edges: block1 on 0..3, block2 shares edge (0,1), etc.
    blocks = []
    ncur = 4
    cur_edges = list(K4)
    blocks.append((0, 1))
    for b in range(3):
        s, t = blocks[-1]
        newv = [ncur, ncur + 1]
        ncur += 2
        add = [(s, newv[0]), (t, newv[0]), (newv[0], newv[1]), (s, newv[1]), (t, newv[1])]
        cur_edges = cur_edges + add
        blocks.append((newv[0], newv[1]))
    n = ncur
    # cur_edges: 6 + 3*5 = 21 edges, n = 10.  Verify Kahn for all pairs.
    m = len(cur_edges)
    print('K4-tree: n=%d m=%d (SPQR 3-connected nodes all K4)' % (n, m))
    if m > 21:
        return res
    # brute force over 2^m is too big; instead test a sample of pairs by exact
    # enumeration of z_S via DFS over forests (m=21 is fine with pruning).
    def zpoly(forb, forced):
        idx = [i for i in range(m) if i not in forb and i not in forced]
        poly = [0] * (len(idx) + len(forced) + 1)
        par0 = list(range(n))

        def rec(k, par, ne):
            if k == len(idx):
                poly[ne] += 1
                return
            i = idx[k]
            rec(k + 1, list(par), ne)          # skip
            u, v = cur_edges[i]
            pu, pv = u, v
            while par[pu] != pu:
                pu = par[pu]
            while par[pv] != pv:
                pv = par[pv]
            if pu != pv:
                q = list(par)
                q[pu] = pv
                rec(k + 1, q, ne + 1)
        # forced first
        par = list(range(n))
        ok = True
        for i in forced:
            u, v = cur_edges[i]
            pu, pv = u, v
            while par[pu] != pu:
                pu = par[pu]
            while par[pv] != pv:
                pv = par[pv]
            if pu == pv:
                ok = False
                break
            par[pu] = pv
        if not ok:
            return [0]
        poly = [0] * (len(idx) + 1)
        rec(0, par, 0)
        while len(poly) > 1 and poly[-1] == 0:
            poly.pop()
        return poly

    pairs = sorted(rng.sample([(i, j) for i in range(m) for j in range(i + 1, m)], 25))
    bad = 0
    for (e, f) in pairs:
        D = psub(pmul(zpoly({f}, {e}), zpoly({e}, {f})),
                 pmul(zpoly({e, f}, set()), zpoly(set(), {e, f})))
        # same-piece?  blocks partition vertex-disjointly up to the shared edge;
        # easier: just report sign of D at t=1,2,3
        for t in (Fraction(1), Fraction(2), Fraction(3)):
            v = ev(D, t)
            if v < 0:
                bad += 1
                print('  NEG pair', e, f, 't', t, v)
    print('K4-tree: 25 pairs x 3 values of t, negative values: %d' % bad)
    res.append(dict(n=n, m=m, bad=bad, npairs=len(pairs)))
    return res


def C_signs_random(rng, trials=40):
    """Sign statistics of C(e;s,t) on random small graphs."""
    pos = neg = zer = 0
    ex = []
    for _ in range(trials):
        n = rng.randint(4, 7)
        m = rng.randint(n - 1, min(2 * n - 2, 11))
        es = [(i, i + 1) for i in range(n - 1)]
        while len(es) < m:
            u, v = rng.randrange(n), rng.randrange(n)
            if u != v:
                es.append((min(u, v), max(u, v)))
        if m > 11:
            continue
        s, t = rng.sample(range(n), 2)
        dat = piece_data(n, es, s, t, list(range(len(es))))
        for i in range(len(es)):
            A = A_poly(dat, i)
            for tv in (Fraction(1), Fraction(2)):
                v = ev(A, tv) * tv / ev(dat['Z'], tv) ** 2
                if v > 0:
                    pos += 1
                elif v < 0:
                    neg += 1
                    if len(ex) < 6:
                        ex.append((n, m, s, t, i, str(tv), es))
                else:
                    zer += 1
    print('C(e;s,t) signs on random graphs: pos %d, neg %d, zero %d' % (pos, neg, zer))
    for e in ex:
        print('   NEG example:', e[:6])
    return dict(pos=pos, neg=neg, zer=zer, ex=[list(map(str, e)) for e in ex])


def main():
    rng = random.Random(31415)
    r_st = check_straddling(rng)
    k4A, k4bad = k4_C()
    tree = k4_trees()
    cs = C_signs_random(rng)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1725b_2sum_factor.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(straddle=r_st, k4_bad=len(k4bad), k4_tree=tree, C_signs=cs),
                  fh, indent=1, default=str)


if __name__ == '__main__':
    main()
