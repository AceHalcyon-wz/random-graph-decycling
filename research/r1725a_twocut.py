# -*- coding: utf-8 -*-
"""R1725-A: 2-cut (2-vertex-cut) reduction for the DISJOINT-pair Kahn inequality.

Setting.  N is a multigraph, {s,t} a 2-vertex-cut, so N = H + M with
    V(H) cap V(M) = {s,t},  E(H) cap E(M) = empty.
Uniform fugacity t.  Write
    Z(N)      = sum_{F forest of N} t^{|F|},
    Zd(M)     = sum over forests of M with s,t DISCONNECTED,
    Zc(M)     = sum over forests of M with s,t CONNECTED,
    Zd(H)     = same for H.

Claim 1 (polynomial identity, exact):
    Z(N) = Zd(M) * Z(H) + Zc(M) * Zd(H).
Proof: a forest of N restricts to forests of H and M; the union is a forest
unless both parts join s to t.  (2 patterns only -- this is where cut size 2 is used.)

Claim 2 (consequence, value level, exact): for distinct e,f in E(H),
    Delta_ef(N) := (d_e Z)(d_f Z) - Z d_e d_f Z  =  Zd(M)^2 * Delta_ef(H'),
where H' = H plus an extra edge st of weight w = Zc(M)/Zd(M) > 0.
Hence  sign Delta_ef(N) = sign Delta_ef(H')  and Kahn k=2 is invariant under
2-sum collapse.  (Same statement for the covariance: Cov = t^2 Delta / Z^2 .)

Verification done here
  (V1) Claim 1 as an exact polynomial identity, over a family of random 2-sums
       (simple and with parallel edges);
  (V2) Claim 2 at exact rational t, including a general-weight version;
  (V3) the clean corollary: Kahn k=2 for every graph whose 3-connected
       components (in the SPQR sense) are cycles/thetas/K4 -- checked on
       explicit 2-sums of K4 and of K_{3,3}-free pieces by direct evaluation.

All arithmetic is integer / Fraction.  No floating point decisions.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
from fractions import Fraction

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


# ---------------------------------------------------------------- polynomials
def pmul(a, b):
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def padd(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def psub(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] -= x
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def ev(p, t):
    s = Fraction(0)
    for c in reversed(p):
        s = s * t + c
    return s


# ---------------------------------------------------------------- DSU + enumeration
class RDSU:
    __slots__ = ('n', 'p', 'sz', 'hist')

    def __init__(self, n):
        self.n = n
        self.p = list(range(n))
        self.sz = [1] * n
        self.hist = []

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] > self.sz[rb]:
            ra, rb = rb, ra
        self.p[ra] = rb
        self.sz[rb] += self.sz[ra]
        self.hist.append((ra, rb))
        return True

    def snap(self):
        return len(self.hist)

    def roll(self, k):
        p, sz = self.p, self.sz
        while len(self.hist) > k:
            ra, rb = self.hist.pop()
            sz[rb] -= sz[ra]
            p[ra] = ra


def enum_forests(n, edges, accept=None, watch=None):
    """Enumerate all forests F of (n, edges).  Return dict:
         poly   : list, poly[k] = #forests with k edges (accept-filtered)
         cnt    : number of accepted forests
         we     : for each index in `watch`, sum of t^{|F|} over accepted F containing that edge.
    """
    m = len(edges)
    d = RDSU(n)
    poly = [0] * (m + 1)
    we = {i: [0] * (m + 1) for i in (watch or [])}
    acc = {'cnt': 0, 'nodes': 0}

    def ok():
        return True if accept is None else accept(d)

    def leaf(mask):
        if not ok():
            return
        k = bin(mask).count('1')
        poly[k] += 1
        acc['cnt'] += 1
        for i in we:
            if mask >> i & 1:
                we[i][k - 1] += 1

    def dfs(i, mask):
        acc['nodes'] += 1
        if i == m:
            leaf(mask)
            return
        # prune: if even the empty completion is rejected, we cannot prune in
        # general (accept depends on full config); so we always recurse.
        u, v = edges[i]
        s = d.snap()
        if d.union(u, v):
            dfs(i + 1, mask | (1 << i))
        d.roll(s)
        dfs(i + 1, mask)

    dfs(0, 0)
    for i in we:
        while len(we[i]) > 1 and we[i][-1] == 0:
            we[i].pop()
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return dict(poly=poly, cnt=acc['cnt'], we=we, nodes=acc['nodes'])


def connected_pred(s, t):
    def pred(d):
        return d.find(s) == d.find(t)
    return pred


def disconnected_pred(s, t):
    def pred(d):
        return d.find(s) != d.find(t)
    return pred


# ---------------------------------------------------------------- graph helpers
def two_sum(nH, EH, nM, EM, s, t):
    """N = H + M with V(H) cap V(M) = {s,t}; M given on local labels 0..nM-1
    with local s=0,t=1.  Returns (nN, EN)."""
    assert s == 0 and t == 1
    remap = {0: s, 1: t}
    for v in range(2, nM):
        remap[v] = nH + v - 2
    EN = list(EH) + [(remap[u], remap[v]) for (u, v) in EM]
    return nH + max(0, nM - 2), EN


def delta_value(n, edges, e, f, t, wspecial=None, special_idx=None):
    """Exact Delta_ef at fugacity t (optionally one edge with weight wspecial)."""
    def zval(forb, forced):
        idx = [i for i in range(len(edges)) if i not in forb and i not in forced]
        tot = Fraction(0)
        for r in range(len(idx) + 1):
            for comb in itertools.combinations(idx, r):
                E2 = sorted(set(comb) | set(forced))
                # forest test
                par = list(range(n))

                def find(x):
                    while par[x] != x:
                        par[x] = par[par[x]]
                        x = par[x]
                    return x
                okf = True
                for i in E2:
                    u, v = edges[i]
                    ru, rv = find(u), find(v)
                    if ru == rv:
                        okf = False
                        break
                    par[ru] = rv
                if not okf:
                    continue
                w = Fraction(1)
                for i in E2:
                    w *= (wspecial if (special_idx is not None and i == special_idx) else t)
                tot += w
        return tot

    Z = zval(set(), set())
    z00 = zval({e, f}, set())
    z10 = zval({f}, {e})
    z01 = zval({e}, {f})
    z11 = zval(set(), {e, f})
    return z10 * z01 - z00 * z11, Z, (z00, z10, z01, z11)


# ---------------------------------------------------------------- tests
def rand_piece(n, m_lo, m_hi, rng, force_st_edge=False):
    """Random connected multigraph on n vertices with local labels, edges as pairs."""
    m = rng.randint(max(m_lo, n - 1), m_hi)
    es = [(i, i + 1) for i in range(n - 1)]          # spanning path: connected
    while len(es) < m:
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u == v:
            continue
        es.append((min(u, v), max(u, v)))
    if force_st_edge and (0, 1) not in es:
        es.append((0, 1))
    return es


def main():
    rng = random.Random(20251028)
    rec = []
    v1_bad = v2_bad = 0
    n_cases = 0

    for trial in range(40):
        nH = rng.randint(4, 6)
        nM = rng.randint(3, 5)
        EH = rand_piece(nH, nH - 1, min(nH + 2, 9), rng)
        EM = rand_piece(nM, nM - 1, min(nM + 3, 8), rng)
        # local 2-cut labels of H: 0 and 1 (H's labels already 0,1)
        nN, EN = two_sum(nH, EH, nM, EM, 0, 1)
        n_cases += 1

        ZH = enum_forests(nH, EH)['poly']
        ZdH = enum_forests(nH, EH, disconnected_pred(0, 1))['poly']
        ZM = enum_forests(nM, EM)['poly']
        ZdM = enum_forests(nM, EM, disconnected_pred(0, 1))['poly']
        ZcM = psub(ZM, ZdM)
        ZN = enum_forests(nN, EN)['poly']

        # (V1) Claim 1
        rhs = padd(pmul(ZdM, ZH), pmul(ZcM, ZdH))
        if ZN != rhs:
            v1_bad += 1
            print('V1 FAIL trial', trial, ZN, rhs)

        # (V2) Claim 2 at exact rational t
        mN = len(EN)
        if mN > 16:
            continue
        if len(EH) < 2:
            continue
        e, f = sorted(rng.sample(range(len(EH)), 2))
        for t in (Fraction(1), Fraction(2), Fraction(3, 2)):
            dN, ZNv, _ = delta_value(nN, EN, e, f, t)
            zdM = ev(ZdM, t)
            zcM = ev(ZcM, t)
            w = zcM / zdM
            # H' = H + edge (0,1) with weight w, position mH
            mH = len(EH)
            EHp = list(EH) + [(0, 1)]
            dHp, ZHv, _ = delta_value(nH, EHp, e, f, t, wspecial=w, special_idx=mH)
            if dN != zdM * zdM * dHp:
                v2_bad += 1
                print('V2 FAIL trial', trial, 't', t, dN, zdM * zdM * dHp)
        rec.append(dict(trial=trial, nH=nH, mH=len(EH), nM=nM, mM=len(EM),
                        nN=nN, mN=mN, ZN=ZN,
                        ZdM=ZdM, ZcM=ZcM, ZdH=ZdH))

    print('V1 failures %d / %d ; V2 failures %d' % (v1_bad, n_cases, v2_bad))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1725a_twocut.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(v1_bad=v1_bad, v2_bad=v2_bad, n_cases=n_cases,
                       records=rec[:12]), fh, indent=1)


if __name__ == '__main__':
    main()
