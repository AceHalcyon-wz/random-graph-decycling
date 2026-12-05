"""R1716: ear-insertion recursion for the Kahn functional Q_{ef} of the t-arboreal gas.

SETTING.  G0 a finite simple graph, p,q two DISTINCT NON-ADJACENT vertices, h >= 1.
Let G be obtained from G0 by inserting an internal path ("ear") p = x_0, x_1, ..., x_h = q
of h new edges and h-1 new internal vertices.  Write

    Z_G(t)   = sum_{F forest of G} t^{|F|},
    Z0(t)    = sum_{F forest of G0} t^{|F|},
    Zc(t)    = sum_{F forest of G0, p ~_F q} t^{|F|}          ("connected" part),

and for an edge e (of G0) write d_e Z := sum_{F ni e} t^{|F|-1}.

EXACT IDENTITY (R1716-A).
    Z_G = v Z0 - u Zc,                    v := (1+t)^h,  u := t^h,
and for any two edges e, f of G0, with Q_A := (d_e Z_A)(d_f Z_A) - Z_A d_e d_f Z_A,

    Q_G(e,f) = v^2 Q0(e,f) + u^2 Qc(e,f) - u v C(e,f),
    C(e,f)   = (d_e Z0)(d_f Zc) + (d_e Zc)(d_f Z0) - Z0 d_e d_f Zc - Zc d_e d_f Z0.

So Q_G >= 0 follows from Q0 >= 0, Qc >= 0 and C <= 0.

This file (i) verifies the identity as a polynomial identity in t, and (ii) reports the
empirical sign of C.  A uniformly negative C would close the induction; a mixed sign is a
precise bottleneck statement (and reduces the ear route to nothing new).
"""

import itertools
from fractions import Fraction

import numpy as np


# ---------------------------------------------------------------- polynomials
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def psub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    if not a or not b:
        return [0]
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def pshift(a, k):
    return [0] * k + list(a)


def peval(a, t):
    v = Fraction(0)
    tt = Fraction(1)
    for c in a:
        v += c * tt
        tt *= t
    return v


def ptrim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


# ---------------------------------------------------------------- forest enumeration
def forests(n, edges):
    """All forests as frozensets of edge indices (acyclic subsets)."""
    m = len(edges)
    out = []
    for mask in range(1 << m):
        p = list(range(n))

        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]
                x = p[x]
            return x

        ok = True
        sel = []
        for i in range(m):
            if mask >> i & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                p[ra] = rb
                sel.append(i)
        if ok:
            out.append((tuple(sel), len(sel)))
    return out


def Zfun(n, edges, require_connected=None):
    """Polynomial sum over forests of t^|F|, optionally requiring p~q (a pair (p,q))."""
    m = len(edges)
    tot = [0]
    fs = forests(n, edges)
    for sel, k in fs:
        if require_connected is not None:
            p_, q_ = require_connected
            p = list(range(n))

            def find(x):
                while p[x] != x:
                    p[x] = p[p[x]]
                    x = p[x]
                return x

            for i in sel:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    p[ra] = rb
            if find(p_) != find(q_):
                continue
        tot = padd(tot, pshift([1], k))
    return tot, fs


def dZ(n, edges, e_idx, fs=None):
    """sum_{F ni e} t^{|F|-1}."""
    if fs is None:
        fs = forests(n, edges)
    tot = [0]
    for sel, k in fs:
        if e_idx in sel:
            tot = padd(tot, pshift([1], k - 1))
    return tot


def d2Z(n, edges, e_idx, f_idx, fs=None):
    if fs is None:
        fs = forests(n, edges)
    tot = [0]
    for sel, k in fs:
        if e_idx in sel and f_idx in sel:
            tot = padd(tot, pshift([1], k - 2))
    return tot


def Qfun(Z, deZ, dfZ, defZ):
    return psub(pmul(deZ, dfZ), pmul(Z, defZ))


# ---------------------------------------------------------------- one experiment
def run_case(n0, edges0, p, q, h, e_idx, f_idx, verbose=False):
    """Compare Q_G on G0 + ear(p,q,h) with the R1716-A formula."""
    # G0 quantities
    Z0, fs0 = Zfun(n0, edges0)
    Zc, _ = Zfun(n0, edges0, require_connected=(p, q))
    deZ0 = dZ(n0, edges0, e_idx, fs0)
    dfZ0 = dZ(n0, edges0, f_idx, fs0)
    defZ0 = d2Z(n0, edges0, e_idx, f_idx, fs0)
    Q0 = Qfun(Z0, deZ0, dfZ0, defZ0)

    # "connected" analogues: derivatives restricted to p~q forests
    fs_c = [item for item in forests(n0, edges0)
            if _conn(n0, edges0, item[0], p, q)]
    deZc = dZ(n0, edges0, e_idx, fs_c)
    dfZc = dZ(n0, edges0, f_idx, fs_c)
    defZc = d2Z(n0, edges0, e_idx, f_idx, fs_c)
    Qc = Qfun(Zc, deZc, dfZc, defZc)

    # cross term
    C = psub(padd(pmul(deZ0, dfZc), pmul(deZc, dfZ0)),
             padd(pmul(Z0, defZc), pmul(Zc, defZ0)))

    # build G = G0 + ear(p,q,h)
    edges = list(edges0)
    verts = n0
    prev = p
    for s in range(1, h):
        edges.append((prev, verts))
        prev = verts
        verts += 1
    edges.append((prev, q))
    n = verts
    ZG, fsG = Zfun(n, edges)
    # locate e, f in the new edge list: they are the first len(edges0) entries
    deZG = dZ(n, edges, e_idx, fsG)
    dfZG = dZ(n, edges, f_idx, fsG)
    defZG = d2Z(n, edges, e_idx, f_idx, fsG)
    QG = Qfun(ZG, deZG, dfZG, defZG)

    # predicted
    v = [1] + [0] * h
    for _ in range(h):
        v = pmul(v, [1, 1])
    u = pshift([1], h)
    pred = psub(padd(pmul(pmul(v, v), Q0), pmul(pmul(u, u), Qc)),
                pmul(pmul(u, v), C))

    # also check Z_G = v Z0 - u Zc
    Zpred = psub(pmul(v, Z0), pmul(u, Zc))
    okZ = ptrim(ZG[:]) == ptrim(Zpred[:])
    okQ = ptrim(QG[:]) == ptrim(pred[:])
    return dict(okZ=okZ, okQ=okQ, Q0=Q0, Qc=Qc, C=C, QG=QG, Z0=Z0, Zc=Zc, v=v, u=u)


def _conn(n, edges, sel, p, q):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for i in sel:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    return find(p) == find(q)


def sign_at(poly, t):
    v = peval(poly, t)
    return 0 if v == 0 else (1 if v > 0 else -1)


def main():
    rng = np.random.default_rng(20261027)
    print("=" * 78)
    print("R1716-A: identity checks (polynomial level)")
    print("   n0  m0   h   Z-identity   Q-identity")
    nZ = nQ = tot = 0
    examples = []
    for n0 in range(4, 8):
        for _ in range(40):
            m0 = int(rng.integers(n0, min(2 * n0, 11)))
            edges0 = [tuple(sorted(rng.choice(n0, 2, replace=False).tolist()))
                      for _ in range(m0)]
            edges0 = list(dict.fromkeys(edges0))
            if len(edges0) < 2:
                continue
            # choose non-adjacent p,q
            cand = [(a, b) for a in range(n0) for b in range(a + 1, n0)
                    if (a, b) not in edges0 and (b, a) not in edges0]
            if not cand:
                continue
            p, q = cand[int(rng.integers(len(cand)))]
            i, j = sorted(rng.choice(len(edges0), 2, replace=False).tolist())
            for h in (1, 2):
                r = run_case(n0, edges0, p, q, h, i, j)
                tot += 1
                nZ += bool(r["okZ"])
                nQ += bool(r["okQ"])
                if not r["okQ"] and len(examples) < 4:
                    examples.append((n0, edges0, p, q, h, i, j))
    print("   cases=%d   Z-identity %d/%d   Q-identity %d/%d" % (tot, nZ, tot, nQ, tot))
    for e in examples:
        print("   FAIL", e)

    print("=" * 78)
    print("sign census of C(e,f):   C <= 0 closes the induction (Q0,Qc >= 0 => QG >= 0)")
    cnt = {}
    neg_examples = []
    Q0neg = Qcneg = 0
    tot2 = 0
    for n0 in range(4, 8):
        for _ in range(60):
            m0 = int(rng.integers(n0, min(2 * n0, 11)))
            edges0 = [tuple(sorted(rng.choice(n0, 2, replace=False).tolist()))
                      for _ in range(m0)]
            edges0 = list(dict.fromkeys(edges0))
            if len(edges0) < 2:
                continue
            cand = [(a, b) for a in range(n0) for b in range(a + 1, n0)
                    if (a, b) not in edges0 and (b, a) not in edges0]
            if not cand:
                continue
            p, q = cand[int(rng.integers(len(cand)))]
            i, j = sorted(rng.choice(len(edges0), 2, replace=False).tolist())
            r = run_case(n0, edges0, p, q, 1, i, j)
            if not r["okQ"]:
                continue
            tot2 += 1
            for t in (Fraction(1), Fraction(2), Fraction(10)):
                sg = sign_at(r["C"], t)
                cnt[sg] = cnt.get(sg, 0) + 1
                if sg > 0 and len(neg_examples) < 6:
                    neg_examples.append((n0, edges0, p, q, (i, j), str(t),
                                         [str(x) for x in r["C"][:8]]))
            if sign_at(r["Q0"], Fraction(2)) < 0:
                Q0neg += 1
            if sign_at(r["Qc"], Fraction(2)) < 0:
                Qcneg += 1
    print("   cases=%d   sign(C) census at t=1,2,10 : %s" % (tot2, cnt))
    print("   Q0<0 at t=2: %d ;  Qc<0 at t=2: %d" % (Q0neg, Qcneg))
    for e in neg_examples:
        print("   C>0 example:", e)

    print("=" * 78)
    print("spot check: C on C_4 with (p,q) the two nonadjacent vertices,")
    print("  G0 = C_4, ear h=1 reconstructs K_4-e; e,f two edges of C_4")
    edges0 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    for (i, j) in [(0, 1), (0, 2)]:
        r = run_case(4, edges0, 0, 2, 1, i, j)
        print("   e=%s f=%s  okQ=%s  C=%s  Q0=%s  Qc=%s"
              % (edges0[i], edges0[j], r["okQ"], r["C"], r["Q0"], r["Qc"]))


if __name__ == "__main__":
    main()
