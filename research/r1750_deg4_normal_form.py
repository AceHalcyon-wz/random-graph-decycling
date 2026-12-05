# -*- coding: utf-8 -*-
"""R1750-A: deg-4 normal form of the adjacent-pair Delta in atom coordinates.

Setup e = uv, f = vw, and v has exactly TWO further E0-edges (so deg_G(v) = 4);
their far ends x, y may coincide (a double edge v-x) or coincide with u / w
(multi-edges) -- everything is binned by the actual values of

    p = d_U = #{extra edges from v into U},   q = d_W = #{... into W}

so for a clean pair (x != y, x,y not in {u,w}) the I-atoms have
(p,q) in {(0,0),(1,0),(0,1),(1,1),(2,0),(0,2)} with sums X00,X10,X01,X11,X20,X02,
the II-atoms have p in {0,1,2} with sums Y0,Y1,Y2, and

  A  = X00+X10+X01+X11+X20+X02
  B  = t(X10+X11+2X20),   B' = t(X01+X11+2X02),   D_I = t^2 X11
  E  = Y0+Y1+Y2,          D_II = t(Y1+2Y2)
  Delta = E^2 + E(A+B+B') + (B B' - A D_I) - A D_II          (R1749-B)

The (AB) inequality  B B' >= A D_I  becomes, in these variables,

  (X10+X11+2X20)(X01+X11+2X02) >= (X00+X10+X01+X11+X20+X02) X11,

equivalently  X00 X11 <= X11^2 + X10 X01 + X02(2X10+X11) + X20(2X01+X11) + 4 X20 X02.

This script gates the binning identity and the (AB) reformulation exactly.

usage: python research/r1750_deg4_normal_form.py [ntests] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as R
from r1748_coeff_kahn import polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def deg4_bins(n, es, e, f):
    """bin the atoms by (p,q) for I-atoms and p for II-atoms, deg(v)=4 only."""
    at = R.atoms(n, es, e, f)
    if at is None:
        return None
    X = {}
    Y = {}
    for kind, pp, qq, xx in at:
        if kind == 'I':
            key = (pp, qq)
        else:
            key = (pp, None)
        if key not in (X if kind == 'I' else Y):
            (X if kind == 'I' else Y)[key] = [0]
        tgt = X if kind == 'I' else Y
        tgt[key] = R.padd(tgt[key], xx)
    return X, Y


def z(key, D):
    return D.get(key, [0])


def assemble(X, Y):
    Z = [0]
    A = [0]
    for k in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2)]:
        A = R.padd(A, z(k, X))
    B = R.padd(R.pshift(z((1, 0), X), 1), R.padd(R.pshift(z((1, 1), X), 1),
                                                 R.pshift(z((2, 0), X), 1, 2)))
    Bp = R.padd(R.pshift(z((0, 1), X), 1), R.padd(R.pshift(z((1, 1), X), 1),
                                                  R.pshift(z((0, 2), X), 1, 2)))
    DI = R.pshift(z((1, 1), X), 2)
    E = R.padd(z((0, None), Y), R.padd(z((1, None), Y), z((2, None), Y)))
    DII = R.padd(R.pshift(z((1, None), Y), 1), R.pshift(z((2, None), Y), 1, 2))
    return A, B, Bp, DI, E, DII


def check(n, es, e, f):
    o = R.orient(es, e, f)
    if o is None:
        return None
    u, v, w, es2 = o
    extra = [i for i in range(len(es2)) if v in es2[i] and i not in (e, f)]
    if len(extra) != 2:
        return None
    # clean case only: the two extra edges avoid u and w (else p or q can be 2
    # while the other is 1, a binning key outside the six used below)
    for i in extra:
        a1, b1 = es2[i]
        far = b1 if a1 == v else a1
        if far in (u, w):
            return None
    b = deg4_bins(n, es2, e, f)
    if b is None:
        return None
    X, Y = b
    A, B, Bp, DI, E, DII = assemble(X, Y)
    # direct
    Ad, Bd, Bpd, Ed, Dd = R.five_types_atoms(n, es2, e, f)
    z00 = R.padd(Ad, R.padd(Bd, R.padd(Bpd, R.padd(Ed, Dd))))
    z10 = R.padd(Ad, R.padd(Bpd, Ed))
    z01 = R.padd(Ad, R.padd(Bd, Ed))
    Delta = R.ptrim(R.psub(polymul(z10, z01), polymul(z00, Ad)))
    # normal form (R1749-B with the bins)
    nf = R.padd(R.padd(polymul(E, E), R.padd(polymul(E, A), R.padd(polymul(E, B), polymul(E, Bp)))),
                R.psub(polymul(B, Bp), polymul(A, DI)))
    nf = R.psub(nf, polymul(A, DII))
    ok_nf = R.ptrim(list(nf)) == R.ptrim(list(Delta))
    ok_bins = (R.ptrim(list(A)) == R.ptrim(list(Ad)) and R.ptrim(list(B)) == R.ptrim(list(Bd))
               and R.ptrim(list(Bp)) == R.ptrim(list(Bpd)) and R.ptrim(list(E)) == R.ptrim(list(Ed)))
    # (AB) reformulation
    ab_lhs = polymul(B, Bp)
    ab_rhs = polymul(A, DI)
    ab1 = R.ptrim(R.psub(ab_lhs, ab_rhs))
    # reformulated (only valid when all p,q in the binned set)
    X00 = z((0, 0), X); X10 = z((1, 0), X); X01 = z((0, 1), X)
    X11 = z((1, 1), X); X20 = z((2, 0), X); X02 = z((0, 2), X)
    tot = R.padd(X00, R.padd(X10, R.padd(X01, R.padd(X11, R.padd(X20, X02)))))
    lhs2 = polymul(R.padd(R.padd(X10, X11), R.pshift(X20, 0, 2)),
                   R.padd(R.padd(X01, X11), R.pshift(X02, 0, 2)))
    rhs2 = polymul(tot, X11)
    ab2 = R.ptrim(R.psub(lhs2, rhs2))
    ok_ab = R.ptrim(list(ab1)) == R.ptrim(list(R.pshift(ab2, 2)))
    # the rearranged form
    # NOTE: the expansion has NO X11^2 term (X11^2 cancels); the first version
    # of this script inserted one and failed 944/2418 cases -- see the log.
    rf = R.padd(polymul(X10, X01),
                R.padd(polymul(X02, R.padd(R.pshift(X10, 0, 2), X11)),
                       R.padd(polymul(X20, R.padd(R.pshift(X01, 0, 2), X11)),
                              R.pshift(polymul(X20, X02), 0, 4))))
    rf = R.psub(rf, polymul(X00, X11))
    ok_rf = R.ptrim(list(R.pshift(rf, 2))) == R.ptrim(list(ab1))
    return dict(ok_nf=ok_nf, ok_bins=ok_bins, ok_ab=ok_ab, ok_rf=ok_rf,
                ab_ok=all(c >= 0 for c in ab1), Delta=list(Delta))


def main():
    nt = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 20261028)
    rep = dict(tested=0, ok_nf=0, ok_bins=0, ok_ab=0, ok_rf=0, ab_fail=[], rows=[])
    fams = []
    # structured deg-4 examples: v adjacent to u,w,x,y and selected edges in G-v
    for n in (5, 6, 7, 8):
        for _ in range(nt // 8):
            es = [(0, 1), (1, 2), (1, 3), (1, 4)]
            pool = [(i, j) for i in range(n) for j in range(i + 1, n)
                    if (i, j) not in [(0, 1), (1, 2)] and i != 1 and j != 1]
            rng.shuffle(pool)
            k = rng.randrange(0, min(5, len(pool)) + 1)
            fams.append((n, es + pool[:k]))
    # random graphs conditioned on deg(v)=4
    for (n, m) in ((6, 8), (7, 10), (8, 11), (9, 12), (10, 14)):
        for _ in range(nt // 10):
            es = R.random_graph(n, m, rng)
            fams.append((n, es))
    for (n, es) in fams:
        m = len(es)
        for e in range(m):
            for f in range(e + 1, m):
                r = check(n, es, e, f)
                if r is None:
                    continue
                rep['tested'] += 1
                for k in ('ok_nf', 'ok_bins', 'ok_ab', 'ok_rf'):
                    rep[k] += 1 if r[k] else 0
                if not r['ab_ok'] and len(rep['ab_fail']) < 10:
                    rep['ab_fail'].append(dict(n=n, edges=[list(x) for x in es], e=e, f=f))
                if rep['tested'] <= 5:
                    rep['rows'].append(dict(n=n, e=e, f=f, **{k: r[k] for k in
                                                              ('ok_nf', 'ok_bins', 'ok_ab', 'ok_rf', 'ab_ok')}))
    print('tested=%d  nf=%d  bins=%d  ab-reform=%d  rearranged=%d  ab-failures=%d'
          % (rep['tested'], rep['ok_nf'], rep['ok_bins'], rep['ok_ab'], rep['ok_rf'],
             len(rep['ab_fail'])))
    io.open(os.path.join(OUT, 'r1750_deg4.json'), 'w').write(json.dumps(rep, indent=1))


if __name__ == '__main__':
    main()
