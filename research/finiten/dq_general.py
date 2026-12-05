"""R1963 probe: remove Hu's u_e(f)=0 hypothesis in Lemma 4.4.

Hu (arXiv:2610.00549) Lemma 4.4 (under u_e(f)=0):
  dQ := Q(G-e)+Q(G-f)-Q(G)-Q(G-e-f) = -f(G)/(2(1-r_e)(1-r_f)),
  f(G) = sum_g u_e(g)^2 u_f(g)^2 + 3 sum_g u_e(g) u_f(g) s_e(g) s_f(g).
Here we compute the exact residual for u_e(f) != 0 and look for its structure.
"""
import sys, itertools, random
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from second_shell_electrical import forest_counts, connected, pinv_apply

def graph_data(n, edges, u, v, w):
    def eidx(a, b):
        for i, (x, y) in enumerate(edges):
            if {x, y} == {a, b}:
                return i
        return None
    ie, jf = eidx(u, v), eidx(v, w)
    if ie is None or jf is None:
        return None
    ed = [e for i, e in enumerate(edges) if i != ie]
    ef = [e for i, e in enumerate(edges) if i != jf]
    efd = [e for i, e in enumerate(ed) if i != (jf - (1 if jf > ie else 0))]
    if not (connected(n, edges) and connected(n, ed) and connected(n, efd)):
        return None
    ZG, ZDe, ZDf, ZDef = forest_counts(n, edges), forest_counts(n, ed), forest_counts(n, ef), forest_counts(n, efd)
    def Q(c, nn):
        tau = c[nn - 1] if nn - 1 < len(c) else 0
        t2 = c[nn - 2] if nn - 2 < len(c) else 0
        return Fr(t2, tau) if tau else None
    QG, QDe, QDf, QDef = Q(ZG, n), Q(ZDe, n), Q(ZDf, n), Q(ZDef, n)
    if None in (QG, QDe, QDf, QDef):
        return None
    dQ = QDe + QDf - QG - QDef
    # electrical
    def bvec(a, b):
        x = [Fr(0)] * n; x[a] += 1; x[b] -= 1; return x
    be, bf = bvec(u, v), bvec(v, w)
    ve = pinv_apply(n, edges, be)
    vf = pinv_apply(n, edges, bf)
    o = 0
    ve = [x - ve[o] for x in ve]
    vf = [x - vf[o] for x in vf]
    def udiff(h, a, b):
        return h[a] - h[b]
    def ssum(h, a, b):
        return h[a] + h[b]
    re = sum(be[i] * ve[i] for i in range(n))
    rf = sum(bf[i] * vf[i] for i in range(n))
    uef = udiff(vf, u, v)
    fG = Fr(0)
    for (a, b) in edges:
        ue = udiff(ve, a, b); uf = udiff(vf, a, b)
        se = ssum(ve, a, b); sf = ssum(vf, a, b)
        fG += ue * ue * uf * uf + 3 * ue * uf * se * sf
    return dict(dQ=dQ, re=re, rf=rf, uef=uef, fG=fG, ve=ve, vf=vf, n=n, edges=edges, uv=(u, v, w))

def main():
    rng = random.Random(31)
    rows = []
    for _ in range(120):
        n = rng.randint(5, 7)
        allp = list(itertools.combinations(range(n), 2))
        m = rng.randint(n, min(len(allp), 11))
        edges = rng.sample(allp, m)
        if not connected(n, edges):
            continue
        for v in range(n):
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            for u, w in itertools.combinations(nb, 2):
                r = graph_data(n, edges, u, v, w)
                if r is None:
                    continue
                pred = -r['fG'] / (2 * (1 - r['re']) * (1 - r['rf']))
                resid = r['dQ'] - pred
                rows.append((r, pred, resid))
    print('cases', len(rows))
    # how often does the u_e(f)=0 formula hold exactly?
    exact = sum(1 for r, p, res in rows if res == 0)
    print('resid==0:', exact)
    # look at residuals for nonzero u_e(f)
    for r, p, res in rows[:12]:
        if r['uef'] != 0:
            print('n=%d uef=%s dQ=%s pred=%s resid=%s resid/uef=%s' % (
                r['n'], r['uef'], r['dQ'], p, res, Fr(res, 1) / r['uef']))

if __name__ == '__main__':
    main()
