"""R1967 probe: conjecture  H1 = tau^2 * [ -f/2 + 2 u_e(f)^2 (Q(G)+Q(G-ef)) ].

f(G) = sum_g u_e(g)^2 u_f(g)^2 + 3 sum_g u_e(g)u_f(g)s_e(g)s_f(g)   (Hu Lemma 4.4),
with mean-zero potentials.  e=(u,v), f=(v,w) adjacent terminal edges.
"""
import sys, itertools, random
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from second_shell_electrical import forest_counts, connected, pinv_apply, delete_graph


def data(n, edges, ie, jf):
    ed = [e for i, e in enumerate(edges) if i != ie]
    ef = [e for i, e in enumerate(edges) if i != jf]
    efd = [e for i, e in enumerate(ed) if i != (jf - (1 if jf > ie else 0))]
    if not (connected(n, ed) and connected(n, efd)):
        return None
    ZG, ZDe, ZDf, ZDef = forest_counts(n, edges), forest_counts(n, ed), forest_counts(n, ef), forest_counts(n, efd)
    def Q(c, nn):
        tau = c[nn - 1] if nn - 1 < len(c) else 0
        t2 = c[nn - 2] if nn - 2 < len(c) else 0
        return Fr(t2, tau) if tau else None
    QG, QDe, QDf, QDef = Q(ZG, n), Q(ZDe, n), Q(ZDf, n), Q(ZDef, n)
    if None in (QG, QDe, QDf, QDef):
        return None
    def mul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out
    d1 = mul(ZDe, ZDf); d2 = mul(ZG, ZDef)
    L = max(len(d1), len(d2))
    D = [(d1[i] if i < len(d1) else 0) - (d2[i] if i < len(d2) else 0) for i in range(L)][2:]
    H1 = Fr(D[2 * n - 5]) if 2 * n - 5 < len(D) else Fr(0)
    a, b = edges[ie]; c, d = edges[jf]
    be = [Fr(0)] * n; be[a] += 1; be[b] -= 1
    bf = [Fr(0)] * n; bf[c] += 1; bf[d] -= 1
    ve = pinv_apply(n, edges, be); vf = pinv_apply(n, edges, bf)
    o = 0
    ve = [x - ve[o] for x in ve]; vf = [x - vf[o] for x in vf]
    uef = vf[a] - vf[b]
    fG = Fr(0)
    for (x, y) in edges:
        ue = ve[x] - ve[y]; uf = vf[x] - vf[y]
        se = ve[x] + ve[y]; sf = vf[x] + vf[y]
        fG += ue * ue * uf * uf + 3 * ue * uf * se * sf
    tau = ZG[n - 1]
    pred = Fr(tau * tau) * (-fG / 2 + 2 * uef * uef * (QG + QDef))
    return H1, pred, dict(u=uef, f=fG, QG=QG, Qef=QDef, tau=tau)


def main():
    rng = random.Random(4321)
    tot = 0; bad = 0; first = None
    for _ in range(150):
        n = rng.randint(5, 7)
        allp = list(itertools.combinations(range(n), 2))
        m = rng.randint(n, min(len(allp), 11))
        edges = rng.sample(allp, m)
        if not connected(n, edges):
            continue
        for v in range(n):
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            for u, w in itertools.combinations(nb, 2):
                def eidx(a, b):
                    for i, (x, y) in enumerate(edges):
                        if {x, y} == {a, b}:
                            return i
                    return None
                ie, jf = eidx(u, v), eidx(v, w)
                r = data(n, edges, ie, jf)
                if r is None:
                    continue
                tot += 1
                if r[0] != r[1]:
                    bad += 1
                    if first is None:
                        first = (n, edges, (u, v, w), r)
    print('cases', tot, 'mismatch', bad)
    if first:
        print('first mismatch:', first)


if __name__ == '__main__':
    main()
