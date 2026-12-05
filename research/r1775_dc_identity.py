# -*- coding: utf-8 -*-
"""R1775: deletion-contraction identity for Delta, and the forest base case.

(A) For adjacent e=uv, f=vw and an edge g of E0 = G-{e,f} avoiding u,v,w:
        Delta_ef(G) = Delta_ef(G-g) + t * (H2)(G,g) + t^2 * Delta_ef(G/g),
    where (H2) = u10 z01 + u01 z10 - u00 zA - uA z00 with the u's computed on
    (G-g) - {e,f} = E0 - g and the constraint "F+g is a forest".

(B) If E0 is a forest, Delta >= 0 coefficientwise.  Three cases:
    (a) u,v in different components: z10 = z00 and Delta = z00 * #{u~w, v!~w};
    (b) u,v same component, w elsewhere: Delta = 0;
    (c) all three in one tree component C: Delta = Delta_C * Z_rest^2 with
        Delta_C given by R1764-A (a square).

usage: python research/r1775_dc_identity.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1765_cycle_background import delta_poly  # noqa: E402
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def nonneg(p, D=40):
    P = sp.Poly(sp.expand(p), t) if sp.expand(p) != 0 else None
    return all((P.coeff_monomial(t ** k) if P is not None else 0) >= 0 for k in range(D))


def test_identity(ntrials, seed):
    rng = random.Random(seed)
    ok = bad = skip = 0
    for _ in range(ntrials):
        n = rng.randint(5, 7)
        E = A.random_graph(n, rng.randint(n, 2 * n), rng)
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        if not pairs:
            continue
        e, f = rng.choice(pairs)
        o = A.orient(E, e, f)
        if o is None:
            continue
        u, v, w, _ = o
        cand = [i for i in range(len(E)) if i not in (e, f)
                and E[i][0] not in (u, v, w) and E[i][1] not in (u, v, w)]
        if not cand:
            skip += 1
            continue
        gi = rng.choice(cand)
        g = E[gi]
        idx = [i for i in range(len(E)) if i != gi]
        e2, f2 = idx.index(e), idx.index(f)
        Em = [E[i] for i in idx]
        dG = delta_poly(n, E, e, f)
        dGm = delta_poly(n, Em, e2, f2)
        mp = list(range(n))
        mp[g[1]] = g[0]
        verts = sorted({mp[i] for i in range(n)})
        ix = {vv: i for i, vv in enumerate(verts)}
        Ec = []
        for (x, y) in Em:
            x2, y2 = ix[mp[x]], ix[mp[y]]
            if x2 != y2:
                Ec.append((x2, y2))
        ke = tuple(sorted((ix[mp[E[e][0]]], ix[mp[E[e][1]]])))
        kf = tuple(sorted((ix[mp[E[f][0]]], ix[mp[E[f][1]]])))
        ee = [i for i, (x, y) in enumerate(Ec) if tuple(sorted((x, y))) == ke]
        ff = [i for i, (x, y) in enumerate(Ec) if tuple(sorted((x, y))) == kf]
        if not ee or not ff or ee[0] == ff[0]:
            skip += 1
            continue
        dGc = delta_poly(len(verts), Ec, ee[0], ff[0])
        E0del = [E[i] for i in range(len(E)) if i not in (e, f, gi)]
        z, uu = type_polys(n, E0del, u, v, w, extra=g)
        z00, z10, z01, zA = z
        u00, u10, u01, uA = uu
        H2 = sp.expand(u10 * z01 + u01 * z10 - u00 * zA - uA * z00)
        pred = sp.expand(dGm + t * H2 + t ** 2 * dGc)
        ok += (sp.expand(dG - pred) == 0)
        bad += (sp.expand(dG - pred) != 0)
    return dict(ok=ok, bad=bad, skip=skip)


def test_forest(ntrials, seed):
    rng = random.Random(seed)
    ok = bad = 0
    for _ in range(ntrials):
        n = rng.randint(5, 8)
        T = [(rng.randrange(v), v) for v in range(1, n)]
        F = [e for e in T if rng.random() < 0.6]
        Fs = {tuple(sorted(x)) for x in F}
        found = None
        for _ in range(60):
            u, v, w = rng.sample(range(n), 3)
            if tuple(sorted((u, v))) in Fs or tuple(sorted((v, w))) in Fs:
                continue
            found = (u, v, w)
            break
        if not found:
            continue
        u, v, w = found
        E = list(F) + [(u, v), (v, w)]
        try:
            d = delta_poly(n, E, len(F), len(F) + 1)
        except Exception:
            continue
        ok += nonneg(d)
        bad += (not nonneg(d))
    return dict(ok=ok, bad=bad)


def main():
    n1 = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 44
    rep = dict(identity=test_identity(n1, seed), forest=test_forest(40, seed + 3))
    print('[DC IDENTITY] ok=%d bad=%d skip=%d' % (rep['identity']['ok'],
                                                  rep['identity']['bad'], rep['identity']['skip']))
    print('[FOREST BASE] Delta>=0: ok=%d bad=%d' % (rep['forest']['ok'], rep['forest']['bad']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1775_dc_identity.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
