# -*- coding: utf-8 -*-
"""R1822: complement form of (H2) and the A*D_h split test.

With the five types A,B,B',E,D (u,v,w connectivity) on E0-g and on H'=(E0-g+g)/g,
regrouping R1779-A gives

  (H2) = E_h (Z-D) + E (Z_h-D_h) + B B'_h + B_h B'  -  A D_h - A_h D.

Every factor in the first group is a nonnegative count; only the two A*D products
carry the sign.  We test
  (i)  the identity, against a direct computation of (H2);
  (ii) the two term-wise splits  A D_h <= E_h (Z-D)  and  A_h D <= E (Z_h-D_h).

usage: python research/r1822_complement_form.py
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def remove_idx(E, idxs):
    return [x for i, x in enumerate(E) if i not in idxs]


def five(n, edges, u, v, w):
    """(A,B,Bp,E,D) forest counts by connectivity of u,v,w."""
    c = [sp.Integer(0)] * 5
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k, ok = 0, True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                k += 1
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        uv = find(u) == find(v)
        vw = find(v) == find(w)
        uw = find(u) == find(w)
        idx = 4 if (uv and vw) else (3 if (uv and not vw) else (2 if (vw and not uv) else (1 if (uw and not uv and not vw) else 0)))
        # order: A,B,Bp,E,D
        if uv and vw:
            c[4] += t ** k
        elif uv:
            c[1] += t ** k
        elif vw:
            c[2] += t ** k
        elif uw:
            c[3] += t ** k
        else:
            c[0] += t ** k
    return [sp.expand(x) for x in c]


def H2(n, E, ie, jf, E0, ig, u, v, w):
    F0 = remove_idx(E0, {ig})
    z, uu = type_polys(n, F0, u, v, w, extra=E0[ig])
    return sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])


def contract_clean(n, E0, ig, u, v, w):
    """contract E0[ig] (assumed clean: no terminal at its ends)."""
    a, b = sorted(E0[ig])
    mp = {i: (a if i == b else i) for i in range(n)}
    out = []
    for i, (p, q) in enumerate(E0):
        if i == ig:
            continue
        p2, q2 = mp[p], mp[q]
        if p2 != q2:
            out.append((min(p2, q2), max(p2, q2)))
    return out, mp[u], mp[v], mp[w]


def cvec(p, D=16):
    P = sp.Poly(sp.expand(p), t)
    return [P.coeff_monomial(t ** k) for k in range(D)] if not P.is_zero else [0] * D


def ge(p, q):
    return all(a >= b for a, b in zip(cvec(p), cvec(q)))


def main():
    rng = random.Random(5)
    rows = []
    idbad = 0
    split1 = split2 = split_sum = 0
    ntest = 0
    for trial in range(60):
        n = rng.randint(5, 7)
        allp = [(p, q) for p in range(n) for q in range(p + 1, n)]
        m = rng.randint(n, min(len(allp), 11))
        E = rng.sample(allp, m)
        cand = []
        for i, (a, b) in enumerate(E):
            for j, (c, d) in enumerate(E):
                if j == i:
                    continue
                if b == c and len({a, b, d}) == 3:
                    cand.append((i, j, a, b, d))
                if b == d and len({a, b, c}) == 3:
                    cand.append((i, j, a, b, c))
                if a == c and len({b, a, d}) == 3:
                    cand.append((i, j, b, a, d))
                if a == d and len({b, a, c}) == 3:
                    cand.append((i, j, b, a, c))
        if not cand:
            continue
        ie, jf, u, v, w = rng.choice(cand)
        E0 = [E[i] for i in range(len(E)) if i not in (ie, jf)]
        for ig in range(len(E0)):
            g = E0[ig]
            if set(g) & {u, v, w}:
                continue          # complement form needs a clean g
            F0 = remove_idx(E0, {ig})
            F5 = five(n, F0, u, v, w)
            A, B, Bp, E_, D_ = F5
            Z = sp.expand(A + B + Bp + E_ + D_)
            Hc, u2, v2, w2 = contract_clean(n, E0, ig, u, v, w)
            H5 = five(n, Hc, u2, v2, w2)
            Ah, Bh, Bph, Eh, Dh = H5
            Zh = sp.expand(Ah + Bh + Bph + Eh + Dh)
            h2 = H2(n, E, ie, jf, E0, ig, u, v, w)
            pred = sp.expand(Eh * (Z - D_) + E_ * (Zh - Dh) + B * Bph + Bh * Bp - A * Dh - Ah * D_)
            ok = sp.expand(pred - h2) == 0
            idbad += 0 if ok else 1
            ntest += 1
            s1 = ge(Eh * (Z - D_), A * Dh)
            s2 = ge(E_ * (Zh - Dh), Ah * D_)
            split1 += 1 if s1 else 0
            split2 += 1 if s2 else 0
            split_sum += 1 if (s1 and s2) else 0
            rows.append(dict(trial=trial, g=list(g), identity=ok, split1=s1, split2=s2,
                             H2=str(sp.factor(h2))))
    print('[identity] %d/%d' % (ntest - idbad, ntest))
    print('[split A*Dh <= Eh(Z-D)] %d/%d' % (split1, ntest))
    print('[split Ah*D <= E(Zh-Dh)] %d/%d' % (split2, ntest))
    print('[both] %d/%d' % (split_sum, ntest))
    bad = [r for r in rows if not (r['split1'] and r['split2'])]
    for r in bad[:5]:
        print('  counter:', r['g'], 'split1', r['split1'], 'split2', r['split2'])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1822_complement_form.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(
        dict(identity_ok=ntest - idbad, n=ntest, split1=split1, split2=split2,
             split_both=split_sum, rows=rows), indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
