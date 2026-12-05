# -*- coding: utf-8 -*-
"""R2372 probe: explicit exchange map for the terminal-edge inequality.

Target (terminal edge e=uv):
    Z_A(G) * Z_{A_e}(G) >= Z_1(G) * Z_e(G),      A = {u !~ v}, Z_1 = {u,v,w pairwise sep},
    A_e = {forests containing e with w separated from u,v},  Z_e = {forests containing e}.

Map on pairs (F,G):  F in Z_1, G in Z_e.
  if w !~_G u :  (F,G) -> (F,G)                      (identity; G already in A_e)
  else         :  P = unique u-w path in G ; pick h = an edge of P (h != e) whose
                  endpoints lie in different F-components (exists: F separates w from u,v)
                  (F,G) -> (F + h, G - h)
Checks: F+h is a forest, u !~ v still, G-h contains e, w !~ u in G-h,
        |F+h| + |G-h| = |F| + |G|.
Open point: injectivity (fibre control).  This script measures fibre sizes exactly.
"""
import itertools
import json
import os
from fractions import Fraction


def find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


def is_forest(n, E, mask):
    p = list(range(n))
    for i in range(len(E)):
        if (mask >> i) & 1:
            a, b = E[i]
            ra, rb = find(p, a), find(p, b)
            if ra == rb:
                return False
            p[rb] = ra
    return True


def comps(n, E, mask):
    p = list(range(n))
    for i in range(len(E)):
        if (mask >> i) & 1:
            a, b = E[i]
            ra, rb = find(p, a), find(p, b)
            if ra != rb:
                p[rb] = ra
    return [find(p, i) for i in range(n)]


def path_u_w(n, E, mask, u, w):
    """unique u-w path in the forest `mask` (list of edge indices), or None."""
    adj = {}
    for i in range(len(E)):
        if (mask >> i) & 1:
            a, b = E[i]
            adj.setdefault(a, []).append((b, i))
            adj.setdefault(b, []).append((a, i))
    # BFS
    prev = {u: None}
    stack = [u]
    while stack:
        x = stack.pop()
        for (y, i) in adj.get(x, []):
            if y not in prev:
                prev[y] = (x, i)
                stack.append(y)
    if w not in prev:
        return None
    out = []
    cur = w
    while prev[cur] is not None:
        x, i = prev[cur]
        out.append(i)
        cur = x
    out.reverse()          # edges from u to w
    return out


def run(n, E, u, v, w, rule='near_w'):
    m = len(E)
    forest = [mask for mask in range(1 << m) if is_forest(n, E, mask)]
    cls = {}
    for mask in forest:
        c = comps(n, E, mask)
        uu, vv, ww = c[u], c[v], c[w]
        if uu != vv and vv != ww and uu != ww:
            cls[mask] = 'n'
        elif uu == vv and vv == ww:
            cls[mask] = 'e'
        elif uu == vv:
            cls[mask] = 'a'
        elif vv == ww:
            cls[mask] = 'b'
        else:
            cls[mask] = 'c'
    eidx = E.index((u, v)) if (u, v) in E else E.index((v, u))
    domain_pairs = 0
    images = {}
    fails = []
    for F in forest:
        if cls[F] != 'n':
            continue
        for G in forest:
            if not ((G >> eidx) & 1):
                continue
            domain_pairs += 1
            cG = comps(n, E, G)
            if cG[u] != cG[w]:
                img = (F, G)
            else:
                P = path_u_w(n, E, G, u, w)
                cands = []
                cF = comps(n, E, F)
                for i in P:
                    if i == eidx:
                        continue
                    a, b = E[i]
                    if cF[a] != cF[b]:
                        cands.append(i)
                if not cands:
                    fails.append(('no_cross', F, G))
                    continue
                h = cands[0] if rule == 'near_u' else cands[-1]
                img = (F | (1 << h), G & ~(1 << h))
            images.setdefault(img, []).append((F, G))
    # verify image properties
    bad_img = []
    for img in images:
        Fp, Gp = img
        cFp = comps(n, E, Fp)
        cGp = comps(n, E, Gp)
        ok = (is_forest(n, E, Fp) and is_forest(n, E, Gp)
              and cFp[u] != cFp[v]
              and ((Gp >> eidx) & 1)
              and cGp[u] != cGp[w])
        if not ok:
            bad_img.append(img)
    fib = max(len(v_) for v_ in images.values())
    multi = sum(1 for v_ in images.values() if len(v_) > 1)
    # target counts
    ZA = sum(1 for F in forest if cls[F] in ('n', 'b', 'c'))
    Z1 = sum(1 for F in forest if cls[F] == 'n')
    Ze = sum(1 for F in forest if (F >> eidx) & 1)
    Ae = sum(1 for F in forest if ((F >> eidx) & 1) and comps(n, E, F)[u] != comps(n, E, F)[w])
    return dict(n=n, E=E, m=m, domain=domain_pairs, images=len(images), maxfib=fib, multi_fibres=multi,
                bad_img=len(bad_img), fails=len(fails),
                lhs=Z1 * Ze, rhs=ZA * Ae, holds=(Z1 * Ze <= ZA * Ae),
                ZA=ZA, Z1=Z1, Ze=Ze, Ae=Ae)


def main():
    cases = []
    # graphs on 5 vertices containing edge (0,1), m <= 7
    allE = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for m in range(1, 8):
        for comb in itertools.combinations(allE, m):
            E = list(comb)
            if (0, 1) in E:
                cases.append((5, E))
    out = []
    for (n, E) in cases:
        r = run(n, E, 0, 1, 2)
        out.append(r)
        if not r['holds'] or r['bad_img'] or r['fails'] or r['maxfib'] > 1:
            pass
    agg = dict(cases=len(out),
               holds=sum(1 for r in out if r['holds']),
               bad_img=sum(r['bad_img'] for r in out),
               no_cross=sum(r['fails'] for r in out),
               maxfib=max(r['maxfib'] for r in out),
               cases_fib_gt1=sum(1 for r in out if r['maxfib'] > 1),
               worst=[r for r in out if r['maxfib'] > 1][:3])
    print(json.dumps({k: v for k, v in agg.items() if k != 'worst'}, indent=1))
    for r in agg['worst']:
        print('FIB', r['E'], 'maxfib', r['maxfib'], 'multi', r['multi_fibres'])
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    p = os.path.join(base, 'decycling_results', 'finiten', 'r2372_exchange_map.json')
    os.makedirs(os.path.dirname(p), exist_ok=True)
    import io
    with io.open(p, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
