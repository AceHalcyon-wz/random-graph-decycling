# -*- coding: utf-8 -*-
"""R1772: monotonicity of Delta under edge addition (a Rayleigh-type law).

Conjecture (M1).  For every graph G, adjacent e=uv, f=vw and every edge
g not in {e,f}:   Delta_ef(G + g) - Delta_ef(G)  is coefficient-nonnegative.

Consequence (proved in the doc).  If (M1) holds, then for any G with
E0 = G - {e,f} connected and any spanning tree T of E0,
        Delta_ef(G) >= Delta_ef(T + {e,f}) >= 0     (R1764-A),
so coefficient-level Kahn holds for every graph with E0 connected.

The script (a) tests (M1) on random graphs (single-edge steps) and
(b) tests the end-to-end inequality against spanning trees.

usage: python research/r1772_monotone.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1765_cycle_background import delta_poly  # noqa: E402

t = sp.symbols('t')


def diff_coeffs(d1, d2):
    deg1 = sp.Poly(d1, t).degree() if not sp.Poly(d1, t).is_zero else -1
    deg2 = sp.Poly(d2, t).degree() if not sp.Poly(d2, t).is_zero else -1
    D = max(deg1, deg2, 0) + 1
    c1 = [sp.Poly(d1, t).coeff_monomial(t ** k) for k in range(D)]
    c2 = [sp.Poly(d2, t).coeff_monomial(t ** k) for k in range(D)]
    return [c2[k] - c1[k] for k in range(D)]


def span_tree(n, E, rng):
    Es = E[:]
    rng.shuffle(Es)
    par = list(range(n))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    T = []
    for (u, v) in Es:
        ru, rv = find(u), find(v)
        if ru != rv:
            par[ru] = rv
            T.append((u, v))
    return T if len(T) == n - 1 else None


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    rng = random.Random(seed)
    rep = dict(steps_up=0, steps_zero=0, steps_down=0, steps_mixed=0,
               tree_ok=0, tree_bad=0, tree_skip=0, bad_steps=[], bad_trees=[])
    for _ in range(ntrials):
        n = rng.randint(5, 8)
        m = rng.randint(n + 1, min(2 * n, n * (n - 1) // 2))
        E = A.random_graph(n, m, rng)
        Eset = {tuple(sorted(x)) for x in E}
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        if not pairs:
            continue
        rng.shuffle(pairs)
        for (e, f) in pairs[:2]:
            non = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in Eset]
            if non:
                g = rng.choice(non)
                try:
                    d1 = delta_poly(n, E, e, f)
                    d2 = delta_poly(n, list(E) + [g], e, f)
                except Exception:
                    d1 = d2 = None
                if d1 is not None:
                    diff = diff_coeffs(d1, d2)
                    if all(x == 0 for x in diff):
                        rep['steps_zero'] += 1
                    elif all(x >= 0 for x in diff):
                        rep['steps_up'] += 1
                    elif all(x <= 0 for x in diff):
                        rep['steps_down'] += 1
                        rep['bad_steps'].append(dict(n=n, E=E, e=E[e], f=E[f], g=g))
                    else:
                        rep['steps_mixed'] += 1
                        rep['bad_steps'].append(dict(n=n, E=E, e=E[e], f=E[f], g=g,
                                                     diff=[str(x) for x in diff]))
            # spanning-tree end-to-end check
            E0 = [E[i] for i in range(len(E)) if i not in (e, f)]
            T = span_tree(n, E0, rng)
            if T is None:
                rep['tree_skip'] += 1
                continue
            H = T + [E[e], E[f]]
            idx = []
            okidx = True
            for x in (E[e], E[f]):
                k = tuple(sorted(x))
                pos = [i for i, y in enumerate(H) if tuple(sorted(y)) == k]
                if not pos:
                    okidx = False
                    break
                idx.append(pos[0])
            if not okidx:
                rep['tree_skip'] += 1
                continue
            d1 = delta_poly(n, E, e, f)
            d2 = delta_poly(n, H, idx[0], idx[1])
            diff = diff_coeffs(d2, d1)  # Delta(E) - Delta(H) must be >= 0
            if all(x >= 0 for x in diff):
                rep['tree_ok'] += 1
            else:
                rep['tree_bad'] += 1
                rep['bad_trees'].append(dict(n=n, no=n, e=E[e], f=E[f]))
    print('[MONOTONE] single-edge steps: up=%d zero=%d down=%d mixed=%d'
          % (rep['steps_up'], rep['steps_zero'], rep['steps_down'], rep['steps_mixed']))
    print('[SPANNING TREE] Delta(G) >= Delta(T+e+f): ok=%d bad=%d skip=%d'
          % (rep['tree_ok'], rep['tree_bad'], rep['tree_skip']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1772_monotone.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
