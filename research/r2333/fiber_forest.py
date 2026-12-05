# -*- coding: utf-8 -*-
"""R2333-A(v) gate: the FOREST-RESTRICTED U-expansion

    v(H) = sum_{S in F(U)} x^S v(H_S),   F(U) = {S subset U : S acyclic in H}

against the direct engine (five class components, exact dict equality).
A Naive all-subsets expansion FAILS on cyclic U (the third edge of a triangle
becomes a loop, so v(G)=v(G-g)+x_g v(G/g) breaks).
"""
import sys, random, json
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2333')
from fiber import vec_with
from mtp_multi import forest_data

POW3 = [3 ** i for i in range(20)]


def _find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def _un(par, a, b):
    ra, rb = _find(par, a), _find(par, b)
    if ra != rb:
        par[ra] = rb


def check(edges, nv, Uidx, restrict=True):
    nonU = [i for i in range(len(edges)) if i not in Uidx]
    pieces = {}
    for bits in range(1 << len(Uidx)):
        S = [Uidx[i] for i in range(len(Uidx)) if bits >> i & 1]
        par = list(range(nv))
        ok = True
        for i in S:
            a, b = edges[i]
            if _find(par, a) == _find(par, b):
                ok = False
                break
            _un(par, a, b)
        if restrict and not ok:
            continue
        par = list(range(nv))
        for i in S:
            _un(par, edges[i][0], edges[i][1])
        E2, keep = [], []
        for i in nonU:
            a, b = _find(par, edges[i][0]), _find(par, edges[i][1])
            if a != b:
                E2.append((a, b))
                keep.append(i)
        pieces[bits] = vec_with(E2, nv, _find(par, 0), _find(par, 1), _find(par, 2), keep)
    tot = [{} for _ in range(5)]
    for b in pieces:
        for k in range(5):
            for code, c in pieces[b][k].items():
                cc = code
                for i in range(len(Uidx)):
                    if b >> i & 1:
                        cc += POW3[Uidx[i]]
                tot[k][cc] = tot[k].get(cc, 0) + c
    codes, cls = forest_data(edges, nv, 0, 1, 2)
    eng = [{} for _ in range(5)]
    for cd, cl in zip(codes, cls):
        k = {'n': 0, 'a': 1, 'b': 2, 'c': 3, 'e': 4}[cl]
        eng[k][int(cd)] = eng[k].get(int(cd), 0) + 1
    bad = 0
    for k in range(5):
        ks = set(tot[k]) | set(eng[k])
        bad += sum(1 for x in ks if tot[k].get(x, 0) != eng[k].get(x, 0))
    return bad, len(pieces)


def main():
    rep = {'restricted': [], 'naive': []}
    cases = [('triangle', [(3, 0), (4, 1), (5, 2), (3, 4), (4, 5), (5, 3)], 6, [3, 4, 5]),
             ('path3', [(3, 0), (4, 1), (5, 2), (6, 0), (3, 4), (4, 5), (5, 6)], 7, [4, 5, 6]),
             ('star3', [(3, 0), (4, 1), (5, 2), (6, 0), (3, 4), (3, 5), (3, 6)], 7, [4, 5, 6])]
    for name, E, nv, U in cases:
        b1, k1 = check(E, nv, U, True)
        b0, k0 = check(E, nv, U, False)
        rep['restricted'].append({'name': name, 'mismatch': b1, 'pieces': k1})
        rep['naive'].append({'name': name, 'mismatch': b0, 'pieces': k0})
        print(f'{name}: restricted {b1} mismatch / {k1} pieces ; naive {b0} / {k0}', flush=True)
    rng = random.Random(7)
    tot = 0
    for _ in range(25):
        nv = 8
        base = [(x, tt) for x in range(3, nv) for tt in (0, 1, 2) if rng.random() < 0.6]
        U = [(3, 4), (4, 5), (5, 3)]
        E = base + U
        Uidx = list(range(len(base), len(E)))
        b1, k1 = check(E, nv, Uidx, True)
        b0, k0 = check(E, nv, Uidx, False)
        tot += 1
        rep.setdefault('rand', []).append({'restricted': b1, 'naive': b0})
    print('random tri3 n=8 x25:', 'restricted mismatch',
          sum(x['restricted'] for x in rep['rand']), '| naive mismatch',
          sum(x['naive'] for x in rep['rand']), flush=True)
    with open(r'D:\Users\15272\Desktop\AI4MATH\research\r2333\fiber_forest.json', 'w') as f:
        json.dump(rep, f, indent=1)


if __name__ == '__main__':
    main()
