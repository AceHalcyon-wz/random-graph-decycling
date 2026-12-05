# -*- coding: utf-8 -*-
"""R2370 gate: exact decomposition of the Kahn gap

  Z_1 Z = C + R,   C = sum_{F class n} sum_{G : F u G forest} t^{|F|+|G|},
                   R = sum_{F class n} sum_{G : F u G cyclic} t^{|F|+|G|},
  hence            Z_A Z_B - Z_1 Z = (Z_A Z_B - C) - R.

Injection lemma (t >= 1):  (F,G) -> (F u G, F)  is injective onto forests
with  F u G in B (v !~ w) and F in A (u !~ v);  weight ratio t^{|F|};
therefore C <= Z_A Z_B for t >= 1.

This script checks, coefficient by coefficient:
  (1) Z_1 Z = C + R                                  (identity, by construction)
  (2) Z_A Z_B - C >= 0                               (lemma, all t here)
  (3) Z_A Z_B - Z_1 Z = (Z_A Z_B - C) - R            (bookkeeping)
and records R / C ratios as diagnostics.
"""
import io
import itertools
import json
import os
import random
import sys


def find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


def prep(n, E):
    m = len(E)
    forest = [False] * (1 << m)
    cls = [None] * (1 << m)
    for mask in range(1 << m):
        p = list(range(n))
        ok = True
        for i in range(m):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = find(p, a), find(p, b)
                if ra == rb:
                    ok = False
                    break
                p[rb] = ra
        forest[mask] = ok
        if ok:
            u, v, w = (find(p, q) for q in (0, 1, 2))
            if u != v and v != w and u != w:
                cls[mask] = 'n'
            elif u == v and v == w:
                cls[mask] = 'e'
            elif u == v:
                cls[mask] = 'a'
            elif v == w:
                cls[mask] = 'b'
            else:
                cls[mask] = 'c'
    return forest, cls, m


def poly_add(dst, deg, cnt=1):
    dst[deg] = dst.get(deg, 0) + cnt


def analyse(n, E, cap_pairs=None):
    forest, cls, m = prep(n, E)
    Z = {}
    ZA = {}
    ZB = {}
    Z1 = {}
    C = {}
    R = {}
    for mask in range(1 << m):
        if not forest[mask]:
            continue
        d = bin(mask).count('1')
        poly_add(Z, d)
        if cls[mask] in ('n', 'b', 'c'):
            poly_add(ZA, d)
        if cls[mask] in ('n', 'a', 'c'):
            poly_add(ZB, d)
        if cls[mask] == 'n':
            poly_add(Z1, d)
    for maskF in range(1 << m):
        if cls[maskF] != 'n':
            continue
        dF = bin(maskF).count('1')
        for maskG in range(1 << m):
            if not forest[maskG]:
                continue
            dG = bin(maskG).count('1')
            if forest[maskF | maskG]:
                poly_add(C, dF + dG)
            else:
                poly_add(R, dF + dG)
    return dict(Z=Z, ZA=ZA, ZB=ZB, Z1=Z1, C=C, R=R, m=m)


def polymul(a, b):
    out = {}
    for i, ci in a.items():
        for j, cj in b.items():
            out[i + j] = out.get(i + j, 0) + ci * cj
    return out


def polysub(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) - v
    return out


def polyeq(a, b):
    keys = set(a) | set(b)
    return all(a.get(k, 0) == b.get(k, 0) for k in keys)


def main():
    random.seed(20261108)
    stats = dict(instances=0, ident_fail=0, lemma_fail=0, book_fail=0,
                 noncoef_neg=0, p4_style_equal=0, min_ratio=None, max_ratio=None)
    examples = []
    cases = []
    # all graphs on 4 vertices (m <= 6) with terminals 0,1,2
    allE4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    for m in range(0, 7):
        for comb in itertools.combinations(allE4, m):
            cases.append((4, list(comb)))
    # random sparse graphs on 5..7 vertices
    for n in (5, 6, 7):
        allE = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(40):
            m = random.randint(n - 1, min(len(allE), 8))
            E = random.sample(allE, m)
            if len({x for e in E for x in e}) != n:
                continue
            cases.append((n, E))

    for (n, E) in cases:
        r = analyse(n, E)
        stats['instances'] += 1
        lhs = polymul(r['Z1'], r['Z'])
        rhs = dict(r['C'])
        for k, v in r['R'].items():
            rhs[k] = rhs.get(k, 0) + v
        if not polyeq(lhs, rhs):
            stats['ident_fail'] += 1
        slack = polysub(polymul(r['ZA'], r['ZB']), r['C'])
        if any(v < 0 for v in slack.values()):
            stats['lemma_fail'] += 1
        gap = polysub(polymul(r['ZA'], r['ZB']), lhs)
        rhs2 = polysub(slack, r['R'])
        if not polyeq(gap, rhs2):
            stats['book_fail'] += 1
        if any(v < 0 for v in gap.values()):
            stats['noncoef_neg'] += 1
        if all(v == 0 for v in gap.values()):
            stats['p4_style_equal'] += 1
        # diagnostics: R / C at t = 1
        C1 = sum(c for d, c in r['C'].items())
        R1 = sum(c for d, c in r['R'].items())
        ratio = (R1 / C1) if C1 else None
        if ratio is not None:
            stats['min_ratio'] = ratio if stats['min_ratio'] is None else min(stats['min_ratio'], ratio)
            stats['max_ratio'] = ratio if stats['max_ratio'] is None else max(stats['max_ratio'], ratio)
        if len(examples) < 6 and n == 4:
            examples.append(dict(E=E, gap={str(k): v for k, v in sorted(gap.items())},
                                 slack={str(k): v for k, v in sorted(slack.items())},
                                 R={str(k): v for k, v in sorted(r['R'].items())}))

    stats['min_ratio'] = round(float(stats['min_ratio']), 6) if stats['min_ratio'] else None
    stats['max_ratio'] = round(float(stats['max_ratio']), 6) if stats['max_ratio'] else None
    out = dict(stats=stats, examples=examples)
    print(json.dumps(stats, indent=1))
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    p = os.path.join(base, 'decycling_results', 'finiten', 'r2370_two_copy_injection.json')
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with io.open(p, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print('written', p)


if __name__ == '__main__':
    main()
