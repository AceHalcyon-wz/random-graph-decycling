# -*- coding: utf-8 -*-
"""R2334-F: canonical toggle involution on the x_h-slice.

For a U-edge h=xy, [x_h]T_c(H) counts ordered forest pairs (F,G) of the SAME H
with h in exactly one of them, sign = 1(piF in A)1(piG in B) - 1(piF = n).
The toggle tau: move h to the other forest.  tau is defined iff the receiver
stays a forest, i.e. x !~ y in the receiver.  Pairs where tau is undefined
("stuck") are exactly those with x ~_F y (h in G) or x ~_G y (h in F).
Decompose each alpha-fiber into orbit contributions + stuck contributions.
"""
import sys, itertools, random, json
import numpy as np
from collections import defaultdict
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2333')

POW3 = [3 ** i for i in range(20)]


def forests(edges, nv):
    """list of (mask, comp-tuple, isforest) only forests."""
    m = len(edges)
    out = []
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[i]
                ra, rb = a, b
                while par[ra] != ra:
                    par[ra] = par[par[ra]]
                    ra = par[ra]
                while par[rb] != rb:
                    par[rb] = par[par[rb]]
                    rb = par[rb]
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            mm >>= 1
            i += 1
        if not ok:
            continue
        r = []
        for z in range(nv):
            q = z
            while par[q] != q:
                q = par[q]
            r.append(q)
        out.append((mask, tuple(r)))
    return out


def cls(comp, u, v, w):
    ru, rv, rw = comp[u], comp[v], comp[w]
    if ru == rv == rw:
        return 'e'
    if ru == rv:
        return 'a'
    if rv == rw:
        return 'b'
    if ru == rw:
        return 'c'
    return 'n'


def sign(clF, clG):
    return (1 if clF in 'nbc' else 0) * (1 if clG in 'nac' else 0) - (1 if clF == 'n' else 0)


def analyze(edges, nv, u, v, w, h):
    m = len(edges)
    F = forests(edges, nv)
    info = {}
    for mask, comp in F:
        info[mask] = (comp, cls(comp, u, v, w))
    codeof = {}
    for mask in range(1 << m):
        cc = 0
        for i in range(m):
            if mask >> i & 1:
                cc += POW3[i]
        codeof[mask] = cc
    tot = defaultdict(int)
    orb = defaultdict(int)
    stuck = defaultdict(int)
    x, y = edges[h]
    seen = set()
    for mask, comp in F:
        clF = info[mask][1]
        for mask2, comp2 in F:
            e1 = (mask >> h) & 1
            e2 = (mask2 >> h) & 1
            if e1 == e2:
                continue
            key = (mask, mask2)
            s = sign(clF, info[mask2][1])
            code = codeof[mask] - ((mask >> h) & 1) * POW3[h] + codeof[mask2] - ((mask2 >> h) & 1) * POW3[h]
            tot[code] += s
            if key in seen:
                continue
            # toggleability: move h from the owner to the other
            if e1:      # h in F, move to G: need x !~ y in G
                ok = comp2[x] != comp2[y]
            else:       # h in G, move to F
                ok = comp[x] != comp[y]
            if ok:
                other = (mask2, mask) if e1 else (mask2, mask)
                # partner is (owner without h, receiver with h)
                if e1:
                    p1, p2 = mask & ~(1 << h), mask2 | (1 << h)
                else:
                    p1, p2 = mask | (1 << h), mask2 & ~(1 << h)
                seen.add((p1, p2))
                s2 = sign(info[p1][1], info[p2][1])
                orb[code] += s + s2
            else:
                stuck[code] += s
    return tot, orb, stuck


def main():
    rng = random.Random(31337)
    rep = {'cases': 0, 'orb_neg': 0, 'stuck_neg': 0, 'tot_neg': 0, 'ex': []}
    for trial in range(24):
        nv = 6
        base = []
        for xx in (3, 4, 5):
            for tt in (0, 1, 2):
                if rng.random() < 0.65:
                    base.append((xx, tt))
        edges = base + [(3, 4), (4, 5)]
        h = len(base)      # U-edge (3,4)
        for (u, v, w) in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
            tot, orb, stuck = analyze(edges, nv, u, v, w, h)
            rep['cases'] += 1
            if any(c < 0 for c in orb.values()):
                rep['orb_neg'] += 1
            if any(c < 0 for c in stuck.values()):
                rep['stuck_neg'] += 1
            if any(c < 0 for c in tot.values()):
                rep['tot_neg'] += 1
                if len(rep['ex']) < 3:
                    rep['ex'].append({'edges': edges, 'T': (u, v, w),
                                      'min': min(tot.values())})
    print('cases', rep['cases'], '| orbit-part negative in', rep['orb_neg'],
          '| stuck-part negative in', rep['stuck_neg'], '| total negative in', rep['tot_neg'],
          flush=True)
    with open(r'D:\Users\15272\Desktop\AI4MATH\research\r2333\toggle.json', 'w') as f:
        json.dump(rep, f, indent=1)


if __name__ == '__main__':
    main()
