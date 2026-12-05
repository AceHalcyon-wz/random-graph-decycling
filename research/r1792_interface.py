# -*- coding: utf-8 -*-
"""R1792: the effective 2-sum interface has 11 states (not Bell(5)=52).

At a 2-sum with interface {x,y}, a forest of the terminal side induces a
partition of {u,v,w,x,y}; what matters for the union is the pair
    (type of {u,v,w} with x≁y , type with x~y).
Enumerating the 52 partitions of 5 elements gives exactly 11 distinct pairs.

usage: python research/r1792_interface.py
"""
from __future__ import annotations
import io, json, os, sys


def partitions(s):
    s = list(s)
    if not s:
        return [frozenset()]
    first, rest = s[0], s[1:]
    out = []
    for p in partitions(rest):
        out.append(p | {frozenset([first])})
        for blk in p:
            new = set(p)
            new.remove(blk)
            new.add(blk | {first})
            out.append(frozenset(new))
    return list(set(out))


def join(p, q):
    blocks = [set(b) for b in p] + [set(b) for b in q]
    changed = True
    while changed:
        changed = False
        for i in range(len(blocks)):
            for j in range(i + 1, len(blocks)):
                if blocks[i] & blocks[j]:
                    blocks[i] |= blocks[j]
                    blocks.pop(j)
                    changed = True
                    break
            if changed:
                break
    return [set(b) for b in blocks]


def typ3(p):
    blocks = [set(b) for b in p if set(b) & {'u', 'v', 'w'}]
    idx = {}
    for i, b in enumerate(blocks):
        for e in b:
            idx[e] = i

    def same(a, b):
        return a in idx and b in idx and idx[a] == idx[b]
    if same('u', 'v') and same('v', 'w'):
        return 'D'
    if same('u', 'v'):
        return 'B'
    if same('v', 'w'):
        return 'Bp'
    if same('u', 'w'):
        return 'E'
    return 'A'


def main():
    P5 = partitions(['u', 'v', 'w', 'x', 'y'])
    p_x = [{'x'}, {'y'}]
    p_xy = [{'x', 'y'}]
    seen = {}
    for p in P5:
        t0 = typ3(join(p, p_x))
        t1 = typ3(join(p, p_xy))
        seen[(t0, t1)] = seen.get((t0, t1), 0) + 1
    print('Bell(5) =', len(P5))
    print('effective interface states =', len(seen))
    for k in sorted(seen):
        print('  ', k, seen[k])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1792_interface.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(
        dict(bell5=len(P5), states=len(seen),
             table={str(k): v for k, v in seen.items()}), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
