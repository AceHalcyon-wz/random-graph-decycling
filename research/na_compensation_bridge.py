# -*- coding: utf-8 -*-
"""R1204  bridge lemma + 2-edge-connected reduction.

(A) bridge lemma: if e is a bridge with one side carrying NO terminal, then Phi(e) = 2*N(H-e) >= 0.
(B) 2EC scan: for 2-edge-connected H, how many edges are "good" (Phi(e)(t) >= 0)? test candidate rules.
"""
import itertools, random, sys
sys.path.insert(0, 'research')
exec(open('research/na_compensation_induction.py').read().split('def main()')[0])
from fractions import Fraction as F

def val(p, t):
    s = F(0)
    for c in reversed(p): s = s * t + c
    return s

def is_bridge(n, el, e):
    p = list(range(n))
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for (a, b) in el:
        if (a, b) == e: continue
        ra, rb = f(a), f(b)
        if ra != rb: p[ra] = rb
    return f(e[0]) != f(e[1])

def side_of(n, el, e, start):
    """vertices reachable from start without using e"""
    adj = {}
    for (a, b) in el:
        if (a, b) == e: continue
        adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    seen = {start}; st = [start]
    while st:
        x = st.pop()
        for y in adj.get(x, []):
            if y not in seen: seen.add(y); st.append(y)
    return seen

def phi_of(n, el, e, u, v, a, b):
    el1 = [x for x in el if x != e]; el2 = contract(n, el, e)
    if not el2: return None, None, None
    u2, v2, a2, b2 = (remap_term(t, e) for t in (u, v, a, b))
    if len({u2, v2}) < 2: return None, None, None
    Z1, n1X, n1Y, B1 = polys(n, el1, u, v, a, b)
    Z2, n2X, n2Y, B2 = polys(n, el2, u2, v2, a2, b2)
    Phi = padd(pmul(n1X, n2Y), pmul(n2X, n1Y))
    Phi = padd(Phi, pmul(B1, Z2), -1); Phi = padd(Phi, pmul(B2, Z1), -1)
    N1, _, _, _, _ = N_of(n, el1, u, v, a, b)
    return Phi, N1, el2

def connected(n, el):
    p = list(range(n))
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for (a, b) in el:
        ra, rb = f(a), f(b)
        if ra != rb: p[ra] = rb
    return len({f(i) for i in range(n)}) == 1

def two_ec(n, el):
    if not connected(n, el): return False
    return not any(is_bridge(n, el, e) for e in el)

def main():
    random.seed(31); t = F(10)
    # (A) bridge lemma
    chk = 0; bad = 0
    for trial in range(4000):
        n1 = random.randint(3, 5); n2 = random.randint(1, 3)
        e1 = [(i, i+1) for i in range(n1-1)]
        e1 = [(a, b) for a, b in e1] + [(a, b) for a, b in
             ((min(x, y), max(x, y)) for x, y in
              [(random.randrange(n1), random.randrange(n1)) for _ in range(random.randint(0, 2))]) if a != b]
        for x in range(n1):
            for y in range(n1):
                if x < y and random.random() < 0.35 and (x, y) not in e1: e1.append((x, y))
        e2 = [(n1+i, n1+i+1) for i in range(n2-1)] if n2 > 1 else []
        bridge = (0+random.randrange(n1), n1+random.randrange(n2))
        el = e1 + e2 + [bridge]
        n = n1 + n2
        el = sorted({(min(a,b), max(a,b)) for a, b in el if a != b})
        if not connected(n, el) or not is_bridge(n, el, bridge): continue
        sideA = side_of(n, el, bridge, bridge[0]); sideB = side_of(n, el, bridge, bridge[1])
        if not sideB: continue
        us = random.sample(sorted(sideA), min(4, len(sideA)))
        if len(us) < 4: continue
        u, v, a, b = us
        Phi, N1, _ = phi_of(n, el, bridge, u, v, a, b)
        if Phi is None: continue
        chk += 1
        expect = padd(N1, N1)                     # 2*N(H-e)
        if Phi != expect or val(Phi, t) < 0: bad += 1
    print("(A) bridge lemma checks:", chk, "| violations:", bad, flush=True)

    # (B) 2EC scan
    hist = {}; nogood = []; per_edge = {}
    for n in (4, 5, 6):
        ap = list(itertools.combinations(range(n), 2)); gm = list(range(1 << len(ap)))
        if n == 5: gm = random.sample(gm, 400)
        if n == 6: gm = random.sample([g for g in gm if bin(g).count("1") <= 10], 300)
        for mask in gm:
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            if len(el) < 3 or len(el) > 12: continue
            if not two_ec(n, el): continue
            for (u, v, a, b) in random.sample(list(itertools.permutations(range(n), 4)), 4):
                good = 0; tot = 0
                for e in el:
                    Phi, N1, el2 = phi_of(n, el, e, u, v, a, b)
                    if Phi is None: continue
                    tot += 1
                    if val(Phi, t) >= 0: good += 1
                if tot == 0: continue
                hist[min(good, 3)] = hist.get(min(good, 3), 0) + 1
                per_edge[(len(el), min(good,3))] = per_edge.get((len(el), min(good,3)), 0) + 1
                if good == 0 and len(nogood) < 4:
                    N, Z, _, _, _ = N_of(n, el, u, v, a, b); nogood.append((n, sorted(el), (u, v, a, b), N[:6]))
    print("(B) 2EC instances min(good,3) histogram:", dict(sorted(hist.items())), flush=True)
    print("    no-good instances:", len(nogood), flush=True)
    for x in nogood: print("      ", x, flush=True)

if __name__ == "__main__":
    main()
