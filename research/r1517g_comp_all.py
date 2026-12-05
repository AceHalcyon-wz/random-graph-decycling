# -*- coding: utf-8 -*-
"""R1517g: per-component Delta census at general m (not only 2n-4).

Delta := c_SI - c_{T1T2} - c_{PT1} - c_{PT2};  S = Delta - c_PS - c_PP.
Global conjecture (CS'): Delta >= 0 (and Delta <= c_PS).
Question: is Delta >= 0 already true component-wise in the single-edge reconfiguration
graph?  Is Delta = 0 component-wise at m = 2n-4?
"""
import json, random, importlib.util

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def valid_masks(n, E):
    m = len(E)
    out = []
    for mask in range(1 << m):
        dA = med.DSU(n)
        ok = True
        for i, (u, v) in enumerate(E):
            if mask >> i & 1:
                if not dA.union(u, v):
                    ok = False
                    break
        if not ok:
            continue
        dB = med.DSU(n)
        for i, (u, v) in enumerate(E):
            if not (mask >> i & 1):
                if not dB.union(u, v):
                    ok = False
                    break
        if ok:
            out.append(mask)
    return out


def components(valid, m):
    vset = set(valid)
    seen = set()
    comps = []
    for s in valid:
        if s in seen:
            continue
        stack = [s]
        seen.add(s)
        comp = []
        while stack:
            x = stack.pop()
            comp.append(x)
            for i in range(m):
                y = x ^ (1 << i)
                if y in vset and y not in seen:
                    seen.add(y)
                    stack.append(y)
        comps.append(comp)
    return comps


CATS = [("S", "I"), ("T1", "T2"), ("P", "T1"), ("P", "T2"), ("P", "S"), ("P", "P")]


def delta_of(n, E, comp, g=0, a=1, b=2):
    cnt = {c: 0 for c in CATS}
    other = 0
    for mask in comp:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        hit = False
        for c in CATS:
            if (tA, tB) == c:
                cnt[c] += 1
                hit = True
                break
        if not hit:
            other += 1
    d = cnt[("S", "I")] - cnt[("T1", "T2")] - cnt[("P", "T1")] - cnt[("P", "T2")]
    return d, cnt, other


def rand_simple(n, m, rng):
    allE = [(u, v) for u in range(n) for v in range(u + 1, n)]
    return rng.sample(allE, m)


def main():
    rng = random.Random(999)
    summary = []
    for n in (7, 8, 9):
        for m in range(n, 2 * n):
            negc = posc = zeroc = 0
            inst = 0
            for _ in range(6):
                E = rand_simple(n, m, rng)
                valid = valid_masks(n, E)
                if not valid:
                    continue
                inst += 1
                comps = components(valid, m)
                for c in comps:
                    d, cnt, other = delta_of(n, E, c)
                    if d < 0:
                        negc += 1
                    elif d == 0:
                        zeroc += 1
                    else:
                        posc += 1
            summary.append(dict(n=n, m=m, inst=inst, neg=negc, zero=zeroc, pos=posc))
            print("n", n, "m", m, "inst", inst, "comp: neg", negc, "zero", zeroc, "pos", posc, flush=True)
    json.dump(summary, open("research/r1517g_comp_delta.json", "w"), indent=1)


if __name__ == "__main__":
    main()