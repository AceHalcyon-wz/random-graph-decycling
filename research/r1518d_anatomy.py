# -*- coding: utf-8 -*-
"""r1518d: anatomy of single-flip components at m=2n-4.
For each component: size, layer counts c(A), type counts, #edges, #cycles (cyclomatic),
per-vertex (type, cA, fwd, bwd). Print a few.
"""
import importlib.util, json, random, sys
from collections import Counter, defaultdict

SPEC = importlib.util.spec_from_file_location("r1517a", "research/r1517a_median.py")
med = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(med)


def comp_edges(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    idx = {mk: i for i, mk in enumerate(masks)}
    m = len(E)
    info = {}
    adj = defaultdict(list)
    for mk in masks:
        tA, cA, tB, cB = med.kind(mk, n, E, g, a, b)
        info[mk] = (tA, tB, cA, cB)
    for mk in masks:
        tA, cA, tB, cB = info[mk]
        # fwd flip: B edge -> A ; only edges currently in B (bit 0)
        for i in range(m):
            if (mk >> i) & 1:
                continue
            new = mk | (1 << i)
            if new in idx:
                adj[mk].append(new)
                adj[new].append(mk)
    # components
    seen = set()
    comps = []
    for mk in masks:
        if mk in seen:
            continue
        stack = [mk]; seen.add(mk); comp = []
        while stack:
            u = stack.pop(); comp.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v); stack.append(v)
        comps.append(comp)
    return masks, info, adj, comps


def summarize_comp(comp, info, adj):
    cA_dist = Counter(info[x][2] for x in comp)
    typ = Counter((info[x][0], info[x][1]) for x in comp)
    ecount = sum(len(adj[x]) for x in comp) // 2
    cyc = ecount - len(comp) + 1
    return dict(size=len(comp), layers=dict(cA_dist), types={f"{t[0]}{t[1]}": v for t, v in typ.items()},
                edges=ecount, cyc=cyc)


def main():
    random.seed(7)
    # a few instances; pick one with mixed types
    found = []
    for trial in range(60):
        n = 8
        m = 2 * n - 4
        E = []
        while len(E) < m:
            x = random.randrange(n); y = random.randrange(n)
            if x != y:
                E.append((x, y))
        g, a, b = random.sample(range(n), 3)
        masks, info, adj, comps = comp_edges(n, E, g, a, b)
        SI = sum(1 for mk in masks if (info[mk][0], info[mk][1]) == ('S', 'I'))
        bad = sum(1 for mk in masks if (info[mk][0], info[mk][1]) in
                  [('T1', 'T2'), ('P', 'T1'), ('P', 'T2')])
        PP = sum(1 for mk in masks if (info[mk][0], info[mk][1]) == ('P', 'P'))
        delta = SI - bad
        if SI > 0 and delta == 0:
            summ = [summarize_comp(c, info, adj) for c in comps]
            big = [s for s in summ if s['size'] > 1]
            found.append(dict(n=n, E=E, terms=(g, a, b), SI=SI, bad=bad, PP=PP,
                              ncomp=len(comps), comps=summ[:40]))
            print("trial", trial, "SI", SI, "bad", bad, "PP", PP, "ncomp", len(comps))
            for s in summ[:10]:
                print("   ", s)
            # check: cycles among big comps?
            print("   big comps:", len(big), "with cycles:", [s['cyc'] for s in big if s['cyc'] != 0])
            if len(found) >= 3:
                break
    json.dump(found, open("research/r1518d_anatomy.json", "w"), indent=1)
    print("saved research/r1518d_anatomy.json; instances:", len(found))


if __name__ == "__main__":
    main()