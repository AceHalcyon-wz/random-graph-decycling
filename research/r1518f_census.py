# -*- coding: utf-8 -*-
"""r1518f: component census at m=2n-4 (and m=2n-5) for structural laws:
  L3 = #{colorings with c(A)=3}, L2, L1 (c(A)=2, c(A)=1)
  laws to test: L3==L1, L2==2*L3, edges(L3,L2)==edges(L2,L1), Delta_comp==0,
                S_comp == -#PP_comp, tau-invariance of component (type multiset symmetry).
"""
import importlib.util, json, random
from collections import Counter, defaultdict

SPEC = importlib.util.spec_from_file_location("r1517a", "research/r1517a_median.py")
med = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(med)


def analyze(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    idx = {mk: i for i, mk in enumerate(masks)}
    m = len(E)
    info = {mk: med.kind(mk, n, E, g, a, b) for mk in masks}
    adj = defaultdict(set)
    for mk in masks:
        dA = med.DSU(n); dB = med.DSU(n)
        for i in range(m):
            x, y = E[i]
            if (mk >> i) & 1:
                dA.union(x, y)
            else:
                dB.union(x, y)
        for i in range(m):
            x, y = E[i]
            if (mk >> i) & 1:
                if dB.find(x) != dB.find(y):
                    w = mk & ~(1 << i)
                    if w in idx:
                        adj[mk].add(w); adj[w].add(mk)
            else:
                if dA.find(x) != dA.find(y):
                    w = mk | (1 << i)
                    if w in idx:
                        adj[mk].add(w); adj[w].add(mk)
    seen = set(); comps = []
    for mk in masks:
        if mk in seen: continue
        stack = [mk]; seen.add(mk); comp = []
        while stack:
            u = stack.pop(); comp.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v); stack.append(v)
        comps.append(comp)
    return masks, info, adj, comps, idx


def eta(tA, tB):
    if tA == 'S' and tB == 'I': return 1
    if tA == 'T1' and tB == 'T2': return -1
    if tA == 'P' and tB != 'I': return -1
    return 0


def census(n, E, g, a, b):
    masks, info, adj, comps, idx = analyze(n, E, g, a, b)
    rows = []
    for comp in comps:
        L = Counter(info[x][1] for x in comp)  # cA layer
        typ = Counter((info[x][0], info[x][2]) for x in comp)
        sidx = set(idx[x] for x in comp)
        e32 = e21 = 0
        for x in comp:
            for y in adj[x]:
                if x < y:
                    ca, cb = info[x][1], info[y][1]
                    if {ca, cb} == {3, 2}: e32 += 1
                    elif {ca, cb} == {2, 1}: e21 += 1
        Sc = sum(eta(info[x][0], info[x][2]) for x in comp)
        neg = sum(typ[t] for t in [('T1', 'T2'), ('P', 'T1'), ('P', 'T2')])
        PP = typ[('P', 'P')]
        SI = typ[('S', 'I')]
        # tau invariance: swap colors -> type (tB,tA); check multiset equality
        tau_typ = Counter((info[x][2], info[x][0]) for x in comp)
        tau_inv = (tau_typ == typ)
        rows.append(dict(size=len(comp), L3=L[3], L2=L[2], L1=L[1], e32=e32, e21=e21,
                         SI=SI, neg=neg, PP=PP, Sc=Sc, tau_inv=tau_inv,
                         law_L3L1=(L[3] == L[1]), law_L2=(L[2] == 2 * L[3]),
                         law_e=(e32 == e21), law_Delta=(SI - neg == 0),
                         law_S=(Sc == -PP)))
    return rows


def main():
    random.seed(424242)
    laws = Counter(); total = Counter()
    bad_examples = []
    for (n, mm) in [(8, 12), (8, 11), (9, 14), (9, 13), (10, 16)]:
        m = mm
        for trial in range(30):
            E = []
            while len(E) < m:
                x = random.randrange(n); y = random.randrange(n)
                if x != y: E.append((x, y))
            g, a, b = random.sample(range(n), 3)
            try:
                rows = census(n, E, g, a, b)
            except MemoryError:
                continue
            for r in rows:
                total['comps'] += 1
                for key in ('law_L3L1', 'law_L2', 'law_e', 'law_Delta', 'law_S', 'tau_inv'):
                    if r[key]:
                        laws[key] += 1
                    elif len(bad_examples) < 40:
                        bad_examples.append(dict(n=n, m=m, trial=trial, g=(g, a, b), E=E, **r))
                total['SI'] += r['SI']; total['neg'] += r['neg']; total['PP'] += r['PP']
    print("comps:", total['comps'])
    print("SI", total['SI'], "neg", total['neg'], "PP", total['PP'])
    for key in ('law_L3L1', 'law_L2', 'law_e', 'law_Delta', 'law_S', 'tau_inv'):
        print(key, laws[key], "/", total['comps'])
    print("bad examples:", len(bad_examples))
    for b in bad_examples[:5]: print({k: b[k] for k in ('n', 'm', 'size', 'L3', 'L2', 'L1', 'e32', 'e21', 'SI', 'neg', 'PP', 'Sc')})
    json.dump(bad_examples, open("research/r1518f_census.json", "w"), indent=1)
    print("saved research/r1518f_census.json")


if __name__ == "__main__":
    main()