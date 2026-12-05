# -*- coding: utf-8 -*-
"""R1519-F: structural diagnostics on the single-flip graph.

Q1: check whether eta is a discrete divergence on each component of the flip graph,
    i.e. whether there exist directed edge weights f such that
        eta(x) = sum_{y -> x} f(y->x) - sum_{x -> y} f(x->y)
    for every x that is not a PP vertex (PP vertices are allowed to absorb).
Q2: check simple degree formulas  eta(x) = a*fwddeg(x) + b*bwddeg(x) + c  (fit per layer).
Q3: print small component examples with (class, eta, cA, fwddeg, bwddeg).
"""
import json
import random
import sys

sys.path.insert(0, 'research')
import importlib.util
spec = importlib.util.spec_from_file_location('med', 'research/r1517a_median.py')
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def analyse(n, edges, g, a, b):
    m = len(edges)
    full = (1 << m) - 1
    col = med.enumerate_colorings(n, edges)
    info = {}
    for mask in col:
        tA, cA, tB, cB = med.kind(mask, n, edges, g, a, b)
        info[mask] = dict(tA=tA, tB=tB, cA=cA, cB=cB, eta=med.eta(tA, tB))
    # flip graph components
    seen = set()
    comps = []
    for x in col:
        if x in seen:
            continue
        stack = [x]
        seen.add(x)
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for i in range(m):
                v = u ^ (1 << i)
                if v in info and v not in seen:
                    seen.add(v)
                    stack.append(v)
        comps.append(comp)
    out = dict(comps=len(comps), sizes=sorted(len(c) for c in comps)[-6:])
    det = []
    for comp in comps:
        if len(comp) > 80:
            continue
        cs = set(comp)
        # edges inside
        edirs = []
        for u in comp:
            for i in range(m):
                v = u ^ (1 << i)
                if v in cs:
                    edirs.append((u, v, i))
        # variables: one per undirected edge
        eidx = {}
        for (u, v, i) in edirs:
            key = (min(u, v), max(u, v))
            if key not in eidx:
                eidx[key] = len(eidx)
        nv = len(eidx)
        # build linear system A f = eta  for non-PP vertices, rational elimination
        from fractions import Fraction
        rows = []
        rhs = []
        for x in comp:
            if info[x]['tA'] == 'P' and info[x]['tB'] == 'P':
                continue  # absorb
            row = [Fraction(0)] * nv
            for (u, v, i) in edirs:
                key = (min(u, v), max(u, v))
                j = eidx[key]
                if u == x:      # x -> v : leaves x
                    row[j] -= 1
                elif v == x:    # u -> x : enters x
                    row[j] += 1
            rows.append(row)
            rhs.append(Fraction(info[x]['eta']))
        # gaussian elimination
        R = [r[:] for r in rows]
        B = rhs[:]
        nr = len(R)
        rank = 0
        pivot_cols = []
        for col in range(nv):
            piv = None
            for rr in range(rank, nr):
                if R[rr][col] != 0:
                    piv = rr
                    break
            if piv is None:
                continue
            R[rank], R[piv] = R[piv], R[rank]
            B[rank], B[piv] = B[piv], B[rank]
            pv = R[rank][col]
            R[rank] = [x / pv for x in R[rank]]
            B[rank] = B[rank] / pv
            for rr in range(nr):
                if rr != rank and R[rr][col] != 0:
                    fac = R[rr][col]
                    R[rr] = [x - fac * y for x, y in zip(R[rr], R[rank])]
                    B[rr] = B[rr] - fac * B[rank]
            pivot_cols.append(col)
            rank += 1
        inconsistent = any(all(x == 0 for x in R[rr]) and B[rr] != 0 for rr in range(nr))
        det.append(dict(size=len(comp), n_edges=len(edirs), nvar=nv, rank=rank,
                        inconsistent=inconsistent,
                        pp=sum(1 for x in comp if info[x]['tA'] == 'P' and info[x]['tB'] == 'P'),
                        eta_sum=sum(info[x]['eta'] for x in comp),
                        classes={}))
        cl = {}
        for x in comp:
            key = (info[x]['tA'], info[x]['tB'])
            cl[key] = cl.get(key, 0) + 1
        det[-1]['classes'] = {'%s,%s' % k: v for k, v in cl.items()}
    out['components'] = det
    # degree formula stats per (class, cA)
    stats = {}
    for comp in comps:
        cs = set(comp)
        for x in comp:
            fwd = sum(1 for i in range(m) if (x ^ (1 << i)) in cs)
            key = (info[x]['tA'], info[x]['tB'], info[x]['cA'], info[x]['eta'])
            d = stats.setdefault(key, dict(n=0, degs={}))
            d['n'] += 1
            d['degs'][fwd] = d['degs'].get(fwd, 0) + 1
    out['deg_stats'] = {'|'.join(map(str, k)): v for k, v in list(stats.items())[:40]}
    return out


def main():
    rng = random.Random(424242)
    outs = []
    for trial in range(6):
        n = rng.choice([6, 7, 8])
        m = rng.choice([n, n + 1, 2 * n - 5, 2 * n - 4])
        E = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            E.append((u, v))
        g, a, b = rng.sample(range(n), 3)
        try:
            outs.append(dict(graph=dict(n=n, m=m, edges=E, g=g, a=a, b=b), res=analyse(n, E, g, a, b)))
        except Exception as exc:
            print('skip', exc)
    json.dump(outs, open('research/r1519f_divergence.json', 'w'), ensure_ascii=False, indent=1)
    for o in outs:
        print('graph', o['graph']['n'], o['graph']['m'], 'ncomps', o['res']['comps'])
        inc = [c for c in o['res']['components'] if c['inconsistent']]
        print('   inconsistent small comps:', len(inc), '/', len(o['res']['components']),
              'total eta_sum all comps', sum(c['eta_sum'] for c in o['res']['components']))
        for c in o['res']['components'][:3]:
            print('   comp', c['size'], c['classes'], 'eta_sum', c['eta_sum'], 'rank', c['rank'],
                  'vars', c['nvar'], 'incons', c['inconsistent'])
        d = o['res']['deg_stats']
        print('   deg stats sample:', list(d.items())[:6])


if __name__ == '__main__':
    main()