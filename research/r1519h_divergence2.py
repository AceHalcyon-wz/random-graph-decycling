# -*- coding: utf-8 -*-
"""R1519-H: cleaner test of the divergence hypothesis (eta = div f on flip graph).

Small instances only (n<=7, m<=2n-4). For each connected component of the
single-flip graph: build the linear system  A f = eta  over Q, where f is one
variable per undirected flip edge, and eta is the signed class weight.
Report rank, consistency, and the dimension of the solution space.
Also print a worked tiny example when the system is inconsistent.
"""
import importlib.util
import json
import random
from fractions import Fraction


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


med = load('research/r1517a_median.py', 'med')


def components(info, m):
    seen = set()
    comps = []
    for x in info:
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
    return comps


def solve_component(comp, info, m):
    cs = set(comp)
    edges = []
    for u in comp:
        for i in range(m):
            v = u ^ (1 << i)
            if v in cs:
                key = (min(u, v), max(u, v))
                if key not in edges:
                    edges.append(key)
    eidx = {e: j for j, e in enumerate(edges)}
    nv = len(edges)
    # rows for every vertex incl PP (we absorb nothing; then also try PP-absorbed)
    def build(absorb_pp):
        rows, rhs = [], []
        for x in comp:
            if absorb_pp and info[x]['tA'] == 'P' and info[x]['tB'] == 'P':
                continue
            row = [Fraction(0)] * nv
            for (u, v) in edges:
                j = eidx[(u, v)]
                if u == x:
                    row[j] -= 1
                if v == x:
                    row[j] += 1
            rows.append(row)
            rhs.append(Fraction(info[x]['eta']))
        return rows, rhs

    def elim(rows, rhs):
        R = [r[:] for r in rows]
        B = rhs[:]
        nr, nc = len(R), nv
        rank = 0
        for col in range(nc):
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
            rank += 1
        incons = False
        for rr in range(nr):
            if all(x == 0 for x in R[rr]) and B[rr] != 0:
                incons = True
        return rank, incons, R, B

    r0, i0, R0, B0 = elim(*build(False))
    r1, i1, R1, B1 = elim(*build(True))
    return dict(size=len(comp), nvert=len(comp), nedge=len(edges),
                rank_free=r0, incons_free=i0, rank_absorb=r1, incons_absorb=i1,
                eta_sum=sum(info[x]['eta'] for x in comp),
                classes={('%s,%s' % (info[x]['tA'], info[x]['tB'])): 0 for x in comp})


def main():
    rng = random.Random(2026)
    out = []
    for trial in range(14):
        n = rng.choice([5, 6, 7])
        m = rng.choice([n, n + 1, 2 * n - 5, 2 * n - 4])
        E = []
        for _ in range(m):
            u, v = rng.randrange(n), rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            E.append((u, v))
        g, a, b = rng.sample(range(n), 3)
        cols = med.enumerate_colorings(n, E)
        info = {}
        for mask in cols:
            tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
            info[mask] = dict(tA=tA, tB=tB, cA=cA, cB=cB, eta=med.eta(tA, tB))
        comps = components(info, len(E))
        recs = []
        for comp in comps:
            if len(comp) > 120:
                continue
            rec = solve_component(comp, info, len(E))
            cls = {}
            for x in comp:
                k = '%s,%s' % (info[x]['tA'], info[x]['tB'])
                cls[k] = cls.get(k, 0) + 1
            rec['classes'] = cls
            recs.append(rec)
        out.append(dict(n=n, m=m, ncomp=len(comps), recs=recs))
        n_tot = sum(len(c) for c in comps)
        bad_free = [r for r in recs if r['incons_free']]
        bad_abs = [r for r in recs if r['incons_absorb']]
        print('trial %2d n=%d m=%d  comps=%d  valid=%d  small_comps=%d  incons(free)=%d  incons(absorb)=%d'
              % (trial, n, m, len(comps), n_tot, len(recs), len(bad_free), len(bad_abs)))
        for r in bad_free[:2]:
            print('    EX free:', r['size'], r['classes'], 'etasum', r['eta_sum'])
        for r in bad_abs[:2]:
            print('    EX abs :', r['size'], r['classes'], 'etasum', r['eta_sum'])
    json.dump(out, open('research/r1519h_divergence.json', 'w'), ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()