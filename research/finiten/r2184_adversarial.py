# -*- coding: utf-8 -*-
"""R2184: adversarial hunt for an R_k-monotonicity counterexample on STRUCTURED
graphs (the atlas used random ER graphs; counterexamples in this project live
on structured families: K_{2,3} chains, K4 chains, theta, wheels, C6+chords).

Also verifies the exact deterministic inequality
    g(B) <= g(A) - 1     for A = B \\ {v}, |B| = |A|+1, both pseudoforests,
which follows from heredity: v is addable to A, and every vertex addable to B
is addable to A while v is not addable to B.

Target functional: F(G) = max_{1<=k<=K-2} N_k N_{k+2} / N_{k+1}^2 ; F>1 means
R_{k+1} < R_k (a counterexample to R2183-A(iv)'s premise).

Output: decycling_results/finiten/r2184_adversarial.json
"""
import io
import itertools
import json
import math
import os
import random
from fractions import Fraction

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2184_adversarial.json')


def masks(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def is_pf(adj, A):
    rem = A
    while rem:
        low = rem & -rem
        comp, frontier = low, low
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            u = bit.bit_length() - 1
            nb = adj[u] & A & ~comp
            comp |= nb
            frontier |= nb
        ec, cc = 0, comp
        while cc:
            bit = cc & -cc
            cc ^= bit
            u = bit.bit_length() - 1
            ec += (adj[u] & comp).bit_count()
        if ec // 2 > comp.bit_count():
            return False
        rem &= ~comp
    return True


def counts(n, adj):
    Ns = [0] * (n + 1)
    pfsets = [[] for _ in range(n + 1)]
    full = (1 << n) - 1
    for A in range(1 << n):
        if is_pf(adj, A):
            k = A.bit_count()
            Ns[k] += 1
            pfsets[k].append(A)
    return Ns, pfsets


def g_add(n, adj, A, full):
    out = 0
    rest = full & ~A
    while rest:
        bit = rest & -rest
        rest ^= bit
        if is_pf(adj, A | bit):
            out += 1
    return out


def F_value(Ns):
    K = max(k for k, v in enumerate(Ns) if v > 0)
    best, arg = 0.0, None
    for k in range(1, K - 1):
        if Ns[k + 1] == 0:
            continue
        v = Ns[k] * Ns[k + 2] / (Ns[k + 1] ** 2)
        if v > best:
            best, arg = v, k
    return best, arg, K


def evaluate(n, edges, tag, check_g=True):
    adj = masks(n, edges)
    Ns, pfsets = counts(n, adj)
    F, arg, K = F_value(Ns)
    gviol, gchecked = 0, 0
    if check_g and n <= 11:
        full = (1 << n) - 1
        for k in range(1, K):
            for B in pfsets[k + 1]:
                gb = g_add(n, adj, B, full)
                bb = B
                while bb:
                    bit = bb & -bb
                    bb ^= bit
                    A = B ^ bit
                    ga = g_add(n, adj, A, full)
                    gchecked += 1
                    if gb > ga - 1:
                        gviol += 1
    return dict(tag=tag, n=n, m=len(edges), K=K, Ns=Ns[:K + 1],
                F=float(F), F_arg=arg, R_violation=bool(F > 1.0),
                g_inequality_violations=gviol, g_pairs_checked=gchecked,
                edges=[list(e) for e in edges])


def edges_from_adjmat(n, mat):
    return [(i, j) for i in range(n) for j in range(i + 1, n) if mat[i][j]]


def structured(n):
    fam = {}
    # complete bipartite K_{a,b}
    for a in range(1, n):
        E = [(i, j) for i in range(a) for j in range(a, n)]
        fam['K_%d_%d' % (a, n - a)] = E
    # cycles with chords
    cyc = [(i, (i + 1) % n) for i in range(n)]
    fam['C%d' % n] = cyc
    for d in (2, 3, n // 2):
        fam['C%d_chord%d' % (n, d)] = cyc + [(0, d % n)]
    fam['C%d_allchords_from0' % n] = cyc + [(0, j) for j in range(2, n - 1)]
    # wheel W_{n-1}
    fam['W%d' % (n - 1)] = [(i, (i + 1) % (n - 1)) for i in range(n - 1)] + \
                           [(n - 1, i) for i in range(n - 1)]
    # K4 chains: cliques of size 4 glued at cut vertices
    for blocks in (2, 3):
        E, base = [], 0
        for b in range(blocks):
            vs = list(range(base, base + 4))
            E += list(itertools.combinations(vs, 2))
            base += 3
        nn = base + 1
        if nn == n:
            fam['K4_chain%d' % blocks] = E
        elif nn < n:
            E += [(nn - 1, j) for j in range(nn, n)]
            fam['K4_chain%d_tail' % blocks] = E
    # theta(a,b,c): three internally disjoint paths between 0 and 1
    for (a, b, c) in [(2, 2, 2), (2, 3, 4), (3, 3, 3), (2, 2, 4)]:
        need = 2 + (a - 1) + (b - 1) + (c - 1)
        if need == n:
            E, cur = [], 2
            for L in (a, b, c):
                path = [0] + list(range(cur, cur + L - 1)) + [1]
                cur += L - 1
                E += list(zip(path[:-1], path[1:]))
            fam['theta_%d_%d_%d' % (a, b, c)] = E
    # complete graph and its subdivisions
    if n <= 8:
        fam['K%d' % n] = list(itertools.combinations(range(n), 2))
    return fam


rows = []
for n in range(6, 15):
    for name, E in structured(n).items():
        rows.append(evaluate(n, E, '%s_n%d' % (name, n), check_g=(n <= 11)))
# known hard families from the document
for n, E, tag in [
    (7, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (4, 3), (5, 6)], 'K4_e_subdiv_n7'),
    (8, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (4, 5), (5, 3), (6, 7)], 'K4_path3_n8'),
    (9, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (4, 5), (5, 6), (6, 3), (7, 8)], 'K4_path4_n9'),
]:
    rows.append(evaluate(n, E, tag, check_g=True))

# hill-climbing on edge flips (adversarial search, several seeds)
random.seed(20261104)
hill = []
for n in (9, 10, 11, 12):
    for seed in range(6):
        allE = list(itertools.combinations(range(n), 2))
        p = random.choice([0.25, 0.4, 0.55])
        E = set(e for e in allE if random.random() < p)
        bestF, bestE = -1, None
        cur_adj = masks(n, sorted(E))
        Ns, _ = counts(n, cur_adj)
        curF = F_value(Ns)[0]
        for step in range(120):
            e = random.choice(allE)
            E2 = set(E)
            if e in E2:
                E2.remove(e)
            else:
                E2.add(e)
            adj2 = masks(n, sorted(E2))
            Ns2, _ = counts(n, adj2)
            f2 = F_value(Ns2)[0]
            if f2 >= curF:
                E, curF, cur_adj, Ns = E2, f2, adj2, Ns2
            if curF > bestF:
                bestF, bestE = curF, sorted(E)
        hill.append(dict(n=n, seed=seed, best_F=float(bestF),
                         R_violation=bool(bestF > 1.0), edges=[list(x) for x in bestE]))
        if bestE:
            rows.append(evaluate(n, bestE, 'hill_n%d_s%d' % (n, seed), check_g=False))

viol = [r for r in rows if r['R_violation']]
gviol_total = sum(r['g_inequality_violations'] for r in rows)
gchecked_total = sum(r['g_pairs_checked'] for r in rows)
maxF = max(r['F'] for r in rows)
argmax = max(rows, key=lambda r: r['F'])

payload = dict(
    title='R2184 adversarial hunt for R_k monotonicity failure on structured graphs',
    functional='F(G)=max_k N_k N_{k+2}/N_{k+1}^2; F>1 <=> R_{k+1}<R_k',
    summary=dict(graphs=len(rows), structured_families=len(rows) - 24,
                 hill_climbs=len(hill), R_violations=len(viol),
                 max_F=float(maxF), argmax_tag=argmax['tag'],
                 g_inequality_pairs_checked=gchecked_total,
                 g_inequality_violations=gviol_total,
                 g_inequality_holds=(gviol_total == 0)),
    deterministic_lemma=dict(
        statement='g(B) <= g(A)-1 for A=B\\{v}, both pseudoforests',
        proof='heredity: v addable to A; every w addable to B is addable to A; '
              'v is not addable to B since it is already in B',
        exact_enumeration_violations=gviol_total),
    hill=hill,
    violations=viol[:6],
    top10=[dict(tag=r['tag'], n=r['n'], m=r['m'], K=r['K'],
                F=round(r['F'], 6), arg=r['F_arg'], Ns=r['Ns'])
           for r in sorted(rows, key=lambda z: -z['F'])[:10]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('graphs=%d | R_k violations=%d | max F=%.6f at %s'
      % (len(rows), len(viol), maxF, argmax['tag']))
print('g-inequality: %d/%d pairs, violations=%d' %
      (gchecked_total, gchecked_total, gviol_total))
print('top F values:')
for r in payload['top10'][:5]:
    print('  %-26s n=%2d K=%2d F=%.6f arg=%s' %
          (r['tag'], r['n'], r['K'], r['F'], r['arg']))
print('JSON ->', OUT)
