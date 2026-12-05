# -*- coding: utf-8 -*-
"""R2188b -- split the degree-sequence count into TWO computable rates.

Define the pf-restricted degree count
    Qt_k = sum_{A pf, |A|=k} prod_{v in A} d_v,
and the three exact ratios
    R1 = (1/n) log(Q_k / Qt_k)   -- rate at which a size-biased k-set fails pf
    R2 = (1/n) log(Qt_k / W_k)   -- rate of the out-neighbour landing in A
    s  = (1/n) log(W_k / N_k)    -- orientation entropy (component-additive)

Conjecture/structure:
    R1 -> kappa*psi(c*kappa)  with psi(lam)=lam/2-log(lam)-1/(2lam) for lam>=1
    R2 -> -kappa log kappa
giving the NEW normal form
    (1/n) log N_k = Phi_deg(kappa) - kappa psi(c kappa) + kappa log kappa - s(kappa),
with Phi_deg the explicit degree-sequence saddle (inf).  (L) is then the
single equation at kappa_q, with no Bethe/RS/Kahn input.

This script checks R1 and R2 separately on exact small-graph data.

Output: decycling_results/finiten/r2188b_split.json
"""
import io
import itertools
import json
import math
import os
import random

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2188b_split.json')


def pf_weight(adj, A):
    rem, w = A, 1
    while rem:
        low = rem & -rem
        comp, frontier = low, low
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            x = bit.bit_length() - 1
            nb = adj[x] & A & ~comp
            comp |= nb
            frontier |= nb
        ec, cc = 0, comp
        while cc:
            bit = cc & -cc
            cc ^= bit
            x = bit.bit_length() - 1
            ec += (adj[x] & comp).bit_count()
        eC, vC = ec // 2, comp.bit_count()
        if eC > vC:
            return None
        w *= vC if eC == vC - 1 else 2
        rem &= ~comp
    return w


def psi(lam):
    if lam <= 1:
        return 0.0
    return lam / 2 - math.log(lam) - 1 / (2 * lam)


def analyse(n, edges, tag, cval):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    degs = [adj[v].bit_count() for v in range(n)]
    Q = [0] * (n + 1)
    Q[0] = 1
    for d in degs:
        for k in range(n, 0, -1):
            Q[k] += d * Q[k - 1]
    N = [0] * (n + 1)
    W = [0] * (n + 1)
    Qt = [0] * (n + 1)
    for S in range(1 << n):
        w = pf_weight(adj, S)
        if w is None:
            continue
        k = S.bit_count()
        N[k] += 1
        W[k] += w
        prod = 1
        ss = S
        while ss:
            bit = ss & -ss
            ss ^= bit
            prod *= degs[bit.bit_length() - 1]
        Qt[k] += prod
    rows = []
    for k in range(1, n + 1):
        if min(Q[k], Qt[k], W[k], N[k]) <= 0:
            continue
        kap = k / n
        lam = cval * kap
        R1 = (math.log(Q[k]) - math.log(Qt[k])) / n
        R2 = (math.log(Qt[k]) - math.log(W[k])) / n
        s = (math.log(W[k]) - math.log(N[k])) / n
        rows.append(dict(k=k, kappa=kap, lam=lam,
                         R1=R1, R1_pred=kap * psi(lam), R1_res=R1 - kap * psi(lam),
                         R2=R2, R2_pred=-kap * math.log(kap) if kap > 0 else 0,
                         R2_res=R2 + kap * math.log(kap) if kap > 0 else 0,
                         s=s,
                         reconstructed_logN=math.log(Q[k]) / n - kap * psi(lam)
                         + kap * math.log(kap) - s if kap > 0 else None,
                         true_logN=math.log(N[k]) / n))
    return dict(tag=tag, n=n, m=len(edges), c=cval, rows=rows)


rows = []
random.seed(20261104)
for n in range(8, 14):
    for cval in (3, 4, 6):
        for seed in range(3):
            E = [e for e in itertools.combinations(range(n), 2)
                 if random.random() < cval / n]
            rows.append(analyse(n, E, 'ER_n%d_c%d_s%d' % (n, cval, seed), cval))

# FSS of R1_res and R2_res at kappa in [0.45,0.55]
fss = []
for cval in (3, 4, 6):
    for n in range(8, 14):
        r1, r2 = [], []
        for r in rows:
            if r['n'] != n or r['c'] != cval:
                continue
            for z in r['rows']:
                if 0.45 <= z['kappa'] <= 0.55:
                    r1.append(z['R1_res'])
                    r2.append(z['R2_res'])
        if r1:
            fss.append(dict(c=cval, n=n, count=len(r1),
                            mean_R1_res=sum(r1) / len(r1),
                            mean_R2_res=sum(r2) / len(r2),
                            max_abs_R1=max(abs(x) for x in r1),
                            max_abs_R2=max(abs(x) for x in r2)))
payload = dict(
    title='R2188b two-rate split of the degree-sequence normal form',
    definitions=dict(Q_k='e_k(d) over ALL k-sets', Qt_k='sum_{A pf} prod_{v in A} d_v',
                     W_k='sum_{A pf} w(A)', N_k='# pf k-sets'),
    conjectured_rates=dict(R1='kappa*psi(c kappa), psi=lam/2-log(lam)-1/(2lam) for lam>=1',
                           R2='-kappa log kappa'),
    normal_form='(1/n)log N_k = Phi_deg - kappa psi(c kappa) + kappa log kappa - s(kappa)',
    L_equation='Phi_deg(kappa_q) - kappa_q psi(c kappa_q) + kappa_q log kappa_q '
               '= s(kappa_q)  (no Bethe/RS/Kahn input)',
    summary=dict(graphs=len(rows), n_range=[8, 13]),
    fss=fss,
    examples=[dict(tag=r['tag'], n=r['n'], c=r['c'], rows=r['rows'][:8])
              for r in rows[:4]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('FSS at kappa in [0.45,0.55]:')
for f in fss:
    print('  c=%d n=%2d cnt=%2d R1_res=%+.5f R2_res=%+.5f maxabs=(%.4f,%.4f)'
          % (f['c'], f['n'], f['count'], f['mean_R1_res'], f['mean_R2_res'],
             f['max_abs_R1'], f['max_abs_R2']))
print('JSON ->', OUT)
