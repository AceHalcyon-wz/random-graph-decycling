# -*- coding: utf-8 -*-
"""R1740: layer decomposition of S at level k=5 (m = 2n-5), enumerated once per graph.

Layer contributions (forced by c_A + c_B = 5 and the eta table):
  (4,1): t_B = I  =>  + c_SI(4,1)                      [call A, >= 0 automatically]
  (2,3): c_A = 2  =>  -[c_T1T2 + c_P](2,3)             [call C, <= 0 automatically]
  (3,2): mixed    =>  c_SI - c_T1T2 - c_P              [call B]
  (1,4): t_A = I  =>  0
So S = A + B + C with A >= 0, C <= 0, and only B is mixed.
"""
from __future__ import annotations
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def unpack(n, dist):
    states = []
    for (ka, kb), w in dist.items():
        PA = [(ka >> (4 * v)) & 15 for v in range(n)]
        PB = [(kb >> (4 * v)) & 15 for v in range(n)]
        states.append((PA, PB, len(set(PA)), len(set(PB)), w))
    return states


def ty(P, g, a, b):
    if P[g] == P[a] and P[g] == P[b]:
        return 'I'
    if P[g] == P[a]:
        return 'T1'
    if P[g] == P[b]:
        return 'T2'
    if P[a] == P[b]:
        return 'P'
    return 'S'


NEG = {('T1', 'T2'), ('P', 'S'), ('P', 'T1'), ('P', 'T2'), ('P', 'P')}


def scan(n, states, triples):
    out = []
    for (g, a, b) in triples:
        A = Bp = Bn = Cn = 0
        for (PA, PB, cA, cB, w) in states:
            if cA + cB != 5:
                continue
            tx, ty_ = ty(PA, g, a, b), ty(PB, g, a, b)
            s = 1 if (tx == 'S' and ty_ == 'I') else (-1 if (tx, ty_) in NEG else 0)
            if s == 0:
                continue
            if (cA, cB) == (4, 1):
                A += w
            elif (cA, cB) == (3, 2):
                if s > 0:
                    Bp += w
                else:
                    Bn += w
            elif (cA, cB) == (2, 3):
                Cn += w
        out.append((A, Bp - Bn, -Cn, Bp, Bn))
    return out


def sample_k5(n, rng, tries=8000, mintarget=3):
    m = 2 * n - 5
    if 2 * m < mintarget * n:
        return None
    for _ in range(tries):
        es = set()
        while len(es) < m:
            u, v = rng.randrange(n), rng.randrange(n)
            if u != v:
                es.add((min(u, v), max(u, v)))
        d = [0] * n
        for (u, v) in es:
            d[u] += 1
            d[v] += 1
        if min(d) >= mintarget:
            return sorted(es)
    return None


def main():
    rng = random.Random(1010)
    st = dict(tot=0, B_le0=0, S_le0=0, A_pos=0, neg_ok=0, bp_le_bn=0)
    rows = []
    for n in (10, 11, 12):
        for _ in range(2):
            es = sample_k5(n, rng)
            if es is None:
                continue
            res = enumerate_valid(n, es, want_masks=False, dedupe=True)
            states = unpack(n, res['dist'])
            adj = [[False] * n for _ in range(n)]
            for (u, v) in es:
                adj[u][v] = adj[v][u] = True
            triples = [(g, a2, b2) for g in range(n) for a2 in range(g + 1, n)
                       for b2 in range(a2 + 1, n)
                       if not (adj[g][a2] or adj[g][b2] or adj[a2][b2])]
            for (A, B, C, Bp, Bn) in scan(n, states, triples):
                S = A + B + C
                st['tot'] += 1
                st['B_le0'] += (B <= 0)
                st['bp_le_bn'] += (Bp <= Bn)
                st['S_le0'] += (S <= 0)
                st['A_pos'] += (A > 0)
                st['neg_ok'] += (C <= 0)
                if len(rows) < 20:
                    rows.append(dict(n=n, A=A, B=B, C=C, S=S, Bp=Bp, Bn=Bn))
            print('n=%d m=%d states=%d triples=%d cum=%d'
                  % (n, len(es), len(states), len(triples), st['tot']), flush=True)
    t = st['tot']
    print('level-5 layers: cases %d' % t)
    print('  C<=0 %d ; A>0 %d ; B<=0 %d ; Bp<=Bn %d ; S<=0 %d  (all out of %d)'
          % (st['neg_ok'], st['A_pos'], st['B_le0'], st['bp_le_bn'], st['S_le0'], t))
    for r in rows[:10]:
        print('   n=%d A=%d B=%d C=%d S=%d (Bp=%d Bn=%d)'
              % (r['n'], r['A'], r['B'], r['C'], r['S'], r['Bp'], r['Bn']))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(stats=st, rows=rows),
              open(os.path.join(OUT, 'r1740_k5_layers.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
