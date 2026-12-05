# -*- coding: utf-8 -*-
import sys, os, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1531a_Rrec as rr
import sympy as sp

t = sp.symbols('t')

def cycle_R(n, g, pairing):
    # positions of terminals
    p = [0]
    for i in range(3):
        p.append(p[-1] + g[i])
    assert p[-1] + g[3] == n, (n, g, p)
    if pairing == 'adj':      # pairs (t0,t1) and (t2,t3)
        lab = {p[0]:0, p[1]:1, p[2]:2, p[3]:3}
    elif pairing == 'cross':  # pairs (t0,t2) and (t1,t3)
        lab = {p[0]:0, p[2]:1, p[1]:2, p[3]:3}
    order = [None]*n
    used = set()
    for v,l in lab.items():
        order[l] = v
    rest = [v for v in range(n) if v not in lab]
    for i,v in enumerate(rest):
        order[4+i] = v
    mp = {v:i for i,v in enumerate(order)}
    E = [(i,(i+1)%n) for i in range(n)]
    E2 = [tuple(sorted((mp[a],mp[b]))) for a,b in E]
    return rr.N_X_R(n, [tuple(e) for e in E2], (0,1,2,3))[2]

def topoly(R):
    return sum(c*t**i for i,c in enumerate(R))

res = {}
for n in range(4, 11):
    rows = []
    seen = set()
    for g in itertools.product(range(1,n), repeat=4):
        if sum(g) != n: continue
        g = tuple(g)
        for pairing in ('adj','cross'):
            R = cycle_R(n, g, pairing)
            P = sp.factor(topoly(R))
            rows.append({'g': g, 'pairing': pairing, 'R': R, 'factor': str(P)})
    res[n] = rows
    # summarise: print distinct factor forms
    forms = {}
    for r in rows:
        forms.setdefault(r['factor'], []).append((r['g'], r['pairing']))
    print('n=',n,'#cases',len(rows),'#distinct factor forms',len(forms))
    for f, cases in list(forms.items())[:12]:
        print('   ', f, ' e.g.', cases[:2], 'count', len(cases))
    # check nonneg of coefficients
    bad = [c for c in rows if any(x<0 for x in c['R'])]
    print('   neg-coeff cases:', len(bad))
with open('decycling_results/finiten/r1548a_cycles2.json','w') as f:
    json.dump(res, f)
print('DONE')
