# -*- coding: utf-8 -*-
import sys, os, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1531a_Rrec as rr

def cyc_R(n, terms):
    # cycle 0-1-..-(n-1)-0, terminals = terms (renumber so terminals -> 0,1,2,3 in order)
    E = [(i, (i+1)%n) for i in range(n)]
    # build relabel: terminals in sorted order -> 0..3 ; others -> 4..
    order = list(terms) + [v for v in range(n) if v not in terms]
    mp = {v:i for i,v in enumerate(order)}
    E2 = [tuple(sorted((mp[a],mp[b]))) for a,b in E]
    # dedupe parallel? cycle has none
    n2 = n
    return rr.N_X_R(n2, [tuple(e) for e in E2], (0,1,2,3))[2]

out = {}
for n in range(4, 13):
    seen = {}
    for terms in itertools.combinations(range(n), 4):
        # gaps between consecutive terminals around the cycle
        t = list(terms)
        gaps = tuple(t[i+1]-t[i] for i in range(3)) + (n-3-(t[3]-t[0])+ 0,)
        # compute R
        R = cyc_R(n, t)
        key = tuple(sorted([gaps] + [gaps[::-1]]))  # crude reflection
        # store by sorted gaps of the minimal rotation: use canonical: sort the 4 gaps cyclically
        tail = min(tuple(gaps[i:]+gaps[:i]) for i in range(4))
        tail = min(tail, tuple([tail[0]]+list(tail[1:])[::-1]))
        if tail not in seen:
            seen[tail] = (t, gaps, R)
    out[n] = {str(k): {'terms': v[0], 'gaps': v[1], 'R': v[2]} for k,v in sorted(seen.items())}
    for k,v in sorted(seen.items()):
        print(n, 'gaps', k, 'R', v[2])
print('JSON_DONE')
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'r1548a_cycles.json'), 'w') as f:
    json.dump(out, f)
